#include "svio.h"

#include <algorithm>
#include <ctime>
#include <map>
#include <set>

#include "util.h"

namespace lsv {

std::vector<BedpeCall> read_bedpe(const std::string &path, const std::string &source) {
    std::vector<BedpeCall> out;
    LineReader r(path);
    std::string line;
    while (r.next(line)) {
        if (strip(line).empty() || line[0] == '#') continue;
        auto c = split(line, '\t');
        if (source == "cnv")
            out.push_back({c[0], std::stoll(c[1]), c[3], std::stoll(c[4]), c[6], c[7], c[9], c[10], c[8], c[12], source});
        else
            out.push_back({c[0], std::stoll(c[1]), c[3], std::stoll(c[4]), c[6], c[7], c[8], c[9], c[10],
                           c.size() > 11 ? c[11] : "", source});
    }
    return out;
}

namespace {

int source_rank(const std::string &s) {
    static const char *const P[] = {"small_deletion", "small_insertion", "large_sv", "cnv"};
    for (int i = 0; i < 4; ++i)
        if (s == P[i]) return i;
    return 4;
}

std::string fragment_support(const std::string &info) {
    for (const auto &kv : split(info, ';'))
        if (starts_with(kv, "NUM_FRAGMENT_SUPPORT=")) return kv.substr(21);
    return "";
}

// one record per event across output files; returns the kept indices and notes[kept] = [(source, support)]
std::vector<size_t> collapse_duplicates(const std::vector<BedpeCall> &calls,
                                        std::map<size_t, std::vector<std::pair<std::string, std::string>>> &notes,
                                        double min_recip = 0.5) {
    std::vector<size_t> idx;
    for (size_t i = 0; i < calls.size(); ++i) {
        const auto &c = calls[i];
        if (c.filt == "PASS" && c.chrom1 == c.chrom2 && (c.svtype == "DEL" || c.svtype == "DUP" || c.svtype == "INV") &&
            c.start2 > c.start1)
            idx.push_back(i);
    }
    std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        int ra = source_rank(calls[a].source), rb = source_rank(calls[b].source);
        if (ra != rb) return ra < rb;
        if (calls[a].chrom1 != calls[b].chrom1) return calls[a].chrom1 < calls[b].chrom1;
        return calls[a].start1 < calls[b].start1;
    });
    std::map<std::pair<std::string, std::string>, std::vector<std::pair<int64_t, int64_t>>> kept;   // (start, index)
    std::map<std::pair<std::string, std::string>, int64_t> longest;
    std::set<size_t> drop;
    for (size_t i : idx) {
        const auto &c = calls[i];
        auto key = std::make_pair(c.chrom1, c.svtype);
        auto &lst = kept[key];
        int64_t lg = longest.count(key) ? longest[key] : 0;
        auto lo = std::lower_bound(lst.begin(), lst.end(), std::make_pair(c.start1 - lg, (int64_t)-1));
        auto hi = std::lower_bound(lst.begin(), lst.end(), std::make_pair(c.start2, (int64_t)-1));
        int64_t dup = -1;
        for (auto it = lo; it < hi; ++it) {
            const auto &k = calls[it->second];
            if (k.source == c.source) continue;
            int64_t o = std::min(k.start2, c.start2) - std::max(k.start1, c.start1);
            if (o > 0 && o >= min_recip * (k.start2 - k.start1) && o >= min_recip * (c.start2 - c.start1)) {
                dup = it->second;
                break;
            }
        }
        if (dup < 0) {
            lst.insert(std::upper_bound(lst.begin(), lst.end(), std::make_pair(c.start1, (int64_t)i)),
                       std::make_pair(c.start1, (int64_t)i));
            longest[key] = std::max(lg, c.start2 - c.start1);
        } else {
            drop.insert(i);
            notes[(size_t)dup].emplace_back(c.source, fragment_support(c.info));
        }
    }
    std::vector<size_t> out;
    for (size_t i = 0; i < calls.size(); ++i)
        if (!drop.count(i)) out.push_back(i);
    return out;
}

}  // namespace

int64_t write_vcf(const std::string &path, const std::string &sample, const Genome &genome, const Reference &ref,
                  const std::vector<BedpeCall> &all, const std::string &version, const std::string &command,
                  HapDepth *hap_depth, bool collapse) {
    std::map<size_t, std::vector<std::pair<std::string, std::string>>> notes0;
    std::vector<size_t> keep;
    if (collapse) keep = collapse_duplicates(all, notes0);
    else for (size_t i = 0; i < all.size(); ++i) keep.push_back(i);
    std::vector<BedpeCall> calls;
    std::map<size_t, std::vector<std::pair<std::string, std::string>>> notes;   // by position in `calls`
    for (size_t k = 0; k < keep.size(); ++k) {
        calls.push_back(all[keep[k]]);
        auto it = notes0.find(keep[k]);
        if (it != notes0.end()) notes[k] = it->second;
    }
    // per-haplotype depth genotypes of PASS deletions up to 50 kb
    std::map<size_t, HapState> states;
    if (hap_depth) {
        std::vector<std::string> order;
        std::map<std::string, std::vector<size_t>> by_chrom;
        for (size_t i = 0; i < calls.size(); ++i) {
            const auto &c = calls[i];
            if (c.filt == "PASS" && c.svtype == "DEL" && c.chrom1 == c.chrom2 && 0 < c.start2 - c.start1 &&
                c.start2 - c.start1 <= 50000) {
                if (!by_chrom.count(c.chrom1)) order.push_back(c.chrom1);
                by_chrom[c.chrom1].push_back(i);
            }
        }
        for (const auto &ch : order) {
            if (!genome.name2tid.count(ch)) continue;
            std::vector<std::pair<int64_t, int64_t>> iv;
            for (size_t i : by_chrom[ch]) iv.emplace_back(calls[i].start1, calls[i].start2);
            auto st = hap_depth->deletion_states(ch, iv);
            for (size_t k = 0; k < st.size(); ++k) states[by_chrom[ch][k]] = st[k];
        }
    }
    struct Rec { int tid; int64_t pos; std::string line; };
    std::vector<Rec> recs;
    for (size_t i = 0; i < calls.size(); ++i) {
        const auto &c = calls[i];
        if (c.filt != "PASS") continue;
        if (!genome.name2tid.count(c.chrom1)) continue;
        int64_t pos0 = std::max<int64_t>(c.start1, 1);
        std::string base = ref.fetch(c.chrom1, pos0 - 1, pos0);
        if (base.empty()) base = "N";
        std::string sid = "LinkedSV_" + c.source + "_" + std::to_string(i + 1);
        std::vector<std::string> info{"SOURCE=" + c.source};
        auto nt = notes.find(i);
        if (nt != notes.end()) {
            std::set<std::string> srcs;
            for (const auto &x : nt->second) srcs.insert(x.first);
            info.push_back("ALSO_FOUND_BY=" + join(std::vector<std::string>(srcs.begin(), srcs.end()), ","));
            bool any = false;
            int64_t mx = 0;
            for (const auto &x : nt->second)
                if (!x.second.empty()) { int64_t v = std::stoll(x.second); mx = any ? std::max(mx, v) : v; any = true; }
            if (any) info.push_back("FRAGMENT_SUPPORT=" + std::to_string(mx));
        }
        std::string alt;
        if ((c.svtype == "DEL" || c.svtype == "DUP" || c.svtype == "INV") && c.chrom1 == c.chrom2) {
            int64_t end = c.start2, ln = end - c.start1;
            int64_t svlen = c.svtype == "DEL" ? -ln : ln;
            alt = "<" + c.svtype + ">";
            info.insert(info.begin(), {"SVTYPE=" + c.svtype, "END=" + std::to_string(end), "SVLEN=" + std::to_string(svlen)});
        } else if (c.svtype == "INS" && c.chrom1 == c.chrom2) {
            alt = "<INS>";
            info.insert(info.begin(), {"SVTYPE=INS", "END=" + std::to_string(pos0), "SVLEN=" + std::to_string(std::stoll(c.svlen))});
        } else {
            std::string mate = c.chrom2 + ":" + std::to_string(std::max<int64_t>(c.start2, 1));
            alt = "N[" + mate + "[";
            info.insert(info.begin(), {"SVTYPE=BND", "CHR2=" + c.chrom2, "END2=" + std::to_string(c.start2),
                                       "ORIG_SVTYPE=" + c.svtype});
        }
        std::string qual = (c.qual != "" && c.qual != ".") ? c.qual : ".";
        std::string gt = "./.";
        auto si = states.find(i);
        if (si != states.end()) {
            const HapState &st = si->second;
            gt = st.genotype != "0/0" ? st.genotype : "./.";
            if (st.hap()) info.push_back("HAP=" + (st.hap() == 3 ? std::string("both") : std::to_string(st.hap())));
            if (st.r1 == st.r1 && st.r2 == st.r2) info.push_back(fmt("HP_DEPTH_RATIO=%.2f,%.2f", st.r1, st.r2));
        }
        recs.push_back({genome.name2tid.at(c.chrom1), pos0,
                        c.chrom1 + "\t" + std::to_string(pos0) + "\t" + sid + "\t" + base + "\t" + alt + "\t" + qual +
                            "\tPASS\t" + join(info, ";") + "\tGT\t" + gt + "\n"});
    }
    std::stable_sort(recs.begin(), recs.end(),
                     [](const Rec &a, const Rec &b) { return a.tid != b.tid ? a.tid < b.tid : a.pos < b.pos; });
    OutFile f(path);
    char date[16];
    std::time_t t = std::time(nullptr);
    std::tm tmv;
    localtime_r(&t, &tmv);
    std::strftime(date, sizeof date, "%Y%m%d", &tmv);
    f.write("##fileformat=VCFv4.2\n");
    f.write(std::string("##fileDate=") + date + "\n");
    f.write("##source=LinkedSV " + version + "\n");
    f.write("##command=" + command + "\n");
    f.write("##reference=file://" + ref.fasta + "\n");
    for (int i = 0; i < genome.n(); ++i)
        f.write("##contig=<ID=" + genome.names[i] + ",length=" + std::to_string(genome.lengths[i]) + ">\n");
    f.write("##ALT=<ID=DEL,Description=\"Deletion\">\n##ALT=<ID=DUP,Description=\"Duplication\">\n"
            "##ALT=<ID=INV,Description=\"Inversion\">\n##ALT=<ID=INS,Description=\"Insertion\">\n");
    f.write("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant\">\n"
            "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length of the variant\">\n"
            "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Chromosome of the second breakpoint\">\n"
            "##INFO=<ID=END2,Number=1,Type=Integer,Description=\"Second breakpoint position (0-based)\">\n"
            "##INFO=<ID=ORIG_SVTYPE,Number=1,Type=String,Description=\"LinkedSV SV type of a breakend call\">\n"
            "##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"Evidence: large_sv (barcodes), "
            "small_deletion (assembly/read pairs), small_insertion (assembly), cnv (read depth)\">\n"
            "##INFO=<ID=ALSO_FOUND_BY,Number=.,Type=String,Description=\"Other LinkedSV sources that reported the "
            "same event (reciprocal overlap >= 0.5; written once)\">\n"
            "##INFO=<ID=FRAGMENT_SUPPORT,Number=1,Type=Integer,Description=\"Linked-read fragments supporting the "
            "event in the large-SV caller\">\n"
            "##INFO=<ID=HAP,Number=1,Type=String,Description=\"Haplotype (HP tag) carrying the deletion: 1, 2 or both, "
            "from per-haplotype read depth\">\n"
            "##INFO=<ID=HP_DEPTH_RATIO,Number=2,Type=Float,Description=\"Read depth of haplotypes 1 and 2 between "
            "the breakpoints relative to their flanks\">\n");
    f.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype: deletions from per-haplotype read depth "
            "(0/1, 1/1), otherwise not inferred (./.)\">\n");
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n");
    for (const auto &r : recs) f.write(r.line);
    f.close();
    return (int64_t)recs.size();
}

}  // namespace lsv
