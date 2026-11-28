#include "reference.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <memory>

#include "config.h"
#include "embedded_data.h"
#include "htslib/sam.h"
#include "ref_gaps.h"
#include "util.h"

namespace lsv {

Reference::Reference(const std::string &fa) : fasta(fa) {
    std::string fai = fasta + ".fai";
    if (!file_exists(fasta)) throw InputError("reference FASTA does not exist: " + fasta);
    if (!file_exists(fai))
        throw InputError("reference FASTA index not found: " + fai + " (create it with 'samtools faidx " + fasta + "')");
    if (ends_with(fasta, ".gz"))
        throw InputError("compressed reference FASTA is not supported; please provide an uncompressed, indexed FASTA");
    LineReader r(fai);
    std::string line;
    int ln = 0;
    while (r.next(line)) {
        ++ln;
        if (strip(line).empty() || line[0] == '#') continue;
        auto c = split(line, '\t');
        if (c.size() < 5) throw InputError("malformed FASTA index " + fai + ":" + std::to_string(ln));
        entries.push_back({c[0], std::stoll(c[1]), std::stoll(c[2]), std::stoll(c[3]), std::stoll(c[4])});
    }
    for (size_t i = 0; i < entries.size(); ++i) by_name[entries[i].name] = i;
}

std::string Reference::fetch(const std::string &name, int64_t start, int64_t end) const {
    auto it = by_name.find(name);
    if (it == by_name.end()) throw InputError("contig " + name + " not found in reference index");
    const FaiEntry &e = entries[it->second];
    start = std::max<int64_t>(0, start);
    end = std::min(end, e.length);
    if (end <= start) return "";
    int64_t lb = e.line_bases, lB = e.line_bytes;
    int64_t o0 = e.offset + (start / lb) * lB + start % lb;
    int64_t o1 = e.offset + ((end - 1) / lb) * lB + (end - 1) % lb + 1;
    std::unique_ptr<FILE, int (*)(FILE *)> fh(std::fopen(fasta.c_str(), "rb"), std::fclose);
    if (!fh) throw InputError("cannot open " + fasta);
    std::string raw(o1 - o0, '\0');
    if (fseeko(fh.get(), o0, SEEK_SET) != 0 || std::fread(&raw[0], 1, raw.size(), fh.get()) != raw.size())
        throw InputError("reference index does not match FASTA content near " + name + ":" + std::to_string(start));
    std::string seq;
    seq.reserve(end - start);
    for (char c : raw)
        if (c != '\n' && c != '\r') seq += (char)std::toupper((unsigned char)c);
    if ((int64_t)seq.size() != end - start)
        throw InputError("reference index does not match FASTA content near " + name + ":" + std::to_string(start));
    return seq;
}

int64_t Genome::total_length() const {
    int64_t t = 0;
    for (auto l : lengths) t += l;
    return t;
}

BamInfo bam_info(const std::string &path) {
    BamInfo b;
    samFile *fp = sam_open(path.c_str(), "r");
    if (!fp) throw std::runtime_error("cannot open alignment file: " + path);
    sam_hdr_t *h = sam_hdr_read(fp);
    if (!h) { sam_close(fp); throw std::runtime_error("cannot read header of: " + path); }
    kstring_t ks = {0, 0, nullptr};
    if (sam_hdr_find_tag_hd(h, "SO", &ks) == 0 && ks.s) b.sort_order = ks.s;
    free(ks.s);
    hts_idx_t *idx = sam_index_load(fp, path.c_str());
    b.has_index = idx != nullptr;
    for (int i = 0; i < sam_hdr_nref(h); ++i) {
        b.names.emplace_back(sam_hdr_tid2name(h, i));
        b.lengths.push_back((int64_t)sam_hdr_tid2len(h, i));
        uint64_t m = 0, u = 0;
        if (idx) hts_idx_get_stat(idx, i, &m, &u);
        b.mapped.push_back((int64_t)m);
        b.unmapped.push_back((int64_t)u);
    }
    if (idx) hts_idx_destroy(idx);
    sam_hdr_destroy(h);
    sam_close(fp);
    return b;
}

Genome load_genome(const std::string &bam, const Reference &ref, const std::string &alt_ctg_file) {
    if (!file_exists(bam)) throw InputError("input BAM does not exist: " + bam);
    std::string low = bam;
    std::transform(low.begin(), low.end(), low.begin(), ::tolower);
    if (ends_with(low, ".cram"))
        throw InputError("CRAM input is not supported; convert it to BAM first (samtools view -b -T ref.fa in.cram)");
    BamInfo b = bam_info(bam);
    if (!b.sort_order.empty() && b.sort_order != "coordinate")
        throw InputError("BAM must be coordinate sorted (@HD SO:" + b.sort_order +
                         "); use the Longranger phased_possorted_bam.bam or sort it with 'samtools sort'");
    if (!b.has_index) throw InputError("BAM index not found for " + bam + "; create it with 'samtools index " + bam + "'");
    if (b.names.empty()) throw InputError("BAM header has no @SQ lines");
    std::vector<std::string> mism;
    for (size_t i = 0; i < b.names.size(); ++i) {
        auto it = ref.by_name.find(b.names[i]);
        if (it == ref.by_name.end()) {
            if (b.mapped[i] > 0) mism.push_back(b.names[i] + " (missing from reference)");
        } else if (ref.entries[it->second].length != b.lengths[i]) {
            mism.push_back(b.names[i] + " (BAM length " + std::to_string(b.lengths[i]) + " != reference length " +
                           std::to_string(ref.entries[it->second].length) + ")");
        }
    }
    if (!mism.empty()) {
        std::vector<std::string> head(mism.begin(), mism.begin() + std::min<size_t>(10, mism.size()));
        throw InputError("the reference FASTA does not match the BAM header: " + join(head, "; ") +
                         (mism.size() > 10 ? " ..." : "") + ". Use the same reference that was used for alignment.");
    }
    Genome g;
    g.names = b.names;
    g.lengths = b.lengths;
    g.mapped = b.mapped;
    for (int i = 0; i < (int)g.names.size(); ++i) g.name2tid[g.names[i]] = i;
    if (!alt_ctg_file.empty() && data_file_exists(alt_ctg_file)) {
        std::set<std::string> alt;
        for (const auto &l : read_lines(alt_ctg_file)) {
            std::string s = strip(l);
            if (!s.empty()) alt.insert(s);
        }
        for (int i = 0; i < g.n(); ++i)
            if (alt.count(g.names[i])) g.alt_tids.insert(i);
    }
    return g;
}

bool data_file_exists(const std::string &path) {
    if (starts_with(path, EMBEDDED_PREFIX)) return embedded_file(path.substr(EMBEDDED_PREFIX.size())) != nullptr;
    return file_exists(path);
}

static std::unique_ptr<LineReader> open_lines(const std::string &path) {
    if (starts_with(path, EMBEDDED_PREFIX)) {
        const EmbeddedFile *f = embedded_file(path.substr(EMBEDDED_PREFIX.size()));
        if (!f) throw InputError("bundled data file missing: " + path);
        return std::unique_ptr<LineReader>(new LineReader(f->data, f->size));
    }
    return std::unique_ptr<LineReader>(new LineReader(path));
}

std::vector<std::string> read_lines(const std::string &path) {
    auto r = open_lines(path);
    std::vector<std::string> out;
    std::string line;
    while (r->next(line)) out.push_back(line);
    return out;
}

std::vector<std::tuple<std::string, int64_t, int64_t>> read_bed(const std::string &path) {
    std::vector<std::tuple<std::string, int64_t, int64_t>> out;
    auto r = open_lines(path);
    std::string line;
    while (r->next(line)) {
        if (strip(line).empty() || starts_with(line, "#") || starts_with(line, "track") || starts_with(line, "browser"))
            continue;
        auto c = split(line, '\t');
        if (c.size() < 3) throw InputError("malformed BED line in " + path + ": " + strip(line).substr(0, 80));
        out.emplace_back(c[0], std::stoll(c[1]), std::stoll(c[2]));
    }
    return out;
}

std::vector<int64_t> bed_bin_keys(const std::string &path, const std::unordered_map<std::string, int> &name2tid,
                                  int bin_size) {
    std::vector<int64_t> keys;
    for (const auto &r : read_bed(path)) {
        auto it = name2tid.find(std::get<0>(r));
        int64_t s = std::get<1>(r), e = std::get<2>(r);
        if (it == name2tid.end() || e <= s) continue;
        for (int64_t pos = s; pos < e; pos += bin_size)
            keys.push_back((int64_t)it->second * FIX_LENGTH + (pos - pos % bin_size));
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    return keys;
}

GapSummary write_reference_gaps(const std::string &fasta, const std::string &out_bed, int min_len) {
    ref_gaps_t g;
    std::memset(&g, 0, sizeof g);
    int ret = ref_gaps_scan(fasta.c_str(), min_len, &g);
    if (ret != 0) {
        ref_gaps_destroy(&g);
        if (ret == -1) throw InputError("cannot open reference FASTA " + fasta);
        if (ret == -3) throw std::bad_alloc();
        throw InputError("cannot read reference FASTA " + fasta + " (read error or not FASTA)");
    }
    GapSummary s;
    s.bed = out_bed;
    s.min_length = min_len;
    s.contigs = g.n_ctg;
    OutFile f(out_bed);
    for (int64_t i = 0; i < g.n; ++i) {
        f.write(fmt("%s\t%lld\t%lld\n", g.ctg_name[g.ctg[i]], (long long)g.beg[i], (long long)g.end[i]));
        s.bp += g.end[i] - g.beg[i];
    }
    s.gaps = g.n;
    f.close();
    ref_gaps_destroy(&g);
    return s;
}

}  // namespace lsv
