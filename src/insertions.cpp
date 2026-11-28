#include "insertions.h"

#include <algorithm>
#include <numeric>
#include <set>
#include <unordered_set>

#include "util.h"

namespace lsv {

namespace {

const char *const FAMILIES[] = {"none", "Alu", "L1", "SVA", "ERV", "Simple", "other_rep"};

int rmsk_family(const std::string &fam_name, const std::string &cls) {
    if (fam_name == "Alu") return 1;
    if (fam_name == "L1") return 2;
    if (fam_name == "SVA") return 3;
    if (fam_name == "ERVK" || fam_name == "ERV1" || fam_name == "ERVL" || fam_name == "ERVL-MaLR") return 4;
    if (cls == "Simple_repeat" || cls == "Low_complexity" || cls == "Satellite") return 5;
    return 6;
}

int64_t default_size(const std::string &f) {
    if (f == "Alu") return 320;
    if (f == "L1") return 4700;
    if (f == "SVA") return 2000;
    if (f == "ERV") return 150;
    if (f == "unmapped") return 400;
    if (f == "none") return 3000;
    return 400;
}

// collections.Counter in insertion order; most_common() = stable sort by count (descending)
struct Counter {
    std::vector<std::pair<std::string, int64_t>> v;
    void add(const std::string &k, int64_t n = 1) {
        for (auto &x : v)
            if (x.first == k) { x.second += n; return; }
        v.emplace_back(k, n);
    }
    int64_t get(const std::string &k) const {
        for (auto &x : v)
            if (x.first == k) return x.second;
        return 0;
    }
    std::vector<std::pair<std::string, int64_t>> most_common() const {
        auto o = v;
        std::stable_sort(o.begin(), o.end(), [](const std::pair<std::string, int64_t> &a,
                                                const std::pair<std::string, int64_t> &b) { return a.second > b.second; });
        return o;
    }
};

}  // namespace

RepeatIndex::RepeatIndex(const std::string &path, const Genome &genome) : genome_(genome) {
    std::set<std::string> want(genome.names.begin(), genome.names.end());
    LineReader r(path);
    std::string line;
    int64_t n = 0;
    while (r.next(line)) {
        auto c = split(line, '\t');
        if (c.size() < 16 || !want.count(c[5])) continue;
        int fam = rmsk_family(c[12], c[11]);
        int64_t st = std::stoll(c[13]), en = std::stoll(c[14]), lf = std::stoll(c[15]);
        Row row;
        row.s = std::stoll(c[6]);
        row.e = std::stoll(c[7]);
        row.fam = fam;
        if (c[9] == "+") { row.a = st; row.b = en; row.L = en - lf; row.strand = 1; }
        else { row.a = lf; row.b = en; row.L = en - st; row.strand = -1; }
        t_[c[5]].push_back(row);
        ++n;
    }
    for (auto &kv : t_)
        std::sort(kv.second.begin(), kv.second.end(), [](const Row &x, const Row &y) {
            return std::tie(x.s, x.e, x.fam, x.a, x.b, x.L, x.strand) < std::tie(y.s, y.e, y.fam, y.a, y.b, y.L, y.strand);
        });
    LOG_INFO("repeat annotation: %lld intervals on %zu contig(s) from %s", (long long)n, t_.size(), path.c_str());
}

bool RepeatIndex::at(const std::string &chrom, int64_t pos, MateClass &out) const {
    auto it = t_.find(chrom);
    if (it == t_.end()) return false;
    const auto &t = it->second;
    int64_t i = (int64_t)(std::upper_bound(t.begin(), t.end(), pos, [](int64_t p, const Row &r) { return p < r.s; }) -
                          t.begin()) - 1;
    for (int64_t j = i; j > std::max<int64_t>(-1, i - 5); --j) {
        if (t[j].s <= pos && pos < t[j].e) {
            int64_t off = pos - t[j].s;
            out.family = FAMILIES[t[j].fam];
            out.cons_pos = t[j].strand > 0 ? t[j].a + off : t[j].b - off;
            out.cons_len = t[j].L;
            return true;
        }
    }
    return false;
}

bool RepeatIndex::classify(const MateEvRec &r, MateClass &out) { return at(genome_.names[r.mtid], r.mpos, out); }

std::string call_mate_insertions(const Genome &genome, const Mapped<MateEvRec> &mate_ev,
                                 const Mapped<ClipSiteRec> &clip_sites, MateClassifier &rep, MateInsSummary &summary,
                                 int min_reads, int min_clips, int min_barcodes, double min_purity, int max_gap,
                                 int win, int slop, int min_side_reads, int min_side_family) {
    summary = MateInsSummary();
    summary.records = mate_ev.size();
    Counter by_family;
    std::string lines;
    if (mate_ev.empty()) return lines;
    std::set<int> tids;
    for (const auto &r : mate_ev) tids.insert(r.tid);
    for (int tid : tids) {
        std::vector<const MateEvRec *> F, R;
        for (const auto &r : mate_ev)
            if (r.tid == tid) (r.rev == 0 ? F : R).push_back(&r);
        auto bypos = [](const MateEvRec *a, const MateEvRec *b) { return a->pos < b->pos; };
        std::stable_sort(F.begin(), F.end(), bypos);
        std::stable_sort(R.begin(), R.end(), bypos);
        std::vector<int64_t> fp, rp;
        for (auto *r : F) fp.push_back(r->pos);
        for (auto *r : R) rp.push_back(r->pos);
        std::vector<const ClipSiteRec *> cs;
        for (const auto &c : clip_sites)
            if (c.tid == tid) cs.push_back(&c);
        std::stable_sort(cs.begin(), cs.end(), [](const ClipSiteRec *a, const ClipSiteRec *b) { return a->pos < b->pos; });
        std::vector<int64_t> cpos;
        for (auto *c : cs) cpos.push_back(c->pos);
        const std::string &chrom = genome.names[tid];
        struct Site { int64_t p; std::vector<const MateEvRec *> f, r; int64_t clipR, clipL; };
        std::vector<Site> sites;
        int64_t last = -1000000000000LL;
        for (size_t i = 0; i < fp.size(); ++i) {
            int64_t p0 = fp[i];
            if (p0 - last < 100) continue;
            int64_t fa = std::lower_bound(fp.begin(), fp.end(), p0 - win) - fp.begin();
            int64_t fb = std::upper_bound(fp.begin(), fp.end(), p0 + slop) - fp.begin();
            int64_t ra = std::lower_bound(rp.begin(), rp.end(), p0 - slop) - rp.begin();
            int64_t rb = std::upper_bound(rp.begin(), rp.end(), p0 + 700) - rp.begin();
            if (fb - fa < std::max(1, min_side_reads) || rb - ra < std::max(1, min_side_reads) ||
                (fb - fa) + (rb - ra) < min_reads)
                continue;
            int64_t fmax = fp[fa], rmin = rp[ra];
            for (int64_t k = fa; k < fb; ++k) fmax = std::max(fmax, fp[k]);
            for (int64_t k = ra; k < rb; ++k) rmin = std::min(rmin, rp[k]);
            if (std::llabs(rmin - fmax) > max_gap) continue;
            std::unordered_set<uint64_t> bf, br;
            for (int64_t k = fa; k < fb; ++k) bf.insert(F[k]->bcd);
            for (int64_t k = ra; k < rb; ++k) br.insert(R[k]->bcd);
            if ((int)bf.size() < min_barcodes || (int)br.size() < min_barcodes) continue;
            int64_t ca = std::lower_bound(cpos.begin(), cpos.end(), std::min(fmax, rmin) - 30) - cpos.begin();
            int64_t cb = std::upper_bound(cpos.begin(), cpos.end(), std::max(fmax, rmin) + 30) - cpos.begin();
            if (cb <= ca) continue;
            int64_t clipR = 0, clipL = 0, best = -1, best_i = 0;
            for (int64_t k = ca; k < cb; ++k) {
                const ClipSiteRec &c = *cs[k];
                int64_t r0 = (int64_t)c.n[0][0] + c.n[0][1] + c.n[0][2], l0 = (int64_t)c.n[1][0] + c.n[1][1] + c.n[1][2];
                clipR += r0;
                clipL += l0;
                if (r0 + l0 > best) { best = r0 + l0; best_i = k; }
            }
            if (std::min(clipR, clipL) < min_clips) continue;
            Site s;
            s.p = cpos[best_i];
            s.f.assign(F.begin() + fa, F.begin() + fb);
            s.r.assign(R.begin() + ra, R.begin() + rb);
            s.clipR = clipR;
            s.clipL = clipL;
            sites.push_back(std::move(s));
            last = p0;
        }
        // one call per 300 bp: the site with the most reads
        std::vector<Site> merged;
        for (auto &s : sites) {
            if (!merged.empty() && s.p - merged.back().p < 300) {
                if (s.f.size() + s.r.size() > merged.back().f.size() + merged.back().r.size()) merged.back() = s;
                continue;
            }
            merged.push_back(s);
        }
        summary.sites += (int64_t)merged.size();
        for (const auto &s : merged) {
            std::vector<const MateEvRec *> both(s.f);
            both.insert(both.end(), s.r.begin(), s.r.end());
            Counter fam;
            std::vector<bool> has(both.size(), false);
            std::vector<MateClass> info(both.size());
            for (size_t k = 0; k < both.size(); ++k) {
                const MateEvRec &r = *both[k];
                if (r.mate_unmapped) { fam.add("unmapped"); continue; }
                has[k] = rep.classify(r, info[k]);
                fam.add(has[k] ? info[k].family : "none");
            }
            auto mc = fam.most_common();
            std::string top = mc[0].first;
            int64_t ntop = mc[0].second;
            if (min_side_family > 0) {
                int64_t nl = 0, nr = 0;
                for (size_t k = 0; k < both.size(); ++k) {
                    std::string c = (!has[k] && both[k]->mate_unmapped) ? "unmapped" : (has[k] ? info[k].family : "none");
                    if (c != top) continue;
                    if (k < s.f.size()) ++nl; else ++nr;
                }
                if (std::min(nl, nr) < min_side_family) { summary.one_sided++; continue; }
            }
            if (top == "Simple") { summary.simple_repeat++; continue; }
            if ((double)ntop < min_purity * (double)both.size()) { summary.impure++; continue; }
            int64_t size = 0;
            if (top == "Alu" || top == "L1" || top == "SVA" || top == "ERV" || top == "other_rep") {
                int64_t mn = INT64_MAX, L = 0;
                bool any = false;
                for (size_t k = 0; k < both.size(); ++k)
                    if (has[k] && info[k].family == top) { any = true; mn = std::min(mn, info[k].cons_pos); L = std::max(L, info[k].cons_len); }
                if (any && L) size = L - mn;
            }
            if (!size) {
                std::vector<std::pair<std::pair<int64_t, int64_t>, std::vector<int64_t>>> pos_by;   // insertion order
                for (const auto *r : both) {
                    if (r->mate_unmapped) continue;
                    std::pair<int64_t, int64_t> key{r->mtid, r->mpos / 20000};
                    auto it = std::find_if(pos_by.begin(), pos_by.end(), [&](const auto &x) { return x.first == key; });
                    if (it == pos_by.end()) { pos_by.push_back({key, {}}); it = pos_by.end() - 1; }
                    it->second.push_back(r->mpos);
                }
                if (!pos_by.empty()) {
                    const std::vector<int64_t> *v = &pos_by[0].second;
                    for (const auto &x : pos_by)
                        if (x.second.size() > v->size()) v = &x.second;
                    if (v->size() >= 3 && (top == "none" || top == "unmapped"))
                        size = *std::max_element(v->begin(), v->end()) - *std::min_element(v->begin(), v->end()) + 150;
                }
            }
            if (size < 50) size = default_size(top);
            int64_t hp1 = 0, hp2 = 0;
            std::unordered_set<uint64_t> bc;
            for (const auto *r : both) {
                if (r->hp == 1) ++hp1;
                else if (r->hp == 2) ++hp2;
                bc.insert(r->bcd);
            }
            std::string mates;
            for (size_t k = 0; k < mc.size(); ++k) mates += (k ? "," : "") + mc[k].first + ":" + std::to_string(mc[k].second);
            lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\tINS\t.\t%lld\t%zu\tPASS\tSVMETHOD=mate_insertion;FAMILY=%s;"
                         "READS=%zu,%zu;BARCODES=%zu;CLIPPED=%lld,%lld;HP_READS=%lld,%lld;MATES=", chrom.c_str(),
                         (long long)s.p, (long long)(s.p + 1), chrom.c_str(), (long long)s.p, (long long)(s.p + 1),
                         (long long)size, both.size(), top.c_str(), s.f.size(), s.r.size(), bc.size(),
                         (long long)s.clipR, (long long)s.clipL, (long long)hp1, (long long)hp2) + mates + "\n";
            summary.called++;
            by_family.add(top);
        }
    }
    summary.by_family = by_family.v;
    return lines;
}

}  // namespace lsv

// ---------------------------------------------------------------------------------------------------------------
// classification of mates by alignment to consensus sequences (LinkedSV 2.0)

#include "embedded_data.h"
#include "htslib/faidx.h"
#include "minimap.h"

namespace lsv {

ConsensusClassifier::ConsensusClassifier(const std::string &fasta, const Genome &genome, int read_len, int k, int w)
    : genome_(genome), read_len_(read_len) {
    const EmbeddedFile *lib = embedded_file("te_consensus.fa");
    if (!lib) throw std::runtime_error("bundled repeat consensus library missing");
    std::vector<std::string> seqs, names;
    std::string data((const char *)lib->data, lib->size), line;
    for (const auto &l : split(data, '\n')) {
        if (l.empty()) continue;
        if (l[0] == '>') {
            auto f = split(l.substr(1), '|');   // family|name|source|offset|full_length
            entries_.push_back({f[0], f[1], std::stoll(f[3]), std::stoll(f[4])});
            names.push_back(f[1]);
            seqs.emplace_back();
        } else {
            seqs.back() += l;
        }
    }
    std::vector<const char *> sp, np;
    for (size_t i = 0; i < seqs.size(); ++i) { sp.push_back(seqs[i].c_str()); np.push_back(names[i].c_str()); }
    mm_idxopt_t iopt;
    mm_mapopt_t *mopt = new mm_mapopt_t;
    mm_set_opt(0, &iopt, mopt);
    mm_set_opt("sr", &iopt, mopt);
    iopt.k = k;           // sensitive seeds: reference copies of a family differ from its consensus by up to ~20 %
    iopt.w = w;
    mopt->flag |= MM_F_CIGAR;
    mopt->min_cnt = 2;
    mopt->min_chain_score = 20;
    mopt->min_dp_max = 40;
    mm_idx_t *mi = mm_idx_str(iopt.w, iopt.k, 0, iopt.bucket_bits, (int)sp.size(), sp.data(), np.data());
    if (!mi) throw std::runtime_error("minimap2 failed to index the repeat consensus library");
    mm_mapopt_update(mopt, mi);
    mi_ = mi;
    mopt_ = mopt;
    tbuf_ = mm_tbuf_init();
    fai_ = fai_load(fasta.c_str());
    if (!fai_) throw std::runtime_error("cannot load the FASTA index of " + fasta);
    LOG_INFO("mate classification: %zu repeat consensus sequences (Dfam / GenBank) aligned with minimap2 %s",
             entries_.size(), MM_VERSION);
}

ConsensusClassifier::~ConsensusClassifier() {
    if (tbuf_) mm_tbuf_destroy((mm_tbuf_t *)tbuf_);
    if (mi_) mm_idx_destroy((mm_idx_t *)mi_);
    delete (mm_mapopt_t *)mopt_;
    if (fai_) fai_destroy((faidx_t *)fai_);
}

bool ConsensusClassifier::classify(const MateEvRec &r, MateClass &out) {
    if (r.mtid < 0 || r.mtid >= genome_.n()) return false;
    hts_pos_t len = 0;
    char *s = faidx_fetch_seq64((faidx_t *)fai_, genome_.names[r.mtid].c_str(), r.mpos, r.mpos + read_len_ - 1, &len);
    if (!s || len < 50) { free(s); return false; }
    std::string seq(s, (size_t)len);
    free(s);
    for (auto &c : seq) c = (char)std::toupper((unsigned char)c);
    ++n_classified;
    int n = 0;
    mm_reg1_t *regs = mm_map((const mm_idx_t *)mi_, (int)seq.size(), seq.c_str(), &n, (mm_tbuf_t *)tbuf_,
                             (const mm_mapopt_t *)mopt_, nullptr);
    int best = -1, best_score = 0;
    for (int j = 0; j < n; ++j) {
        const mm_reg1_t *g = &regs[j];
        int score = g->p ? g->p->dp_score : g->score;
        bool ok = g->qe - g->qs >= 50 && g->blen > 0 && (double)g->mlen / g->blen >= 0.6;
        if (ok && score > best_score) { best = j; best_score = score; }
    }
    bool hit = best >= 0;
    if (hit) {
        const mm_reg1_t *g = &regs[best];
        const Entry &e = entries_[g->rid];
        // consensus position of the mate's first base (forward hit: rs - qs; reverse: re + qs), in the coordinates of
        // the full-length element
        int64_t cp = g->rev ? (int64_t)g->re + g->qs : (int64_t)g->rs - g->qs;
        cp = std::min(std::max<int64_t>(cp + e.offset, 0), e.full_len);
        out.family = e.family;
        out.name = e.name;
        out.cons_pos = cp;
        out.cons_len = e.full_len;
        if (e.family == "Simple") ++n_simple;
    }
    for (int j = 0; j < n; ++j) free(regs[j].p);
    free(regs);
    if (hit) return true;
    // no consensus hit: microsatellites / low-complexity sequence are the "Simple" class: >= half of the bases in
    // 64 bp windows whose DUST score (triplet counts c: sum c(c-1)/2 / (triplets - 1)) exceeds 2 (minimap2's sdust,
    // T = 20, W = 64; computed with a sliding window)
    const int W = 64;
    std::vector<int> code;
    for (char ch : seq) code.push_back(ch == 'A' ? 0 : ch == 'C' ? 1 : ch == 'G' ? 2 : ch == 'T' ? 3 : 4);
    int nseq = (int)code.size();
    std::vector<int> trip(nseq, -1);   // triplet ending at i (-1: contains N)
    for (int i = 2; i < nseq; ++i)
        if (code[i] < 4 && code[i - 1] < 4 && code[i - 2] < 4) trip[i] = code[i - 2] * 16 + code[i - 1] * 4 + code[i];
    std::vector<char> masked(nseq, 0);
    if (nseq >= W) {
        int cnt[64] = {0};
        int64_t S = 0, nt = 0;   // S = sum c(c-1)/2 over the window's triplets
        auto add = [&](int t) { if (t >= 0) { S += cnt[t]; cnt[t]++; nt++; } };
        auto del = [&](int t) { if (t >= 0) { cnt[t]--; S -= cnt[t]; nt--; } };
        for (int i = 2; i < W; ++i) add(trip[i]);
        for (int s = 0; s + W <= nseq; ++s) {
            if (s > 0) { del(trip[s + 1]); add(trip[s + W - 1]); }
            if (nt > 1 && (double)S / (double)(nt - 1) > 2.0)
                for (int k = s; k < s + W; ++k) masked[k] = 1;
        }
    }
    int nm = 0;
    for (char m : masked) nm += m;
    if (nm * 2 >= nseq) {
        out.family = "Simple";
        out.name = "dust";
        out.cons_pos = out.cons_len = 0;
        ++n_simple;
        return true;
    }
    ++n_none;
    return false;
}

}  // namespace lsv
