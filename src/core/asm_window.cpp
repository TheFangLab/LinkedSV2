// Local assembly of one window, entirely in native code (new in LinkedSV 1.4).
//
// Port of linkedsv/assembly.py: process_window -> fetch_reads (per haplotype read group) -> fermi-lite
// fml_assemble -> extend_unitigs -> minimap2 (contigs vs. the reference window) -> call_deletions
// (deletions_from_cigar, deletions_from_splits, pileup_mapq, left-normalisation, tandem filter, de-duplication).
// The Python implementation is kept (assembly.process_window_py) and tests/test_asm_window.py checks that both give
// identical calls.  Every Python idiom whose result depends on edge cases (negative slice bounds, stable sorts,
// the order of de-duplication) is reproduced exactly.
#include "asm_window.h"

#include <algorithm>
#include <cctype>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>

#include <htslib/faidx.h>

extern "C" {
#include "fml.h"
#include "minimap.h"
}

using lsv::ReadBatch;
using lsv::fetch_reads;

namespace {

// ------------------------------------------------------------------ Python-like slicing helpers
static inline long py_index(long i, long n) { return i < 0 ? std::max(0L, i + n) : std::min(i, n); }

static std::string py_slice(const std::string &s, long a, long b)
{
    long n = (long)s.size();
    a = py_index(a, n); b = py_index(b, n);
    return b > a ? s.substr(a, b - a) : std::string();
}

static std::string rc(const std::string &s)
{
    std::string r(s.rbegin(), s.rend());
    for (char &c : r) {
        switch (c) {
        case 'A': c = 'T'; break; case 'C': c = 'G'; break; case 'G': c = 'C'; break; case 'T': c = 'A'; break;
        case 'N': c = 'N'; break; case 'a': c = 't'; break; case 'c': c = 'g'; break; case 'g': c = 'c'; break;
        case 't': c = 'a'; break; case 'n': c = 'n'; break; default: break;
        }
    }
    return r;
}

static std::string rev(const std::string &s) { return std::string(s.rbegin(), s.rend()); }

// ------------------------------------------------------------------ reference access (thread-local faidx cache)
struct FaiCache { std::string path; faidx_t *fai = nullptr; ~FaiCache() { if (fai) fai_destroy(fai); } };
thread_local FaiCache tl_fai;

static std::string fetch_ref(const std::string &fasta, const std::string &name, int64_t start, int64_t end)
{
    if (tl_fai.path != fasta || !tl_fai.fai) {
        if (tl_fai.fai) fai_destroy(tl_fai.fai);
        tl_fai.fai = fai_load(fasta.c_str());
        tl_fai.path = fasta;
        if (!tl_fai.fai) throw std::runtime_error("cannot load reference index of " + fasta);
    }
    int64_t L = faidx_seq_len64(tl_fai.fai, name.c_str());
    if (L < 0) throw std::runtime_error("contig " + name + " not found in reference index");
    start = std::max<int64_t>(0, start);
    end = std::min<int64_t>(end, L);
    if (end <= start) return std::string();
    hts_pos_t len = 0;
    char *s = faidx_fetch_seq64(tl_fai.fai, name.c_str(), start, end - 1, &len);
    if (!s) throw std::runtime_error("reference fetch failed for " + name);
    std::string out(s, (size_t)len);
    free(s);
    for (char &c : out) c = (char)std::toupper((unsigned char)c);
    if ((int64_t)out.size() != end - start) throw std::runtime_error("reference index does not match FASTA content near " + name);
    return out;
}

// ------------------------------------------------------------------ contig alignment (minimap2)
struct Hit {
    int qs, qe; bool rev; int rs, re, mapq; bool primary, supplementary; int mlen, blen, score;
    std::vector<uint32_t> cigar;
};

static std::vector<std::vector<Hit>> align_contigs(const std::string &ref, const std::vector<std::string> &q)
{
    std::vector<std::vector<Hit>> out(q.size());
    if (ref.empty()) throw std::runtime_error("empty reference");
    mm_idxopt_t iopt; mm_mapopt_t mopt;
    mm_set_opt(0, &iopt, &mopt);
    mm_set_opt("asm10", &iopt, &mopt);
    // MM2_OPTS of assembly.py: asm10 -k23 -w11 --mid-occ 1000 -n2 -s100 --end-bonus 5 (Fermikit's mode)
    iopt.k = 23; iopt.w = 11;
    mopt.mid_occ = 1000; mopt.min_cnt = 2; mopt.min_dp_max = 100; mopt.end_bonus = 5;
    mopt.flag |= MM_F_CIGAR;
    const char *seqs[1] = {ref.c_str()};
    const char *names[1] = {"ref"};
    mm_idx_t *mi = mm_idx_str(iopt.w, iopt.k, iopt.flag & MM_I_HPC, iopt.bucket_bits, 1, seqs, names);
    if (!mi) throw std::runtime_error("minimap2 failed to index the reference");
    mm_mapopt_update(&mopt, mi);
    mm_tbuf_t *tb = mm_tbuf_init();
    for (size_t i = 0; i < q.size(); ++i) {
        if (q[i].empty()) continue;
        int n = 0;
        mm_reg1_t *regs = mm_map(mi, (int)q[i].size(), q[i].c_str(), &n, tb, &mopt, nullptr);
        for (int j = 0; j < n; ++j) {
            mm_reg1_t *r = &regs[j];
            Hit h;
            h.qs = r->qs; h.qe = r->qe; h.rev = r->rev != 0; h.rs = r->rs; h.re = r->re; h.mapq = (int)r->mapq;
            h.primary = r->id == r->parent; h.supplementary = (r->id == r->parent && !r->sam_pri);
            h.mlen = r->mlen; h.blen = r->blen; h.score = r->p ? r->p->dp_score : r->score;
            if (r->p) h.cigar.assign(r->p->cigar, r->p->cigar + r->p->n_cigar);
            out[i].push_back(std::move(h));
            free(r->p);
        }
        free(regs);
    }
    mm_tbuf_destroy(tb);
    mm_idx_destroy(mi);
    return out;
}

// ------------------------------------------------------------------ indel calling (assembly.py)
struct Call {
    long start, end; std::string method; int contig; std::string svtype; long ins_len; int depth;
    std::string ins_seq;
    long size() const { return svtype == "INS" ? ins_len : end - start; }
};

static int pileup_mapq(const Hit &h, double div_coef = 0.01)
{
    long nm = (long)h.blen - h.mlen;
    if (nm <= 0 || div_coef >= 1.0) return h.mapq;
    long n_gaps = 0, n_opens = 0, n_matches = 0;
    for (uint32_t c : h.cigar) {
        long ln = c >> 4; int op = c & 0xF;
        if (op == 0) n_matches += ln;
        else if (op == 1 || op == 2) { n_opens += 1; n_gaps += ln; }
    }
    if (n_gaps > nm) return h.mapq;
    long x = (nm - n_gaps) + n_opens;
    double expected = (double)(n_matches + n_gaps) * div_coef;
    if ((double)x < expected) return h.mapq;
    double y = 1.0, p = 1.0;
    for (long k = 1; k < x; ++k) { y *= expected / (double)k; p += y; }
    p = 1.0 - p * std::exp(-expected);
    int q = (int)((p > 1e-6 ? -4.343 * std::log(p) : 60.0) + 0.499);
    return h.mapq > q ? h.mapq - q : 0;
}

static inline int covat(const std::string &cov, long i) { return (int)(unsigned char)cov[(size_t)i]; }

static void deletions_from_cigar(const Hit &h, const std::string &cov, int ci, int min_del, const std::string *seq,
                                 std::vector<Call> &out, int min_mapq = 20, int min_supp_len = 300, int min_depth = 5)
{
    if (!h.primary || (h.supplementary && (h.qe - h.qs) < min_supp_len)) return;
    if (pileup_mapq(h) < min_mapq) return;
    long r = h.rs, q = 0, qlen = (long)cov.size();
    for (uint32_t c : h.cigar) {
        long ln = c >> 4; int op = c & 0xF;
        if (op == 0 || op == 7 || op == 8) { r += ln; q += ln; }
        else if (op == 1) {
            if (seq && ln >= min_del && qlen) {
                long q0 = !h.rev ? h.qs + q : h.qe - q - ln;
                long q1 = q0 + ln;
                int depth = std::min(covat(cov, std::min(std::max(q0 - 1, 0L), qlen - 1)),
                                     covat(cov, std::min(q1, qlen - 1))) - 33;
                if (depth >= min_depth) {
                    std::string ins = py_slice(*seq, q0, q1);
                    if (h.rev) ins = rc(ins);
                    out.push_back(Call{r, r, "cigar", ci, "INS", ln, depth, ins});
                }
            }
            q += ln;
        } else if (op == 2) {
            if (ln >= min_del) {
                long qpos = !h.rev ? h.qs + q : h.qe - q;
                int depth = 0;
                if (qlen) {
                    long a = std::min(std::max(qpos - 1, 0L), qlen - 1), b = std::min(std::max(qpos, 0L), qlen - 1);
                    depth = std::min(covat(cov, a), covat(cov, b)) - 33;
                }
                if (depth >= min_depth) out.push_back(Call{r, r + ln, "cigar", ci, "DEL", 0, depth, ""});
            }
            r += ln;
        } else if (op == 3) r += ln;
    }
}

static void deletions_from_splits(const std::vector<Hit> &hits, long contig_len, int ci, const std::string *seq,
                                  const std::string &cov, std::vector<Call> &out, int min_mapq = 40,
                                  int min_score = 80, long min_contig_len = 150, long min_ins = 50)
{
    if (contig_len < min_contig_len) return;
    std::vector<const Hit *> aa;
    for (const Hit &h : hits) if (h.mapq > min_mapq && h.score >= min_score) aa.push_back(&h);
    std::stable_sort(aa.begin(), aa.end(), [](const Hit *a, const Hit *b) { return a->qs < b->qs; });
    long n = (long)cov.size();
    for (size_t i = 1; i < aa.size(); ++i) {
        const Hit *q = aa[i - 1], *p = aa[i];
        if (q->rev != p->rev) continue;
        long qgap = (long)p->qs - q->qe;
        long q_qe = q->qe, p_qs = p->qs;
        long qt_end = q->rev ? q->rs : q->re;
        long pt_start = p->rev ? p->re : p->rs;
        if (p->rev) { std::swap(q, p); std::swap(qt_end, pt_start); }
        if (q->rs >= p->rs) continue;
        if (!(pt_start - qt_end > qgap)) {
            long ln = qgap - (pt_start - qt_end);
            if (seq && ln >= min_ins) {
                std::string ins = qgap > 0 ? py_slice(*seq, q_qe, p_qs) : std::string();
                if (q->rev) ins = rc(ins);
                int depth = 0;
                if (n) depth = std::min(covat(cov, std::min(std::max(q_qe - 1, 0L), n - 1)),
                                        covat(cov, std::min(std::max(p_qs, 0L), n - 1))) - 33;
                out.push_back(Call{qt_end, qt_end, "split", ci, "INS", ln, depth, ins});
            }
            continue;
        }
        long ln = (pt_start - qt_end) - qgap;
        long s = std::min(qt_end, pt_start - ln);
        int depth = 0;
        if (n) depth = std::min(covat(cov, std::min(std::max(q_qe - 1, 0L), n - 1)),
                                covat(cov, std::min(std::max(p_qs, 0L), n - 1))) - 33;
        out.push_back(Call{s, s + ln, "split", ci, "DEL", 0, depth, ""});
    }
}

static void left_normalize(const std::string &ref, long &s, long &e)
{
    long L = (long)ref.size();
    while (s > 0 && e - 1 < L && ref[(size_t)(s - 1)] == ref[(size_t)(e - 1)]) { --s; --e; }
}

static long tandem_shift(const std::string &ref, long s, long e)
{
    long ls = s, le = e;
    left_normalize(ref, ls, le);
    long rs = s, re = e, L = (long)ref.size();
    while (re < L && ref[(size_t)rs] == ref[(size_t)re]) { ++rs; ++re; }
    return rs - ls;
}

static void left_normalize_insertion(const std::string &ref, long &pos, std::string &ins)
{
    if (ins.empty()) return;
    while (pos > 0 && ref[(size_t)(pos - 1)] == ins.back()) {
        ins = ins.back() + ins.substr(0, ins.size() - 1);
        --pos;
    }
}

struct Contig { std::string seq, cov; };

static std::vector<Call> call_deletions(const std::string &ref, const std::vector<Contig> &contigs,
                                        const std::vector<std::vector<Hit>> &hits, int min_del, bool insertions,
                                        int max_tandem_shift)
{
    std::vector<Call> dels;
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        const std::string *seq = insertions ? &contigs[ci].seq : nullptr;
        for (const Hit &h : hits[ci]) deletions_from_cigar(h, contigs[ci].cov, (int)ci, min_del, seq, dels);
        deletions_from_splits(hits[ci], (long)contigs[ci].seq.size(), (int)ci, seq, contigs[ci].cov, dels);
    }
    std::set<std::tuple<int, long, long>> seen;     // (0 DEL | 1 INS, start, end | ins_len)
    std::vector<Call> out;
    long L = (long)ref.size();
    for (const Call &d : dels) {
        if (d.svtype == "INS") {
            if (d.start < 0 || d.start > L || d.ins_len < min_del) continue;
            long s = d.start;
            std::string ins = d.ins_seq;
            if ((long)d.ins_seq.size() == d.ins_len) left_normalize_insertion(ref, s, ins);
            auto key = std::make_tuple(1, s, d.ins_len);
            if (seen.count(key)) continue;
            seen.insert(key);
            out.push_back(Call{s, s, d.method, d.contig, "INS", d.ins_len, d.depth, ins});
            continue;
        }
        long s = d.start, e = d.end;
        left_normalize(ref, s, e);
        if (e - s < min_del || s < 0 || e > L) continue;
        if (max_tandem_shift > 0 && tandem_shift(ref, s, e) > max_tandem_shift) continue;
        auto key = std::make_tuple(0, s, e);
        if (seen.count(key)) continue;
        seen.insert(key);
        out.push_back(Call{s, e, d.method, d.contig, "DEL", 0, d.depth, ""});
    }
    std::stable_sort(out.begin(), out.end(), [](const Call &a, const Call &b) {
        if (a.start != b.start) return a.start < b.start;
        if (a.end != b.end) return a.end < b.end;
        if (a.svtype != b.svtype) return a.svtype < b.svtype;
        return a.size() < b.size();
    });
    return out;
}

// ------------------------------------------------------------------ fermi-lite
struct Utg { std::string seq, cov; int nsr; std::vector<std::array<int, 4>> ovlp; };

static std::vector<Utg> assemble(const ReadBatch &rb, const fml_opt_t &opt_in)
{
    std::vector<Utg> out;
    int n = (int)rb.lens.size();
    if (n == 0) return out;
    fml_opt_t opt = opt_in;
    bseq1_t *seqs = (bseq1_t *)calloc(n, sizeof(bseq1_t));
    if (!seqs) throw std::bad_alloc();
    size_t off = 0;
    for (int i = 0; i < n; ++i) {
        int l = rb.lens[i];
        seqs[i].l_seq = l;
        seqs[i].seq = (char *)malloc(l + 1);
        seqs[i].qual = (char *)malloc(l + 1);
        if (!seqs[i].seq || !seqs[i].qual) throw std::bad_alloc();
        memcpy(seqs[i].seq, rb.seqs.data() + off, l); seqs[i].seq[l] = 0;
        memcpy(seqs[i].qual, rb.quals.data() + off, l); seqs[i].qual[l] = 0;
        off += l;
    }
    int n_utg = 0;
    fml_utg_t *utg = fml_assemble(&opt, n, seqs, &n_utg);   // frees seqs
    for (int i = 0; i < n_utg; ++i) {
        Utg u;
        u.seq.assign(utg[i].seq, utg[i].len);
        u.cov.assign(utg[i].cov, utg[i].len);
        u.nsr = utg[i].nsr;
        int no = utg[i].n_ovlp[0] + utg[i].n_ovlp[1];
        for (int j = 0; j < no; ++j) {
            const fml_ovlp_t *o = &utg[i].ovlp[j];
            u.ovlp.push_back({(int)o->len, (int)o->from, (int)o->id, (int)o->to});
        }
        out.push_back(std::move(u));
    }
    if (utg) fml_utg_destroy(n_utg, utg);
    return out;
}

static std::vector<Contig> extend_unitigs(const std::vector<Utg> &utgs, long max_flank = 1000)
{
    std::vector<Contig> out;
    for (size_t i = 0; i < utgs.size(); ++i) {
        const Utg &u = utgs[i];
        if (u.ovlp.empty()) continue;
        std::vector<const std::array<int, 4> *> left, right;
        for (auto &o : u.ovlp) (o[1] == 0 ? left : right).push_back(&o);
        std::string ls, lc, rs_, rcv;
        if (left.size() == 1) {
            long ln = (*left[0])[0]; int j = (*left[0])[2], to = (*left[0])[3];
            const std::string &js = utgs[j].seq, &jc = utgs[j].cov;
            if (to == 1) { ls = py_slice(js, 0, (long)js.size() - ln); lc = py_slice(jc, 0, (long)jc.size() - ln); }
            else { ls = py_slice(rc(js), 0, (long)js.size() - ln); lc = py_slice(rev(jc), 0, (long)jc.size() - ln); }
            ls = py_slice(ls, -max_flank, (long)ls.size()); lc = py_slice(lc, -max_flank, (long)lc.size());
        }
        if (right.size() == 1) {
            long ln = (*right[0])[0]; int j = (*right[0])[2], to = (*right[0])[3];
            const std::string &js = utgs[j].seq, &jc = utgs[j].cov;
            if (to == 0) { rs_ = py_slice(js, ln, (long)js.size()); rcv = py_slice(jc, ln, (long)jc.size()); }
            else { rs_ = py_slice(rc(js), ln, (long)js.size()); rcv = py_slice(rev(jc), ln, (long)jc.size()); }
            rs_ = py_slice(rs_, 0, max_flank); rcv = py_slice(rcv, 0, max_flank);
        }
        if (!ls.empty() || !rs_.empty()) out.push_back(Contig{ls + u.seq + rs_, lc + u.cov + rcv});
    }
    return out;
}

} // namespace

// ------------------------------------------------------------------ one window
void assemble_window(const AsmParams &P, int tid, int64_t s, int64_t e, int64_t contig_len, const std::string &contig,
                     int64_t ref_flank, AsmWindowResult &res)
{
    res = AsmWindowResult();
    int64_t max_bases = (e - s) * (int64_t)P.max_depth;
    std::map<std::tuple<int, long, long, long>, std::pair<Call, int>> found;   // (DEL 0/INS 1, start, end, ins_len)
    std::vector<std::tuple<int, long, long, long>> order;
    std::vector<std::string> skips;
    int assembled = 0;
    std::string refseq;
    bool have_ref = false;
    int64_t rs = 0;
    for (size_t gi = 0; gi < P.groups.size(); ++gi) {
        int mask = P.groups[gi].first, hap = P.groups[gi].second;
        ReadBatch rb;
        fetch_reads(P.bam, tid, s, e, P.exclude_flags, max_bases + 1, P.thin_bucket, P.per_bucket, rb, mask);
        int64_t n = rb.total_reads, total = rb.total_bases;
        if (gi == 0 || mask == 7) {
            res.n_reads = std::max<int64_t>(res.n_reads, n);
            res.n_assembled_reads = std::max<int64_t>(res.n_assembled_reads, (int64_t)rb.lens.size());
        }
        int64_t fastq_bytes = 2 * total + 51 * n;
        std::string skip;
        if (total > max_bases || fastq_bytes > 2 * (e - s) * (int64_t)P.max_depth) skip = "depth";
        else if (fastq_bytes < (mask == 7 ? 20000 : 10000)) skip = "few_reads";
        if (!skip.empty()) { skips.push_back(skip); continue; }
        ++assembled;
        std::vector<Utg> utgs = assemble(rb, P.fml);
        res.n_contigs += (int64_t)utgs.size();
        if (utgs.empty()) continue;
        if (!have_ref) {
            rs = std::max<int64_t>(0, s - ref_flank);
            int64_t re = std::min<int64_t>(contig_len, e + ref_flank);
            refseq = fetch_ref(P.fasta, contig, rs, re);
            have_ref = true;
        }
        std::vector<Contig> contigs;
        for (const Utg &u : utgs) contigs.push_back(Contig{u.seq, u.cov});
        if (P.extend_unitigs) {
            std::vector<Contig> ext = extend_unitigs(utgs);
            contigs.insert(contigs.end(), ext.begin(), ext.end());
        }
        std::vector<std::string> qs;
        for (const Contig &c : contigs) qs.push_back(c.seq);
        auto hits = align_contigs(refseq, qs);
        std::vector<Call> calls = call_deletions(refseq, contigs, hits, P.min_del, P.call_insertions,
                                                 P.max_tandem_shift);
        for (const Call &d : calls) {
            auto key = std::make_tuple(d.svtype == "INS" ? 1 : 0, d.start, d.end, d.ins_len);
            auto it = found.find(key);
            if (it != found.end()) {
                it->second.second |= hap;
                if (!(it->second.first.depth >= d.depth)) it->second.first = d;
            } else {
                found.emplace(key, std::make_pair(d, hap));
                order.push_back(key);
            }
        }
    }
    if (!assembled) {
        res.skipped = std::find(skips.begin(), skips.end(), "depth") != skips.end() ? "depth" : skips[0];
        return;
    }
    // Python: sorted(found, key=(start, end, svtype, ins_len)); svtype strings sort "DEL" < "INS"
    std::vector<std::tuple<int, long, long, long>> keys = order;
    std::stable_sort(keys.begin(), keys.end(), [](const std::tuple<int, long, long, long> &a,
                                                  const std::tuple<int, long, long, long> &b) {
        if (std::get<1>(a) != std::get<1>(b)) return std::get<1>(a) < std::get<1>(b);
        if (std::get<2>(a) != std::get<2>(b)) return std::get<2>(a) < std::get<2>(b);
        if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
        return std::get<3>(a) < std::get<3>(b);
    });
    for (const auto &k : keys) {
        const auto &v = found[k];
        const Call &d = v.first;
        AsmCall c;
        c.start = d.start + rs - s; c.end = d.end + rs - s; c.method = d.method; c.contig = d.contig;
        c.svtype = d.svtype; c.ins_len = d.ins_len; c.depth = d.depth; c.ins_seq = d.ins_seq; c.hap = v.second;
        res.calls.push_back(std::move(c));
    }
}

void asm_quiet() { fm_verbose = 0; mm_verbose = 0; }
const char *asm_fml_version() { return FML_VERSION; }
const char *asm_mm2_version() { return MM_VERSION; }
