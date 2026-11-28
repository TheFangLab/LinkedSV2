// Per-haplotype read depth of deletion intervals and the genotype it implies (port of linkedsv/haplotypes.py).
//
// Coverage is that of clip_profiles (primary, non-duplicate, non-QC-fail, mapped reads with MAPQ >= min_mapq;
// M/=/X operations; haplotype from the HP tag) on the region [max(0, s - far), e + far) of each interval; ratios are
// inside / flank means with flanks [s - far, s - near) and [e + near, e + far) clipped to the region, exactly as
// haplotypes._ratio computes them with numpy (exact integer sums divided by the counts).
#include "hap_depth.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <stdexcept>

#include <htslib/sam.h>

namespace {

struct Slice { long a, b; };

static inline long py_index(long i, long n) { return i < 0 ? std::max(0L, i + n) : std::min(i, n); }
static inline Slice py_slice(long a, long b, long n) { a = py_index(a, n); b = py_index(b, n); return {a, std::max(a, b)}; }

// (inside mean / flank mean, flank mean); NaN ratio if either part is empty or the flank mean is <= 0
static std::pair<double, double> ratio(const std::vector<int32_t> &cov, long L, long R, long rb, long near, long far)
{
    long n = (long)cov.size();
    Slice in = py_slice(std::max(0L, L - rb), std::max(0L, R - rb), n);
    Slice f1 = py_slice(std::max(0L, L - rb - far), std::max(0L, L - rb - near), n);
    Slice f2 = py_slice(R - rb + near, R - rb + far, n);
    long nin = in.b - in.a, nfl = (f1.b - f1.a) + (f2.b - f2.a);
    long long sin = 0, sfl = 0;
    for (long i = in.a; i < in.b; ++i) sin += cov[(size_t)i];
    for (long i = f1.a; i < f1.b; ++i) sfl += cov[(size_t)i];
    for (long i = f2.a; i < f2.b; ++i) sfl += cov[(size_t)i];
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double fmean = nfl ? (double)sfl / (double)nfl : nan;
    if (nin == 0 || nfl == 0 || fmean <= 0) return {nan, nfl ? fmean : 0.0};
    double imean = (double)sin / (double)nin;
    return {imean / fmean, fmean};
}

} // namespace

void hap_depth_states(const std::string &bam, int tid, const std::vector<std::pair<int64_t, int64_t>> &iv,
                      const HapDepthParams &P, std::vector<HapStateRec> &out)
{
    out.clear();
    samFile *fp = sam_open(bam.c_str(), "r");
    if (!fp) throw std::runtime_error("cannot open " + bam);
    sam_hdr_t *h = sam_hdr_read(fp);
    hts_idx_t *idx = h ? sam_index_load(fp, bam.c_str()) : nullptr;
    if (!h || !idx) { if (h) sam_hdr_destroy(h); sam_close(fp); throw std::runtime_error("cannot read header/index of " + bam); }
    bam1_t *b = bam_init1();
    const uint16_t excl = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL;
    int r = 0;
    std::vector<int32_t> cov, h1, h2;
    for (size_t k = 0; k < iv.size() && r >= -1; ++k) {
        int64_t s = iv[k].first, e = iv[k].second;
        int64_t beg = std::max<int64_t>(0, s - P.far), end = e + P.far;
        cov.assign((size_t)(end - beg), 0); h1.assign((size_t)(end - beg), 0); h2.assign((size_t)(end - beg), 0);
        hts_itr_t *itr = sam_itr_queryi(idx, tid, beg, end);
        if (itr) {
            while ((r = sam_itr_next(fp, itr, b)) >= 0) {
                if (b->core.flag & excl) continue;
                if ((int)b->core.qual < P.min_mapq) continue;
                const uint32_t *cig = bam_get_cigar(b);
                int n = b->core.n_cigar;
                if (n == 0) continue;
                int64_t pos = b->core.pos;
                uint8_t *hpt = bam_aux_get(b, "HP");
                int hp = hpt ? (int)bam_aux2i(hpt) : 0;
                std::vector<int32_t> *hv = hp == 1 ? &h1 : (hp == 2 ? &h2 : nullptr);
                for (int i = 0; i < n; ++i) {
                    int op = bam_cigar_op(cig[i]), len = bam_cigar_oplen(cig[i]);
                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        int64_t lo = std::max(pos, beg), hi = std::min(pos + len, end);
                        for (int64_t x = lo; x < hi; ++x) cov[(size_t)(x - beg)]++;
                        if (hv) for (int64_t x = lo; x < hi; ++x) (*hv)[(size_t)(x - beg)]++;
                    }
                    if (bam_cigar_type(op) & 2) pos += len;
                }
            }
            hts_itr_destroy(itr);
        }
        HapStateRec st;
        std::tie(st.ratio, st.flank) = ratio(cov, s, e, beg, P.near, P.far);
        std::tie(st.r1, st.f1) = ratio(h1, s, e, beg, P.near, P.far);
        std::tie(st.r2, st.f2) = ratio(h2, s, e, beg, P.near, P.far);
        hap_genotype(st, P);
        out.push_back(st);
    }
    bam_destroy1(b);
    hts_idx_destroy(idx);
    sam_hdr_destroy(h);
    sam_close(fp);
    if (r < -1) throw std::runtime_error("error while reading " + bam);
}

void hap_genotype(HapStateRec &st, const HapDepthParams &P)
{
    st.phased = st.f1 >= P.min_flank && st.f2 >= P.min_flank && st.r1 == st.r1 && st.r2 == st.r2;
    bool bad = P.expected > 0 && !(0.5 * P.expected <= st.flank && st.flank <= 2.0 * P.expected);
    std::string g;
    if (bad || st.ratio != st.ratio) g = "./.";
    else if (st.phased) {
        bool g1 = st.r1 <= P.gone, g2 = st.r2 <= P.gone;
        if (g1 && g2) g = "1/1";
        else if ((g1 && st.r2 >= P.kept) || (g2 && st.r1 >= P.kept)) g = "0/1";
        else if (st.r1 >= P.kept && st.r2 >= P.kept) g = "0/0";
        else g = "./.";
    } else if (st.ratio <= 0.2) g = "1/1";
    else if (0.3 <= st.ratio && st.ratio <= 0.7) g = "0/1";
    else if (st.ratio >= 0.85) g = "0/0";
    else g = "./.";
    st.genotype = g;
    if (g == "1/1") st.hap = 3;
    else if (g == "0/1" && st.phased) st.hap = st.r1 <= P.gone ? 1 : 2;
    else st.hap = 0;
}
