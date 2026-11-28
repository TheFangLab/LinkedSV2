// LinkedSV native scanning core (see scan_core.h for an overview).
#include "scan_core.h"

#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <sys/stat.h>

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <cctype>
#include <stdexcept>
#include <mutex>
#include <thread>
#include <atomic>
#include <htslib/thread_pool.h>

namespace lsv {

// ------------------------------------------------------------------ helpers

static inline uint64_t mix64(uint64_t x)
{   // splitmix64 finalizer
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

uint64_t hash_qname(const char *s)
{
    uint64_t h = 1469598103934665603ULL; // FNV-1a
    for (; *s; ++s) { h ^= (unsigned char)*s; h *= 1099511628211ULL; }
    return mix64(h);
}

uint64_t encode_barcode(const char *s, std::unordered_map<uint64_t, std::string> *odd)
{
    // Standard 10x barcode: 16 x [ACGT] '-' digits
    uint64_t seq = 0;
    int i = 0;
    for (; i < 16; ++i) {
        uint64_t v;
        switch (s[i]) {
            case 'A': v = 0; break;
            case 'C': v = 1; break;
            case 'G': v = 2; break;
            case 'T': v = 3; break;
            default: v = 4;
        }
        if (v > 3) break;
        seq = (seq << 2) | v;
    }
    if (i == 16 && s[16] == '-' && s[17] >= '0' && s[17] <= '9') {
        uint64_t suffix = 0;
        const char *q = s + 17;
        int nd = 0;
        while (*q >= '0' && *q <= '9' && nd < 9) { suffix = suffix * 10 + (uint64_t)(*q - '0'); ++q; ++nd; }
        if (*q == '\0' && suffix < (1ULL << 30)) {
            return (1ULL << 63) | (suffix << 32) | seq;
        }
    }
    uint64_t h = 1469598103934665603ULL;
    for (const char *p = s; *p; ++p) { h ^= (unsigned char)*p; h *= 1099511628211ULL; }
    h = mix64(h) & ~(1ULL << 63);
    if (odd) {
        auto it = odd->find(h);
        if (it == odd->end()) (*odd)[h] = std::string(s);
    }
    return h;
}

// Light-weight alignment summary used by the clustering logic.
struct Aln {
    int32_t tid, start, end;
    int32_t isize, mtid, mpos;
    uint64_t qhash;
    uint16_t flag;
    uint8_t mapq;
    int8_t hp;
};

static inline bool is_read1(const Aln &a) { return (a.flag & 0x40) != 0; }
static inline bool is_read2(const Aln &a) { return (a.flag & 0x80) != 0; }
static inline int map_dir(const Aln &a) { return (a.flag & 0x10) ? -1 : 1; }

// Exact port of inner_size() from the original cluster_reads.cpp
static int32_t inner_size(const Aln &a1, const Aln &a2)
{
    const int32_t invalid = -(1 << 30);
    int32_t isize = invalid;
    if (is_read1(a1) == is_read1(a2) || is_read2(a1) == is_read2(a2)) return invalid;
    if (map_dir(a1) == map_dir(a2)) return invalid;
    if (a1.tid != a2.tid) return invalid;
    if (map_dir(a1) == 1 && a1.start > a2.start) return invalid;
    if (map_dir(a2) == 1 && a2.start > a1.start) return invalid;
    if (map_dir(a1) == 1) isize = a2.start - a1.end;
    if (map_dir(a2) == 1) isize = a1.start - a2.end;
    return isize;
}

// Exact port of is_weird_read_pair() from the original cluster_reads.cpp
static int32_t is_weird_read_pair(const Aln &a1, const Aln &a2, int cutoff)
{
    int32_t ret = 0;
    if (is_read1(a1) == is_read1(a2) || is_read2(a1) == is_read2(a2)) return 0;
    if (std::llabs((int64_t)a1.start - a2.end) < cutoff && std::llabs((int64_t)a2.start - a1.end) < cutoff) return 0;
    if (a1.tid != a2.tid) {
        ret |= 0x1;
    } else {
        if (is_read1(a1) != is_read1(a2) && map_dir(a1) == map_dir(a2)) ret |= 0x2;
        if (map_dir(a1) == 1 && map_dir(a2) == -1 && a1.start > a2.start) ret |= 0x4;
        if (map_dir(a2) == 1 && map_dir(a1) == -1 && a2.start > a1.start) ret |= 0x4;
        int32_t isize = inner_size(a1, a2);
        if (isize > cutoff) ret |= 0x8;
    }
    return ret;
}

// ------------------------------------------------ shared decompression pool
static std::mutex g_pool_mu;
static hts_tpool *g_pool = nullptr;
static int g_pool_n = 0;

static void attach_shared_pool(samFile *fp)
{
    std::lock_guard<std::mutex> lk(g_pool_mu);
    if (!g_pool) return;
    htsThreadPool tp = {g_pool, 0};
    hts_set_thread_pool(fp, &tp);
}

// RAII wrapper around an indexed BAM iterator
struct BamReader {
    samFile *fp = nullptr;
    sam_hdr_t *hdr = nullptr;
    hts_idx_t *idx = nullptr;
    hts_itr_t *itr = nullptr;
    bam1_t *b = nullptr;

    BamReader(const std::string &path, int threads)
    {
        fp = sam_open(path.c_str(), "r");
        if (!fp) throw std::runtime_error("failed to open alignment file: " + path);
        if (threads > 0) hts_set_threads(fp, threads);
        else if (threads < 0) attach_shared_pool(fp);
        hdr = sam_hdr_read(fp);
        if (!hdr) { close(); throw std::runtime_error("failed to read header of: " + path); }
        idx = sam_index_load(fp, path.c_str());
        if (!idx) { close(); throw std::runtime_error("failed to load index (.bai/.csi) of: " + path); }
        b = bam_init1();
    }
    void query(int tid, int64_t beg, int64_t end)
    {
        if (itr) { hts_itr_destroy(itr); itr = nullptr; }
        if (tid == HTS_IDX_NOCOOR) {           // unplaced unmapped reads at the end of the file
            itr = sam_itr_queryi(idx, HTS_IDX_NOCOOR, 0, 0);
            if (!itr) throw std::runtime_error("failed to create iterator for unplaced reads");
            return;
        }
        if (tid < 0 || tid >= sam_hdr_nref(hdr)) throw std::runtime_error("contig index out of range");
        itr = sam_itr_queryi(idx, tid, beg, end);
        if (!itr) throw std::runtime_error("failed to create region iterator");
    }
    // returns true if a record was read; throws on I/O error
    bool next()
    {
        int r = sam_itr_next(fp, itr, b);
        if (r >= 0) return true;
        if (r < -1) throw std::runtime_error("truncated or corrupted alignment file (htslib error " + std::to_string(r) + ")");
        return false;
    }
    void close()
    {
        if (b) { bam_destroy1(b); b = nullptr; }
        if (itr) { hts_itr_destroy(itr); itr = nullptr; }
        if (idx) { hts_idx_destroy(idx); idx = nullptr; }
        if (hdr) { sam_hdr_destroy(hdr); hdr = nullptr; }
        if (fp) { sam_close(fp); fp = nullptr; }
    }
    ~BamReader() { close(); }
};

static inline void fill_aln(const bam1_t *b, int hp, Aln &a)
{
    a.tid = b->core.tid;
    a.start = (int32_t)b->core.pos;
    a.end = (int32_t)bam_endpos(b);
    a.isize = (int32_t)b->core.isize;
    a.mtid = b->core.mtid;
    a.mpos = (int32_t)b->core.mpos;
    a.qhash = hash_qname(bam_get_qname(b));
    a.flag = b->core.flag;
    a.mapq = b->core.qual;
    a.hp = (int8_t)(hp < -128 ? -128 : (hp > 127 ? 127 : hp));
}

static inline int get_hp(const bam1_t *b, bool *has)
{
    uint8_t *s = bam_aux_get(b, "HP");
    if (!s) { *has = false; return 0; }
    *has = true;
    return (int)bam_aux2i(s);
}

// ---------------------------------------------------------- fold-back clips

bool is_foldback_clip(const bam1_t *b, bool left, const char *contig, int k, int window, int sa_dist)
{
    const uint32_t *cig = bam_get_cigar(b);
    int n = b->core.n_cigar;
    if (n == 0) return false;
    uint32_t c = left ? cig[0] : cig[n - 1];
    if (bam_cigar_op(c) != BAM_CSOFT_CLIP) return false;
    int clip = (int)bam_cigar_oplen(c);
    int64_t junction = left ? (int64_t)b->core.pos : (int64_t)bam_endpos(b);
    // (1) supplementary piece on the opposite strand close to the junction
    uint8_t *sa = contig ? bam_aux_get(b, "SA") : nullptr;
    const char *s = sa ? bam_aux2Z(sa) : nullptr;
    if (s) {
        bool rev = (b->core.flag & BAM_FREVERSE) != 0;
        size_t cl = std::strlen(contig);
        while (*s) {
            const char *e = std::strchr(s, ';');
            if (!e) e = s + std::strlen(s);
            const char *c1 = (const char *)std::memchr(s, ',', (size_t)(e - s));
            if (c1 && (size_t)(c1 - s) == cl && std::strncmp(s, contig, cl) == 0) {
                char *c2;
                long pos = std::strtol(c1 + 1, &c2, 10) - 1;
                if (c2 && *c2 == ',' && c2 + 1 < e) {
                    bool srev = c2[1] == '-';
                    if (srev != rev && std::llabs((long long)(pos - junction)) <= sa_dist) return true;
                }
            }
            s = *e ? e + 1 : e;
        }
    }
    // (2) hairpin: reverse complement of the k clipped bases next to the junction inside the aligned part
    int qlen = b->core.l_qseq;
    if (clip < k || k <= 0 || k > 64 || qlen <= 0) return false;
    const uint8_t *seq = bam_get_seq(b);
    int lclip = bam_cigar_op(cig[0]) == BAM_CSOFT_CLIP ? (int)bam_cigar_oplen(cig[0]) : 0;
    int rclip = (n > 1 && bam_cigar_op(cig[n - 1]) == BAM_CSOFT_CLIP) ? (int)bam_cigar_oplen(cig[n - 1]) : 0;
    int ks = left ? clip - k : qlen - clip;
    static const uint8_t comp4[16] = {15, 8, 4, 15, 2, 15, 15, 15, 1, 15, 15, 15, 15, 15, 15, 15};
    uint8_t probe[64];
    unsigned seen = 0;
    for (int i = 0; i < k; ++i) {
        uint8_t code = comp4[bam_seqi(seq, ks + k - 1 - i)];
        if (code == 15) return false;
        probe[i] = code;
        seen |= code;
    }
    if (__builtin_popcount(seen) < 3) return false;
    int a0, a1;
    if (left) { a0 = lclip; a1 = std::min(qlen - rclip, lclip + window); }
    else { a1 = qlen - rclip; a0 = std::max(lclip, a1 - window); }
    for (int p = a0; p + k <= a1; ++p) {
        int i = 0;
        while (i < k && bam_seqi(seq, p + i) == probe[i]) ++i;
        if (i == k) return true;
    }
    return false;
}

static inline bool clip_probe(const bam1_t *b, bool left, int k, char *probe)
{   // reverse complement of the k clipped bases next to the junction, as A/C/G/T text; false if untestable
    const uint32_t *cig = bam_get_cigar(b);
    int n = b->core.n_cigar, qlen = b->core.l_qseq;
    if (n == 0 || k <= 0 || k > 64 || qlen <= 0) return false;
    uint32_t c = left ? cig[0] : cig[n - 1];
    if (bam_cigar_op(c) != BAM_CSOFT_CLIP) return false;
    int clip = (int)bam_cigar_oplen(c);
    if (clip < k) return false;
    const uint8_t *seq = bam_get_seq(b);
    int ks = left ? clip - k : qlen - clip;
    static const char comp[16] = {'N', 'T', 'G', 'N', 'C', 'N', 'N', 'N', 'A', 'N', 'N', 'N', 'N', 'N', 'N', 'N'};
    unsigned seen = 0;
    for (int i = 0; i < k; ++i) {
        char ch = comp[bam_seqi(seq, ks + k - 1 - i)];
        if (ch == 'N') return false;
        probe[i] = ch;
        seen |= ch == 'A' ? 1 : ch == 'C' ? 2 : ch == 'G' ? 4 : 8;
    }
    return __builtin_popcount(seen) >= 3;
}

bool is_foldback_clip_ref(const bam1_t *b, bool left, const char *ref, int64_t ref_beg, int64_t ref_len, int k,
                          int ref_window)
{
    char probe[64];
    if (!ref || ref_len <= 0 || !clip_probe(b, left, k, probe)) return false;
    int64_t j = left ? (int64_t)b->core.pos : (int64_t)bam_endpos(b);
    int64_t lo = std::max<int64_t>(ref_beg, j - ref_window - k), hi = std::min<int64_t>(ref_beg + ref_len, j + ref_window + k);
    for (int64_t p = lo; p + k <= hi; ++p) {
        if (std::memcmp(ref + (p - ref_beg), probe, (size_t)k) == 0) return true;
    }
    return false;
}

void set_shared_decompress_pool(int n)
{
    std::lock_guard<std::mutex> lk(g_pool_mu);
    if (g_pool && n == g_pool_n) return;
    if (g_pool) { hts_tpool_destroy(g_pool); g_pool = nullptr; g_pool_n = 0; }
    if (n > 0) {
        g_pool = hts_tpool_init(n);
        if (!g_pool) throw std::runtime_error("cannot create the decompression thread pool");
        g_pool_n = n;
    }
}

int shared_decompress_pool_size()
{
    std::lock_guard<std::mutex> lk(g_pool_mu);
    return g_pool_n;
}

std::string fetch_reference(const std::string &ref_path, const char *name, int64_t beg, int64_t end, int64_t *out_beg)
{
    *out_beg = beg < 0 ? 0 : beg;
    if (ref_path.empty() || !name) return std::string();
    faidx_t *fai = fai_load(ref_path.c_str());
    if (!fai) throw std::runtime_error("cannot load the FASTA index of " + ref_path);
    std::string out = fetch_reference(fai, name, beg, end, out_beg);
    fai_destroy(fai);
    return out;
}

std::string fetch_reference(faidx_t *fai, const char *name, int64_t beg, int64_t end, int64_t *out_beg)
{
    *out_beg = beg < 0 ? 0 : beg;
    if (!fai || !name) return std::string();
    std::string out;
    if (faidx_has_seq(fai, name)) {
        hts_pos_t len = 0;
        char *s = faidx_fetch_seq64(fai, name, *out_beg, end - 1, &len);
        if (s) {
            out.assign(s, (size_t)len);
            free(s);
            for (auto &ch : out) ch = (char)std::toupper((unsigned char)ch);
        }
    }
    return out;
}

// ---------------------------------------------------------- round 1 (estimate)

struct EstRead { int32_t start, end; uint16_t flag; uint64_t qhash; int32_t tid; };
struct EstState { std::vector<EstRead> reads; int32_t num_good = 0; };

static void est_close(EstState &st, const ScanParams &p, EstimateResult &out)
{
    std::vector<EstRead> &v = st.reads;
    if (v.empty()) return;
    if (st.num_good >= p.frag_min_good) {
        out.n_fragments++;
        if (v.size() >= 2) {
            // inner sizes of read pairs within the fragment
            std::unordered_map<uint64_t, std::pair<int, int>> idx;
            idx.reserve(v.size());
            for (int i = 0; i < (int)v.size(); ++i) {
                if (v[i].flag & (0x4 + 0x100 + 0x200 + 0x400 + 0x800)) continue;
                auto it = idx.find(v[i].qhash);
                if (it == idx.end()) it = idx.emplace(v[i].qhash, std::make_pair(-1, -1)).first;
                if (v[i].flag & 0x40) it->second.first = i; else it->second.second = i;
            }
            for (auto &kv : idx) {
                int r1 = kv.second.first, r2 = kv.second.second;
                if (r1 < 0 || r2 < 0) continue;
                Aln a1{}, a2{};
                a1.tid = v[r1].tid; a1.start = v[r1].start; a1.end = v[r1].end; a1.flag = v[r1].flag;
                a2.tid = v[r2].tid; a2.start = v[r2].start; a2.end = v[r2].end; a2.flag = v[r2].flag;
                if (is_weird_read_pair(a1, a2, MAX_INNER_SIZE * 2)) continue;
                int32_t isize = inner_size(a1, a2);
                int64_t shifted = (int64_t)isize + 2 * MAX_READ_LENGTH;
                if (shifted > MAX_INNER_SIZE - 1) shifted = MAX_INNER_SIZE - 1;
                if (shifted > 0) out.inner_hist[shifted] += 1;
            }
            for (size_t i = 1; i < v.size(); ++i) {
                if (v[i].qhash == v[i - 1].qhash) continue;
                int64_t gap = (int64_t)v[i].start - v[i - 1].end;
                if (gap > MAX_GAP_DISTANCE) gap = MAX_GAP_DISTANCE;
                if (gap > 0) out.gap_hist[gap] += 1;
            }
        }
    }
    v.clear();
    st.num_good = 0;
}

void estimate_region(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                     const ScanParams &p, EstimateResult &out)
{
    if (out.inner_hist.empty()) out.inner_hist.assign(MAX_INNER_SIZE + 10, 0);
    if (out.gap_hist.empty()) out.gap_hist.assign(MAX_GAP_DISTANCE + 10, 0);
    BamReader rd(bam_path, p.decompress_threads);
    rd.query(tid, beg, end);
    std::unordered_map<uint64_t, EstState> states;
    states.reserve(1 << 16);
    int64_t last_sweep = -1;
    while (rd.next()) {
        const bam1_t *b = rd.b;
        uint16_t flag = b->core.flag;
        if (flag & (4 + 256 + 1024 + 2048)) continue;
        uint8_t *bx = bam_aux_get(b, "BX");
        if (!bx) continue;
        const char *bxs = bam_aux2Z(bx);
        if (!bxs) continue;
        out.n_alignments++;
        uint64_t key = encode_barcode(bxs, nullptr);
        EstRead r;
        r.start = (int32_t)b->core.pos;
        r.end = (int32_t)bam_endpos(b);
        r.flag = flag;
        r.qhash = hash_qname(bam_get_qname(b));
        r.tid = b->core.tid;
        EstState &st = states[key];
        if (!st.reads.empty() && !((int64_t)r.start - st.reads.back().end < p.est_length_cut)) {
            est_close(st, p, out);
        }
        st.reads.push_back(r);
        if ((int)b->core.qual >= p.frag_min_mapq) st.num_good++;

        if (last_sweep < 0) last_sweep = r.start;
        if (r.start - last_sweep > 2 * (int64_t)p.est_length_cut) {
            for (auto it = states.begin(); it != states.end();) {
                if (it->second.reads.empty() || (int64_t)r.start - it->second.reads.back().end >= p.est_length_cut) {
                    est_close(it->second, p, out);
                    it = states.erase(it);
                } else {
                    ++it;
                }
            }
            last_sweep = r.start;
        }
    }
    for (auto &kv : states) est_close(kv.second, p, out);
}

// ---------------------------------------------------------------- round 2

struct FragState {
    int64_t local_id = -1;
    int32_t start = 0, last_start = 0, last_end = 0;
    uint64_t last_qhash = 0;
    uint16_t last_flag = 0;
    int32_t num_reads = 0, num_good = 0, hp[3] = {0, 0, 0};
    int32_t split_gap = 0, split_end1 = -1, split_start2 = -1, split_n1 = -1;
    bool sampled = false;
    std::vector<int32_t> gaps;
};

struct TwinState {
    bool open = false;
    bool has_prev = false;
    int32_t sb = 0, eb = 0;     // current segment (bins)
    int32_t last_pos = 0;       // last mid position (original semantics: not max)
    int32_t prev_eb = 0;        // last bin of previous (closed) segment
};

struct BcdState {
    FragState f;
    TwinState t;
};

struct Pending {
    Aln a;
    int64_t frag;
    uint64_t bcd;
};

class ContigScanner {
public:
    ContigScanner(const ScanParams &p, int tid, int64_t len, ScanResult &out)
        : p_(p), tid_(tid), len_(len), out_(out)
    {
        n_depth_ = (int64_t)(len / p.depth_bin + 2);
        n_twin_ = (int64_t)(len / p.twin_shift + 2);
        twin_n_ = p.twin_win / p.twin_shift;
        if (twin_n_ < 1) twin_n_ = 1;
        out.depth_high.assign(n_depth_, 0);
        out.depth_low.assign(n_depth_, 0);
        out.hap.assign(6 * n_depth_, 0);
        out.sig_clip.assign(n_depth_, 0);
        out.sig_del.assign(n_depth_, 0);
        diff_w1_.assign(n_twin_ + 1, 0);
        diff_w2_.assign(n_twin_ + 1, 0);
        diff_ov_.assign(n_twin_ + 1, 0);
        states_.reserve(1 << 18);
        pending_.reserve(1 << 16);
    }

    void process(const bam1_t *b)
    {
        int64_t *st = out_.stats;
        uint16_t flag = b->core.flag;
        if (flag & BAM_FUNMAP) { st[ST_UNMAPPED]++; return; }
        if (flag & BAM_FSUPPLEMENTARY) st[ST_SUPPL]++;
        if (flag & BAM_FSECONDARY) st[ST_SECONDARY]++;
        if (flag & BAM_FDUP) st[ST_DUP]++;
        if (!(flag & (BAM_FSUPPLEMENTARY | BAM_FSECONDARY))) st[ST_TOTAL]++;
        uint8_t *bx = bam_aux_get(b, "BX");
        const char *bxs = bx ? bam_aux2Z(bx) : nullptr;
        if (!bxs) { st[ST_NO_BX]++; return; }
        bool has_hp;
        int hp = get_hp(b, &has_hp);
        if (!has_hp) st[ST_NO_HP]++;
        int mapq = b->core.qual;
        if (mapq >= 30) st[ST_MAPQ30]++;
        else if (mapq >= 20) st[ST_MAPQ20]++;
        else if (mapq >= 10) st[ST_MAPQ10]++;
        st[ST_OUTPUT]++;

        Aln a;
        fill_aln(b, hp, a);
        uint64_t key = encode_barcode(bxs, &out_.odd_barcodes);
        cur_pos_ = a.start;
        if (!sites_.empty() && sites_.begin()->first < a.start) flush_sites(a.start);

        if (!(flag & (BAM_FSECONDARY | BAM_FDUP | BAM_FSUPPLEMENTARY))) {
            add_depth(a, mapq);
            if (mapq >= p_.sig_min_mapq) {
                cur_key_ = key; add_signals(b, a); add_split_evidence(b, a, key);
                if (flag & BAM_FPAIRED) add_mate_evidence(a, key);
            }
            if (mapq >= p_.twin_min_mapq) add_twin(key, a);
        }
        if (!(flag & (BAM_FUNMAP | BAM_FDUP))) {
            int64_t fid = add_frag(key, a);
            if (!(flag & (0x100 | 0x200 | 0x400 | 0x800)) && mapq >= 10) pair_mates(key, a, fid);
        }
        if (cur_pos_ - last_sweep_ > sweep_interval()) sweep();
    }

    void finish()
    {
        flush_sites(INT32_MAX);
        for (auto &kv : states_) {
            close_frag(kv.first, kv.second.f);
            if (kv.second.t.open) close_twin_segment(kv.second.t);
        }
        out_.peak_active_barcodes = std::max<int64_t>(out_.peak_active_barcodes, (int64_t)states_.size());
        states_.clear();
        pending_.clear();
        // integrate twin-window difference arrays
        out_.twin_w1.assign(n_twin_, 0);
        out_.twin_w2.assign(n_twin_, 0);
        out_.twin_ov.assign(n_twin_, 0);
        int64_t c1 = 0, c2 = 0, c3 = 0;
        for (int64_t i = 0; i < n_twin_; ++i) {
            c1 += diff_w1_[i]; c2 += diff_w2_[i]; c3 += diff_ov_[i];
            out_.twin_w1[i] = (int32_t)c1;
            out_.twin_w2[i] = (int32_t)c2;
            out_.twin_ov[i] = (int32_t)c3;
        }
        std::vector<int32_t>().swap(diff_w1_);
        std::vector<int32_t>().swap(diff_w2_);
        std::vector<int32_t>().swap(diff_ov_);
    }

private:
    const ScanParams &p_;
    int tid_;
    int64_t len_;
    ScanResult &out_;
    int64_t n_depth_, n_twin_;
    int32_t twin_n_;
    std::vector<int32_t> diff_w1_, diff_w2_, diff_ov_;
    std::unordered_map<uint64_t, BcdState> states_;
    std::unordered_map<uint64_t, Pending> pending_;
    struct ClipSite { uint16_t n[2][3] = {{0, 0, 0}, {0, 0, 0}}; uint16_t max_clip = 0; std::vector<uint64_t> bcd; };
    std::map<int32_t, ClipSite> sites_;
    int64_t next_frag_id_ = 0;
    std::vector<uint32_t> sa_cig_;
public:
    std::string contig_name_;
    int16_t cur_hp_ = 0;
private:
    int64_t cur_pos_ = 0;
    uint64_t cur_key_ = 0;
    int64_t last_sweep_ = 0;

    int64_t sweep_interval() const
    {
        int64_t a = 2 * (int64_t)p_.gap_cutoff;
        int64_t b = 2 * (int64_t)p_.twin_win;
        return std::max<int64_t>(200000, std::max(a, b));
    }

    static inline void add_sat(int32_t &x, int64_t v)
    {
        int64_t r = (int64_t)x + v;
        x = r > INT32_MAX ? INT32_MAX : (int32_t)r;
    }

    void add_depth(const Aln &a, int mapq)
    {
        int bin = p_.depth_bin;
        int64_t mid_idx = ((int64_t)a.start + a.end) / (2 * bin);
        int32_t maplen = a.end - a.start;
        if (mid_idx >= 0 && mid_idx < n_depth_) {
            if (mapq >= p_.depth_min_mapq) add_sat(out_.depth_high[mid_idx], maplen);
            else add_sat(out_.depth_low[mid_idx], maplen);
        }
        // haplotype-resolved depth (spread over bins as cal_hap_read_depth_from_bcd21)
        int h = (a.hp == 1) ? 1 : (a.hp == 2 ? 2 : 0);
        int lane = h * 2 + (mapq >= p_.depth_min_mapq ? 0 : 1);
        int32_t *d = out_.hap.data() + (int64_t)lane * n_depth_;
        int64_t si = a.start / bin, ei = a.end / bin;
        if (si < 0 || si >= n_depth_) return;
        if (ei >= n_depth_) ei = n_depth_ - 1;
        if (ei > si) {
            add_sat(d[si], bin - a.start % bin);
            add_sat(d[ei], a.end % bin);
            for (int64_t i = si + 1; i < ei; ++i) add_sat(d[i], bin);
        } else {
            add_sat(d[si], (int64_t)a.end - a.start);
        }
    }

    // mean base quality of a soft clip (query bases in CIGAR orientation); 255 (no qualities) counts as high
    static int clip_mean_qual(const bam1_t *b, bool left, int len)
    {
        const uint8_t *q = bam_get_qual(b);
        int l = b->core.l_qseq;
        if (l <= 0 || len <= 0 || q[0] == 0xff) return 99;
        int s = left ? 0 : l - len;
        if (s < 0) s = 0;
        long sum = 0;
        int n = 0;
        for (int i = s; i < s + len && i < l; ++i) { sum += q[i]; ++n; }
        return n ? (int)(sum / n) : 0;
    }

    void add_mate_evidence(const Aln &a, uint64_t key)
    {
        bool munmap = (a.flag & BAM_FMUNMAP) != 0;
        bool far = munmap || a.mtid != a.tid || std::llabs((long long)a.mpos - a.start) >= p_.mate_far;
        if (!far) return;
        MateEvRec r{};
        r.bcd = key; r.qhash = a.qhash; r.tid = a.tid;
        r.rev = (a.flag & BAM_FREVERSE) ? 1 : 0;
        r.pos = r.rev ? a.start : a.end;
        r.mtid = munmap ? -1 : a.mtid; r.mpos = munmap ? -1 : a.mpos;
        r.hp = a.hp; r.mapq = a.mapq; r.mate_unmapped = munmap ? 1 : 0;
        out_.mate_ev.push(r);
    }

    void add_site(int32_t pos, int side, int hp, uint64_t key, int clip_len)
    {
        ClipSite &s = sites_[pos];
        int h = (hp == 1) ? 1 : (hp == 2 ? 2 : 0);
        if (s.n[side][h] < UINT16_MAX) s.n[side][h]++;
        if (clip_len > s.max_clip) s.max_clip = (uint16_t)std::min(clip_len, (int)UINT16_MAX);
        if (s.bcd.size() < 255 && std::find(s.bcd.begin(), s.bcd.end(), key) == s.bcd.end()) s.bcd.push_back(key);
    }

    // write (and forget) the clip sites at positions < before; reads arrive sorted by start, and a read's clip
    // junctions lie at or after its start, so no later read adds to these sites
    void flush_sites(int32_t before)
    {
        auto it = sites_.begin();
        while (it != sites_.end() && it->first < before) {
            const ClipSite &s = it->second;
            int tot = 0;
            for (int i = 0; i < 2; ++i) for (int j = 0; j < 3; ++j) tot += s.n[i][j];
            if (tot >= p_.clip_site_min_reads) {
                ClipSiteRec r{};
                r.tid = tid_; r.pos = it->first;
                std::memcpy(r.n, s.n, sizeof(r.n));
                r.n_bcd = (uint16_t)s.bcd.size();
                r.max_clip = s.max_clip;
                out_.clip_sites.push(r);
            }
            it = sites_.erase(it);
        }
    }

    void add_signals(const bam1_t *b, const Aln &a)
    {
        const uint32_t *cig = bam_get_cigar(b);
        int n = b->core.n_cigar;
        if (n == 0) return;
        int bin = p_.depth_bin;
        int op0 = bam_cigar_op(cig[0]), op1 = bam_cigar_op(cig[n - 1]);
        int smin = std::min(p_.sig_min_clip, p_.clip_site_min);
        for (int side = 0; side < 2; ++side) {           // side 1: clip at the alignment start, 0: at its end
            bool left = side == 1;
            if (!left && n < 2) continue;
            int op = left ? op0 : op1;
            int len = (int)bam_cigar_oplen(cig[left ? 0 : n - 1]);
            if (!(op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) || len < smin) continue;
            bool sig = len >= p_.sig_min_clip;
            if (sig) out_.n_clip_signals++;
            bool fb = p_.foldback_filter && is_foldback_clip(b, left, contig_name_.c_str(), p_.foldback_k,
                                                             p_.foldback_window, p_.foldback_sa_dist);
            if (fb) {
                if (sig) out_.n_foldback_clips++;
                continue;
            }
            int32_t pos = left ? a.start : a.end;
            if (sig) {
                int64_t i = pos / bin;
                if (i >= 0 && i < n_depth_) out_.sig_clip[i]++;
            }
            if (len >= p_.clip_site_min && op == BAM_CSOFT_CLIP && clip_mean_qual(b, left, len) >= p_.clip_site_min_qual)
                add_site(pos, side, a.hp, cur_key_, len);
        }
        int64_t r = a.start;
        for (int k = 0; k < n; ++k) {
            int op = bam_cigar_op(cig[k]);
            int len = bam_cigar_oplen(cig[k]);
            if (op == BAM_CDEL && len >= p_.sig_min_del) {
                int64_t i = r / bin;
                if (i >= 0 && i < n_depth_) out_.sig_del[i]++;
            }
            if (bam_cigar_type(op) & 2) r += len;
        }
    }

    // query interval [qs, qe) covered by the aligned part of a CIGAR (clips counted, in CIGAR orientation),
    // its reference length and the total query length including hard clips
    static void cigar_span(const uint32_t *cig, int n, int &qs, int &qe, int &rlen, int &qlen)
    {
        qs = qe = rlen = qlen = 0;
        int lclip = 0, rclip = 0;
        for (int k = 0; k < n; ++k) {
            int op = bam_cigar_op(cig[k]), len = bam_cigar_oplen(cig[k]);
            if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
                if (k == 0) lclip = len; else rclip = len;
                qlen += len;
            } else {
                if (bam_cigar_type(op) & 1) qlen += len;
                if (bam_cigar_type(op) & 2) rlen += len;
            }
        }
        qs = lclip;
        qe = qlen - rclip;
    }

    static bool parse_sa_cigar(const char *s, const char *e, std::vector<uint32_t> &out)
    {
        out.clear();
        while (s < e) {
            char *end;
            long len = std::strtol(s, &end, 10);
            if (end == s || end >= e) return false;
            int op;
            switch (*end) {
            case 'M': op = BAM_CMATCH; break; case 'I': op = BAM_CINS; break; case 'D': op = BAM_CDEL; break;
            case 'N': op = BAM_CREF_SKIP; break; case 'S': op = BAM_CSOFT_CLIP; break; case 'H': op = BAM_CHARD_CLIP; break;
            case 'P': op = BAM_CPAD; break; case '=': op = BAM_CEQUAL; break; case 'X': op = BAM_CDIFF; break;
            default: return false;
            }
            out.push_back(bam_cigar_gen(len, op));
            s = end + 1;
        }
        return !out.empty();
    }

    void push_split(uint64_t key, int32_t pos, int32_t size, int32_t kind)
    {
        SplitEvRec r;
        r.bcd = key; r.tid = tid_; r.pos = pos; r.size = size; r.kind = (int16_t)kind; r.hp = cur_hp_;
        out_.split_ev.push(r);
    }

    // Long CIGAR indels and same-strand, same-contig split alignments (one SA entry) whose two pieces
    // explain the whole read: deletion = reference gap - query gap, insertion = query gap - reference gap.
    void add_split_evidence(const bam1_t *b, const Aln &a, uint64_t key)
    {
        cur_hp_ = a.hp;
        const uint32_t *cig = bam_get_cigar(b);
        int n = b->core.n_cigar;
        if (n == 0) return;
        int64_t r = a.start;
        for (int k = 0; k < n; ++k) {
            int op = bam_cigar_op(cig[k]), len = bam_cigar_oplen(cig[k]);
            if (op == BAM_CDEL && len >= p_.split_min_size) push_split(key, (int32_t)r, len, 0);
            if (op == BAM_CINS && len >= p_.split_min_size) push_split(key, (int32_t)r, len, 2);
            if (bam_cigar_type(op) & 2) r += len;
        }
        uint8_t *sa = bam_aux_get(b, "SA");
        if (!sa) return;
        const char *s = bam_aux2Z(sa);
        if (!s) return;
        const char *semi = std::strchr(s, ';');
        if (!semi || semi[1] != '\0') return;                       // exactly one supplementary piece
        const char *f[6]; int nf = 0; f[nf++] = s;
        for (const char *c = s; c < semi && nf < 6; ++c) if (*c == ',') f[nf++] = c + 1;
        if (nf != 6) return;
        if ((size_t)(f[1] - 1 - f[0]) != contig_name_.size() || std::strncmp(f[0], contig_name_.c_str(), contig_name_.size()) != 0) return;
        long spos = std::strtol(f[1], nullptr, 10) - 1;
        bool srev = f[2][0] == '-';
        if (srev != ((b->core.flag & BAM_FREVERSE) != 0)) return;
        long smapq = std::strtol(f[4], nullptr, 10);
        if (smapq < p_.sig_min_mapq) return;
        if (!parse_sa_cigar(f[3], f[4] - 1, sa_cig_)) return;
        // SAM puts the SA CIGAR in reference orientation, like the CIGAR field.  Some aligners (Long Ranger's
        // Lariat) write it in read orientation, i.e. reversed for '-' pieces; such pieces then cannot tile
        // the read with the primary alignment.  Use the SA CIGAR as written if the two pieces are consistent,
        // otherwise, for reverse-strand reads, try it reversed.
        if (split_from_sa(b, a, key, spos)) return;
        if (srev) {
            std::reverse(sa_cig_.begin(), sa_cig_.end());
            if (split_from_sa(b, a, key, spos)) out_.n_sa_cigar_reversed++;
        }
    }

    // Two same-strand pieces (primary `a`, SA piece sa_cig_ at spos) -> split-read record.  Returns false if the
    // pieces are not a consistent tiling of the read (query length, piece length, outer clips, overlap).
    bool split_from_sa(const bam1_t *b, const Aln &a, uint64_t key, long spos)
    {
        const uint32_t *cig = bam_get_cigar(b);
        int n = b->core.n_cigar;
        int aqs, aqe, arl, aql, bqs, bqe, brl, bql;
        cigar_span(cig, n, aqs, aqe, arl, aql);
        cigar_span(sa_cig_.data(), (int)sa_cig_.size(), bqs, bqe, brl, bql);
        if (aql != bql) return false;
        int64_t ars = a.start, are = a.start + arl, brs = spos, bre = spos + brl;
        // order the pieces along the query (both CIGARs are in the same orientation)
        int q0, q1, p0, p1; int64_t r0s, r0e, r1s;
        if (aqs <= bqs) { q0 = aqs; q1 = aqe; p0 = bqs; p1 = bqe; r0s = ars; r0e = are; r1s = brs; }
        else            { q0 = bqs; q1 = bqe; p0 = aqs; p1 = aqe; r0s = brs; r0e = bre; r1s = ars; }
        if (std::min(q1 - q0, p1 - p0) < p_.split_min_seg) return false;
        if (q0 > p_.split_max_outer || aql - p1 > p_.split_max_outer) return false;
        int64_t qgap = p0 - q1, rgap = r1s - r0e;
        if (qgap < -20) return false;
        if (r0s >= r1s) return true;                                   // consistent, but not a deletion/insertion
        if (rgap - qgap >= p_.split_min_size && rgap < MAX_INNER_SIZE && qgap <= p_.split_max_qgap) {
            int64_t ln = rgap - qgap;
            int64_t st = std::min<int64_t>(r0e, r1s - ln);
            push_split(key, (int32_t)st, (int32_t)ln, 1);
        } else if (qgap - rgap >= p_.split_min_size && std::llabs(rgap) <= p_.split_max_rgap) {
            push_split(key, (int32_t)r0e, (int32_t)(qgap - rgap), 3);
        }
        return true;
    }

    inline void diff_add(std::vector<int32_t> &d, int64_t lo, int64_t hi)
    {   // +1 on [lo, hi] (inclusive), clipped to [0, n_twin_-1]
        if (lo < 0) lo = 0;
        if (hi > n_twin_ - 1) hi = n_twin_ - 1;
        if (lo > hi) return;
        d[lo] += 1;
        d[hi + 1] -= 1;
    }

    void close_twin_segment(TwinState &t)
    {
        int64_t sb = t.sb, eb = t.eb, n = twin_n_;
        diff_add(diff_w1_, sb + 1, eb + n);
        diff_add(diff_w2_, sb - n + 1, eb);
        diff_add(diff_ov_, sb + 1, eb);
        if (t.has_prev) {
            int64_t lo = std::max<int64_t>(sb - n + 1, (int64_t)t.prev_eb + 1);
            int64_t hi = std::min<int64_t>((int64_t)t.prev_eb + n, std::min<int64_t>(eb, sb));
            // windows in which win1 overlaps the previous segment and win2 this one
            diff_add(diff_ov_, lo, hi);
        }
        t.has_prev = true;
        t.prev_eb = t.eb;
        t.open = false;
    }

    void add_twin(uint64_t key, const Aln &a)
    {
        int32_t pos = (int32_t)(((int64_t)a.start + a.end) / 2);
        TwinState &t = states_[key].t;
        int32_t sh = p_.twin_shift;
        if (!t.open) {
            t.open = true;
            t.sb = pos / sh;
            t.eb = pos / sh;
            t.last_pos = pos;
            return;
        }
        if (pos / sh - t.last_pos / sh < twin_n_) {
            t.last_pos = pos;
            t.eb = pos / sh;
        } else {
            close_twin_segment(t);
            t.open = true;
            t.sb = pos / sh;
            t.eb = pos / sh;
            t.last_pos = pos;
        }
    }

    void open_frag(FragState &f, uint64_t key, const Aln &a)
    {
        f.local_id = next_frag_id_++;
        f.start = a.start;
        f.last_start = a.start;
        f.last_end = a.end;
        f.last_qhash = a.qhash;
        f.last_flag = a.flag;
        f.num_reads = 1;
        f.num_good = (a.mapq >= p_.frag_min_mapq) ? 1 : 0;
        f.hp[0] = f.hp[1] = f.hp[2] = 0;
        if (a.hp >= 0 && a.hp <= 2) f.hp[a.hp] = 1;
        f.split_gap = 0; f.split_end1 = -1; f.split_start2 = -1; f.split_n1 = -1;
        uint64_t h = mix64(key ^ ((uint64_t)(uint32_t)a.tid << 40) ^ (uint64_t)(uint32_t)a.start);
        f.sampled = h < p_.gap_sample_threshold;
        f.gaps.clear();
    }

    void close_frag(uint64_t key, FragState &f)
    {
        if (f.local_id < 0) return;
        if (f.num_good > p_.frag_min_good) {
            FragRec r;
            r.local_id = f.local_id;
            r.bcd = key;
            r.tid = tid_;
            r.start = f.start;
            r.end = f.last_end;
            r.num_reads = f.num_reads;
            r.num_good = f.num_good;
            r.hp0 = f.hp[0]; r.hp1 = f.hp[1]; r.hp2 = f.hp[2];
            r.split_gap = f.split_gap; r.split_end1 = f.split_end1;
            r.split_start2 = f.split_start2; r.split_n1 = f.split_n1;
            if (f.sampled) {
                r.gap_off = (int64_t)out_.gaps.size();
                r.gap_cnt = (int32_t)f.gaps.size();
                out_.gaps.insert(out_.gaps.end(), f.gaps.begin(), f.gaps.end());
            } else {
                r.gap_off = -1;
                r.gap_cnt = 0;
            }
            r.pad = 0;
            out_.frags.push_back(r);
        } else {
            out_.n_fragments_dropped++;
        }
        f.local_id = -1;
        std::vector<int32_t>().swap(f.gaps);
    }

    int64_t add_frag(uint64_t key, const Aln &a)
    {
        FragState &f = states_[key].f;
        if (f.local_id < 0) {
            open_frag(f, key, a);
            return f.local_id;
        }
        Aln prev{};
        prev.tid = tid_; prev.start = f.last_start; prev.end = f.last_end; prev.flag = f.last_flag;
        bool cut = false;
        if (a.qhash == f.last_qhash && inner_size(a, prev) > p_.inner_size_cutoff) cut = true;
        else if ((int64_t)a.start - f.last_end > p_.gap_cutoff) cut = true;
        if (cut) {
            close_frag(key, f);
            open_frag(f, key, a);
            return f.local_id;
        }
        // append
        int32_t g = a.start - f.last_start;
        if (g > f.split_gap) {
            f.split_gap = g;
            f.split_end1 = f.last_end;
            f.split_start2 = a.start;
            f.split_n1 = f.num_reads;
        }
        if (f.sampled) f.gaps.push_back(a.end - f.last_start); // original gap_distances() quirk
        f.num_reads++;
        if (a.mapq >= p_.frag_min_mapq) f.num_good++;
        if (a.hp >= 0 && a.hp <= 2) f.hp[a.hp]++;
        f.last_start = a.start;
        f.last_end = a.end;
        f.last_qhash = a.qhash;
        f.last_flag = a.flag;
        return f.local_id;
    }

    void emit_weird(const Aln &a, int64_t fid, int32_t w)
    {
        WeirdRec r;
        r.frag_local = fid;
        r.qhash = a.qhash;
        r.tid = a.tid; r.start = a.start; r.end = a.end; r.mapq = a.mapq; r.hp = a.hp;
        r.flag = a.flag; r.isize = a.isize; r.mtid = a.mtid; r.mpos = a.mpos; r.wflag = w;
        out_.weird.push(r);
    }

    void pair_mates(uint64_t key, const Aln &a, int64_t fid)
    {
        auto it = pending_.find(a.qhash);
        if (it != pending_.end()) {
            Pending pd = it->second;
            pending_.erase(it);
            if (pd.bcd != key) return;
            int32_t w = is_weird_read_pair(pd.a, a, p_.inner_size_cutoff);
            if (w == 0) return;
            emit_weird(pd.a, pd.frag, w);
            emit_weird(a, fid, w);
            if (w == 0x8) {
                int32_t is1 = pd.a.isize;
                if (is1 < p_.gap_cutoff && is1 > -p_.gap_cutoff) {
                    const Aln &l = (a.start < pd.a.start) ? a : pd.a;
                    const Aln &r = (a.start < pd.a.start) ? pd.a : a;
                    WeirdPairRec wp;
                    wp.bcd = key; wp.qhash = a.qhash; wp.tid = a.tid;
                    wp.end1 = l.end; wp.start2 = r.start; wp.hp = l.hp;
                    out_.weird_pairs.push(wp);
                }
            }
            return;
        }
        if (a.flag & 0x8) return;             // mate unmapped: never paired
        if (a.mtid == a.tid) {
            if (a.mpos >= a.start) pending_[a.qhash] = Pending{a, fid, key};
            return;                           // mate upstream but absent: filtered mate
        }
        if (a.mtid >= 0) {
            InterRec r;
            r.qhash = a.qhash; r.bcd = key; r.frag_local = fid;
            r.tid = a.tid; r.start = a.start; r.end = a.end; r.flag = a.flag; r.mapq = a.mapq;
            r.hp = a.hp; r.isize = a.isize; r.mtid = a.mtid; r.mpos = a.mpos; r.pad = 0;
            out_.inter.push(r);
        }
    }

    void sweep()
    {
        int64_t pos = cur_pos_;
        int64_t cur_bin = pos / p_.twin_shift;
        out_.peak_active_barcodes = std::max<int64_t>(out_.peak_active_barcodes, (int64_t)states_.size());
        for (auto it = states_.begin(); it != states_.end();) {
            BcdState &s = it->second;
            if (s.f.local_id >= 0 && pos - s.f.last_end > p_.gap_cutoff) close_frag(it->first, s.f);
            if (s.t.open && cur_bin - s.t.last_pos / p_.twin_shift >= twin_n_) close_twin_segment(s.t);
            if (!s.t.open && s.t.has_prev && cur_bin - s.t.prev_eb >= 2 * (int64_t)twin_n_) s.t.has_prev = false;
            if (s.f.local_id < 0 && !s.t.open && !s.t.has_prev) it = states_.erase(it);
            else ++it;
        }
        for (auto it = pending_.begin(); it != pending_.end();) {
            if (it->second.a.mpos < pos) it = pending_.erase(it);
            else ++it;
        }
        last_sweep_ = pos;
    }
};

void scan_contig(const std::string &bam_path, int tid, int64_t contig_len,
                 const ScanParams &p, ScanResult &out, const std::string &spill_prefix)
{
    if (p.depth_bin < 1 || p.twin_shift < 1) throw std::runtime_error("bin sizes must be positive");
    if (!spill_prefix.empty()) {
        out.weird.open(spill_prefix + ".weird");
        out.weird_pairs.open(spill_prefix + ".weird_pairs");
        out.inter.open(spill_prefix + ".inter");
        out.split_ev.open(spill_prefix + ".split_ev");
        out.clip_sites.open(spill_prefix + ".clip_sites");
        out.mate_ev.open(spill_prefix + ".mate_ev");
    }
    BamReader rd(bam_path, p.decompress_threads);
    rd.query(tid, 0, HTS_POS_MAX);
    ContigScanner sc(p, tid, contig_len, out);
    sc.contig_name_ = sam_hdr_tid2name(rd.hdr, tid);
    while (rd.next()) sc.process(rd.b);
    sc.finish();
    out.weird.close();
    out.weird_pairs.close();
    out.inter.close();
    out.split_ev.close();
    out.clip_sites.close();
    out.mate_ev.close();
}

// Per-thread cache of an open BAM + index for the many small region queries made by local assembly
// and filtering (re-loading a whole-genome index costs ~50 ms per query).  The file identity
// (device, inode, size, mtime) is checked so that a replaced file is reopened.
namespace {
struct CachedReader {
    std::string path;
    dev_t dev = 0; ino_t ino = 0; off_t size = 0; time_t mtime = 0;
    std::unique_ptr<BamReader> reader;
};
thread_local CachedReader tl_cache;

BamReader &cached_reader(const std::string &path)
{
    struct stat st;
    if (stat(path.c_str(), &st) != 0) {
        tl_cache.reader.reset();
        throw std::runtime_error("failed to open alignment file: " + path);
    }
    if (!tl_cache.reader || tl_cache.path != path || tl_cache.dev != st.st_dev || tl_cache.ino != st.st_ino ||
        tl_cache.size != st.st_size || tl_cache.mtime != st.st_mtime) {
        tl_cache.reader.reset();
        tl_cache.reader.reset(new BamReader(path, 0));
        tl_cache.path = path;
        tl_cache.dev = st.st_dev; tl_cache.ino = st.st_ino; tl_cache.size = st.st_size; tl_cache.mtime = st.st_mtime;
    }
    return *tl_cache.reader;
}
} // namespace

void query_barcode_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                         const std::vector<uint64_t> &sorted_barcodes, int max_mapq_excl,
                         std::vector<BarcodeHit> &out)
{
    BamReader &rd = cached_reader(bam_path);
    rd.query(tid, beg, end);
    while (rd.next()) {
        const bam1_t *b = rd.b;
        if (b->core.flag & BAM_FUNMAP) continue;
        if ((int)b->core.qual >= max_mapq_excl) continue;
        uint8_t *bx = bam_aux_get(b, "BX");
        const char *bxs = bx ? bam_aux2Z(bx) : nullptr;
        if (!bxs) continue;
        uint64_t key = encode_barcode(bxs, nullptr);
        if (!std::binary_search(sorted_barcodes.begin(), sorted_barcodes.end(), key)) continue;
        out.push_back(BarcodeHit{key, (int32_t)b->core.pos, (int32_t)bam_endpos(b)});
    }
}

void collect_barcode_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                           const std::vector<uint64_t> &sorted_barcodes, int max_mapq_excl, int exclude_flags,
                           int threads, BarcodeReads &out)
{
    static const char comp[16] = {'N','T','G','N','C','N','N','N','A','N','N','N','N','N','N','N'};
    BamReader rd(bam_path, threads);
    rd.query(tid, beg, end);
    std::string s, q;
    while (rd.next()) {
        const bam1_t *b = rd.b;
        uint16_t flag = b->core.flag;
        if (flag & exclude_flags) continue;
        if (!(flag & BAM_FUNMAP) && (int)b->core.qual >= max_mapq_excl) continue;
        uint8_t *bx = bam_aux_get(b, "BX");
        const char *bxs = bx ? bam_aux2Z(bx) : nullptr;
        if (!bxs) continue;
        uint64_t key = encode_barcode(bxs, nullptr);
        if (!std::binary_search(sorted_barcodes.begin(), sorted_barcodes.end(), key)) continue;
        int l = b->core.l_qseq;
        if (l <= 0) continue;
        const uint8_t *seq = bam_get_seq(b);
        const uint8_t *qual = bam_get_qual(b);
        s.resize(l); q.resize(l);
        bool rev = (flag & BAM_FREVERSE) != 0;
        for (int i = 0; i < l; ++i) {
            int code = bam_seqi(seq, i);
            int j = rev ? (l - 1 - i) : i;
            s[j] = rev ? comp[code] : seq_nt16_str[code];
            q[j] = (qual[0] == 0xff) ? 'I' : (char)(qual[i] + 33);
        }
        BarcodeRead r{};
        r.bcd = key; r.qhash = hash_qname(bam_get_qname(b));
        r.tid = b->core.tid; r.pos = (int32_t)b->core.pos; r.mtid = b->core.mtid; r.mpos = (int32_t)b->core.mpos;
        r.flag = flag; r.mapq = b->core.qual; r.len = (int16_t)l;
        bool has;
        int hp = get_hp(b, &has);
        r.hp = (int8_t)(has ? hp : 0);
        out.recs.push_back(r);
        out.seqs += s;
        out.quals += q;
    }
}

void region_barcode_bins(const std::string &bam_path, int tid, int64_t beg, int64_t end, int bin_size,
                         int min_mapq, int exclude_flags, std::vector<BinBarcode> &out)
{
    if (bin_size <= 0) throw std::invalid_argument("bin_size must be positive");
    BamReader &rd = cached_reader(bam_path);
    rd.query(tid, beg, end);
    while (rd.next()) {
        const bam1_t *b = rd.b;
        if (b->core.flag & (BAM_FUNMAP | exclude_flags)) continue;
        if ((int)b->core.qual < min_mapq) continue;
        int64_t mid = ((int64_t)b->core.pos + (int64_t)bam_endpos(b)) / 2;
        if (mid < beg || mid >= end) continue;
        uint8_t *bx = bam_aux_get(b, "BX");
        const char *bxs = bx ? bam_aux2Z(bx) : nullptr;
        if (!bxs) continue;
        out.push_back(BinBarcode{encode_barcode(bxs, nullptr), (int32_t)(mid / bin_size), 0});
    }
    std::sort(out.begin(), out.end(), [](const BinBarcode &x, const BinBarcode &y) {
        return x.bin != y.bin ? x.bin < y.bin : x.bcd < y.bcd; });
    out.erase(std::unique(out.begin(), out.end(), [](const BinBarcode &x, const BinBarcode &y) {
        return x.bin == y.bin && x.bcd == y.bcd; }), out.end());
}

void clip_records(const std::string &bam_path, int tid, int64_t beg, int64_t end, int min_mapq, int min_clip,
                  int k, int window, int sa_dist, const std::string &ref_path, int ref_window,
                  std::vector<ClipRec> &out)
{
    BamReader &rd = cached_reader(bam_path);
    rd.query(tid, beg, end);
    const char *contig = sam_hdr_tid2name(rd.hdr, tid);
    int64_t rbeg = 0;
    std::string refseq = fetch_reference(ref_path, contig, beg - 1000, end + 1000, &rbeg);
    const uint16_t excl = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL;
    while (rd.next()) {
        const bam1_t *b = rd.b;
        if ((b->core.flag & excl) || (int)b->core.qual < min_mapq) continue;
        if (b->core.pos < beg || b->core.pos >= end) continue;
        const uint32_t *cig = bam_get_cigar(b);
        int n = b->core.n_cigar;
        if (n == 0) continue;
        bool has_hp;
        int hp = get_hp(b, &has_hp);
        for (int side = 0; side < 2; ++side) {
            bool left = side == 0;
            if (!left && n < 2) continue;
            uint32_t c = left ? cig[0] : cig[n - 1];
            if (bam_cigar_op(c) != BAM_CSOFT_CLIP || (int)bam_cigar_oplen(c) < min_clip) continue;
            ClipRec r{};
            r.qhash = hash_qname(bam_get_qname(b));
            r.pos = (int32_t)(left ? b->core.pos : bam_endpos(b));
            r.clip_len = (int16_t)std::min<uint32_t>(bam_cigar_oplen(c), 32767);
            r.flag = b->core.flag;
            r.left = left;
            r.foldback = is_foldback_clip(b, left, contig, k, window, sa_dist) ||
                         is_foldback_clip_ref(b, left, refseq.data(), rbeg, (int64_t)refseq.size(), k, ref_window);
            r.hp = (int8_t)(hp < -128 ? -128 : (hp > 127 ? 127 : hp));
            r.mapq = b->core.qual;
            out.push_back(r);
        }
    }
}

void fetch_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                 int exclude_flags, int64_t max_bases, int bucket_size, int max_per_bucket, ReadBatch &out,
                 int hp_mask)
{
    static const char comp[16] = {'N','T','G','N','C','N','N','N','A','N','N','N','N','N','N','N'};
    if (bucket_size <= 0) bucket_size = 1;
    BamReader &rd = cached_reader(bam_path);
    rd.query(tid, beg, end);
    // reads of the current start bucket: offsets into pending_s/pending_q and lengths
    std::string pend_s, pend_q;
    std::vector<int32_t> pend_l;
    int64_t cur_bucket = INT64_MIN;
    auto flush = [&]() {
        int64_t k = (int64_t)pend_l.size();
        int64_t m = (max_per_bucket > 0 && k > max_per_bucket) ? max_per_bucket : k;
        size_t off = 0;
        for (int64_t i = 0; i < k; ++i) {
            int32_t l = pend_l[i];
            if (m == k || ((i + 1) * m) / k > (i * m) / k) {   // evenly spaced selection
                out.seqs.append(pend_s, off, l);
                out.quals.append(pend_q, off, l);
                out.lens.push_back(l);
            }
            off += l;
        }
        pend_s.clear(); pend_q.clear(); pend_l.clear();
    };
    std::string s, q;
    while (rd.next()) {
        const bam1_t *b = rd.b;
        if (b->core.flag & exclude_flags) continue;
        int l = b->core.l_qseq;
        if (l <= 0) continue;
        if (hp_mask != 7) {                 // bit 0: reads without HP 1/2, bit 1: HP 1, bit 2: HP 2
            bool has;
            int hp = get_hp(b, &has);
            int bit = (has && hp == 1) ? 2 : ((has && hp == 2) ? 4 : 1);
            if (!(hp_mask & bit)) continue;
        }
        int64_t bucket = (int64_t)b->core.pos / bucket_size;
        if (bucket != cur_bucket) { flush(); cur_bucket = bucket; }
        const uint8_t *seq = bam_get_seq(b);
        const uint8_t *qual = bam_get_qual(b);
        s.resize(l);
        q.resize(l);
        bool rev = (b->core.flag & BAM_FREVERSE) != 0;
        for (int i = 0; i < l; ++i) {
            int code = bam_seqi(seq, i);
            int j = rev ? (l - 1 - i) : i;
            s[j] = rev ? comp[code] : seq_nt16_str[code];
            q[j] = (qual[0] == 0xff) ? 'I' : (char)(qual[i] + 33);
        }
        pend_s += s;
        pend_q += q;
        pend_l.push_back(l);
        out.total_bases += l;
        out.total_reads += 1;
        if (max_bases > 0 && out.total_bases > max_bases) break;
    }
    flush();
}

// ---------------------------------------------------------- discordant-pair clustering

namespace {
struct DSU {
    std::vector<int64_t> p;
    explicit DSU(size_t n) : p(n) { for (size_t i = 0; i < n; ++i) p[i] = (int64_t)i; }
    int64_t find(int64_t a) { while (p[a] != a) { p[a] = p[p[a]]; a = p[a]; } return a; }
    void unite(int64_t a, int64_t b) { a = find(a); b = find(b); if (a != b) { if (a < b) std::swap(a, b); p[a] = b; } }
};
}

void cluster_points(const std::vector<int64_t> &x, const std::vector<int64_t> &y, int max_distance, int max_supp,
                    std::vector<int64_t> &members, std::vector<int64_t> &bounds)
{
    const size_t n = x.size();
    members.clear();
    bounds.clear();
    if (n == 0) { bounds.push_back(0); return; }
    const int64_t link = max_distance - 1;                   // Chebyshev distance <= link
    const double r = max_distance * 1.415, r2 = r * r;       // Euclidean ball for the crowding count
    const int64_t cell = std::max<int64_t>(1, (int64_t)std::ceil(r));
    // grid of cells (cx, cy) -> points, as sorted (cell key, index) pairs
    std::vector<std::pair<std::pair<int64_t, int64_t>, int64_t>> grid(n);
    auto cx = [&](int64_t v) { return v >= 0 ? v / cell : -((-v + cell - 1) / cell); };
    for (size_t i = 0; i < n; ++i) grid[i] = {{cx(x[i]), cx(y[i])}, (int64_t)i};
    std::sort(grid.begin(), grid.end());
    auto cell_range = [&](int64_t a, int64_t b) {
        auto lo = std::lower_bound(grid.begin(), grid.end(), std::make_pair(std::make_pair(a, b), (int64_t)INT64_MIN));
        auto hi = std::upper_bound(grid.begin(), grid.end(), std::make_pair(std::make_pair(a, b), (int64_t)INT64_MAX));
        return std::make_pair(lo, hi);
    };
    // crowded points: more than max_supp points within r (counting stops once the limit is passed)
    std::vector<char> crowded(n, 0);
    for (size_t i = 0; i < n; ++i) {
        int64_t gx = cx(x[i]), gy = cx(y[i]);
        int64_t cnt = 0;
        for (int64_t a = gx - 1; a <= gx + 1 && cnt <= max_supp; ++a)
            for (int64_t b = gy - 1; b <= gy + 1 && cnt <= max_supp; ++b) {
                auto rg = cell_range(a, b);
                for (auto it = rg.first; it != rg.second; ++it) {
                    double dx = (double)(x[it->second] - x[i]), dy = (double)(y[it->second] - y[i]);
                    if (dx * dx + dy * dy <= r2 && ++cnt > max_supp) break;
                }
            }
        crowded[i] = cnt > max_supp;
    }
    // links (a link between two crowded points is ignored; a non-crowded point has <= max_supp neighbours)
    DSU d(n);
    for (size_t i = 0; i < n; ++i) {
        if (crowded[i]) continue;
        int64_t gx = cx(x[i]), gy = cx(y[i]);
        for (int64_t a = gx - 1; a <= gx + 1; ++a)
            for (int64_t b = gy - 1; b <= gy + 1; ++b) {
                auto rg = cell_range(a, b);
                for (auto it = rg.first; it != rg.second; ++it) {
                    int64_t j = it->second;
                    if (j != (int64_t)i && std::llabs(x[j] - x[i]) <= link && std::llabs(y[j] - y[i]) <= link)
                        d.unite((int64_t)i, j);
                }
            }
    }
    // components by lowest index, members in index order
    std::vector<int64_t> root(n), label(n, -1), size;
    std::vector<int64_t> root_label(n, -1);
    int64_t nl = 0;
    for (size_t i = 0; i < n; ++i) {
        int64_t rt = d.find((int64_t)i);
        if (root_label[rt] < 0) { root_label[rt] = nl++; size.push_back(0); }
        label[i] = root_label[rt];
        size[label[i]]++;
    }
    bounds.assign((size_t)nl + 1, 0);
    for (int64_t l = 0; l < nl; ++l) bounds[l + 1] = bounds[l] + size[l];
    std::vector<int64_t> fill(bounds.begin(), bounds.end() - 1);
    members.assign(n, 0);
    for (size_t i = 0; i < n; ++i) members[fill[label[i]]++] = (int64_t)i;
}

// ---------------------------------------------------------- DBO model fit

double numpy_percentile_sorted(const std::vector<double> &v, double p)
{
    // numpy.percentile(..., method='linear') on an already sorted sample
    const int64_t n = (int64_t)v.size();
    if (n == 0) return std::nan("");
    const double q = p / 100.0;
    const double vi = (double)(n - 1) * q;
    int64_t prev, next;
    double prev_f = std::floor(vi);
    if (vi >= (double)(n - 1)) { prev = next = n - 1; }
    else if (vi < 0) { prev = next = 0; }
    else { prev = (int64_t)prev_f; next = prev + 1; }
    double gamma = vi - (vi >= (double)(n - 1) ? -1.0 : (vi < 0 ? 0.0 : prev_f));
    const double a = v[prev], b = v[next], d = b - a;
    if (gamma >= 0.5) return b - d * (1 - gamma);
    return a + d * gamma;
}

static void fit_mean_std(std::vector<double> &x, double &mean, double &r, double &l)
{
    std::sort(x.begin(), x.end());
    double p15 = numpy_percentile_sorted(x, 15.865), p50 = numpy_percentile_sorted(x, 50.0),
           p84 = numpy_percentile_sorted(x, 84.135);
    mean = p50; r = p84 - p50; l = p50 - p15;
}

static bool solve4(long double A[4][4], long double y[4], double out[4])
{
    int idx[4] = {0, 1, 2, 3};
    for (int c = 0; c < 4; ++c) {
        int piv = c;
        for (int r = c + 1; r < 4; ++r) if (std::fabs((double)A[r][c]) > std::fabs((double)A[piv][c])) piv = r;
        if (A[piv][c] == 0) return false;
        if (piv != c) { for (int k = 0; k < 4; ++k) std::swap(A[c][k], A[piv][k]); std::swap(y[c], y[piv]); }
        for (int r = c + 1; r < 4; ++r) {
            long double f = A[r][c] / A[c][c];
            for (int k = c; k < 4; ++k) A[r][k] -= f * A[c][k];
            y[r] -= f * y[c];
        }
    }
    (void)idx;
    long double xs[4];
    for (int c = 3; c >= 0; --c) {
        long double s = y[c];
        for (int k = c + 1; k < 4; ++k) s -= A[c][k] * xs[k];
        xs[c] = s / A[c][c];
    }
    for (int c = 0; c < 4; ++c) out[c] = (double)xs[c];
    return true;
}

void dbo_fit(const std::vector<DboContig> &contigs, bool is_wgs, double c, DboModel &out)
{
    auto base = [](const DboContig &c, int64_t i) {
        return c.m1[i] >= 0 && c.m2[i] >= 0 && c.m0[i] >= 1 && c.m1[i] <= 1e7 && c.m2[i] <= 1e7 &&
               c.c1[i] >= 0 && c.c2[i] >= 0;
    };
    std::vector<double> v;
    double m1_mean, m1_r, m1_l, m2_mean, m2_r, m2_l;
    for (int which = 0; which < 2; ++which) {
        v.clear();
        for (auto &c : contigs)
            for (int64_t i = 0; i < c.n; ++i)
                if (base(c, i)) v.push_back((double)(which ? c.m2[i] : c.m1[i]));
        if (v.size() < 3) throw std::runtime_error("too few informative twin windows for the barcode-overlap model");
        if (which == 0) fit_mean_std(v, m1_mean, m1_r, m1_l); else fit_mean_std(v, m2_mean, m2_r, m2_l);
    }
    std::vector<double>().swap(v);
    double min_m1, min_m2, max_m1, max_m2;
    if (is_wgs) {
        min_m1 = std::max(m1_mean - 3 * m1_l, m1_mean / 3.0);
        min_m2 = std::max(m2_mean - 3 * m2_l, m2_mean / 3.0);
        max_m1 = std::min(m1_mean + 3 * m1_r, m1_mean * 3.0);
        max_m2 = std::min(m2_mean + 3 * m2_r, m2_mean * 3.0);
    } else {
        min_m1 = m1_mean / 3.0; min_m2 = m2_mean / 3.0; max_m1 = m1_mean * 3.0; max_m2 = m2_mean * 3.0;
    }
    auto sel = [&](const DboContig &c, int64_t i) {
        if (!base(c, i)) return false;
        double a1 = c.m1[i], a2 = c.m2[i];
        return a1 >= min_m1 && a2 >= min_m2 && c.m0[i] >= 1 && a1 <= max_m1 && a2 <= max_m2;
    };
    long double A[4][4] = {{0}}, yv[4] = {0};
    int64_t ns = 0;
    for (auto &c : contigs)
        for (int64_t i = 0; i < c.n; ++i) {
            if (!sel(c, i)) continue;
            long double x[4] = {std::log((double)c.m1[i]), std::log((double)c.m2[i]), c.c2[i] - c.c1[i], 1.0L};
            long double y = std::log((double)c.m0[i]);
            for (int r = 0; r < 4; ++r) {
                for (int k = 0; k < 4; ++k) A[r][k] += x[r] * x[k];
                yv[r] += x[r] * y;
            }
            ++ns;
        }
    if (ns < 10) throw std::runtime_error("too few informative twin windows to fit the barcode-overlap model");
    double coef[4];
    if (!solve4(A, yv, coef)) throw std::runtime_error("singular barcode-overlap model");
    const double a = coef[0], b = coef[1], alpha = coef[2], logn = -coef[3];
    std::vector<double> Y;
    Y.reserve((size_t)ns);
    for (auto &c : contigs)
        for (int64_t i = 0; i < c.n; ++i) {
            if (!sel(c, i)) continue;
            double d = c.c2[i] - c.c1[i];
            double pred = std::exp(a * std::log((double)c.m1[i]) + b * std::log((double)c.m2[i]) + alpha * d - logn) + 1e-3;
            Y.push_back(std::log2(pred / (double)c.m0[i]));
        }
    double y_mean, y_r, y_l;
    fit_mean_std(Y, y_mean, y_r, y_l);                 // sorts Y
    out.y_pct.clear();
    out.bk_list.clear();
    int max_n = (int)(std::log((double)Y.size()) / std::log(c));        // int(math.log(len(Y), c))
    for (int i = 1; i < max_n; ++i) {
        double p = 100.0 - 100.0 / std::pow(c, (double)i);
        out.bk_list.push_back(p);
        out.y_pct.push_back(numpy_percentile_sorted(Y, p));
    }
    out.a = a; out.b = b; out.alpha = alpha; out.logn = logn;
    out.min_m1 = min_m1; out.min_m2 = min_m2; out.max_m1 = max_m1; out.max_m2 = max_m2;
    out.y_mean = y_mean; out.y_std_r = y_r; out.y_std_l = y_l; out.n_fit = ns;
}

} // namespace lsv
