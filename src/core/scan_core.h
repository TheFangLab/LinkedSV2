// LinkedSV native scanning core.
//
// A single streaming pass over one chromosome of a coordinate-sorted BAM file
// replaces the original LinkedSV steps
//   output_bam_coreinfo | samtools sort -t BX | extract_barcode_info  (bcd21)
//   cluster_reads (round 1 + round 2)                                  (bcd22, weird reads)
//   cal_read_depth_from_bcd21, cal_hap_read_depth_from_bcd21,
//   cal_twin_win_bcd_cnt                                               (bins)
// while reproducing their per-record semantics (see docs/MIGRATION.md).
//
// All records produced here are plain-old-data structs whose layout is mirrored
// by numpy dtypes in linkedsv/native.py.  Field order and sizes must not change
// without updating that module.

#ifndef LINKEDSV_SCAN_CORE_H
#define LINKEDSV_SCAN_CORE_H

#include <stdint.h>
#include <string>
#include <vector>

#include <cstdio>
#include <stdexcept>

#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <unordered_map>
#include <stdexcept>

namespace lsv {

// ---------------------------------------------------------------- records
#pragma pack(push, 8)
struct FragRec {             // one linked-read fragment (molecule)
    int64_t local_id;        // id unique within one scanned region
    uint64_t bcd;            // encoded barcode
    int64_t gap_off;         // offset into gap sample array (-1 if not sampled)
    int32_t tid, start, end; // end = end of the last read in start order (as original)
    int32_t num_reads, num_good, hp0, hp1, hp2;
    int32_t split_gap, split_end1, split_start2, split_n1; // largest start-to-start gap
    int32_t gap_cnt, pad;
};

struct WeirdRec {            // alignment flagged as part of a discordant pair
    int64_t frag_local;
    uint64_t qhash;
    int32_t tid, start, end, mapq, hp, flag, isize, mtid, mpos, wflag;
};

struct WeirdPairRec {        // deletion-type (0x8 only) discordant pair
    uint64_t bcd;
    uint64_t qhash;
    int32_t tid, end1, start2, hp;
};

struct InterRec {            // primary alignment whose mate maps to another contig
    uint64_t qhash;
    uint64_t bcd;
    int64_t frag_local;
    int32_t tid, start, end, flag, mapq, hp, isize, mtid, mpos, pad;
};
struct SplitEvRec {          // read-level indel evidence: CIGAR D/I or a split (SA) alignment of one read
    uint64_t bcd;
    int32_t tid, pos, size;
    int16_t kind;                   // 0 DEL (CIGAR), 1 DEL (split), 2 INS (CIGAR), 3 INS (split)
    int16_t hp;                     // HP tag of the read (0 = unphased / no tag)
};
struct MateEvRec {           // read whose mate is unmapped / on another contig / far away (insertion evidence)
    uint64_t bcd, qhash;
    int32_t tid, pos;               // pos: read end (forward reads) or read start (reverse reads), i.e. the side
                                    // the read points to
    int32_t mtid, mpos;             // mate position (-1 if unmapped)
    int8_t rev, hp;
    uint8_t mapq, mate_unmapped;
    int32_t pad;
};
struct ClipSiteRec {         // reads clipped at one reference position (exact-position clip clusters, new in 1.4)
    int32_t tid, pos;               // pos: clip junction (alignment end for side 0, alignment start for side 1)
    uint16_t n[2][3];               // [side][hp]: side 0 = clipped after pos (right clip), 1 = before pos (left clip)
    uint16_t n_bcd;                 // distinct barcodes (capped at 255)
    uint16_t max_clip;              // longest clip at the site
};
struct ClipRec {             // one soft clip of a primary alignment (clip_records)
    uint64_t qhash;
    int32_t pos;                    // reference position of the clip junction
    int16_t clip_len;
    uint16_t flag;
    int8_t left;                    // 1: clip at the alignment start (CIGAR begin), 0: at the end
    int8_t foldback;
    int8_t hp;
    uint8_t mapq;
    int32_t pad;
};
#pragma pack(pop)

static_assert(sizeof(SplitEvRec) == 24, "SplitEvRec layout");
static_assert(sizeof(ClipRec) == 24, "ClipRec layout");
static_assert(sizeof(FragRec) == 80, "FragRec layout");
static_assert(sizeof(WeirdRec) == 56, "WeirdRec layout");
static_assert(sizeof(WeirdPairRec) == 32, "WeirdPairRec layout");
static_assert(sizeof(InterRec) == 64, "InterRec layout");

enum StatIdx {
    ST_TOTAL = 0, ST_UNMAPPED, ST_SUPPL, ST_SECONDARY, ST_DUP, ST_OUTPUT,
    ST_MAPQ30, ST_MAPQ20, ST_MAPQ10, ST_NO_BX, ST_NO_HP, ST_N
};

struct ScanParams {
    // fragment clustering (round 2)
    int gap_cutoff = 10000;        // max distance between adjacent reads of a molecule
    int inner_size_cutoff = 1000;  // read pairs with larger inner size are "weird"
    int frag_min_mapq = 20;        // mapq threshold of a "good" read
    int frag_min_good = 6;         // round 2 keeps fragments with num_good >  this
    // round 1 (distribution estimation) keeps fragments with num_good >= this
    int est_length_cut = 50000;
    // bins
    int depth_bin = 100;
    int depth_min_mapq = 20;
    int twin_shift = 100;
    int twin_win = 10000;
    int twin_min_mapq = 20;
    // gap sampling: a fragment is sampled when mix(bcd,tid,start) < threshold
    uint64_t gap_sample_threshold = UINT64_MAX;
    int decompress_threads = 0;        // > 0: own threads per file; < 0: the shared pool (set_shared_decompress_pool)
    // breakpoint signals for targeted assembly
    int sig_min_mapq = 20;
    int sig_min_clip = 20;
    int sig_min_del = 30;
    // read-level indel evidence (split reads / long CIGAR indels) of primary reads with MAPQ >= sig_min_mapq
    int split_min_size = 50;       // record events of at least this size
    int split_min_seg = 30;        // both aligned pieces of a split read >= this many query bases
    int split_max_outer = 5;       // query bases left unaligned outside the two pieces
    int split_max_qgap = 10;       // deletion: query bases between the pieces in [-20, this]
    int split_max_rgap = 50;       // insertion: |reference gap| between the pieces <= this
    // fold-back (inverted) soft clips: not counted as breakpoint signals
    int foldback_filter = 1;
    int foldback_k = 12;           // clipped bases next to the junction whose reverse complement is searched
    int foldback_window = 100;     // ... in the aligned part of the read within this many bases of the junction
    int foldback_sa_dist = 2000;   // or: an SA piece on the same contig, opposite strand, within this distance
    // exact-position clip sites (haplotype-resolved breakpoint evidence)
    int clip_site_min = 10;        // clips of at least this many bases (fold-back clips excluded)
    int clip_site_min_reads = 2;   // sites with at least this many clipped reads are written
    int clip_site_min_qual = 20;
    // insertion evidence: reads whose mate is unmapped, on another contig or >= mate_far bp away
    int mate_far = 20000;   // mean base quality of the clipped bases (low-quality 3' tails are not breakpoints)
};

// Fold-back soft clip (10x Chromium libraries: snap-back of the nascent strand during isothermal
// amplification): the clipped bases are an inverted copy of the sequence next to the clip.  `left`: the clip at
// the alignment start (CIGAR begin), otherwise at its end.  True if (1) the read has an SA piece on `contig`
// (may be null) on the opposite strand within `sa_dist` of the clip junction, or (2) the reverse complement of
// the `k` clipped bases next to the junction occurs in the aligned part of the read within `window` bases of
// the junction (a hairpin).  k-mers with an N or fewer than 3 distinct bases are not tested (e.g. (AT)n is its
// own reverse complement).
bool is_foldback_clip(const bam1_t *b, bool left, const char *contig, int k, int window, int sa_dist);

// (3) with the reference: the reverse complement of the k clipped bases next to the junction occurs in the
// reference within `ref_window` bases of the junction on either side (an inverted copy of sequence the read does
// not cover, which (2) cannot see).  `ref` holds the reference from `ref_beg` (upper case), `ref_len` bases.
bool is_foldback_clip_ref(const bam1_t *b, bool left, const char *ref, int64_t ref_beg, int64_t ref_len, int k,
                          int ref_window);

struct EstimateResult {
    std::vector<int64_t> inner_hist;   // size MAX_INNER_SIZE + 10, shifted by 1000
    std::vector<int64_t> gap_hist;     // size MAX_GAP_DISTANCE + 10
    int64_t n_alignments = 0;
    int64_t n_fragments = 0;
};

// Output records of one kind: kept in a vector, or (after open()) streamed to a binary file in fixed-size
// chunks so that the memory of a contig scan does not grow with the number of discordant / split reads.
template <typename T>
struct RecSink {
    std::vector<T> vec;          // vector mode
    FILE *fp = nullptr;          // file mode
    std::vector<T> buf;
    int64_t n = 0;
    static const size_t CHUNK = 1 << 15;

    void open(const std::string &path)
    {
        fp = std::fopen(path.c_str(), "wb");
        if (!fp) throw std::runtime_error("cannot write scratch file " + path);
        buf.reserve(CHUNK);
    }
    void push(const T &x)
    {
        ++n;
        if (!fp) { vec.push_back(x); return; }
        buf.push_back(x);
        if (buf.size() >= CHUNK) flush();
    }
    void flush()
    {
        if (fp && !buf.empty()) {
            if (std::fwrite(buf.data(), sizeof(T), buf.size(), fp) != buf.size())
                throw std::runtime_error("write error on a scratch file (disk full?)");
            buf.clear();
        }
    }
    void close()
    {
        if (!fp) return;
        flush();
        int rc = std::fclose(fp);
        fp = nullptr;
        if (rc != 0) throw std::runtime_error("write error on a scratch file (disk full?)");
    }
    int64_t size() const { return n; }
    ~RecSink() { if (fp) std::fclose(fp); }
};

struct ScanResult {
    int64_t stats[ST_N] = {0};
    std::vector<int32_t> depth_high, depth_low;      // sum of mapped length per bin (mid point)
    std::vector<int32_t> hap;                        // 6 * n_bin: h0hi,h0lo,h1hi,h1lo,h2hi,h2lo
    std::vector<int32_t> twin_w1, twin_w2, twin_ov;  // barcode counts
    std::vector<int32_t> sig_clip, sig_del;          // breakpoint signals per depth bin (assembly targeting)
    std::vector<FragRec> frags;
    std::vector<int32_t> gaps;
    RecSink<WeirdRec> weird;
    RecSink<WeirdPairRec> weird_pairs;
    RecSink<InterRec> inter;
    RecSink<SplitEvRec> split_ev;
    RecSink<ClipSiteRec> clip_sites;
    RecSink<MateEvRec> mate_ev;
    std::unordered_map<uint64_t, std::string> odd_barcodes; // non-standard barcode strings
    int64_t n_fragments_dropped = 0;
    int64_t peak_active_barcodes = 0;
    int64_t n_sa_cigar_reversed = 0;
    int64_t n_clip_signals = 0, n_foldback_clips = 0;   // clips >= sig_min_clip; of these fold-backs (not counted)   // split reads whose SA CIGAR was read in read orientation
};

const int MAX_INNER_SIZE = 100 * 1000;
const int MAX_GAP_DISTANCE = 100 * 1000;
const int MAX_READ_LENGTH = 500;

// Encode a BX barcode string into a 64-bit key.  Standard 10x barcodes
// ([ACGT]{16}-N) are encoded reversibly; others are hashed (bit 63 = 0) and
// recorded in *odd so they can be decoded later.
uint64_t encode_barcode(const char *s, std::unordered_map<uint64_t, std::string> *odd);
uint64_t hash_qname(const char *s);

// Round-1 estimation over [beg, end) of contig tid.
void estimate_region(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                     const ScanParams &p, EstimateResult &out);

// Full scan of one contig.  With a non-empty spill_prefix the discordant-read, discordant-pair,
// inter-contig and split-read records are written to <prefix>.weird / .weird_pairs / .inter / .split_ev
// instead of being kept in memory.
void scan_contig(const std::string &bam_path, int tid, int64_t contig_len,
                 const ScanParams &p, ScanResult &out, const std::string &spill_prefix = "");

// Unmapped reads and reads with MAPQ < max_mapq_excl (not matching exclude_flags) whose barcode is in
// `sorted_barcodes`, in [beg, end) of contig tid, or the unplaced unmapped reads (tid = HTS_IDX_NOCOOR).
// Sequences / qualities in sequencing orientation, concatenated (BarcodeRead.len each).
#pragma pack(push, 1)
struct BarcodeRead {
    uint64_t bcd, qhash;
    int32_t tid, pos, mtid, mpos;
    uint16_t flag;
    uint8_t mapq;
    int8_t hp;
    int16_t len;
    int16_t pad;
};
#pragma pack(pop)
struct BarcodeReads { std::vector<BarcodeRead> recs; std::string seqs, quals; };
void collect_barcode_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                           const std::vector<uint64_t> &sorted_barcodes, int max_mapq_excl, int exclude_flags,
                           int threads, BarcodeReads &out);

// Reads with mapq < max_mapq_excl whose barcode is in `barcodes`, overlapping
// region [beg, end) of tid.  Returns (bcd, start, end) triples.
struct BarcodeHit { uint64_t bcd; int32_t start, end; };
void query_barcode_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                         const std::vector<uint64_t> &sorted_barcodes, int max_mapq_excl,
                         std::vector<BarcodeHit> &out);

// Soft clips >= min_clip of primary, non-duplicate alignments with MAPQ >= min_mapq starting in [beg, end),
// with the fold-back classification (is_foldback_clip).
void clip_records(const std::string &bam_path, int tid, int64_t beg, int64_t end, int min_mapq, int min_clip,
                  int k, int window, int sa_dist, const std::string &ref_path, int ref_window,
                  std::vector<ClipRec> &out);

// Connected components of 2-D points (discordant read pairs: x = left read end, y = right read start, as
// tid * FIX_LENGTH + position), reproducing cluster_weird_reads() of LinkedSV 1.0.1 (scipy KD-tree version):
// two points are linked if |dx| <= max_distance - 1 and |dy| <= max_distance - 1, unless both are "crowded"
// (more than max_supp points within Euclidean distance max_distance * 1.415, the point itself included).
// Components are numbered by their lowest point index; `members` lists every component's point indices in
// increasing order, component after component, `bounds` the start of each component in `members` (+ end).
void cluster_points(const std::vector<int64_t> &x, const std::vector<int64_t> &y, int max_distance, int max_supp,
                    std::vector<int64_t> &members, std::vector<int64_t> &bounds);

// Barcode-overlap (DBO) model fit over all twin windows (dbo.compute_dbo_scores of LinkedSV 1.0.1), in one
// pass per step instead of genome-wide float copies.  Per contig: m1, m2, m0 (int32 barcode counts of the two
// windows and their overlap) and c1, c2 (float64 centroids; < 0 = invalid).  Percentiles follow numpy's
// default 'linear' method exactly; the least-squares fit of log m0 ~ log m1 + log m2 + (c2 - c1) + 1 is solved
// from normal equations accumulated in long double.
struct DboContig { const int32_t *m1, *m2, *m0; const double *c1, *c2; int64_t n; };
struct DboModel {
    double a = 0, b = 0, alpha = 0, logn = 0, min_m1 = 0, min_m2 = 0, max_m1 = 0, max_m2 = 0;
    double y_mean = 0, y_std_r = 0, y_std_l = 0;
    int64_t n_fit = 0;
    std::vector<double> bk_list, y_pct;   // percentiles 100 - 100 / c^i (i = 1 .. int(log_c n) - 1) of Y
};
void dbo_fit(const std::vector<DboContig> &contigs, bool is_wgs, double c, DboModel &out);
double numpy_percentile_sorted(const std::vector<double> &sorted, double p);

// Reference sequence of contig `name` in [beg, end) (clamped; upper case) via the FASTA index; "" if unavailable.
std::string fetch_reference(const std::string &ref_path, const char *name, int64_t beg, int64_t end, int64_t *out_beg);
// Same with an already loaded index (nullptr -> "").
std::string fetch_reference(faidx_t *fai, const char *name, int64_t beg, int64_t end, int64_t *out_beg);

// Process-wide htslib thread pool for BGZF decompression, shared by all BAM readers opened with
// decompress_threads < 0 (scan_contig): idle cores help whichever contig scans are still running.
// n <= 0 destroys the pool; call only while no reader uses it.
void set_shared_decompress_pool(int n);
int shared_decompress_pool_size();

// Barcodes of the reads in a region, by bin (for the 2D barcode-overlap heat map; replaces
// cal_2d_overlapping_barcodes' read collection): one record per distinct (bin, barcode), where
// bin = ((start + end) / 2) / bin_size over reads with that midpoint in [beg, end) that have a BX
// tag, MAPQ >= min_mapq and none of exclude_flags.
struct BinBarcode { uint64_t bcd; int32_t bin; int32_t pad; };
void region_barcode_bins(const std::string &bam_path, int tid, int64_t beg, int64_t end, int bin_size,
                         int min_mapq, int exclude_flags, std::vector<BinBarcode> &out);

// Reads for local assembly (FASTQ-equivalent of `samtools fastq` on a region):
// excludes flags in `exclude_flags`; reverse-strand reads are reverse
// complemented back to the sequencing orientation.
struct ReadBatch {
    std::string seqs;           // concatenated sequences
    std::string quals;          // concatenated qualities (phred+33)
    std::vector<int32_t> lens;
    int64_t total_bases = 0;    // bases of all passing reads (before thinning)
    int64_t total_reads = 0;    // passing reads (before thinning)
};
// Reads overlapping [beg, end) in forward orientation.  If max_per_bucket > 0, reads are grouped by
// alignment start into buckets of bucket_size bp and buckets with more than max_per_bucket reads are
// thinned deterministically (evenly spaced in BAM order) to max_per_bucket reads.  Stops once
// total_bases exceeds max_bases (> 0).
void fetch_reads(const std::string &bam_path, int tid, int64_t beg, int64_t end,
                 int exclude_flags, int64_t max_bases, int bucket_size, int max_per_bucket, ReadBatch &out,
                 int hp_mask = 7);

} // namespace lsv

#endif
