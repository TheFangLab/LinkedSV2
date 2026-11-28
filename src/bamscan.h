// Single-pass BAM scanning driver (port of bamscan.py): round-1 cutoff estimation, concurrent contig scans
// within the memory budget, and the merge of the per-contig records into genome-wide tables.
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "config.h"
#include "mapped.h"
#include "reference.h"
#include "scan_core.h"

namespace lsv {

const int64_t EST_WINDOW = 2000000;

struct Cutoffs {
    int64_t inner_size_cutoff = 0, gap_distance_cutoff = 0;
    double inner_size_median = 0;
    std::vector<std::pair<std::string, double>> inner_size_quantiles, gap_distance_quantiles;
    int64_t n_alignments = 0, n_fragments = 0;
    bool sampled = false;
    int64_t regions = 0;
};

struct ContigBins {
    Mapped<int32_t> depth_high, depth_low;
    Mapped<int32_t> hap;            // 6 x n: h0hi, h0lo, h1hi, h1lo, h2hi, h2lo
    Mapped<int32_t> twin_w1, twin_w2, twin_ov;
    Mapped<int32_t> sig_clip, sig_del;
    int64_t n_hap() const { return hap.size() / 6; }
    const int32_t *hap_row(int r) const { return hap.data() + r * n_hap(); }
};

const char *const STAT_NAMES[ST_N] = {"total", "unmapped", "supplementary", "secondary", "duplicate", "output",
                                      "mapq30", "mapq20", "mapq10", "no_bx", "no_hp"};

struct ScanData {
    Mapped<FragRec> frags;                  // global order (tid, start, end, barcode); pad = contig index
    std::vector<int32_t> gaps;              // gap samples (offsets in frags[i].gap_off)
    Mapped<WeirdRec> weird;                 // frag_local = global fragment id; sorted by (fragment, start)
    Mapped<int8_t> weird_class;             // 0 left, 1 right, 2 other
    Mapped<WeirdPairRec> weird_pairs;
    Mapped<SplitEvRec> split_ev;
    Mapped<ClipSiteRec> clip_sites;
    Mapped<MateEvRec> mate_ev;
    std::map<int, ContigBins> bins;         // tid -> bins
    int64_t stats[ST_N] = {0};
    std::unordered_map<uint64_t, std::string> odd_barcodes;
    Cutoffs cutoffs;
    std::vector<int> scanned_tids;
    std::vector<int32_t> n_left_weird, n_right_weird;
    std::vector<std::pair<std::string, double>> timings;   // contig -> seconds (completion order)
    int64_t peak_active_barcodes = 0, n_fragments_dropped = 0, n_sa_cigar_reversed = 0;
    int64_t n_clip_signals = 0, n_foldback_clips = 0;
    std::vector<uint8_t> frag_excluded;     // per fragment: not used for barcode-overlap SVs (hubs)
    int64_t stat(const std::string &name) const;
};

std::vector<int> target_contigs(const Config &cfg, const Genome &genome);
Cutoffs estimate_cutoffs(const Config &cfg, const Genome &genome);
// scans every target contig; per-contig records go to <scratch>/scan
void scan_genome(const Config &cfg, const Genome &genome, const Cutoffs &cut, const std::string &scratch, ScanData &out);
int64_t effective_reads(const ScanData &d);
void write_statistics(const std::string &path, const std::string &bam, const ScanData &d);

// barcode keys -> strings (inverse of encode_barcode; odd barcodes from the scan table, else "BX<hex>")
std::string decode_barcode(uint64_t key, const std::unordered_map<uint64_t, std::string> &odd);

}  // namespace lsv
