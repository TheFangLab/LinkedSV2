// Run configuration, output file layout and library-level statistics (port of config.py).
#pragma once
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace lsv {

// Bundled data files are embedded in the executable; such paths are written "embedded:<file name>".
const std::string EMBEDDED_PREFIX = "embedded:";

struct ConfigValue { std::string text, json; };
struct ConfigItem { std::string key; ConfigValue value; };

struct Config {
    // ---- inputs
    std::string bam, out_dir, ref, ref_version;
    std::string gap_region_bed;      // set by the pipeline to the gaps found in the reference
    std::string black_region_bed;
    int n_thread = 1;
    int min_fragment_length = -1;
    int min_reads_in_fragment = -1;
    int min_supp_barcodes = 10;
    bool is_wgs = true;
    bool germline_mode = true;
    std::string target_region;
    int gap_distance_cut_off = -1;
    bool save_temp_files = false;

    // ---- resources and fixed settings (former options of LinkedSV 1.3/1.4; defaults as 1.4)
    long memory_mb = 12000;
    std::vector<std::string> contigs;
    bool run_assembly = true;
    std::string assembly_mode = "full";
    std::string assembly_graph = "fermi-lite";
    std::string assembly_haplotypes = "off";
    bool assembly_extend_unitigs = true;
    bool make_plots = false;
    bool write_vcf = true;
    std::string fragment_filter = "legacy";
    bool legacy_filters = false;
    int64_t estimate_max_reads = 30000000;
    int64_t gap_sample_max = 20000000;
    int assembly_window = 20000;
    int assembly_window_overlap = 5000;
    int assembly_max_depth = 500;
    int assembly_max_local_depth = 200;
    bool call_insertions = true;
    int max_tandem_shift = 111;
    bool split_reads = true;
    int split_min_reads = 5;
    int split_min_barcodes = 4;
    bool pair_clip = true;
    int pair_clip_min_barcodes = 5;
    double pair_clip_max_depth_ratio = 0.7;
    bool foldback_filter = true;
    bool use_haplotypes = true;
    int split_hap_min_reads = 4;
    int split_hap_min_barcodes = 3;
    int split_hap_mixed_min_reads = 8;
    double pair_clip_max_hap_depth_ratio = 0.2;
    std::string assembly_cache;
    int pair_clip_hap_min_barcodes = 2;
    std::string repeat_annotation;
    bool mate_insertions = true;
    bool unified_deletions = true;
    bool hap_depth_rescue = true;
    bool hap_depth_filter = true;
    int hap_filter_min_size = 80;
    double hap_filter_min_ratio = 0.8;
    bool hub_filter = true;
    double hub_depth_ratio = 10.0;
    int64_t max_frags_per_barcode = 0;
    std::string log_level = "INFO";

    // ---- fixed algorithm constants of the original implementation
    int min_mapq = 20;
    int depth_bin = 100;
    int dbo_bin_size = 100;

    // checks and defaults (Config.__post_init__)
    void finalize();

    // derived settings
    int min_support_fragments() const;
    std::string black_region_2d_file() const;   // embedded:<ref>.2D.blacklist.gz or ""
    std::string alt_ctg_file() const { return EMBEDDED_PREFIX + "alternative_contigs.txt"; }
    int twin_win_size() const { return is_wgs ? 10000 : 40000; }
    std::pair<int, int> fragment_min_mapq_and_good() const;

    // the settings as (name, value) pairs, values as Python printed them (arguments file)
    std::vector<std::pair<std::string, std::string>> items() const;
    // the settings with both forms of their values; value.json is the JSON value (run summary)
    std::vector<ConfigItem> typed_items() const;
};

struct OutputPaths {
    std::string out_dir, prefix, scratch;
    static OutputPaths create(const Config &cfg, const std::string &scratch);
    std::string p(const std::string &suffix) const { return prefix + suffix; }
    std::string filtered_bedpe() const { return p(".filtered_large_svcalls.bedpe"); }
    std::string raw_bedpe() const { return p(".raw_large_svcalls.bedpe"); }
    std::string small_deletions() const { return p(".small_deletions.bedpe"); }
    std::string small_insertions() const { return p(".small_insertions.bedpe"); }
    std::string reference_gaps() const { return p(".reference_gaps.bed"); }
    std::string hub_regions() const { return p(".hub_regions.bed"); }
    std::string large_cnv() const { return p(".large_cnv.bedpe"); }
    std::string vcf() const { return p(".linkedsv.vcf"); }
    std::string stats_file() const { return p(".barcode_statistics"); }
    std::string distribution_file() const { return p(".fragment_statistics"); }
    std::string arguments_file() const { return p(".arguments"); }
    std::string run_summary() const { return p(".run_summary.json"); }
    std::string plot_data() const { return p(".plot_data.tsv.gz"); }
    std::string bcd22() const { return p(".bcd22"); }
    std::string bk_cand_pairs() const { return p(".bk_cand_pairs"); }
    std::string quantified() const { return p(".qbkpair.bedpe"); }
    std::string weird_reads_clusters() const { return p(".weird_reads.clusters.txt"); }
    std::string bcd13() const { return p(".bcd13"); }
};

// Library-level statistics ('fragment_statistics'); written in the field order and number format of LinkedSV 1.4.
struct GlobalDistribution {
    int64_t num_reads_genome = 0;
    int64_t num_reads_ontarget = 0;
    int64_t num_reads_offtarget = 0;
    int64_t min_frag_length = 5000;
    double fragment_length_lmda = 0.0;
    double median_fragment_length = 50000.0;
    double mean_fragment_length = 72000.0;
    double gap_distance_lmda = 0.0;
    double gap_distance500 = 200.0;
    double gap_distance750 = 0.0;
    double gap_distance900 = 3000.0;
    double gap_distance950 = 5000.0;
    double gap_distance990 = 7000.0;
    double gap_distance999 = 10000.0;
    double mean_num_fragment_per_bcd = 0.0;
    double median_num_fragment_per_bcd = 0.0;
    int64_t total_num_fragment = 0;
    int64_t total_num_bcd = 0;
    double read_per_bp_genome = 0.0;
    int64_t genome_length = 0;
    int64_t target_region_length = 0;
    double read_per_bp_ontarget = 0.0;
    double read_per_bp_offtarget = 0.0;
    double gap_distance_cutoff = 10000.0;
    bool gap_distance_cutoff_is_int = false;   // Python max(5000, x) kept the int 5000
    int64_t n50_fragment_length = 0;
    int64_t n95_fragment_length = 0;
    int64_t n98_fragment_length = 0;
    int64_t n99_fragment_length = 0;
    std::vector<std::pair<std::string, int64_t>> extra;

    std::string gap_distance_cutoff_str() const;
    void write(const std::string &path) const;
};

}  // namespace lsv
