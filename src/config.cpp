#include "config.h"

#include "util.h"

namespace lsv {

void Config::finalize() {
    bam = abspath(bam);
    out_dir = abspath(out_dir);
    ref = abspath(ref);
    if (!ref_version.empty() && ref_version != "hg19" && ref_version != "b37" && ref_version != "hg38")
        throw InputError("unsupported --ref_version '" + ref_version + "' (use one of hg19, b37, hg38)");
    if (n_thread < 1) throw InputError("--n_thread must be >= 1");
    if (assembly_window < 1000 || !(0 <= assembly_window_overlap && assembly_window_overlap < assembly_window))
        throw InputError("--assembly-window must be >= 1000 and 0 <= --assembly-window-overlap < --assembly-window");
    if (assembly_mode != "full" && assembly_mode != "targeted") throw InputError("--assembly-mode must be 'full' or 'targeted'");
    if (fragment_filter != "legacy" && fragment_filter != "fixed") throw InputError("--fragment-filter must be 'legacy' or 'fixed'");
    if (!is_wgs && target_region.empty()) throw InputError("--target_region BED is required with --targeted");
    if (!ref_version.empty() && black_region_bed.empty())
        black_region_bed = EMBEDDED_PREFIX + ref_version + "_black_list.bed";
}

int Config::min_support_fragments() const {
    if (min_supp_barcodes > 5) return min_supp_barcodes;
    if (min_supp_barcodes > 0) return 5;
    return 10;
}

std::string Config::black_region_2d_file() const {
    if (ref_version.empty()) return "";
    // b37 and hg19 share coordinates: one file (chr-prefixed names, stripped for b37 when it is read)
    return EMBEDDED_PREFIX + (ref_version == "b37" ? std::string("hg19") : ref_version) + ".2D.blacklist.gz";
}

std::pair<int, int> Config::fragment_min_mapq_and_good() const {
    if (fragment_filter == "legacy") {
        int mapq = min_reads_in_fragment;   // what LinkedSV 1.0.1 passed as min_mapq
        int good = min_mapq;                // what it passed as min_reads
        if (good <= 0) good = is_wgs ? 6 : 3;
        return {mapq, good};
    }
    int good = min_reads_in_fragment > 0 ? min_reads_in_fragment : (is_wgs ? 6 : 3);
    return {min_mapq, good};
}

std::vector<ConfigItem> Config::typed_items() const {
    // each setting as Python printed it (arguments file) and as Python's json.dump wrote it (run summary)
    auto b = [](bool x) { return ConfigValue{py_bool(x), x ? "true" : "false"}; };
    auto i = [](int64_t x) { return ConfigValue{std::to_string(x), std::to_string(x)}; };
    auto f = [](double x) { return ConfigValue{py_float(x), json_float(x)}; };
    auto s = [](const std::string &x) { return ConfigValue{x, json_string(x)}; };
    auto list = [](const std::vector<std::string> &v) {
        std::string text = "[", js = "[";
        for (size_t k = 0; k < v.size(); ++k) {
            text += (k ? ", '" : "'") + v[k] + "'";
            js += (k ? ", " : "") + json_string(v[k]);
        }
        return ConfigValue{text + "]", js + "]"};
    };
    return {{"bam", s(bam)}, {"out_dir", s(out_dir)}, {"ref", s(ref)}, {"ref_version", s(ref_version)},
            {"gap_region_bed", s(gap_region_bed)}, {"black_region_bed", s(black_region_bed)},
            {"n_thread", i(n_thread)}, {"min_fragment_length", i(min_fragment_length)},
            {"min_reads_in_fragment", i(min_reads_in_fragment)}, {"min_supp_barcodes", i(min_supp_barcodes)},
            {"is_wgs", b(is_wgs)}, {"germline_mode", b(germline_mode)}, {"target_region", s(target_region)},
            {"gap_distance_cut_off", i(gap_distance_cut_off)}, {"save_temp_files", b(save_temp_files)},
            {"memory_mb", i(memory_mb)}, {"contigs", list(contigs)},
            {"run_assembly", b(run_assembly)}, {"assembly_mode", s(assembly_mode)},
            {"assembly_graph", s(assembly_graph)}, {"assembly_haplotypes", s(assembly_haplotypes)},
            {"assembly_extend_unitigs", b(assembly_extend_unitigs)}, {"make_plots", b(make_plots)},
            {"write_vcf", b(write_vcf)}, {"fragment_filter", s(fragment_filter)},
            {"legacy_filters", b(legacy_filters)}, {"estimate_max_reads", i(estimate_max_reads)},
            {"gap_sample_max", i(gap_sample_max)}, {"assembly_window", i(assembly_window)},
            {"assembly_window_overlap", i(assembly_window_overlap)}, {"assembly_max_depth", i(assembly_max_depth)},
            {"assembly_max_local_depth", i(assembly_max_local_depth)}, {"call_insertions", b(call_insertions)},
            {"max_tandem_shift", i(max_tandem_shift)}, {"split_reads", b(split_reads)},
            {"split_min_reads", i(split_min_reads)}, {"split_min_barcodes", i(split_min_barcodes)},
            {"pair_clip", b(pair_clip)}, {"pair_clip_min_barcodes", i(pair_clip_min_barcodes)},
            {"pair_clip_max_depth_ratio", f(pair_clip_max_depth_ratio)}, {"foldback_filter", b(foldback_filter)},
            {"use_haplotypes", b(use_haplotypes)}, {"split_hap_min_reads", i(split_hap_min_reads)},
            {"split_hap_min_barcodes", i(split_hap_min_barcodes)},
            {"split_hap_mixed_min_reads", i(split_hap_mixed_min_reads)},
            {"pair_clip_max_hap_depth_ratio", f(pair_clip_max_hap_depth_ratio)},
            {"assembly_cache", s(assembly_cache)}, {"pair_clip_hap_min_barcodes", i(pair_clip_hap_min_barcodes)},
            {"repeat_annotation", s(repeat_annotation)}, {"mate_insertions", b(mate_insertions)},
            {"unified_deletions", b(unified_deletions)}, {"hap_depth_rescue", b(hap_depth_rescue)},
            {"hap_depth_filter", b(hap_depth_filter)}, {"hap_filter_min_size", i(hap_filter_min_size)},
            {"hap_filter_min_ratio", f(hap_filter_min_ratio)}, {"hub_filter", b(hub_filter)},
            {"hub_depth_ratio", f(hub_depth_ratio)}, {"max_frags_per_barcode", i(max_frags_per_barcode)},
            {"log_level", s(log_level)}, {"min_mapq", i(min_mapq)}, {"depth_bin", i(depth_bin)},
            {"dbo_bin_size", i(dbo_bin_size)}};
}

std::vector<std::pair<std::string, std::string>> Config::items() const {
    std::vector<std::pair<std::string, std::string>> out;
    for (const auto &it : typed_items()) out.emplace_back(it.key, it.value.text);
    return out;
}

OutputPaths OutputPaths::create(const Config &cfg, const std::string &scratch) {
    OutputPaths o;
    o.out_dir = cfg.out_dir;
    o.prefix = cfg.out_dir + "/" + basename(cfg.bam);
    o.scratch = scratch;
    return o;
}

std::string GlobalDistribution::gap_distance_cutoff_str() const {
    return gap_distance_cutoff_is_int ? std::to_string((int64_t)gap_distance_cutoff) : py_float(gap_distance_cutoff);
}

void GlobalDistribution::write(const std::string &path) const {
    OutFile f(path);
    auto I = [&](const char *k, int64_t v) { f.write(std::string(k) + "\t" + std::to_string(v) + "\n"); };
    auto F = [&](const char *k, double v) { f.write(std::string(k) + "\t" + py_float(v) + "\n"); };
    I("num_reads_genome", num_reads_genome);
    I("num_reads_ontarget", num_reads_ontarget);
    I("num_reads_offtarget", num_reads_offtarget);
    I("min_frag_length", min_frag_length);
    F("fragment_length_lmda", fragment_length_lmda);
    F("median_fragment_length", median_fragment_length);
    F("mean_fragment_length", mean_fragment_length);
    F("gap_distance_lmda", gap_distance_lmda);
    F("gap_distance500", gap_distance500);
    F("gap_distance750", gap_distance750);
    F("gap_distance900", gap_distance900);
    F("gap_distance950", gap_distance950);
    F("gap_distance990", gap_distance990);
    F("gap_distance999", gap_distance999);
    F("mean_num_fragment_per_bcd", mean_num_fragment_per_bcd);
    F("median_num_fragment_per_bcd", median_num_fragment_per_bcd);
    I("total_num_fragment", total_num_fragment);
    I("total_num_bcd", total_num_bcd);
    F("read_per_bp_genome", read_per_bp_genome);
    I("genome_length", genome_length);
    I("target_region_length", target_region_length);
    F("read_per_bp_ontarget", read_per_bp_ontarget);
    F("read_per_bp_offtarget", read_per_bp_offtarget);
    f.write("gap_distance_cutoff\t" + gap_distance_cutoff_str() + "\n");
    I("n50_fragment_length", n50_fragment_length);
    I("n95_fragment_length", n95_fragment_length);
    I("n98_fragment_length", n98_fragment_length);
    I("n99_fragment_length", n99_fragment_length);
    for (const auto &kv : extra) I(kv.first.c_str(), kv.second);
    f.close();
}

}  // namespace lsv
