#include "pipeline.h"

#include <algorithm>
#include <iterator>
#include <map>
#include <memory>
#include <set>

#include "assembly.h"
#include "bamscan.h"
#include "breakpoints.h"
#include "dbo.h"
#include "filters.h"
#include "haplotypes.h"
#include "hubs.h"
#include "insertions.h"
#include "plotdata.h"
#include "quantify.h"
#include "fragments.h"
#include "reference.h"
#include "short_reads.h"
#include "split_reads.h"
#include "svio.h"
#include "util.h"
#include "version.h"

namespace lsv {

namespace {

std::string json_unescape(const std::string &s, size_t &i) {   // s[i] == '"'
    std::string out;
    for (++i; i < s.size() && s[i] != '"'; ++i) {
        if (s[i] != '\\') { out += s[i]; continue; }
        char c = s[++i];
        if (c == 'n') out += '\n';
        else if (c == 't') out += '\t';
        else if (c == 'r') out += '\r';
        else if (c == 'u') { out += (char)std::stoi(s.substr(i + 1, 4), nullptr, 16); i += 4; }
        else out += c;
    }
    return out;
}

// reads a cache written with the same assembly settings; false (assemble again) otherwise
bool read_assembly_cache(const Config &cfg, std::string &bedpe) {
    std::string s;
    for (const auto &l : read_lines(cfg.assembly_cache)) s += l + "\n";
    size_t b = s.find("\"bedpe\"");
    if (b == std::string::npos) return false;
    size_t i = s.find('"', s.find(':', b));
    std::string text = json_unescape(s, i);
    auto field = [&](const std::string &k) {
        size_t p = s.find("\"" + k + "\"", i);
        if (p == std::string::npos) return std::string();
        size_t c = s.find(':', p) + 1;
        while (s[c] == ' ') ++c;
        size_t e = s.find_first_of(",}", c);
        std::string v = s.substr(c, e - c);
        if (!v.empty() && v[0] == '"') v = v.substr(1, v.size() - 2);
        return v;
    };
    std::string want_win = cfg.assembly_mode == "full" ? std::to_string(cfg.assembly_window) : "0";
    std::string want_ovl = cfg.assembly_mode == "full" ? std::to_string(cfg.assembly_window_overlap) : "0";
    if (field("mode") != cfg.assembly_mode || field("graph") != cfg.assembly_graph || field("window") != want_win ||
        field("overlap") != want_ovl) {
        LOG_WARN("assembly cache %s was made with other assembly settings: assembling again", cfg.assembly_cache.c_str());
        return false;
    }
    bedpe = text;
    return true;
}

void write_assembly_cache(const Config &cfg, const std::string &bedpe, const AssemblySummary &sm) {
    std::string o = "{\"bedpe\": \"";
    for (char c : bedpe) {
        if (c == '\n') o += "\\n";
        else if (c == '\t') o += "\\t";
        else if (c == '"' || c == '\\') { o += '\\'; o += c; }
        else o += c;
    }
    o += "\", \"summary\": {";
    for (size_t k = 0; k < sm.items.size(); ++k) o += (k ? ", \"" : "\"") + sm.items[k].first + "\": " + sm.items[k].second;
    o += "}}";
    OutFile f(cfg.assembly_cache);
    f.write(o);
    f.close();
}

}  // namespace

void run_pipeline(Config &cfg, const std::string &command_line) {
    double t_start = now_seconds();
    make_dirs(cfg.out_dir);
    if (!is_writable(cfg.out_dir)) throw InputError("output directory is not writable: " + cfg.out_dir);
    for (const auto &p : {std::make_pair(cfg.black_region_bed, "black region BED"),
                          std::make_pair(cfg.target_region, "target region BED")})
        if (!p.first.empty() && !data_file_exists(p.first))
            throw InputError(std::string(p.second) + " does not exist: " + p.first);
    if (cfg.ref_version.empty() && cfg.black_region_bed.empty())
        LOG_WARN("no --ref_version and no blacklist BED given: the blacklist filter is disabled");
    std::string scratch = make_temp_dir(cfg.out_dir, "linkedsv_tmp_");   // scratch files: in the output directory
    OutputPaths paths = OutputPaths::create(cfg, scratch);
    std::vector<std::pair<std::string, double>> timings;
    struct ScratchGuard {
        const Config &cfg;
        std::string dir;
        ~ScratchGuard() {
            if (cfg.save_temp_files) LOG_INFO("scratch directory kept: %s", dir.c_str());
            else remove_tree(dir);
        }
    } guard{cfg, scratch};

    std::unique_ptr<Reference> ref;
    Genome genome;
    int64_t fai_len = 0;
    {
        Stage s("validating inputs", &timings);
        ref.reset(new Reference(cfg.ref));
        genome = load_genome(cfg.bam, *ref, cfg.alt_ctg_file());
        for (const auto &e : ref->entries) fai_len += e.length;
    }
    if (cfg.gap_region_bed.empty()) {
        GapSummary gs;
        {
            Stage s("reference gaps (runs of N)", &timings);
            gs = write_reference_gaps(cfg.ref, paths.reference_gaps());
        }
        cfg.gap_region_bed = paths.reference_gaps();
        LOG_INFO("reference gaps: %lld runs of >= %d N (%.1f Mb) -> %s", (long long)gs.gaps, gs.min_length,
                 gs.bp / 1e6, paths.reference_gaps().c_str());
    }
    Cutoffs cut;
    {
        Stage s("round-1 fragment clustering (distribution estimate)", &timings);
        cut = estimate_cutoffs(cfg, genome);
    }
    ScanData data;
    {
        Stage s("scanning BAM (fragments, depth, twin windows)", &timings);
        scan_genome(cfg, genome, cut, scratch, data);
    }
    write_statistics(paths.stats_file(), cfg.bam, data);
    if (data.n_clip_signals)
        LOG_INFO("soft clips >= 20 bp: %lld, of which %lld fold-back clips (%.1f%%)%s", (long long)data.n_clip_signals,
                 (long long)data.n_foldback_clips, 100.0 * data.n_foldback_clips / data.n_clip_signals,
                 cfg.foldback_filter ? "" : " (fold-back filter off: counted)");
    GlobalDistribution gd;
    {
        Stage s("global fragment statistics", &timings);
        gd = estimate_global_distribution(cfg, genome, data, fai_len);
        gd.write(paths.distribution_file());
    }
    if (cfg.save_temp_files) {
        Stage s("writing fragment file (bcd22)", &timings);
        write_bcd22(paths.bcd22(), data);
    }
    BarcodeNamer bcd_names(data.odd_barcodes);
    TwinMap twin;
    std::vector<std::pair<std::string, std::string>> dbo_model;
    {
        Stage s("twin-window barcode overlap (DBO)", &timings);
        twin = build_twin_windows(cfg, data);
        dbo_model = compute_dbo_scores(cfg, twin);
        if (cfg.save_temp_files) write_bcd13(paths.bcd13(), twin, cfg.twin_win_size(), cfg.dbo_bin_size);
    }
    std::vector<int64_t> black_keys;
    if (!cfg.black_region_bed.empty()) black_keys = bed_bin_keys(cfg.black_region_bed, genome.name2tid);
    std::unique_ptr<Hubs> hubs;
    if (cfg.hub_filter) {
        Stage s("detecting barcode hubs", &timings);
        hubs.reset(new Hubs(detect_hubs(data, cfg.depth_bin, cfg.hub_depth_ratio)));
        log_hubs(*hubs, genome.names);
        hubs->write_bed(paths.hub_regions(), genome.names);
        data.frag_excluded = hub_fragments(data.frags, *hubs);
        std::vector<int64_t> hk = hubs->bin_keys(), merged;
        std::set_union(black_keys.begin(), black_keys.end(), hk.begin(), hk.end(), std::back_inserter(merged));
        black_keys.swap(merged);
        int64_t nex = 0;
        for (auto x : data.frag_excluded) nex += x;
        LOG_INFO("%lld fragments lying mostly inside hubs are not used for barcode-overlap SVs", (long long)nex);
    }
    for (const auto &bw : {std::make_pair(cfg.black_region_bed, "blacklist"), std::make_pair(cfg.gap_region_bed, "gap region")}) {
        if (bw.first.empty()) continue;
        bool any = false, hit = false;
        for (const auto &r : read_bed(bw.first)) {
            any = true;
            if (genome.name2tid.count(std::get<0>(r))) { hit = true; break; }
        }
        if (any && !hit)
            LOG_WARN("none of the contig names in the %s file (%s) occur in the BAM header; check --ref_version "
                     "(hg19/hg38 use 'chr1', b37 uses '1')", bw.second, bw.first.c_str());
    }
    WeirdIndex wi(data);
    BreakpointResult bk;
    {
        Stage s("searching paired breakpoints", &timings);
        bk = find_paired_breakpoints(cfg, genome, gd, data, black_keys, wi, bcd_names);
        if (cfg.save_temp_files) {
            OutFile f(paths.bk_cand_pairs());
            for (const auto &c : bk.cands) f.write(c.output() + "\n");
            f.close();
        }
    }
    std::vector<QuantifiedCand> qcalls, merged, passed;
    {
        Stage s("quantifying SV candidates", &timings);
        if (!cfg.is_wgs) throw InputError("targeted sequencing data are not supported by LinkedSV 2.0");
        std::vector<QuantifiedCand> q = quantify_candidates(cfg, genome, gd, data, wi, bk.cands, twin,
                                                            bk.node_totals[0], bcd_names);
        for (auto &x : q)
            if (x.score > 0) qcalls.push_back(std::move(x));
        if (cfg.save_temp_files) {
            OutFile f(paths.quantified());
            for (const auto &x : qcalls) f.write(x.output() + "\n");
            f.close();
        }
    }
    {
        Stage s("merging SV candidates", &timings);
        merged = merge_quantified(qcalls);
        OutFile f(paths.raw_bedpe());
        for (const auto &m : merged) f.write(m.output_core() + "\n");
        f.close();
    }
    std::map<int, DepthTable> depth_tables;
    {
        Stage s("filtering SV calls", &timings);
        depth_tables = read_depth_tables(data, cfg.depth_bin);
        int64_t n_bins_all = 0;
        for (const auto &e : ref->entries) n_bins_all += e.length / cfg.depth_bin + 2;
        std::set<std::string> alt_names;
        for (int t : genome.alt_tids) alt_names.insert(genome.names[t]);
        if (data_file_exists(cfg.alt_ctg_file()))
            for (const auto &l : read_lines(cfg.alt_ctg_file()))
                if (!strip(l).empty()) alt_names.insert(strip(l));
        passed = filter_calls(cfg, genome, merged, depth_tables, data.scanned_tids, n_bins_all, alt_names,
                              paths.filtered_bedpe(), hubs.get());
    }
    // one per-haplotype depth service for all stages (results cached per interval)
    std::unique_ptr<HapDepth> shared_hd;
    if (cfg.use_haplotypes) shared_hd.reset(new HapDepth(cfg.bam, genome, cfg.min_mapq, expected_depth(data, cfg.depth_bin)));
    std::string asm_text;
    AssemblySummary asm_summary;
    bool cached = false;
    if (cfg.run_assembly && !cfg.assembly_cache.empty() && file_exists(cfg.assembly_cache))
        cached = read_assembly_cache(cfg, asm_text);
    if (cached) {
        LOG_INFO("local assembly: %lld call(s) read from %s", (long long)std::count(asm_text.begin(), asm_text.end(), '\n'),
                 cfg.assembly_cache.c_str());
    } else if (cfg.run_assembly) {
        {
            Stage s("local assembly (fermi-lite)", &timings);
            asm_text = run_local_assembly(cfg, genome, *ref, data.scanned_tids, asm_summary);
        }
        if (!cfg.assembly_cache.empty()) write_assembly_cache(cfg, asm_text, asm_summary);
    }
    std::string split_text, split_del_cands;
    SplitSummary sr;
    if (cfg.split_reads) {
        Stage s("split-read indels", &timings);
        HapDepth *hd = (cfg.hap_depth_rescue && !cfg.unified_deletions) ? shared_hd.get() : nullptr;
        if (cfg.unified_deletions && cfg.use_haplotypes)
            split_del_cands = split_deletion_candidates(genome, *ref, data.split_ev, 2, 50, cfg.max_tandem_shift);
        split_text = call_split_read_indels(genome, *ref, data.split_ev, cfg.split_min_reads, cfg.split_min_barcodes,
                                            cfg.max_tandem_shift, cfg.call_insertions, cfg.use_haplotypes,
                                            cfg.split_hap_min_reads, cfg.split_hap_min_barcodes,
                                            cfg.split_hap_mixed_min_reads, hd, sr);
        int64_t phased = 0;
        for (const auto &e : data.split_ev) phased += e.hp > 0;
        LOG_INFO("split reads: %lld deletion/insertion records (%lld phased; %lld split alignments, of all sizes, had the "
                 "SA CIGAR in read orientation), %lld deletion and %lld insertion calls (haplotype rules: %lld rescued, "
                 "%lld rejected; haplotype depth: %lld clusters checked, %lld homozygous and %lld heterozygous deletions "
                 "rescued)", (long long)sr.records, (long long)phased, (long long)data.n_sa_cigar_reversed,
                 (long long)sr.deletions, (long long)sr.insertions, (long long)sr.haplotype_rescued,
                 (long long)sr.haplotype_rejected, (long long)sr.depth_checked, (long long)sr.depth_rescued_hom,
                 (long long)sr.depth_rescued_het);
    }
    std::string mate_ins_text;
    MateInsSummary mi;
    if (cfg.call_insertions && cfg.mate_insertions) {
        Stage s("insertions from unmapped / distant mates", &timings);
        // mates are classified with the bundled repeat consensus library; a RepeatMasker annotation
        // (developer option --repeat-annotation) reproduces LinkedSV 1.4
        std::unique_ptr<MateClassifier> rep;
        if (!cfg.repeat_annotation.empty()) rep.reset(new RepeatIndex(cfg.repeat_annotation, genome));
        else rep.reset(new ConsensusClassifier(cfg.ref, genome));
        mate_ins_text = call_mate_insertions(genome, data.mate_ev, data.clip_sites, *rep, mi);
        std::string bf = "{";
        for (size_t k = 0; k < mi.by_family.size(); ++k)
            bf += (k ? ", '" : "'") + mi.by_family[k].first + "': " + std::to_string(mi.by_family[k].second);
        bf += "}";
        LOG_INFO("mate insertions: %lld reads with unmapped / distant mates, %lld sites, %lld calls %s (%lld with mates "
                 "in simple repeats and %lld with mixed mate classes not called)", (long long)mi.records,
                 (long long)mi.sites, (long long)mi.called, bf.c_str(), (long long)mi.simple_repeat, (long long)mi.impure);
    }
    {
        Stage s("small deletions and large CNVs from short reads", &timings);
        HapDepth *hd = (cfg.hap_depth_filter || cfg.unified_deletions) ? shared_hd.get() : nullptr;
        detect_small_deletions_and_cnv(cfg, genome, data, bcd_names, asm_text, paths.small_deletions(), paths.large_cnv(),
                                       cfg.save_temp_files ? paths.weird_reads_clusters() : "", split_text,
                                       cfg.call_insertions ? paths.small_insertions() : "", hubs.get(), hd,
                                       mate_ins_text, cfg.split_reads ? split_del_cands : "");
    }
    int64_t n_vcf = 0;
    if (cfg.write_vcf) {
        Stage s("writing VCF", &timings);
        std::vector<BedpeCall> calls = read_bedpe(paths.filtered_bedpe(), "large_sv");
        auto add = [&](std::vector<BedpeCall> v) { calls.insert(calls.end(), v.begin(), v.end()); };
        add(read_bedpe(paths.small_deletions(), "small_deletion"));
        if (cfg.call_insertions) add(read_bedpe(paths.small_insertions(), "small_insertion"));
        add(read_bedpe(paths.large_cnv(), "cnv"));
        n_vcf = write_vcf(paths.vcf(), split(basename(cfg.bam), '.')[0], genome, *ref, calls, LINKEDSV_VERSION,
                          command_line, shared_hd.get());
    }
    if (cfg.make_plots) {
        Stage s("writing plot data", &timings);
        int64_t np_ = write_plot_data(paths.plot_data(), cfg, genome, depth_tables, data.scanned_tids, twin, passed);
        LOG_INFO("plot data for %lld call(s) in %s (draw the figures with: linkedsv-plot %s)", (long long)np_,
                 paths.plot_data().c_str(), paths.plot_data().c_str());
    }
    if (cfg.save_temp_files) {
        OutFile f(paths.arguments_file());
        for (const auto &kv : cfg.items()) f.write(kv.first + "\t" + kv.second + "\n");
        f.write("inner_size_cutoff\t" + std::to_string(cut.inner_size_cutoff) + "\n");
        f.write("gap_distance_cutoff\t" + std::to_string(cut.gap_distance_cutoff) + "\n");
        f.write("inner_size_median\t" + py_float(cut.inner_size_median) + "\n");
        f.write("n_alignments\t" + std::to_string(cut.n_alignments) + "\n");
        f.write("n_fragments\t" + std::to_string(cut.n_fragments) + "\n");
        f.write("sampled\t" + py_bool(cut.sampled) + "\n");
        f.write("regions\t" + std::to_string(cut.regions) + "\n");
        f.close();
    }
    double wall = now_seconds() - t_start;
    {
        // run summary (JSON)
        auto q = json_string;
        std::string js = "{\n  \"version\": " + q(LINKEDSV_VERSION) + ",\n  \"htslib\": " + q(LINKEDSV_HTS_VERSION) +
                         ",\n  \"config\": {";
        auto items = cfg.typed_items();
        for (size_t k = 0; k < items.size(); ++k) js += (k ? ", " : "") + q(items[k].key) + ": " + items[k].value.json;
        js += "},\n  \"timings\": {";
        for (size_t k = 0; k < timings.size(); ++k) js += (k ? ", " : "") + q(timings[k].first) + ": " + json_float(timings[k].second);
        js += "},\n  \"scan\": {\"fragments\": " + std::to_string(data.frags.size()) +
              ", \"clip_signals\": " + std::to_string(data.n_clip_signals) +
              ", \"foldback_clips\": " + std::to_string(data.n_foldback_clips) +
              ", \"fragments_dropped\": " + std::to_string(data.n_fragments_dropped) +
              ", \"discordant_alignments\": " + std::to_string(data.weird.size()) +
              ", \"deletion_type_discordant_pairs\": " + std::to_string(data.weird_pairs.size()) +
              ", \"inner_size_cutoff\": " + std::to_string(cut.inner_size_cutoff) +
              ", \"gap_distance_cutoff\": " + std::to_string(cut.gap_distance_cutoff) + "}";
        js += ",\n  \"dbo_model\": {";
        for (size_t k = 0; k < dbo_model.size(); ++k) js += (k ? ", " : "") + q(dbo_model[k].first) + ": " + dbo_model[k].second;
        js += "},\n  \"large_svs\": {\"candidates\": " + std::to_string(bk.cands.size()) + ", \"quantified\": " +
              std::to_string(qcalls.size()) + ", \"merged\": " + std::to_string(merged.size()) + ", \"pass\": " +
              std::to_string(passed.size()) + "}";
        js += ",\n  \"assembly\": {";
        for (size_t k = 0; k < asm_summary.items.size(); ++k)
            js += (k ? ", " : "") + q(asm_summary.items[k].first) + ": " + asm_summary.items[k].second;
        js += "},\n  \"mate_insertions\": {\"records\": " + std::to_string(mi.records) + ", \"sites\": " +
              std::to_string(mi.sites) + ", \"called\": " + std::to_string(mi.called) + "}";
        js += ",\n  \"vcf_records\": " + std::to_string(n_vcf) + ",\n  \"wall_seconds\": " + py_round(wall, 2) +
              ",\n  \"peak_rss_mb\": " + py_round(peak_rss_mb(), 1) + "\n}\n";
        OutFile f(paths.run_summary());
        f.write(js);
        f.close();
    }
    std::string outs = paths.filtered_bedpe() + ", " + paths.small_deletions();
    if (cfg.call_insertions) outs += ", " + paths.small_insertions();
    LOG_INFO("done in %.1f s; outputs: %s, %s", wall, outs.c_str(), paths.large_cnv().c_str());
}

}  // namespace lsv
