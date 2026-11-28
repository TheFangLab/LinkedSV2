// LinkedSV 2.0 command line (usage text in the style of minimap2; the long option names of LinkedSV 1.4
// (--bam, --out_dir, --ref, --ref_version, --n_thread) and LinkedSV 1.0.1 names that only select defaults are accepted).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <new>
#include <sched.h>
#include <unistd.h>
#include <algorithm>
#include <set>
#include <string>
#include <vector>

#include "asm_window.h"
#include "config.h"
#include "pipeline.h"
#include "util.h"
#include "version.h"

using namespace lsv;

namespace {

const char *USAGE_LINE = "Usage: linkedsv [options] -i <in.bam> -d <out_dir> -r <ref.fa>\n";

const char *OPTIONS =
    "Options:\n"
    "  Input/output:\n"
    "    -i FILE                 coordinate-sorted, indexed BAM with BX (and HP) tags, e.g. Long\n"
    "                            Ranger's phased_possorted_bam.bam\n"
    "    -d DIR                  output directory (also holds the scratch files of the run)\n"
    "    -r FILE                 reference FASTA used for the alignment (samtools faidx indexed)\n"
    "    -v STR                  reference version (hg19, b37 or hg38): selects the bundled blacklists\n"
    "    --black_region_bed FILE blacklist regions in BED (needed only without -v)\n"
    "    --contigs STR           comma-separated contigs to analyse [all contigs with reads]\n"
    "  SV calling:\n"
    "    --min_supp_barcodes INT min. number of barcodes shared by the breakpoints of a large SV [10]\n"
    "    --no-assembly           skip local assembly: much faster, but fewer small deletions and\n"
    "                            almost no insertions <= 300 bp\n"
    "  Resources:\n"
    "    -t INT                  number of threads; 0 for all available CPU cores [1]\n"
    "    --memory-mb INT         memory budget in MB; 0 for no limit [12000]\n"
    "  Output:\n"
    "    --plot-data             write the data for evidence plots of PASS large SVs\n"
    "                            (prefix.plot_data.tsv.gz; drawn by scripts/linkedsv-plot)\n"
    "    --save_temp_files       keep intermediate and scratch files\n"
    "    --log-level STR         DEBUG, INFO, WARNING or ERROR [INFO]\n"
    "  Other:\n"
    "    -h, --help              print this help and exit\n"
    "    --version               print the version number and exit\n"
    "\n"
    "See README.md for the output files.\n";

void print_usage(FILE *fp) { std::fprintf(fp, "%s%s", USAGE_LINE, OPTIONS); }

[[noreturn]] void usage_error(const std::string &msg) {
    std::fprintf(stderr, "%slinkedsv: error: %s\nRun 'linkedsv -h' for the options.\n", USAGE_LINE, msg.c_str());
    std::exit(2);
}

int available_cpus() {
    cpu_set_t set;
    if (sched_getaffinity(0, sizeof set, &set) == 0) return std::max(1, CPU_COUNT(&set));
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 1;
}

int to_int(const std::string &opt, const std::string &v) {
    char *end = nullptr;
    long x = std::strtol(v.c_str(), &end, 10);
    if (v.empty() || *end) usage_error("argument " + opt + ": invalid int value: '" + v + "'");
    return (int)x;
}

}  // namespace

int main(int argc, char **argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    if (args.empty()) { print_usage(stderr); return 1; }   // as minimap2: the options on stderr, exit code 1
    // options taking a value; flags; hidden LinkedSV 1.0.1 options (accepted, not shown)
    const std::map<std::string, std::string> alias = {
        {"-i", "--bam"}, {"-d", "--out_dir"}, {"-r", "--ref"}, {"-v", "--ref_version"}, {"-t", "--n_thread"},
        {"-h", "--help"}};
    const std::set<std::string> with_value = {
        "--bam", "--out_dir", "--ref", "--ref_version", "--black_region_bed", "--n_thread", "--memory-mb",
        "--contigs", "--min_supp_barcodes", "--log-level", "--min_fragment_length",
        "--min_reads_in_fragment", "--gap_distance_cut_off", "--samtools", "--bedtools", "--assembly-cache",
        "--repeat-annotation"};
    const std::set<std::string> flags = {"--no-assembly", "--plot-data", "--save_temp_files", "--version",
                                         "--help", "--wgs", "--germline_mode"};
    std::map<std::string, std::string> v;
    std::set<std::string> f;
    std::vector<std::string> unknown;
    for (size_t i = 0; i < args.size(); ++i) {
        std::string a = args[i], val;
        bool has_val = false;
        size_t eq = a.find('=');
        if (starts_with(a, "--") && eq != std::string::npos) { val = a.substr(eq + 1); a = a.substr(0, eq); has_val = true; }
        if (alias.count(a)) a = alias.at(a);
        if (with_value.count(a)) {
            if (!has_val) {
                if (i + 1 >= args.size()) usage_error("argument " + a + ": expected one argument");
                val = args[++i];
            }
            v[a] = val;
        } else if (flags.count(a) && !has_val) {
            f.insert(a);
        } else {
            unknown.push_back(args[i]);
        }
    }
    if (f.count("--help")) { print_usage(stdout); return 0; }
    if (f.count("--version")) { std::printf("linkedsv %s\n", LINKEDSV_VERSION); return 0; }
    if (!unknown.empty()) usage_error("unrecognized arguments: " + join(unknown, " "));
    std::vector<std::string> missing;
    for (const char *r : {"--bam", "--out_dir", "--ref"})
        if (!v.count(r)) missing.push_back(std::string(r) == "--bam" ? "-i/--bam" : std::string(r) == "--out_dir" ? "-d/--out_dir" : "-r/--ref");
    if (!missing.empty()) usage_error("the following arguments are required: " + join(missing, ", "));
    if (v.count("--log-level") && v["--log-level"] != "DEBUG" && v["--log-level"] != "INFO" &&
        v["--log-level"] != "WARNING" && v["--log-level"] != "ERROR")
        usage_error("argument --log-level: invalid choice: '" + v["--log-level"] +
                    "' (choose from DEBUG, INFO, WARNING, ERROR)");

    std::string level = v.count("--log-level") ? v["--log-level"] : "INFO";
    log_setup(parse_log_level(level));
    asm_quiet();
    try {
        Config cfg;
        cfg.bam = v["--bam"];
        cfg.out_dir = v["--out_dir"];
        cfg.ref = v["--ref"];
        if (v.count("--ref_version")) cfg.ref_version = v["--ref_version"];
        if (v.count("--black_region_bed")) cfg.black_region_bed = abspath(v["--black_region_bed"]);
        int nt = v.count("--n_thread") ? to_int("-t/--n_thread", v["--n_thread"]) : 1;
        if (nt < 0) throw InputError("--n_thread must be >= 0 (0 = all available CPU cores)");
        cfg.n_thread = nt > 0 ? nt : available_cpus();
        if (v.count("--memory-mb")) cfg.memory_mb = to_int("--memory-mb", v["--memory-mb"]);
        if (v.count("--contigs"))
            for (const auto &c : split(v["--contigs"], ','))
                if (!c.empty()) cfg.contigs.push_back(c);
        if (v.count("--min_supp_barcodes")) cfg.min_supp_barcodes = to_int("--min_supp_barcodes", v["--min_supp_barcodes"]);
        if (v.count("--min_fragment_length")) cfg.min_fragment_length = to_int("--min_fragment_length", v["--min_fragment_length"]);
        if (v.count("--min_reads_in_fragment"))
            cfg.min_reads_in_fragment = to_int("--min_reads_in_fragment", v["--min_reads_in_fragment"]);
        if (v.count("--gap_distance_cut_off"))
            cfg.gap_distance_cut_off = to_int("--gap_distance_cut_off", v["--gap_distance_cut_off"]);
        if (v.count("--assembly-cache")) cfg.assembly_cache = v["--assembly-cache"];
        if (v.count("--repeat-annotation")) cfg.repeat_annotation = abspath(v["--repeat-annotation"]);
        cfg.run_assembly = !f.count("--no-assembly");
        cfg.make_plots = f.count("--plot-data") > 0;
        cfg.save_temp_files = f.count("--save_temp_files") > 0;
        cfg.log_level = level;
        cfg.finalize();
        try {
            make_dirs(cfg.out_dir);
            if (!is_writable(cfg.out_dir)) throw InputError("not writable");
        } catch (const InputError &e) {
            throw InputError("cannot create or write the output directory " + cfg.out_dir);
        }
        log_setup(parse_log_level(level), cfg.out_dir + "/linkedsv.log");
        LOG_INFO("LinkedSV %s: %s", LINKEDSV_VERSION, join(args, " ").c_str());
        run_pipeline(cfg, "linkedsv " + join(args, " "));
    } catch (const InputError &e) {
        LOG_ERROR("%s", e.what());
        return 1;
    } catch (const std::bad_alloc &) {
        LOG_ERROR("out of memory; use --memory-mb to limit concurrent contig scans, fewer threads, or --contigs");
        return 1;
    } catch (const std::exception &e) {
        LOG_ERROR("%s", e.what());
        return 1;
    }
    return 0;
}
