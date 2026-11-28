#include "fragments.h"

#include <algorithm>
#include <cmath>

#include "npcompat.h"
#include "util.h"

namespace lsv {

namespace {

struct LengthStats { int64_t n50, n95, n98, n99; };

// N50/N95/N98/N99 exactly as calculate_length_statistics()
LengthStats length_statistics(std::vector<int64_t> lengths) {
    if (lengths.empty()) return {-1, -1, -1, -1};
    std::sort(lengths.begin(), lengths.end(), std::greater<int64_t>());
    double total = 0;
    for (auto l : lengths) total += (double)l;   // integer valued: exact
    std::vector<double> cs(lengths.size());
    double acc = 0;
    for (size_t i = 0; i < lengths.size(); ++i) { acc += (double)lengths[i]; cs[i] = acc; }
    auto nx = [&](double f) -> int64_t {
        size_t i = std::upper_bound(cs.begin(), cs.end(), f * total) - cs.begin();   // first index with cs > f*total
        return i < lengths.size() ? lengths[i] : -1;
    };
    return {nx(0.50), nx(0.95), nx(0.98), nx(0.99)};
}

// fit_geometric_distribution: median over five quantile levels of the geometric parameter
double fit_geometric(const std::vector<double> &sorted_values, bool readpair) {
    const double cdf1[5] = {90.0, 92.0, 94.0, 96.0, 98.0};
    const double cdf2r[5] = {95.0, 96.0, 97.0, 98.0, 99.0};
    const double *cdf2 = readpair ? cdf2r : cdf1;
    std::vector<double> p(5);
    for (int i = 0; i < 5; ++i) {
        double k = np::percentile_sorted(sorted_values, cdf2[i]);
        p[i] = 1.0 - std::pow(1.0 - cdf1[i] / 100.0, 1.0 / (k + 1.0));
    }
    std::sort(p.begin(), p.end());
    return p[2];
}

}  // namespace

GlobalDistribution estimate_global_distribution(const Config &cfg, const Genome &genome, const ScanData &data,
                                                int64_t fai_genome_length) {
    GlobalDistribution gd;
    gd.num_reads_genome = effective_reads(data);
    LOG_INFO("total number of reads in the genome is: %lld", (long long)gd.num_reads_genome);
    if (!cfg.is_wgs) throw InputError("targeted sequencing data are not supported by LinkedSV 2.0");
    const Mapped<FragRec> &f = data.frags;
    int64_t n = f.size();
    if (n == 0) throw InputError("no fragments were reconstructed; check that the BAM has BX tags");
    std::vector<int64_t> lengths(n);
    for (int64_t i = 0; i < n; ++i) lengths[i] = (int64_t)f[i].end - f[i].start;
    LengthStats ls = length_statistics(lengths);
    gd.n50_fragment_length = ls.n50;
    gd.n95_fragment_length = ls.n95;
    gd.n98_fragment_length = ls.n98;
    gd.n99_fragment_length = ls.n99;
    LOG_INFO("N95_fragment_length is: %lld", (long long)ls.n95);
    gd.min_frag_length = std::max<int64_t>(ls.n95, 5000);
    if (cfg.min_fragment_length > 0) gd.min_frag_length = cfg.min_fragment_length;
    gd.fragment_length_lmda = fit_geometric(np::sorted_as_double(lengths), false);

    std::vector<int64_t> long_len;
    std::vector<uint64_t> long_bcd;
    std::vector<double> gaps;
    int64_t total_long = 0;
    for (int64_t i = 0; i < n; ++i) {
        if (lengths[i] < gd.min_frag_length) continue;
        ++total_long;
        long_len.push_back(lengths[i]);
        long_bcd.push_back(f[i].bcd);
        if (f[i].gap_off >= 0 && f[i].gap_cnt > 0)
            for (int64_t j = 0; j < f[i].gap_cnt; ++j) gaps.push_back((double)data.gaps[f[i].gap_off + j]);
    }
    if (long_len.empty())
        throw InputError(fmt("no fragments longer than min_frag_length=%lld", (long long)gd.min_frag_length));
    if (gaps.empty()) throw InputError("no read gaps available to estimate the gap-distance distribution");
    std::vector<double> sl = np::sorted_as_double(long_len);
    gd.median_fragment_length = np::median_sorted(sl);
    double s = 0;
    for (auto l : long_len) s += (double)l;   // integer valued: exact
    gd.mean_fragment_length = s / (double)long_len.size();
    int64_t n_gaps = (int64_t)gaps.size();
    std::sort(gaps.begin(), gaps.end());
    gd.gap_distance_lmda = fit_geometric(gaps, true);
    gd.gap_distance500 = np::percentile_sorted(gaps, 50);
    gd.gap_distance750 = np::percentile_sorted(gaps, 75);
    gd.gap_distance900 = np::percentile_sorted(gaps, 90);
    gd.gap_distance950 = np::percentile_sorted(gaps, 95);
    gd.gap_distance990 = np::percentile_sorted(gaps, 99);
    gd.gap_distance999 = np::percentile_sorted(gaps, 99.9);
    std::sort(long_bcd.begin(), long_bcd.end());
    std::vector<double> counts;
    for (size_t i = 0; i < long_bcd.size();) {
        size_t j = i;
        while (j < long_bcd.size() && long_bcd[j] == long_bcd[i]) ++j;
        counts.push_back((double)(j - i));
        i = j;
    }
    gd.total_num_bcd = (int64_t)counts.size();
    double cs = 0;
    for (double c : counts) cs += c;
    gd.mean_num_fragment_per_bcd = cs / (double)counts.size();
    std::sort(counts.begin(), counts.end());
    gd.median_num_fragment_per_bcd = np::median_sorted(counts);
    gd.total_num_fragment = total_long;
    gd.read_per_bp_genome = gd.gap_distance_lmda;
    gd.genome_length = fai_genome_length;
    // cal_gap_distance_cutoff()
    const int64_t lower = 5000;
    double x = std::log(1.0 - 0.99) / std::log(1.0 - gd.read_per_bp_genome);
    if (x > (double)lower) { gd.gap_distance_cutoff = x; gd.gap_distance_cutoff_is_int = false; }
    else { gd.gap_distance_cutoff = (double)lower; gd.gap_distance_cutoff_is_int = true; }
    if (cfg.gap_distance_cut_off > 5000) {
        gd.gap_distance_cutoff = (double)cfg.gap_distance_cut_off;
        gd.gap_distance_cutoff_is_int = false;
    }
    gd.extra = {{"gap_samples_used", n_gaps}, {"fragments_total", n}};
    LOG_INFO("min_frag_length=%lld median_fragment_length=%.0f gap_distance_cutoff=%.1f read_per_bp=%.6f",
             (long long)gd.min_frag_length, gd.median_fragment_length, gd.gap_distance_cutoff, gd.read_per_bp_genome);
    return gd;
}

void write_bcd22(const std::string &path, const ScanData &data) {
    const Mapped<FragRec> &f = data.frags;
    const Mapped<WeirdRec> &w = data.weird;
    OutFile out(path);
    out.write("#tid\tfrag_start\tfrag_end\tfrag_length\tfrag_barcode\tfrag_ID\tnum_reads\thptype0\thptype1\t"
              "hptype2\tmap_pos\tmap_qual\tnum_left_weird_reads\tnum_right_weird_reads\tleft_weird_reads_info\t"
              "right_weird_reads_info\tother_weird_reads_info\n");
    out.write(fmt("#gap_distance_cut_off=%lld\n", (long long)data.cutoffs.gap_distance_cutoff));
    out.write(fmt("#inner_size_cutoff=%lld\n", (long long)data.cutoffs.inner_size_cutoff));
    int64_t wi = 0;
    std::string parts[3];
    for (int64_t i = 0; i < f.size(); ++i) {
        const FragRec &r = f[i];
        for (auto &p : parts) p.clear();
        while (wi < w.size() && w[wi].frag_local < i) ++wi;
        for (; wi < w.size() && w[wi].frag_local == i; ++wi) {
            const WeirdRec &x = w[wi];
            parts[data.weird_class[wi]] += fmt("[%016llx]%d]%d]%d]%d]%d]%d]%d]%d]%d]", (unsigned long long)x.qhash,
                                               x.tid, x.start, x.end, x.mapq, x.hp, x.flag, x.isize, x.mtid, x.mpos);
        }
        out.write(fmt("%d\t%d\t%d\t%d\t", r.tid, r.start, r.end, r.end - r.start) +
                  decode_barcode(r.bcd, data.odd_barcodes) +
                  fmt("\t%lld\t%d\t%d\t%d\t%d\t.\t.\t%d\t%d\t", (long long)i, r.num_reads, r.hp0, r.hp1, r.hp2,
                      data.n_left_weird[i], data.n_right_weird[i]) +
                  (parts[0].empty() ? "." : parts[0]) + "\t" + (parts[1].empty() ? "." : parts[1]) + "\t" +
                  (parts[2].empty() ? "." : parts[2]) + "\n");
    }
    out.close();
}

const std::string &BarcodeNamer::operator()(uint64_t key) {
    auto it = cache_.find(key);
    if (it != cache_.end()) return it->second;
    return cache_.emplace(key, decode_barcode(key, odd_)).first->second;
}

}  // namespace lsv
