#include "filters.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <thread>
#include <unordered_set>

#include "npcompat.h"
#include "reference.h"
#include "util.h"

namespace lsv {

namespace {

// int(i / bin_size) of Python: true division, truncated toward zero
inline int64_t pybin(int64_t i, int bin_size) { return (int64_t)((double)i / bin_size); }

std::map<std::string, std::unordered_set<int64_t>> bin_sets(const std::string &path, int bin_size, int mode) {
    // mode 0: every bin of the region; 1: [s - 5000, s + 1000); 2: [e - 1000, e + 5000)
    std::map<std::string, std::unordered_set<int64_t>> out;
    if (path.empty() || !data_file_exists(path)) return out;
    for (const auto &r : read_bed(path)) {
        auto &st = out[std::get<0>(r)];
        int64_t s = std::get<1>(r), e = std::get<2>(r), a, b;
        if (mode == 0) { a = s; b = e; }
        else if (mode == 1) { a = s - 5000; b = s + 1000; }
        else { a = e - 1000; b = e + 5000; }
        for (int64_t i = a; i < b; i += bin_size) st.insert(pybin(i, bin_size));
    }
    return out;
}

bool in_set(const std::map<std::string, std::unordered_set<int64_t>> &m, const std::string &c, int64_t i) {
    auto it = m.find(c);
    return it != m.end() && it->second.count(i);
}

void filter_1d_blacklist(const Config &cfg, std::vector<QuantifiedCand> &calls, const std::set<std::string> &alt_names,
                         int bin_size = 100) {
    auto black = bin_sets(cfg.black_region_bed, bin_size, 0);
    auto gap_left = bin_sets(cfg.gap_region_bed, bin_size, 1);
    auto gap_right = bin_sets(cfg.gap_region_bed, bin_size, 2);
    for (auto &c : calls) {
        if (c.ft != ".") continue;
        std::string &attr = cfg.legacy_filters ? c.fl : c.ft;
        int64_t sv_length = c.chrm1 != c.chrm2 ? 10000000000LL : std::llabs(c.start2 - c.start1);
        if (alt_names.count(c.chrm1) || alt_names.count(c.chrm2)) { c.ft = "NON_PRIMARY_CONTIG"; continue; }
        int64_t i1 = pybin(c.start1, bin_size), i2 = pybin(c.start2, bin_size);
        if (in_set(black, c.chrm1, i1) || in_set(black, c.chrm2, i2)) { attr = "1D_BLACKLIST"; continue; }
        if (sv_length < 200000) {
            bool hit = (c.endtype1 == "R_end" && in_set(gap_left, c.chrm1, i1)) ||
                       (c.endtype1 == "L_end" && in_set(gap_right, c.chrm1, i1)) ||
                       (c.endtype2 == "R_end" && in_set(gap_left, c.chrm2, i2)) ||
                       (c.endtype2 == "L_end" && in_set(gap_right, c.chrm2, i2));
            if (hit) attr = "GAP_REGION";
        }
    }
}

const int64_t QUERY_PIECE = 1000000;

void filter_low_mapq_gaps(const Config &cfg, const Genome &genome, std::vector<QuantifiedCand> &calls,
                          int64_t region_size = 10000) {
    std::vector<QuantifiedCand *> todo;
    for (auto &c : calls)
        if (c.ft == ".") todo.push_back(&c);
    struct Job { size_t i; int tid; int64_t s, e, qs, qe; };
    std::vector<Job> jobs;
    std::vector<std::vector<uint64_t>> bkeys_of(todo.size()), keys_of(todo.size());
    for (size_t i = 0; i < todo.size(); ++i) {
        QuantifiedCand &c = *todo[i];
        std::string bl = c.support_barcodes;
        while (!bl.empty() && bl.back() == ',') bl.pop_back();
        for (const auto &b : split(bl, ','))
            if (!b.empty()) bkeys_of[i].push_back(encode_barcode(b.c_str(), nullptr));
        keys_of[i] = bkeys_of[i];
        std::sort(keys_of[i].begin(), keys_of[i].end());
        keys_of[i].erase(std::unique(keys_of[i].begin(), keys_of[i].end()), keys_of[i].end());
        int t1 = genome.name2tid.at(c.chrm1), t2 = genome.name2tid.at(c.chrm2);
        std::vector<std::tuple<int, int64_t, int64_t>> regs;
        if (c.svtype == "DEL") {
            regs.emplace_back(t1, c.start1, c.start2);
        } else {
            int64_t s1 = c.endtype1 == "L_end" ? c.start1 - region_size : c.start1;
            int64_t s2 = c.endtype2 == "L_end" ? c.start2 - region_size : c.start2;
            regs.emplace_back(t1, s1, s1 + region_size);
            regs.emplace_back(t2, s2, s2 + region_size);
        }
        for (const auto &r : regs) {
            int tid = std::get<0>(r);
            int64_t s = std::get<1>(r), e = std::get<2>(r);
            if (e <= s) continue;
            for (int64_t qs = s; qs < e; qs += QUERY_PIECE) jobs.push_back({i, tid, s, e, qs, std::min(e, qs + QUERY_PIECE)});
        }
    }
    std::stable_sort(jobs.begin(), jobs.end(), [](const Job &a, const Job &b) { return a.qs - a.qe < b.qs - b.qe; });
    std::vector<std::unordered_set<uint64_t>> hit(todo.size());
    std::mutex m;
    std::atomic<size_t> next(0);
    auto body = [&] {
        for (;;) {
            size_t k = next.fetch_add(1);
            if (k >= jobs.size()) return;
            const Job &j = jobs[k];
            std::vector<BarcodeHit> hits;
            query_barcode_reads(cfg.bam, j.tid, std::max<int64_t>(0, j.qs), j.qe, keys_of[j.i], cfg.min_mapq, hits);
            std::lock_guard<std::mutex> lk(m);
            for (const auto &h : hits)
                if (h.start > j.s && h.end < j.e) hit[j.i].insert(h.bcd);
        }
    };
    int nt = (cfg.n_thread > 1 && jobs.size() > 1) ? cfg.n_thread : 1;
    std::vector<std::thread> th;
    for (int w = 1; w < nt; ++w) th.emplace_back(body);
    body();
    for (auto &t : th) t.join();
    for (size_t i = 0; i < todo.size(); ++i) {
        int64_t n_low = 0;
        for (uint64_t k : bkeys_of[i])
            if (hit[i].count(k)) ++n_low;   // per list entry, as the original
        double ratio = n_low / (double)todo[i]->num_fragment_support;
        if (!(ratio < 0.2 && todo[i]->score * (1 - ratio) > 20)) todo[i]->ft = "LOW_MAPQ_BETWEEN_BK";
    }
}

struct Blacklist2D {
    std::vector<int64_t> pos1;
    std::vector<std::vector<int64_t>> pos2s;
};

std::map<std::pair<std::string, std::string>, Blacklist2D> read_2d_blacklist(const std::string &path, bool strip_chr,
                                                                             const std::set<std::pair<std::string, std::string>> &wanted,
                                                                             int64_t &bin_size) {
    std::map<std::pair<std::string, std::string>, std::vector<std::pair<int64_t, std::vector<int64_t>>>> data;
    bin_size = 0;
    std::pair<std::string, std::string> key;
    bool keep = false;
    for (const auto &line : read_lines(path)) {
        if (line.empty()) continue;
        if (line[0] == '#') { bin_size = std::stoll(split(strip(line), '=')[1]); continue; }
        if (line[0] == '>') {
            auto c = split(strip(line.substr(1)), ',');
            std::string c1 = c[0], c2 = c.size() > 1 ? c[1] : "";
            if (strip_chr) { c1 = c1.substr(3); c2 = c2.substr(3); }
            key = {c1, c2};
            keep = wanted.count(key) > 0;
            if (keep) data[key].clear();
            continue;
        }
        if (!keep) continue;
        auto f = split(line, '\t');
        std::vector<int64_t> p2;
        for (const auto &x : split(f[1], ',')) p2.push_back(std::stoll(x));
        data[key].emplace_back(std::stoll(f[0]), std::move(p2));
    }
    std::map<std::pair<std::string, std::string>, Blacklist2D> out;
    for (auto &kv : data) {
        auto &v = kv.second;
        std::stable_sort(v.begin(), v.end(), [](const std::pair<int64_t, std::vector<int64_t>> &a,
                                                const std::pair<int64_t, std::vector<int64_t>> &b) { return a.first < b.first; });
        Blacklist2D &b = out[kv.first];
        for (auto &d : v) { b.pos1.push_back(d.first); b.pos2s.push_back(std::move(d.second)); }
    }
    return out;
}

int64_t n_points(int64_t s1, int64_t e1, int64_t s2, int64_t e2, const Blacklist2D &b, int64_t bin) {
    auto mod = [&](int64_t x) { int64_t r = x % bin; return r < 0 ? r + bin : r; };   // Python %
    int64_t s1b = s1 - mod(s1), e1b = e1 - mod(e1), s2b = s2 - mod(s2), e2b = e2 - mod(e2);
    int64_t n = 0;
    const auto &pos1 = b.pos1;
    int64_t i1 = std::max<int64_t>(0, (int64_t)(std::lower_bound(pos1.begin(), pos1.end(), s1b) - pos1.begin()) - 1);
    while (i1 < (int64_t)pos1.size() && pos1[i1] <= e1b) {
        if (pos1[i1] >= s1b) {
            const auto &p2 = b.pos2s[i1];
            int64_t i2 = std::max<int64_t>(0, (int64_t)(std::lower_bound(p2.begin(), p2.end(), s2b) - p2.begin()) - 1);
            while (i2 < (int64_t)p2.size() && p2[i2] <= e2b) {
                if (p2[i2] >= s2b) ++n;
                ++i2;
            }
        }
        ++i1;
    }
    return n;
}

void filter_calls_2d(const Config &cfg, std::vector<QuantifiedCand> &calls) {
    std::string path = cfg.black_region_2d_file();
    bool any = false;
    for (const auto &c : calls) any |= c.ft == ".";
    if (path.empty() || !data_file_exists(path) || !any) return;
    std::set<std::pair<std::string, std::string>> wanted;
    for (const auto &c : calls)
        if (c.ft == ".") { wanted.insert({c.chrm1, c.chrm2}); wanted.insert({c.chrm2, c.chrm1}); }
    int64_t bin = 0;
    auto bl = read_2d_blacklist(path, cfg.ref_version == "b37", wanted, bin);
    const int64_t box = 20000;
    for (auto &c : calls) {
        if (c.ft != ".") continue;
        int64_t s1 = c.endtype1 == "R_end" ? c.start1 - box : c.start1;
        int64_t s2 = c.endtype2 == "R_end" ? c.start2 - box : c.start2;
        int64_t e1 = s1 + box, e2 = s2 + box, n = 0;
        auto a = bl.find({c.chrm1, c.chrm2});
        if (a != bl.end()) n = n_points(s1, e1, s2, e2, a->second, bin);
        else {
            auto b = bl.find({c.chrm2, c.chrm1});
            if (b != bl.end()) n = n_points(s2, e2, s1, e1, b->second, bin);
        }
        if (n >= 20) c.ft = "2D_BLACKLIST";
    }
}

void filter_dbo_score(const Config &cfg, std::vector<QuantifiedCand> &calls) {
    double min_inv = 1, min_tra = 0.5;
    if (cfg.is_wgs && cfg.germline_mode) { min_inv = 2; min_tra = 1; }
    for (auto &c : calls) {
        if (c.svtype == "INV" && std::min(c.dbo_score1, c.dbo_score2) < min_inv) c.ft = "LOW_DBO_SCORE";
        else if (c.chrm1 != c.chrm2 && std::min(c.dbo_score1, c.dbo_score2) < min_tra) c.ft = "LOW_DBO_SCORE";
    }
}

void filter_read_depth(const Config &cfg, const Genome &genome, std::vector<QuantifiedCand> &calls,
                       const std::map<int, DepthTable> &depth_tables, const std::vector<int> &order,
                       int64_t n_bins_all) {
    if (!cfg.is_wgs || !cfg.germline_mode) return;
    double wg_mean, q_lo, q_hi;
    if (cfg.legacy_filters) {
        double total = 0;
        for (int t : order) total += np::sum(depth_tables.at(t).tot);
        wg_mean = total / (double)std::max<int64_t>(n_bins_all, 1);
        q_lo = 0.25;
        q_hi = 0.75;
    } else {
        std::vector<double> all;
        for (int t : order) {
            const auto &v = depth_tables.at(t).tot;
            all.insert(all.end(), v.begin(), v.end());
        }
        if (all.empty()) all.push_back(0.0);
        wg_mean = np::mean(all);
        q_lo = 25;
        q_hi = 75;
    }
    const int bin_size = cfg.depth_bin;
    for (auto &c : calls) {
        if (c.svtype == "INV" || c.svtype == "TRA" || c.chrm1 != c.chrm2) continue;
        int tid = genome.name2tid.at(c.chrm1);
        auto it = depth_tables.find(tid);
        if (it == depth_tables.end()) continue;
        const auto &tot = it->second.tot;
        int64_t a = pybin(c.start1, bin_size), b = pybin(c.end2, bin_size) + 1;
        a = std::max<int64_t>(0, std::min<int64_t>(a, (int64_t)tot.size()));
        b = std::max<int64_t>(a, std::min<int64_t>(b, (int64_t)tot.size()));
        std::vector<double> reg(tot.begin() + a, tot.begin() + b);
        if (reg.size() < 2) continue;
        std::sort(reg.begin(), reg.end());
        double med = np::median_sorted(reg), q1 = np::percentile_sorted(reg, q_lo), q3 = np::percentile_sorted(reg, q_hi);
        if (c.svtype == "DEL" && med <= wg_mean * 0.667 && q3 < wg_mean) continue;
        if (c.svtype == "DUP" && med >= wg_mean * 1.25 && q1 > wg_mean) continue;
        c.ft = "DEPTH_FILTER";
    }
}

std::string output_core2(const QuantifiedCand &c) {
    std::string bc = c.support_barcodes;
    while (!bc.empty() && bc.back() == ',') bc.pop_back();
    while (!bc.empty() && bc.front() == ',') bc.erase(0, 1);
    return c.chrm1 + "\t" + std::to_string(c.start1) + "\t" + std::to_string(c.end1) + "\t" + c.chrm2 + "\t" +
           std::to_string(c.start2) + "\t" + std::to_string(c.end2) + "\t" + c.svtype + "\t" + c.sv_id + "\t" +
           c.svlength + "\t" + std::to_string((int64_t)c.score) + "\t" + c.ft +
           "\tSVMETHOD=LINKED_READS;NUM_FRAGMENT_SUPPORT=" + std::to_string(c.num_fragment_support) +
           ";NUM_READ_PAIR=" + std::to_string(c.n_readpair_support) + ";ENDPOINT1=" + c.endtype1 +
           ";ENDPOINT2=" + c.endtype2 + ";BARCODES=" + bc + "\n";
}

}  // namespace

std::vector<QuantifiedCand> filter_calls(const Config &cfg, const Genome &genome, std::vector<QuantifiedCand> &merged,
                                         const std::map<int, DepthTable> &depth_tables,
                                         const std::vector<int> &table_order, int64_t n_bins_all,
                                         const std::set<std::string> &alt_names, const std::string &out_file,
                                         const Hubs *hubs) {
    for (auto &c : merged) c.ft = ".";
    auto n = [&] {
        int64_t k = 0;
        for (const auto &c : merged) k += c.ft == ".";
        return (long long)k;
    };
    filter_1d_blacklist(cfg, merged, alt_names);
    LOG_INFO("after 1D blacklist/gap filters: %lld", n());
    if (hubs && hubs->n()) {
        for (auto &c : merged)
            if (c.ft == "." && (in_hub(*hubs, genome.name2tid, c.chrm1, c.start1) ||
                                in_hub(*hubs, genome.name2tid, c.chrm2, c.start2)))
                c.ft = "HUB";
        LOG_INFO("after hub filter: %lld", n());
    }
    filter_low_mapq_gaps(cfg, genome, merged);
    LOG_INFO("after low-mapq filter: %lld", n());
    filter_calls_2d(cfg, merged);
    LOG_INFO("after 2D blacklist filter: %lld", n());
    filter_dbo_score(cfg, merged);
    filter_read_depth(cfg, genome, merged, depth_tables, table_order, n_bins_all);
    for (auto &c : merged)
        if (c.chrm1 == c.chrm2 && std::stoll(c.svlength) < 5000) c.ft = "LENGTH_FILTER";
    std::vector<QuantifiedCand> passed;
    for (auto &c : merged)
        if (c.ft == ".") passed.push_back(c);
    LOG_INFO("number of retained SVs: %zu", passed.size());
    int n_digit = merged.empty() ? 0 : (int)(std::log10((double)merged.size()) + 2);
    OutFile f(out_file);
    f.write("#chrom1\tstart1\tstop1\tchrom2\tstart2\tstop2\tsv_type\tsv_id\tsv_length\tqual_score\tfilter\tinfo\n");
    for (size_t i = 0; i < passed.size(); ++i) {
        passed[i].ft = "PASS";
        std::string num = std::to_string(i + 1);
        if ((int)num.size() < n_digit) num = std::string(n_digit - num.size(), '0') + num;
        passed[i].sv_id = "ID" + num;
        f.write(output_core2(passed[i]));
    }
    f.close();
    return passed;
}

}  // namespace lsv
