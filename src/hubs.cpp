#include "hubs.h"

#include <algorithm>

#include "reference.h"
#include "util.h"

namespace lsv {

const int64_t HUB_WINDOW = 2000;

int64_t Hubs::n() const {
    int64_t k = 0;
    for (const auto &kv : regions) k += (int64_t)kv.second.size();
    return k;
}

int64_t Hubs::total_bp() const {
    int64_t k = 0;
    for (const auto &kv : regions)
        for (const auto &r : kv.second) k += r.second - r.first;
    return k;
}

bool Hubs::contains(int tid, int64_t pos) const {
    auto it = regions.find(tid);
    if (it == regions.end() || it->second.empty()) return false;
    const auto &r = it->second;
    auto p = std::upper_bound(r.begin(), r.end(), pos,
                              [](int64_t x, const std::pair<int64_t, int64_t> &a) { return x < a.first; });
    if (p == r.begin()) return false;
    --p;
    return pos < p->second;
}

int64_t Hubs::overlap(int tid, int64_t start, int64_t end) const {
    auto it = regions.find(tid);
    if (it == regions.end() || it->second.empty()) return 0;
    const auto &r = it->second;
    // regions are sorted and disjoint: bases in hubs below x = F(x)
    auto F = [&](int64_t x) -> int64_t {
        auto p = std::upper_bound(r.begin(), r.end(), x,
                                  [](int64_t v, const std::pair<int64_t, int64_t> &a) { return v < a.first; });
        if (p == r.begin()) return 0;
        size_t i = (size_t)(p - r.begin()) - 1;
        int64_t cum = 0;
        for (size_t j = 0; j < i; ++j) cum += r[j].second - r[j].first;
        return cum + std::min(x, r[i].second) - r[i].first;
    };
    return std::max<int64_t>(F(end) - F(start), 0);
}

std::vector<int64_t> Hubs::bin_keys(int bin_size) const {
    std::vector<int64_t> keys;
    for (const auto &kv : regions)
        for (const auto &r : kv.second)
            for (int64_t b = r.first - r.first % bin_size; b < r.second; b += bin_size)
                keys.push_back((int64_t)kv.first * FIX_LENGTH + b);
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    return keys;
}

void Hubs::write_bed(const std::string &path, const std::vector<std::string> &names) const {
    OutFile f(path);
    f.write(fmt("#hub regions: 2 kb windows with depth >= %g x median (%.1f)\n", ratio, median_depth));
    f.write("#chrom\tstart\tend\tmax_depth_ratio\n");
    for (const auto &kv : regions) {
        const auto &rr = ratios.at(kv.first);
        for (size_t i = 0; i < kv.second.size(); ++i)
            f.write(fmt("%s\t%lld\t%lld\t%.1f\n", names[kv.first].c_str(), (long long)kv.second[i].first,
                        (long long)kv.second[i].second, rr[i]));
    }
    f.close();
}

Hubs detect_hubs(const ScanData &data, int depth_bin, double ratio) {
    int64_t per = std::max<int64_t>(1, HUB_WINDOW / depth_bin);
    std::vector<std::pair<int, std::vector<double>>> win;   // in scan (contig) order, as dict insertion order
    for (int tid : data.scanned_tids) {
        auto bi = data.bins.find(tid);
        if (bi == data.bins.end()) continue;
        const ContigBins &b = bi->second;
        int64_t len = b.depth_high.size();
        int64_t n = len / per * per;
        std::vector<double> w;
        for (int64_t i = 0; i < n; i += per) {
            int64_t s = 0;
            for (int64_t j = i; j < i + per; ++j) s += (int64_t)b.depth_high[j] + b.depth_low[j];
            w.push_back((double)s / (double)(per * depth_bin));
        }
        if (n < len) {
            int64_t s = 0;
            for (int64_t j = n; j < len; ++j) s += (int64_t)b.depth_high[j] + b.depth_low[j];
            w.push_back((double)s / (double)((len - n) * depth_bin));
        }
        win.emplace_back(tid, std::move(w));
    }
    std::vector<double> covered;
    for (const auto &kv : win)
        for (double x : kv.second)
            if (x > 0) covered.push_back(x);
    Hubs hubs;
    hubs.ratio = ratio;
    if (covered.empty()) return hubs;
    std::sort(covered.begin(), covered.end());
    size_t m = covered.size();
    double med = m % 2 ? covered[m / 2] : (covered[m / 2 - 1] + covered[m / 2]) / 2.0;
    hubs.median_depth = med;
    if (med <= 0) return hubs;
    for (const auto &kv : win) {
        const std::vector<double> &w = kv.second;
        std::vector<int64_t> hot;
        for (size_t i = 0; i < w.size(); ++i)
            if (w[i] >= ratio * med) hot.push_back((int64_t)i);
        if (hot.empty()) continue;
        auto &regs = hubs.regions[kv.first];
        auto &rats = hubs.ratios[kv.first];
        size_t a = 0;
        while (a < hot.size()) {   // merge adjacent windows
            size_t b = a;
            while (b + 1 < hot.size() && hot[b + 1] - hot[b] <= 1) ++b;
            int64_t s = hot[a], e = hot[b] + 1;
            regs.emplace_back(s * HUB_WINDOW, e * HUB_WINDOW);
            double mx = w[s];
            for (int64_t i = s; i < e; ++i) mx = std::max(mx, w[i]);
            rats.push_back(mx / med);
            a = b + 1;
        }
    }
    return hubs;
}

std::vector<uint8_t> hub_fragments(const Mapped<FragRec> &frags, const Hubs &hubs, double min_fraction) {
    std::vector<uint8_t> out(frags.size(), 0);
    if (!hubs.n() || frags.empty()) return out;
    for (int64_t i = 0; i < frags.size(); ++i) {
        const FragRec &f = frags[i];
        int64_t ov = hubs.overlap(f.tid, f.start, f.end);
        int64_t span = std::max<int64_t>(1, (int64_t)f.end - f.start);
        out[i] = (double)ov >= min_fraction * (double)span;
    }
    return out;
}

bool in_hub(const Hubs &hubs, const std::unordered_map<std::string, int> &name2tid, const std::string &chrom,
            int64_t pos) {
    auto it = name2tid.find(chrom);
    return it != name2tid.end() && hubs.contains(it->second, pos);
}

void log_hubs(const Hubs &hubs, const std::vector<std::string> &names) {
    if (!hubs.n()) {
        LOG_INFO("hub regions: none (no 2 kb window with depth >= %g x the median %.1f)", hubs.ratio, hubs.median_depth);
        return;
    }
    std::vector<std::pair<double, std::string>> top;
    for (const auto &kv : hubs.regions) {
        const auto &rr = hubs.ratios.at(kv.first);
        for (size_t i = 0; i < kv.second.size(); ++i)
            top.emplace_back(rr[i], fmt("%s:%lld-%lld", names[kv.first].c_str(), (long long)kv.second[i].first,
                                        (long long)kv.second[i].second));
    }
    std::sort(top.begin(), top.end(), std::greater<std::pair<double, std::string>>());
    std::vector<std::string> best;
    for (size_t i = 0; i < top.size() && i < 5; ++i) best.push_back(fmt("%s (%.0fx)", top[i].second.c_str(), top[i].first));
    LOG_INFO("hub regions: %lld (%.2f Mb) with depth >= %g x the median %.1f; largest: %s", (long long)hubs.n(),
             hubs.total_bp() / 1e6, hubs.ratio, hubs.median_depth, join(best, ", ").c_str());
}

}  // namespace lsv
