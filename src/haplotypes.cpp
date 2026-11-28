#include "haplotypes.h"

#include <algorithm>
#include <set>

namespace lsv {

double expected_depth(const ScanData &data, int depth_bin) {
    std::vector<double> v;
    for (int tid : data.scanned_tids) {   // concatenation in bins (contig) order
        auto it = data.bins.find(tid);
        if (it == data.bins.end()) continue;
        const auto &d = it->second.depth_high;
        for (int64_t i = 0; i < d.size(); ++i)
            if (d[i] > 0) v.push_back((double)d[i]);
    }
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    double med = n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2.0;
    return med / depth_bin;
}

HapDepth::HapDepth(const std::string &bam, const Genome &genome, int min_mapq, double exp)
    : expected(exp), bam_(bam), genome_(genome) {
    params_.min_mapq = min_mapq;
    params_.near = FLANK_NEAR;
    params_.far = FLANK_FAR;
    params_.gone = HAP_GONE;
    params_.kept = HAP_KEPT;
    params_.min_flank = HAP_MIN_FLANK;
    params_.expected = exp;
}

std::vector<HapState> HapDepth::deletion_states(const std::string &chrom,
                                                const std::vector<std::pair<int64_t, int64_t>> &iv) {
    std::vector<HapState> out;
    if (iv.empty()) return out;
    std::lock_guard<std::mutex> lk(m_);
    std::set<std::pair<int64_t, int64_t>> todo_set;
    for (const auto &x : iv)
        if (!cache_.count(std::make_tuple(chrom, x.first, x.second))) todo_set.insert(x);
    if (!todo_set.empty()) {
        std::vector<std::pair<int64_t, int64_t>> todo(todo_set.begin(), todo_set.end());
        std::vector<HapStateRec> res;
        hap_depth_states(bam_, genome_.name2tid.at(chrom), todo, params_, res);
        for (size_t i = 0; i < todo.size(); ++i) {
            HapState st;
            st.ratio = res[i].ratio;
            st.r1 = res[i].r1;
            st.r2 = res[i].r2;
            st.f1 = res[i].f1;
            st.f2 = res[i].f2;
            st.flank = res[i].flank;
            st.genotype = res[i].genotype;
            cache_[std::make_tuple(chrom, todo[i].first, todo[i].second)] = st;
        }
    }
    for (const auto &x : iv) out.push_back(cache_.at(std::make_tuple(chrom, x.first, x.second)));
    return out;
}

}  // namespace lsv
