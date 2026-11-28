#include "plotdata.h"

#include <algorithm>
#include <cmath>
#include <unordered_map>

#include "npcompat.h"
#include "scan_core.h"
#include "util.h"
#include "zlib.h"

namespace lsv {

namespace {

const int64_t HEATMAP_FLANK = 100000, HEATMAP_BIN = 1000, HEATMAP_MAX = 100, DEPTH_BIN = 500;
const int64_t TWIN_MAX_ONE_FIGURE = 500000;

// mean over consecutive groups of `factor` bins (plotting.rebin)
std::vector<double> rebin(const std::vector<double> &v, int64_t factor) {
    std::vector<double> out;
    int64_t n = (int64_t)v.size() / factor * factor;
    for (int64_t i = 0; i < n; i += factor) out.push_back(np::pairwise_sum(v.data() + i, factor) / (double)factor);
    if (n < (int64_t)v.size()) out.push_back(np::pairwise_sum(v.data() + n, (int64_t)v.size() - n) / (double)(v.size() - n));
    return out;
}

std::string join_d(const std::vector<double> &v, int64_t a, int64_t b) {
    std::string s;
    for (int64_t i = a; i < b; ++i) s += (i > a ? "," : "") + py_float(v[i]);
    return s;
}

class GzOut {
public:
    explicit GzOut(const std::string &p) : path_(p) {
        gz_ = gzopen(p.c_str(), "wb6");
        if (!gz_) throw InputError("cannot write " + p);
    }
    ~GzOut() { if (gz_) gzclose(gz_); }
    void write(const std::string &s) {
        if (!s.empty() && gzwrite(gz_, s.data(), (unsigned)s.size()) != (int)s.size())
            throw std::runtime_error("write error on " + path_);
    }
    void close() { if (gz_ && gzclose(gz_) != Z_OK) { gz_ = nullptr; throw std::runtime_error("cannot close " + path_); } gz_ = nullptr; }
private:
    std::string path_;
    gzFile gz_ = nullptr;
};

}  // namespace

int64_t write_plot_data(const std::string &path, const Config &cfg, const Genome &genome,
                        const std::map<int, DepthTable> &depth_tables, const std::vector<int> &order,
                        const TwinMap &twin, const std::vector<QuantifiedCand> &calls) {
    int64_t factor = std::max<int64_t>(1, DEPTH_BIN / cfg.depth_bin);
    std::map<int, std::pair<std::vector<double>, std::vector<double>>> depth;   // tid -> (hi, tot), 500 bp bins
    std::vector<double> all_tot;
    for (int t : order) {
        auto it = depth_tables.find(t);
        if (it == depth_tables.end()) continue;
        auto &d = depth[t];
        d.first = rebin(it->second.hi, factor);
        d.second = rebin(it->second.tot, factor);
        all_tot.insert(all_tot.end(), d.second.begin(), d.second.end());
    }
    double wg_mean = all_tot.empty() ? 0.0 : np::mean(all_tot);
    int64_t depth_bin = cfg.depth_bin * factor;
    GzOut f(path);
    f.write("#linkedsv-plot-data\t1\n");
    f.write("meta\t" + basename(cfg.bam) + "\t" + py_float(wg_mean) + "\t" + std::to_string(depth_bin) + "\t" +
            std::to_string(HEATMAP_BIN) + "\t" + std::to_string(HEATMAP_MAX) + "\t" + std::to_string(cfg.dbo_bin_size) + "\n");
    int64_t n = 0;
    for (const auto &c : calls) {
        int t1 = genome.name2tid.at(c.chrm1), t2 = genome.name2tid.at(c.chrm2);
        f.write("call\t" + c.sv_id + "\t" + c.svtype + "\t" + c.chrm1 + "\t" + std::to_string(c.start1) + "\t" +
                std::to_string(c.end1) + "\t" + c.chrm2 + "\t" + std::to_string(c.start2) + "\t" + std::to_string(c.end2) +
                "\t" + std::to_string(genome.lengths[t1]) + "\t" + std::to_string(genome.lengths[t2]) + "\n");
        ++n;
        // read depth of intra-chromosomal calls: 500 bp bins from start1 - L to end2 + L
        auto dt = depth.find(t1);
        if (t1 == t2 && dt != depth.end()) {
            int64_t p1 = c.start1, p2 = c.end2;
            if (p2 < p1) std::swap(p1, p2);
            int64_t L = std::max<int64_t>(p2 - p1, 1);
            int64_t s = std::max<int64_t>(0, p1 - L), e = std::min(genome.lengths[t1], p2 + L);
            const auto &tot = dt->second.second;
            int64_t i0 = s / depth_bin, i1 = std::min<int64_t>(e / depth_bin + 1, (int64_t)tot.size());
            if (i1 > i0)
                f.write("depth\t" + c.sv_id + "\t" + std::to_string(i0) + "\t" + join_d(tot, i0, i1) + "\t" +
                        join_d(dt->second.first, i0, i1) + "\n");
        }
        // twin-window barcode similarity (all types but DEL and DUP, as LinkedSV 1.0.1)
        if (c.svtype != "DEL" && c.svtype != "DUP") {
            double dist = t1 == t2 ? (double)std::llabs(c.start2 - c.start1) : INFINITY;
            int64_t flank = (int64_t)std::min(std::max(dist, 10000.0), 50000.0);
            auto put = [&](const std::string &label, int tid, const std::string &chrom, int64_t rs, int64_t re, int64_t bk1,
                           int64_t bk2) {
                auto it = twin.find(tid);
                if (it == twin.end() || it->second.logp.empty()) return;
                const auto &lp = it->second.logp;
                int64_t i0 = rs / cfg.dbo_bin_size, i1 = std::min<int64_t>(re / cfg.dbo_bin_size + 1, (int64_t)lp.size());
                if (i1 <= i0) return;
                f.write("twin\t" + c.sv_id + "\t" + label + "\t" + chrom + "\t" + std::to_string(bk1) + "\t" +
                        std::to_string(bk2) + "\t" + std::to_string(i0) + "\t" + join_d(lp, i0, i1) + "\n");
            };
            if (dist > TWIN_MAX_ONE_FIGURE) {
                put("breakpoint1", t1, c.chrm1, std::max<int64_t>(0, c.start1 - flank), std::min(genome.lengths[t1], c.end1 + flank),
                    c.start1, c.start1);
                put("breakpoint2", t2, c.chrm2, std::max<int64_t>(0, c.start2 - flank), std::min(genome.lengths[t2], c.end2 + flank),
                    c.start2, c.start2);
            } else {
                put("both_breakpoints", t1, c.chrm1, std::max<int64_t>(0, c.start1 - flank),
                    std::min(genome.lengths[t1], c.end2 + flank), c.start1, c.start2);
            }
        }
        // barcodes shared by every pair of 1 kb bins within +-100 kb of the two breakpoints
        int64_t s1 = std::max<int64_t>(0, c.start1 - HEATMAP_FLANK), e1 = std::min(genome.lengths[t1], c.start1 + HEATMAP_FLANK);
        int64_t s2 = std::max<int64_t>(0, c.start2 - HEATMAP_FLANK), e2 = std::min(genome.lengths[t2], c.start2 + HEATMAP_FLANK);
        int64_t b01 = s1 / HEATMAP_BIN, n1 = e1 / HEATMAP_BIN + 1 - b01, b02 = s2 / HEATMAP_BIN, n2 = e2 / HEATMAP_BIN + 1 - b02;
        std::vector<BinBarcode> r1, r2;
        region_barcode_bins(cfg.bam, t1, b01 * HEATMAP_BIN, (b01 + n1) * HEATMAP_BIN, HEATMAP_BIN, 0, 0, r1);
        region_barcode_bins(cfg.bam, t2, b02 * HEATMAP_BIN, (b02 + n2) * HEATMAP_BIN, HEATMAP_BIN, 0, 0, r2);
        std::unordered_map<uint64_t, std::vector<int64_t>> bins1;
        for (const auto &x : r1) bins1[x.bcd].push_back(x.bin - b01);
        std::vector<int64_t> mat((size_t)(n1 * n2), 0);
        for (const auto &x : r2) {
            auto it = bins1.find(x.bcd);
            if (it == bins1.end()) continue;
            int64_t row = x.bin - b02;
            if (row < 0 || row >= n2) continue;
            for (int64_t col : it->second)
                if (col >= 0 && col < n1) mat[(size_t)(row * n1 + col)]++;
        }
        std::string m;
        for (size_t i = 0; i < mat.size(); ++i) m += (i ? "," : "") + std::to_string(std::min(mat[i], HEATMAP_MAX));
        f.write("heatmap\t" + c.sv_id + "\t" + std::to_string(b01) + "\t" + std::to_string(b02) + "\t" + std::to_string(n1) +
                "\t" + std::to_string(n2) + "\t" + m + "\n");
    }
    f.close();
    return n;
}

}  // namespace lsv
