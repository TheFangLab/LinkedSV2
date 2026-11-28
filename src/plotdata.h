// Data for the evidence plots of PASS large SV calls (LinkedSV 1.4 --plot): written by the binary
// (prefix.plot_data.tsv.gz), drawn by scripts/linkedsv-plot (matplotlib).
#pragma once
#include <map>
#include <string>
#include <vector>

#include "dbo.h"
#include "quantify.h"

namespace lsv {

int64_t write_plot_data(const std::string &path, const Config &cfg, const Genome &genome,
                        const std::map<int, DepthTable> &depth_tables, const std::vector<int> &order,
                        const TwinMap &twin, const std::vector<QuantifiedCand> &calls);

}  // namespace lsv
