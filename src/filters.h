// Filtering of merged large SV calls (port of filters.py).
#pragma once
#include <map>
#include <set>
#include <string>
#include <vector>

#include "dbo.h"
#include "hubs.h"
#include "quantify.h"

namespace lsv {

// returns the PASS calls (ft = "PASS", sv_id set) and writes them to out_file
std::vector<QuantifiedCand> filter_calls(const Config &cfg, const Genome &genome, std::vector<QuantifiedCand> &merged,
                                         const std::map<int, DepthTable> &depth_tables,
                                         const std::vector<int> &table_order, int64_t n_bins_all,
                                         const std::set<std::string> &alt_names, const std::string &out_file,
                                         const Hubs *hubs);

}  // namespace lsv
