// Small deletions and large CNVs from short-read evidence; small-insertion output (port of short_reads.py).
#pragma once
#include <string>
#include <vector>

#include "bamscan.h"
#include "fragments.h"
#include "haplotypes.h"
#include "hubs.h"
#include "svcall.h"

namespace lsv {

std::string cluster_weird_reads(const Genome &genome, const ScanData &data, BarcodeNamer &bcd_names,
                                int max_distance, int min_supp, int max_supp, int min_sv_length, int n_threads);

void detect_small_deletions_and_cnv(const Config &cfg, const Genome &genome, const ScanData &data,
                                    BarcodeNamer &bcd_names, const std::string &assembly_bedpe,
                                    const std::string &out_small, const std::string &out_cnv,
                                    const std::string &keep_cluster_file, const std::string &split_bedpe,
                                    const std::string &out_ins, const Hubs *hubs, HapDepth *hap_depth,
                                    const std::string &mate_ins_bedpe, const std::string &split_del_candidates);

}  // namespace lsv
