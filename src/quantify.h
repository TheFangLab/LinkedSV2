// Quantification and merging of paired-breakpoint candidates (port of quantify.py).
#pragma once
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "breakpoints.h"
#include "dbo.h"

namespace lsv {

struct QuantifiedCand {
    std::string chrm1;
    int64_t start1, end1;
    std::string chrm2;
    int64_t start2, end2;
    std::string svtype, svlength;
    int64_t num_fragment_support;
    std::string endtype1, endtype2;
    double score, logp_nosv_one_mol, logp_nosv_two_mol, logp_sv_one_mol, logp_sv_two_mol, dbo_score1, dbo_score2,
        type_score, endtype1_logp, endtype2_logp, start1_logp, end1_logp, start2_logp, end2_logp;
    std::string support_frm_ids1, support_frm_ids2, support_barcodes;
    int tid1, tid2;
    int64_t n_readpair_support;
    std::string ft = ".";       // filtering state
    std::string sv_id = ".";
    std::string fl = ".";       // the misspelled attribute LinkedSV 1.0.1's no-op filters wrote (legacy_filters)
    std::string output() const;
    std::string output_core() const;
    std::set<int64_t> all_frm_ids() const;
};

std::vector<QuantifiedCand> quantify_candidates(const Config &cfg, const Genome &genome, const GlobalDistribution &gd,
                                                const ScanData &data, const WeirdIndex &wi,
                                                const std::vector<PairedBkCand> &cands, const TwinMap &twin,
                                                int64_t n_node33, BarcodeNamer &bcd_names);
std::vector<QuantifiedCand> merge_quantified(const std::vector<QuantifiedCand> &calls, double min_score = 20);

}  // namespace lsv
