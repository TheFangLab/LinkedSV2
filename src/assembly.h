// Local assembly driver (port of assembly.py): the genome in overlapping windows, each assembled natively
// (core/asm_window.cpp: read fetching, fermi-lite, unitig extension, minimap2, indel calling).
#pragma once
#include <cstdint>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "config.h"
#include "reference.h"

namespace lsv {

const int ASSEMBLY_READ_LENGTH = 151;   // LinkedSV 1.0.1 runs 'fermi2.pl unitig -l 151'
const int MIN_DEL = 50;

std::vector<std::tuple<int, int64_t, int64_t>> assembly_windows(const Genome &genome, const std::vector<int> &tids,
                                                                int64_t size, int64_t overlap);

struct AssemblySummary {
    std::vector<std::pair<std::string, std::string>> items;   // for the run summary (values as JSON text)
};

// bedpe text in the original local_assembly format, and the summary
std::string run_local_assembly(const Config &cfg, const Genome &genome, const Reference &ref,
                               const std::vector<int> &tids, AssemblySummary &summary);

// tandem-repeat helpers shared with the split-read caller
std::pair<int64_t, int64_t> left_normalize(const std::string &ref, int64_t s, int64_t e);
int64_t tandem_shift(const std::string &ref, int64_t s, int64_t e);

}  // namespace lsv
