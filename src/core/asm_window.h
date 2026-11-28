// Native local assembly of one window (see asm_window.cpp).
#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "scan_core.h"

extern "C" {
#include "fml.h"
}

struct AsmParams {
    std::string bam, fasta;
    int exclude_flags = 0x900 | 0x400;
    int thin_bucket = 100, per_bucket = 0;
    int max_depth = 500;
    std::vector<std::pair<int, int>> groups{{7, 0}};   // (fetch_reads hp_mask, haplotype bit)
    fml_opt_t fml;
    bool extend_unitigs = true, call_insertions = true;
    int max_tandem_shift = 111, min_del = 50;
};

struct AsmCall {
    long start, end;           // relative to the window start
    std::string method;
    int contig;
    std::string svtype;
    long ins_len;
    int depth;
    std::string ins_seq;
    int hap;
};

struct AsmWindowResult {
    int64_t n_reads = 0, n_assembled_reads = 0, n_contigs = 0;
    std::string skipped;
    std::vector<AsmCall> calls;
};

void assemble_window(const AsmParams &p, int tid, int64_t s, int64_t e, int64_t contig_len, const std::string &contig,
                     int64_t ref_flank, AsmWindowResult &res);
void asm_quiet();
const char *asm_fml_version();
const char *asm_mm2_version();
