// Reference genome, contig table and region files (port of reference.py).
#pragma once
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace lsv {

const int64_t FIX_LENGTH = 10000000000LL;   // tid * FIX_LENGTH + position keys (as LinkedSV 1.0.1)

struct FaiEntry {
    std::string name;
    int64_t length, offset, line_bases, line_bytes;
};

class Reference {
public:
    explicit Reference(const std::string &fasta);
    std::string fasta;
    std::vector<FaiEntry> entries;
    std::unordered_map<std::string, size_t> by_name;
    int64_t length(const std::string &name) const { return entries.at(by_name.at(name)).length; }
    // uppercase sequence of [start, end) (0-based, clipped to the contig)
    std::string fetch(const std::string &name, int64_t start, int64_t end) const;
};

struct Genome {
    std::vector<std::string> names;
    std::vector<int64_t> lengths, mapped;
    std::unordered_map<std::string, int> name2tid;
    std::set<int> alt_tids;
    int n() const { return (int)names.size(); }
    int64_t total_length() const;
    int tid(const std::string &name) const {
        auto it = name2tid.find(name);
        return it == name2tid.end() ? -1 : it->second;
    }
};

struct BamInfo {
    std::vector<std::string> names;
    std::vector<int64_t> lengths, mapped, unmapped;
    std::string sort_order;
    bool has_index = false;
};
BamInfo bam_info(const std::string &path);

Genome load_genome(const std::string &bam, const Reference &ref, const std::string &alt_ctg_file);

// BED regions (chrom, start, end); `path` may be "embedded:<file>" for a bundled file
std::vector<std::tuple<std::string, int64_t, int64_t>> read_bed(const std::string &path);
// lines of a text file (plain, gzip or embedded)
std::vector<std::string> read_lines(const std::string &path);
bool data_file_exists(const std::string &path);

// sorted unique tid * FIX_LENGTH + (bin start) keys of every 100 bp bin start in the BED regions
std::vector<int64_t> bed_bin_keys(const std::string &path, const std::unordered_map<std::string, int> &name2tid,
                                  int bin_size = 100);

const int MIN_GAP_LENGTH = 10;   // bp of N (the shortest gaps of the UCSC hg19/hg38 gap tables are 10 bp)
struct GapSummary {
    std::string bed;
    int64_t gaps = 0, bp = 0, contigs = 0;
    int min_length = MIN_GAP_LENGTH;
};
GapSummary write_reference_gaps(const std::string &fasta, const std::string &out_bed, int min_len = MIN_GAP_LENGTH);

}  // namespace lsv
