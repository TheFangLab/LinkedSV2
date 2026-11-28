// Insertions from reads with unmapped or distant mates (port of insertions.py).
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "bamscan.h"
#include "reference.h"

namespace lsv {

// mate class of one read: family ("Alu", "L1", ...), consensus position and consensus length (0 if unknown)
struct MateClass {
    std::string family;
    std::string name;            // consensus entry (or "dust") that gave the class
    int64_t cons_pos = 0, cons_len = 0;
};

// classifies the mate of a read: returns false for mates in unique sequence (class "none")
class MateClassifier {
public:
    virtual ~MateClassifier() = default;
    virtual bool classify(const MateEvRec &r, MateClass &out) = 0;
};

// RepeatMasker annotation (UCSC rmsk.txt[.gz]) looked up at the mates' mapping positions (LinkedSV 1.4)
class RepeatIndex : public MateClassifier {
public:
    RepeatIndex(const std::string &path, const Genome &genome);
    bool classify(const MateEvRec &r, MateClass &out) override;
    bool at(const std::string &chrom, int64_t pos, MateClass &out) const;
private:
    struct Row { int64_t s, e; int fam; int64_t a, b, L; int strand; };
    std::map<std::string, std::vector<Row>> t_;
    const Genome &genome_;
};

// Mates classified by aligning the reference sequence at their mapping position (the mate's sequence) to bundled
// consensus sequences of mobile-element families and satellites (data/te_consensus.fa: Dfam, CC0, and L1.3 from
// GenBank) with minimap2; low-complexity sequence (sdust) counts as "Simple".  Needs no annotation of the reference.
class ConsensusClassifier : public MateClassifier {
public:
    ConsensusClassifier(const std::string &fasta, const Genome &genome, int read_len = 150, int k = 11, int w = 5);
    ~ConsensusClassifier() override;
    bool classify(const MateEvRec &r, MateClass &out) override;
    int64_t n_classified = 0, n_simple = 0, n_none = 0;
private:
    struct Entry { std::string family, name; int64_t offset, full_len; };
    std::vector<Entry> entries_;
    void *mi_ = nullptr, *tbuf_ = nullptr, *fai_ = nullptr, *mopt_ = nullptr, *km_ = nullptr;
    const Genome &genome_;
    int read_len_;
};

struct MateInsSummary {
    int64_t records = 0, sites = 0, called = 0, simple_repeat = 0, impure = 0, one_sided = 0;
    std::vector<std::pair<std::string, int64_t>> by_family;   // first-call order
};

std::string call_mate_insertions(const Genome &genome, const Mapped<MateEvRec> &mate_ev,
                                 const Mapped<ClipSiteRec> &clip_sites, MateClassifier &rep, MateInsSummary &summary,
                                 int min_reads = 8, int min_clips = 3, int min_barcodes = 2, double min_purity = 0.7,
                                 int max_gap = 60, int win = 600, int slop = 50, int min_side_reads = 4,
                                 int min_side_family = 2);

}  // namespace lsv
