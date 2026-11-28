#include "small_deletions.h"

#include <algorithm>
#include <cmath>
#include <set>

namespace lsv {

namespace {

int priority(const std::string &s) {
    if (s == "asm") return 0;
    if (s == "split") return 1;
    if (s == "pc") return 2;
    return 3;
}

int64_t ev_get(const std::vector<std::pair<std::string, int64_t>> &ev, const std::string &k) {
    for (const auto &x : ev)
        if (x.first == k) return x.second;
    return 0;
}

// candidates of different sources that overlap reciprocally by >= min_recip are one event
std::vector<std::vector<const Candidate *>> group(const std::vector<Candidate> &cands, double min_recip = 0.5,
                                                  int lookback = 60) {
    std::vector<const Candidate *> s;
    for (const auto &c : cands) s.push_back(&c);
    std::stable_sort(s.begin(), s.end(), [](const Candidate *a, const Candidate *b) {
        if (a->chrom != b->chrom) return a->chrom < b->chrom;
        if (a->start != b->start) return a->start < b->start;
        if (a->end != b->end) return a->end < b->end;
        return priority(a->source) < priority(b->source);
    });
    struct G { std::string ch; int64_t s, e; std::vector<const Candidate *> m; };
    std::vector<G> groups;
    for (const Candidate *c : s) {
        int64_t hit = -1;
        for (int64_t gi = (int64_t)groups.size() - 1; gi > std::max<int64_t>(-1, (int64_t)groups.size() - lookback); --gi) {
            const G &g = groups[gi];
            if (g.ch != c->chrom) break;
            int64_t o = std::min(g.e, c->end) - std::max(g.s, c->start);
            if (o > 0 && o >= min_recip * (g.e - g.s) && o >= min_recip * (c->end - c->start)) { hit = gi; break; }
        }
        if (hit < 0) groups.push_back({c->chrom, c->start, c->end, {c}});
        else groups[hit].m.push_back(c);
    }
    std::vector<std::vector<const Candidate *>> out;
    for (auto &g : groups) out.push_back(std::move(g.m));
    return out;
}

}  // namespace

std::vector<SVCall> validate(const std::vector<Candidate> &cands, HapDepth *hap_depth, ValidateSummary &summary,
                             int min_support, int strong_reads, int strong_read_barcodes, int strong_pair_barcodes,
                             double strong_ratio, int loss_min_size, double loss_min_ratio, double max_ratio,
                             double clear_gone, int clear_support) {
    summary = ValidateSummary();
    summary.candidates = (int64_t)cands.size();
    auto groups = group(cands);
    summary.events = (int64_t)groups.size();
    std::vector<const Candidate *> reps;
    for (const auto &members : groups) {
        const Candidate *rep = members[0];
        for (const Candidate *m : members)
            if (std::make_pair(priority(m->source), m->start) < std::make_pair(priority(rep->source), rep->start)) rep = m;
        reps.push_back(rep);
    }
    std::vector<HapState> states(reps.size());
    std::vector<bool> has_state(reps.size(), false);
    if (hap_depth) {
        std::vector<std::string> order;
        std::map<std::string, std::vector<size_t>> by_chrom;
        for (size_t i = 0; i < reps.size(); ++i) {
            if (!by_chrom.count(reps[i]->chrom)) order.push_back(reps[i]->chrom);
            by_chrom[reps[i]->chrom].push_back(i);
        }
        for (const auto &ch : order) {
            const auto &idx = by_chrom[ch];
            std::vector<std::pair<int64_t, int64_t>> iv;
            for (size_t i : idx) iv.emplace_back(reps[i]->start, reps[i]->end);
            auto st = hap_depth->deletion_states(ch, iv);
            for (size_t k = 0; k < idx.size(); ++k) { states[idx[k]] = st[k]; has_state[idx[k]] = true; }
        }
    }
    std::vector<SVCall> out;
    for (size_t i = 0; i < groups.size(); ++i) {
        const auto &members = groups[i];
        const Candidate *rep = reps[i];
        std::set<std::string> src;
        std::vector<std::pair<std::string, int64_t>> ev;
        for (const Candidate *m : members) {
            src.insert(m->source);
            for (const auto &kv : m->ev) {
                bool found = false;
                for (auto &x : ev)
                    if (x.first == kv.first) { x.second = std::max(x.second, kv.second); found = true; }
                if (!found) ev.push_back(kv);
            }
        }
        const HapState *st = has_state[i] ? &states[i] : nullptr;
        std::string gt = st ? st->genotype : "./.";
        bool phased = st && st->phased();
        double ratio = st ? st->ratio : NAN;
        int64_t sp_reads = ev_get(ev, "sp_reads"), sp_bc = ev_get(ev, "sp_barcodes");
        int64_t pc_bc = ev_get(ev, "pc_barcodes"), pc_cl = ev_get(ev, "pc_clipped");
        int64_t support = std::max(sp_bc >= 2 ? sp_reads : 0, pc_cl >= 1 ? pc_bc : 0);
        bool strong = (sp_reads >= strong_reads && sp_bc >= strong_read_barcodes) ||
                      (pc_bc >= strong_pair_barcodes && ratio <= strong_ratio);
        bool clear = gt == "1/1" ||
                     (gt == "0/1" && st && (st->hap() == 1 || st->hap() == 2) && std::min(st->r1, st->r2) <= clear_gone);
        bool ok = src.count("asm") || src.count("rp") ||
                  (ratio <= max_ratio && ((support >= min_support && (gt == "0/1" || gt == "1/1")) ||
                                          (support >= clear_support && clear))) ||
                  (strong && !phased && ratio <= strong_ratio);
        if (!ok) continue;
        if (st && phased && rep->end - rep->start >= loss_min_size && std::min(st->r1, st->r2) >= loss_min_ratio) {
            summary.no_haplotype_loss++;
            continue;
        }
        std::vector<std::string> tags(src.begin(), src.end());
        std::stable_sort(tags.begin(), tags.end(),
                         [](const std::string &a, const std::string &b) { return priority(a) < priority(b); });
        std::string tag = join(tags, "+");
        std::string extra = ";SOURCES=" + tag;
        if (st && st->r1 == st->r1 && st->r2 == st->r2) extra += fmt(";HP_DEPTH_RATIO=%.2f,%.2f;GT=", st->r1, st->r2) + gt;
        SVCall c = rep->call;
        c.aux_info += extra;
        out.push_back(c);
        summary.called++;
        bool found = false;
        for (auto &x : summary.by_source)
            if (x.first == tag) { x.second++; found = true; }
        if (!found) summary.by_source.emplace_back(tag, 1);
    }
    std::stable_sort(out.begin(), out.end(), [](const SVCall &a, const SVCall &b) {
        return a.key1() != b.key1() ? a.key1() < b.key1() : a.key2() < b.key2();
    });
    return out;
}

}  // namespace lsv
