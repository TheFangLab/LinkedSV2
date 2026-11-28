// One SV call in the LinkedSV bedpe format (short_reads.SVCall of LinkedSV 1.4).
#pragma once
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "util.h"

namespace lsv {

struct SVCall {
    std::string chrm1;
    int64_t pos1;
    std::string chrm2;
    int64_t pos2;
    std::string sv_type, sv_id;
    int64_t sv_size;
    double score;
    std::string filter, aux_info;
    int tid1, tid2;
    int64_t key1() const { return (int64_t)tid1 * 10000000000LL + pos1; }
    int64_t key2() const { return (int64_t)tid2 * 10000000000LL + pos2; }
    int64_t size() const { return pos2 - pos1; }
    std::string output_bedpe_line() const {
        return chrm1 + "\t" + std::to_string(pos1) + "\t" + std::to_string(pos1 + 1) + "\t" + chrm2 + "\t" +
               std::to_string(pos2) + "\t" + std::to_string(pos2 + 1) + "\t" + sv_type + "\t" + sv_id + "\t" +
               std::to_string(sv_size) + "\t" + std::to_string((int64_t)score) + "\t" + filter + "\t" + aux_info;
    }
};

inline std::vector<SVCall> parse_sv_bedpe(const std::string &text, const std::unordered_map<std::string, int> &name2tid) {
    std::vector<SVCall> out;
    for (const auto &line : split(text, '\n')) {
        if (line.empty() || line[0] == '#') continue;
        auto c = split(line, '\t');
        if (c.size() < 10) throw std::runtime_error("bedpe line with fewer than 10 columns: " + line.substr(0, 80));
        auto t1 = name2tid.find(c[0]), t2 = name2tid.find(c[3]);
        out.push_back(SVCall{c[0], std::stoll(c[1]), c[3], std::stoll(c[4]), c[6], c[7], std::stoll(c[8]),
                             std::strtod(c[9].c_str(), nullptr), c.size() > 10 ? c[10] : ".", c.size() > 11 ? c[11] : "",
                             t1 == name2tid.end() ? -1 : t1->second, t2 == name2tid.end() ? -1 : t2->second});
    }
    return out;
}

// integer value of KEY=... in an info string (first comma-separated field), 0 if absent
inline int64_t info_int(const std::string &aux, const std::string &key) {
    for (const auto &x : split(aux, ';'))
        if (starts_with(x, key + "=")) return std::stoll(split(x.substr(key.size() + 1), ',')[0]);
    return 0;
}

}  // namespace lsv
