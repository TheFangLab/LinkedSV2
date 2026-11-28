#include "embedded_data.h"

#include <cstring>

#define LSV_DECL(sym) extern "C" const unsigned char sym[]; extern "C" const unsigned char sym##_end[];
LSV_DECL(lsv_hg19_2d_blacklist_gz)
LSV_DECL(lsv_hg38_2d_blacklist_gz)
LSV_DECL(lsv_hg19_black_list_bed)
LSV_DECL(lsv_b37_black_list_bed)
LSV_DECL(lsv_hg38_black_list_bed)
LSV_DECL(lsv_alternative_contigs_txt)
LSV_DECL(lsv_te_consensus_fa)

namespace lsv {

const EmbeddedFile *embedded_file(const std::string &name) {
#define LSV_ENTRY(file, sym) {file, sym, static_cast<size_t>(sym##_end - sym)}
    static const EmbeddedFile files[] = {
        LSV_ENTRY("hg19.2D.blacklist.gz", lsv_hg19_2d_blacklist_gz),
        LSV_ENTRY("hg38.2D.blacklist.gz", lsv_hg38_2d_blacklist_gz),
        LSV_ENTRY("hg19_black_list.bed", lsv_hg19_black_list_bed),
        LSV_ENTRY("b37_black_list.bed", lsv_b37_black_list_bed),
        LSV_ENTRY("hg38_black_list.bed", lsv_hg38_black_list_bed),
        LSV_ENTRY("alternative_contigs.txt", lsv_alternative_contigs_txt),
        LSV_ENTRY("te_consensus.fa", lsv_te_consensus_fa),
    };
#undef LSV_ENTRY
    for (const auto &f : files)
        if (name == f.name) return &f;
    return nullptr;
}

}  // namespace lsv
