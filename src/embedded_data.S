/* Bundled data files compiled into the executable (paths relative to the source tree root; see Makefile). */
    .section .rodata
    .balign 16
#define EMBED(sym, file) \
    .global sym; .global sym##_end; .balign 16; sym: .incbin file; sym##_end: .byte 0
EMBED(lsv_hg19_2d_blacklist_gz, "data/hg19.2D.blacklist.gz")
EMBED(lsv_hg38_2d_blacklist_gz, "data/hg38.2D.blacklist.gz")
EMBED(lsv_hg19_black_list_bed, "data/hg19_black_list.bed")
EMBED(lsv_b37_black_list_bed, "data/b37_black_list.bed")
EMBED(lsv_hg38_black_list_bed, "data/hg38_black_list.bed")
EMBED(lsv_alternative_contigs_txt, "data/alternative_contigs.txt")
EMBED(lsv_te_consensus_fa, "data/te_consensus.fa")
    .section .note.GNU-stack,"",@progbits
