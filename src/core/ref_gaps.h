/* Reference gaps (runs of N) of a FASTA file, found in one streaming pass (see ref_gaps.c). */
#ifndef LINKEDSV_REF_GAPS_H
#define LINKEDSV_REF_GAPS_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int32_t n_ctg, m_ctg;     /* contigs in file order */
    char **ctg_name;
    int64_t *ctg_len;
    int64_t n, m;             /* gaps, sorted by contig (file order) and start */
    int32_t *ctg;             /* contig index of each gap */
    int64_t *beg, *end;       /* 0-based, half-open */
} ref_gaps_t;

/* Scan `fasta` (plain, gzip or bgzip) and record every run of >= min_len 'N'/'n' bases.
   Returns 0 on success, -1 if the file cannot be opened, -2 on a read error or a malformed file (sequence before
   the first header), -3 if out of memory.  `out` must be zero-initialised; free it with ref_gaps_destroy. */
int ref_gaps_scan(const char *fasta, int64_t min_len, ref_gaps_t *out);
void ref_gaps_destroy(ref_gaps_t *g);

#ifdef __cplusplus
}
#endif
#endif
