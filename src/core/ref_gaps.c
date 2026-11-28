/* Reference gaps: every run of N (or n) bases of a FASTA file, in one streaming pass.
 *
 * Assembly gaps of a reference (UCSC "gap" table: telomeres, centromeres, short arms, heterochromatin, clone and
 * contig gaps) are exactly its runs of N, so LinkedSV derives them from the reference instead of shipping a BED
 * file per reference version.  The file is read through htslib's BGZF layer, so plain, gzip and bgzip FASTA are
 * accepted; header lines ('>name description') start a contig named by the first word.  Line breaks (LF or CRLF)
 * may be anywhere and lines may have any length.  Characters other than N/n (including IUPAC codes) are
 * sequence; whitespace inside sequence lines is ignored.
 */
#include "ref_gaps.h"

#include <stdlib.h>
#include <string.h>

#include "htslib/bgzf.h"

#define BUF_SIZE (1 << 22)

static int add_ctg(ref_gaps_t *g, const char *name, size_t len) {
    if (g->n_ctg == g->m_ctg) {
        int32_t m = g->m_ctg ? 2 * g->m_ctg : 64;
        char **nm = (char **)realloc(g->ctg_name, (size_t)m * sizeof(char *));
        if (!nm) return -3;
        g->ctg_name = nm;
        int64_t *ln = (int64_t *)realloc(g->ctg_len, (size_t)m * sizeof(int64_t));
        if (!ln) return -3;
        g->ctg_len = ln;
        g->m_ctg = m;
    }
    char *s = (char *)malloc(len + 1);
    if (!s) return -3;
    memcpy(s, name, len);
    s[len] = 0;
    g->ctg_name[g->n_ctg] = s;
    g->ctg_len[g->n_ctg] = 0;
    g->n_ctg++;
    return 0;
}

static int add_gap(ref_gaps_t *g, int32_t ctg, int64_t beg, int64_t end) {
    if (g->n == g->m) {
        int64_t m = g->m ? 2 * g->m : 1024;
        int32_t *c = (int32_t *)realloc(g->ctg, (size_t)m * sizeof(int32_t));
        if (!c) return -3;
        g->ctg = c;
        int64_t *b = (int64_t *)realloc(g->beg, (size_t)m * sizeof(int64_t));
        if (!b) return -3;
        g->beg = b;
        int64_t *e = (int64_t *)realloc(g->end, (size_t)m * sizeof(int64_t));
        if (!e) return -3;
        g->end = e;
        g->m = m;
    }
    g->ctg[g->n] = ctg;
    g->beg[g->n] = beg;
    g->end[g->n] = end;
    g->n++;
    return 0;
}

int ref_gaps_scan(const char *fasta, int64_t min_len, ref_gaps_t *g) {
    BGZF *fp = bgzf_open(fasta, "r");
    if (!fp) return -1;
    unsigned char *buf = (unsigned char *)malloc(BUF_SIZE);
    char *name = NULL;
    size_t name_len = 0, name_cap = 0;
    if (!buf) { bgzf_close(fp); return -3; }
    if (min_len < 1) min_len = 1;

    /* state: 0 = sequence, 1 = reading the contig name, 2 = rest of a header line */
    int state = 0, at_line_start = 1, ret = 0;
    int32_t ctg = -1;
    int64_t pos = 0, run = -1;            /* run = start of the current N run, -1 if none */
    for (;;) {
        ssize_t n = bgzf_read(fp, buf, BUF_SIZE);
        if (n < 0) { ret = -2; break; }
        if (n == 0) break;
        for (ssize_t i = 0; i < n; i++) {
            unsigned char c = buf[i];
            if (state == 0) {
                if (c == '>' && at_line_start) {
                    if (run >= 0 && pos - run >= min_len && (ret = add_gap(g, ctg, run, pos)) != 0) goto done;
                    if (ctg >= 0) g->ctg_len[ctg] = pos;
                    run = -1;
                    pos = 0;
                    state = 1;
                    name_len = 0;
                    at_line_start = 0;
                    continue;
                }
                if (c == '\n') { at_line_start = 1; continue; }
                at_line_start = 0;
                if (c == '\r' || c == ' ' || c == '\t') continue;
                if (ctg < 0) { ret = -2; goto done; }          /* sequence before the first header */
                if (c == 'N' || c == 'n') {
                    if (run < 0) run = pos;
                } else if (run >= 0) {
                    if (pos - run >= min_len && (ret = add_gap(g, ctg, run, pos)) != 0) goto done;
                    run = -1;
                }
                pos++;
            } else if (state == 1) {
                if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
                    if ((ret = add_ctg(g, name ? name : "", name_len)) != 0) goto done;
                    ctg = g->n_ctg - 1;
                    state = (c == '\n') ? 0 : 2;
                    at_line_start = (c == '\n');
                    continue;
                }
                if (name_len + 1 >= name_cap) {
                    size_t cap = name_cap ? 2 * name_cap : 256;
                    char *t = (char *)realloc(name, cap);
                    if (!t) { ret = -3; goto done; }
                    name = t;
                    name_cap = cap;
                }
                name[name_len++] = (char)c;
            } else if (c == '\n') {                              /* end of the header line */
                state = 0;
                at_line_start = 1;
            }
        }
    }
    if (ret == 0) {
        if (state == 1 && (ret = add_ctg(g, name ? name : "", name_len)) == 0) ctg = g->n_ctg - 1;  /* header at EOF */
        if (ret == 0 && run >= 0 && pos - run >= min_len) ret = add_gap(g, ctg, run, pos);
        if (ret == 0 && ctg >= 0) g->ctg_len[ctg] = pos;
    }
done:
    free(name);
    free(buf);
    bgzf_close(fp);
    return ret;
}

void ref_gaps_destroy(ref_gaps_t *g) {
    for (int32_t i = 0; i < g->n_ctg; i++) free(g->ctg_name[i]);
    free(g->ctg_name);
    free(g->ctg_len);
    free(g->ctg);
    free(g->beg);
    free(g->end);
    memset(g, 0, sizeof(*g));
}
