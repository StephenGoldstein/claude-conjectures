/*
 * Fast streaming FASTA scanner for Conjecture #312 plankton RNA segments
 * and dinoflagellate spliced-leader (SL) control mRNAs.
 *
 * Reads FASTA from stdin (e.g. `zstdcat run.contigs.fa.zst | ./scan_segments ...`).
 * Checks both forward and reverse-complement strands, orients hits to sense (5'->3').
 *
 * Usage:
 *   scan_segments [options]
 *     --min-len N          minimum contig length (default 300)
 *     --run TAG            run accession tag to prepend to output headers
 *     --out-seg PATH       FASTA output for candidate segments (3'-motif hits, oriented 5'->3')
 *     --out-sl PATH        FASTA output for SL-bearing contigs without 3'-motif (control pool)
 *     --max-sl N           max SL-control contigs to emit (default 50000)
 *     --min-g N            minimum trailing G count right after CTTGAG (default 2)
 *     --end-win N          window from 3' end to search for CTTGAG+G{min_g} (default 45)
 *     --start-win N        window from 5' end to search for CTCAAG (default 45)
 *     --motif3 STR         override 3' hexamer (default CTTGAG)
 *     --motif5 STR         override 5' hexamer (default CTCAAG)
 *     --tsv PATH           optional TSV metadata output for all candidate segments
 */

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char DINO_SL[] = "TCCGTAGCCATTTTGGCTCAAG"; /* 22 nt */
static const int DINO_SL_LEN = 22;

static inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static void revcomp(const char *src, char *dst, size_t len) {
    for (size_t i = 0; i < len; i++) {
        dst[i] = comp_base(src[len - 1 - i]);
    }
    dst[len] = '\0';
}

/* Parse ka:f:<float> from Logan header if present, else -1.0 */
static double parse_ka(const char *hdr) {
    const char *p = strstr(hdr, "ka:f:");
    if (!p) return -1.0;
    return strtod(p + 5, NULL);
}

/* Search for motif3 + >=min_g G's within the last end_win bases of seq[0..len-1].
 * Returns position of motif3 start (0-based), or -1 if not found.
 * Sets *g_run to exact number of consecutive Gs immediately after motif3,
 * and *tail_after_g to remaining bases after the G-run.
 */
static int find_3prime_motif(const char *seq, size_t len, const char *motif3,
                             int mlen, int min_g, int end_win,
                             int *g_run_out, int *tail_after_g_out) {
    if ((int)len < mlen + min_g) return -1;
    int start = (int)len - end_win;
    if (start < 0) start = 0;
    int best_pos = -1;
    int best_g = -1;
    int best_tail = 9999;
    /* Search right-to-left to prefer the motif closest to the true 3' tip */
    for (int i = (int)len - mlen - min_g; i >= start; i--) {
        if (memcmp(seq + i, motif3, (size_t)mlen) == 0) {
            int g = 0;
            int p = i + mlen;
            while (p < (int)len && seq[p] == 'G') {
                g++;
                p++;
            }
            if (g >= min_g) {
                int tail = (int)len - p;
                /* Prefer match with tail <= 6 (true terminal) or largest g_run */
                if (best_pos < 0 || (tail <= 6 && best_tail > 6) ||
                    ((tail <= 6) == (best_tail <= 6) && g > best_g)) {
                    best_pos = i;
                    best_g = g;
                    best_tail = tail;
                }
            }
        }
    }
    if (best_pos >= 0) {
        *g_run_out = best_g;
        *tail_after_g_out = best_tail;
    }
    return best_pos;
}

/* Search for motif5 within the first start_win bases of seq[0..len-1].
 * Returns 0-based start of motif5, or -1 if not found.
 * Also computes how many bases upstream of motif5 match the dinoflagellate SL suffix.
 */
static int find_5prime_motif(const char *seq, size_t len, const char *motif5,
                             int mlen, int start_win, int *sl_up_match,
                             int *sl_up_avail) {
    int lim = start_win;
    if (lim > (int)len - mlen) lim = (int)len - mlen;
    for (int i = 0; i <= lim; i++) {
        if (memcmp(seq + i, motif5, (size_t)mlen) == 0) {
            /* Check upstream bases against DINO_SL[0..15] (16 nt before CTCAAG) */
            int avail = i;
            if (avail > DINO_SL_LEN - 6) avail = DINO_SL_LEN - 6;
            int match = 0;
            for (int k = 1; k <= avail; k++) {
                if (seq[i - k] == DINO_SL[DINO_SL_LEN - 6 - k]) {
                    match++;
                }
            }
            *sl_up_match = match;
            *sl_up_avail = i; /* total bases upstream of motif5 */
            return i;
        }
    }
    *sl_up_match = 0;
    *sl_up_avail = 0;
    return -1;
}

/* Check for strong dinoflagellate SL prefix (>=12 nt suffix of DINO_SL, i.e. ATTTTGGCTCAAG or TTGGCTCAAG)
 * within first 40 nt of seq. Returns position of CTCAAG or -1.
 */
static int find_strong_sl(const char *seq, size_t len, int start_win, int *match_len_out) {
    /* Look for "TTGGCTCAAG" (10 nt) or "TTTGGCTCAAG" (11 nt) within start_win */
    const char *needle = "TTGGCTCAAG";
    int nlen = 10;
    int lim = start_win;
    if (lim > (int)len - nlen) lim = (int)len - nlen;
    for (int i = 0; i <= lim; i++) {
        if (memcmp(seq + i, needle, (size_t)nlen) == 0) {
            int ctcaag_pos = i + 4;
            /* Count full contiguous match extending upstream from end of CTCAAG */
            int m = 10;
            int si = i - 1;
            int di = DINO_SL_LEN - 11;
            while (si >= 0 && di >= 0 && seq[si] == DINO_SL[di]) {
                m++;
                si--;
                di--;
            }
            *match_len_out = m;
            return ctcaag_pos;
        }
    }
    *match_len_out = 0;
    return -1;
}

static void calc_gc_and_ends(const char *seq, size_t len, double *gc_out,
                             char *head30, char *tail30) {
    size_t gc = 0, atgc = 0;
    for (size_t i = 0; i < len; i++) {
        char c = seq[i];
        if (c == 'G' || c == 'C') { gc++; atgc++; }
        else if (c == 'A' || c == 'T') { atgc++; }
    }
    *gc_out = atgc ? (double)gc / (double)atgc : 0.0;
    size_t h = len < 30 ? len : 30;
    memcpy(head30, seq, h);
    head30[h] = '\0';
    size_t t = len < 30 ? len : 30;
    memcpy(tail30, seq + (len - t), t);
    tail30[t] = '\0';
}

typedef struct {
    char *data;
    size_t len;
    size_t cap;
} StrBuf;

static void sb_init(StrBuf *sb, size_t cap) {
    sb->data = (char *)malloc(cap);
    sb->len = 0;
    sb->cap = cap;
    sb->data[0] = '\0';
}

static void sb_append_upper(StrBuf *sb, const char *s, size_t n) {
    if (sb->len + n + 1 > sb->cap) {
        while (sb->len + n + 1 > sb->cap) sb->cap *= 2;
        sb->data = (char *)realloc(sb->data, sb->cap);
    }
    for (size_t i = 0; i < n; i++) {
        unsigned char c = (unsigned char)s[i];
        if (c > ' ') {
            sb->data[sb->len++] = (char)toupper(c);
        }
    }
    sb->data[sb->len] = '\0';
}

static void process_record(
    const char *hdr, const char *seq, size_t len,
    char **rc_buf, size_t *rc_cap,
    int min_len, const char *run_tag,
    const char *motif5, const char *motif3,
    int min_g, int end_win, int start_win,
    FILE *f_seg, FILE *f_sl, FILE *f_tsv,
    long *n_total, long *n_ge_minlen,
    long *n_seg_both, long *n_seg_3only, long *n_sl_ctrl, long max_sl
) {
    (*n_total)++;
    if ((int)len < min_len) return;
    (*n_ge_minlen)++;

    if (len + 1 > *rc_cap) {
        *rc_cap = (len + 1) * 2;
        *rc_buf = (char *)realloc(*rc_buf, *rc_cap);
    }
    revcomp(seq, *rc_buf, len);

    int m5len = (int)strlen(motif5);
    int m3len = (int)strlen(motif3);

    /* Check forward strand for 3' motif */
    int f_g = 0, f_tail = 9999;
    int f_p3 = find_3prime_motif(seq, len, motif3, m3len, min_g, end_win, &f_g, &f_tail);
    int f_sl_m = 0, f_sl_a = 0;
    int f_p5 = find_5prime_motif(seq, len, motif5, m5len, start_win, &f_sl_m, &f_sl_a);

    /* Check reverse-complement strand for 3' motif */
    int r_g = 0, r_tail = 9999;
    int r_p3 = find_3prime_motif(*rc_buf, len, motif3, m3len, min_g, end_win, &r_g, &r_tail);
    int r_sl_m = 0, r_sl_a = 0;
    int r_p5 = find_5prime_motif(*rc_buf, len, motif5, m5len, start_win, &r_sl_m, &r_sl_a);

    /* Extract short contig id (first token of header) */
    char cid[256];
    size_t ci = 0;
    while (hdr[ci] && !isspace((unsigned char)hdr[ci]) && ci < sizeof(cid) - 1) {
        cid[ci] = hdr[ci];
        ci++;
    }
    cid[ci] = '\0';
    double ka = parse_ka(hdr);

    /* Decide if this contig is a 3'-motif segment hit (forward or rc) */
    int is_seg = 0;
    int strand = 0; /* +1 fwd, -1 rc */
    int p5 = -1, p3 = -1, g_run = 0, tail_after = 0, sl_m = 0, sl_a = 0;
    const char *orient_seq = NULL;

    if (f_p3 >= 0 && r_p3 < 0) {
        is_seg = 1; strand = +1;
    } else if (r_p3 >= 0 && f_p3 < 0) {
        is_seg = 1; strand = -1;
    } else if (f_p3 >= 0 && r_p3 >= 0) {
        /* Both strands matched — prefer one with 5' motif, then cleaner tail/longer G */
        is_seg = 1;
        if ((f_p5 >= 0) != (r_p5 >= 0)) strand = (f_p5 >= 0) ? +1 : -1;
        else if (f_tail != r_tail) strand = (f_tail < r_tail) ? +1 : -1;
        else strand = (f_g >= r_g) ? +1 : -1;
    }

    if (is_seg) {
        if (strand == +1) {
            orient_seq = seq; p5 = f_p5; p3 = f_p3; g_run = f_g;
            tail_after = f_tail; sl_m = f_sl_m; sl_a = f_sl_a;
        } else {
            orient_seq = *rc_buf; p5 = r_p5; p3 = r_p3; g_run = r_g;
            tail_after = r_tail; sl_m = r_sl_m; sl_a = r_sl_a;
        }
        if (p5 >= 0) (*n_seg_both)++;
        else (*n_seg_3only)++;

        double gc = 0.0;
        char h30[32], t30[32];
        calc_gc_and_ends(orient_seq, len, &gc, h30, t30);

        if (f_seg) {
            fprintf(f_seg, ">%s|%s strand=%c len=%zu ka=%.2f p5=%d p3=%d g_run=%d tail=%d sl_up=%d/%d gc=%.4f\n%s\n",
                    run_tag, cid, (strand == 1 ? '+' : '-'), len, ka,
                    p5, p3, g_run, tail_after, sl_m, sl_a, gc, orient_seq);
        }
        if (f_tsv) {
            fprintf(f_tsv, "%s\t%s\t%c\t%zu\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%s\t%s\n",
                    run_tag, cid, (strand == 1 ? '+' : '-'), len, ka,
                    p5, p3, g_run, tail_after, sl_m, sl_a, gc, h30, t30);
        }
        return;
    }

    /* Otherwise, check if it's a clean dinoflagellate SL-bearing control mRNA */
    if (f_sl && *n_sl_ctrl < max_sl) {
        int fm = 0, rm = 0;
        int fp = find_strong_sl(seq, len, start_win, &fm);
        int rp = find_strong_sl(*rc_buf, len, start_win, &rm);
        int cstrand = 0;
        int cp5 = -1, cmlen = 0;
        if (fp >= 0 && rp < 0) { cstrand = +1; cp5 = fp; cmlen = fm; orient_seq = seq; }
        else if (rp >= 0 && fp < 0) { cstrand = -1; cp5 = rp; cmlen = rm; orient_seq = *rc_buf; }
        else if (fp >= 0 && rp >= 0) {
            if (fm >= rm) { cstrand = +1; cp5 = fp; cmlen = fm; orient_seq = seq; }
            else { cstrand = -1; cp5 = rp; cmlen = rm; orient_seq = *rc_buf; }
        }
        if (cstrand != 0) {
            (*n_sl_ctrl)++;
            double gc = 0.0;
            char h30[32], t30[32];
            calc_gc_and_ends(orient_seq, len, &gc, h30, t30);
            fprintf(f_sl, ">%s|%s strand=%c len=%zu ka=%.2f sl_pos=%d sl_match=%d gc=%.4f\n%s\n",
                    run_tag, cid, (cstrand == 1 ? '+' : '-'), len, ka,
                    cp5, cmlen, gc, orient_seq);
        }
    }
}

int main(int argc, char **argv) {
    int min_len = 300;
    const char *run_tag = "RUN";
    const char *out_seg = NULL;
    const char *out_sl = NULL;
    const char *out_tsv = NULL;
    const char *motif5 = "CTCAAG";
    const char *motif3 = "CTTGAG";
    int min_g = 2;
    int end_win = 45;
    int start_win = 45;
    long max_sl = 50000;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--min-len") == 0 && i + 1 < argc) min_len = atoi(argv[++i]);
        else if (strcmp(argv[i], "--run") == 0 && i + 1 < argc) run_tag = argv[++i];
        else if (strcmp(argv[i], "--out-seg") == 0 && i + 1 < argc) out_seg = argv[++i];
        else if (strcmp(argv[i], "--out-sl") == 0 && i + 1 < argc) out_sl = argv[++i];
        else if (strcmp(argv[i], "--tsv") == 0 && i + 1 < argc) out_tsv = argv[++i];
        else if (strcmp(argv[i], "--motif5") == 0 && i + 1 < argc) motif5 = argv[++i];
        else if (strcmp(argv[i], "--motif3") == 0 && i + 1 < argc) motif3 = argv[++i];
        else if (strcmp(argv[i], "--min-g") == 0 && i + 1 < argc) min_g = atoi(argv[++i]);
        else if (strcmp(argv[i], "--end-win") == 0 && i + 1 < argc) end_win = atoi(argv[++i]);
        else if (strcmp(argv[i], "--start-win") == 0 && i + 1 < argc) start_win = atoi(argv[++i]);
        else if (strcmp(argv[i], "--max-sl") == 0 && i + 1 < argc) max_sl = atol(argv[++i]);
    }

    FILE *f_seg = out_seg ? fopen(out_seg, "w") : NULL;
    FILE *f_sl = out_sl ? fopen(out_sl, "w") : NULL;
    FILE *f_tsv = out_tsv ? fopen(out_tsv, "w") : NULL;
    if (f_tsv) {
        fprintf(f_tsv, "run\tcontig\tstrand\tlen\tka\tp5\tp3\tg_run\ttail_after_g\tsl_up_match\tsl_up_avail\tgc\thead30\ttail30\n");
    }

    StrBuf seq;
    sb_init(&seq, 65536);
    char hdr[4096];
    hdr[0] = '\0';
    int have_rec = 0;

    char *rc_buf = (char *)malloc(65536);
    size_t rc_cap = 65536;

    long n_total = 0, n_ge_minlen = 0, n_seg_both = 0, n_seg_3only = 0, n_sl_ctrl = 0;

    char *line = NULL;
    size_t lcap = 0;
    ssize_t llen;
    while ((llen = getline(&line, &lcap, stdin)) != -1) {
        if (llen > 0 && line[0] == '>') {
            if (have_rec) {
                process_record(hdr, seq.data, seq.len, &rc_buf, &rc_cap,
                               min_len, run_tag, motif5, motif3,
                               min_g, end_win, start_win,
                               f_seg, f_sl, f_tsv,
                               &n_total, &n_ge_minlen,
                               &n_seg_both, &n_seg_3only, &n_sl_ctrl, max_sl);
            }
            /* copy header without '>' and newline */
            while (llen > 0 && (line[llen - 1] == '\n' || line[llen - 1] == '\r')) llen--;
            size_t hlen = (size_t)(llen - 1);
            if (hlen >= sizeof(hdr)) hlen = sizeof(hdr) - 1;
            memcpy(hdr, line + 1, hlen);
            hdr[hlen] = '\0';
            seq.len = 0;
            seq.data[0] = '\0';
            have_rec = 1;
        } else if (have_rec) {
            sb_append_upper(&seq, line, (size_t)llen);
        }
    }
    if (have_rec) {
        process_record(hdr, seq.data, seq.len, &rc_buf, &rc_cap,
                       min_len, run_tag, motif5, motif3,
                       min_g, end_win, start_win,
                       f_seg, f_sl, f_tsv,
                       &n_total, &n_ge_minlen,
                       &n_seg_both, &n_seg_3only, &n_sl_ctrl, max_sl);
    }

    fprintf(stderr, "[%s] total=%ld ge_%d=%ld seg_both=%ld seg_3only=%ld seg_all=%ld sl_ctrl=%ld\n",
            run_tag, n_total, min_len, n_ge_minlen, n_seg_both, n_seg_3only,
            n_seg_both + n_seg_3only, n_sl_ctrl);

    if (f_seg) fclose(f_seg);
    if (f_sl) fclose(f_sl);
    if (f_tsv) fclose(f_tsv);
    free(line);
    free(seq.data);
    free(rc_buf);
    return 0;
}
