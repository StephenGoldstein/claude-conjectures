/*
 * strand_map.c — Ultra-fast k-mer seeded, ungapped stranded paired-end FASTQ mapper
 * with 5' spliced-leader (SL) and 3' terminal (poly-G / poly-A) forensics.
 *
 * Compile: clang -O3 -march=native -o strand_map strand_map.c -lz
 *
 * Usage:
 *   strand_map --ref targets.fa --r1 R1.fq.gz [--r2 R2.fq.gz] --out stats.tsv
 *              [--ends ends.tsv] [--max-reads N] [--max-mm 0.10] [--min-ov 45]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>

#define KMER_K 15
#define KMER_MASK (((uint64_t)1 << (2 * KMER_K)) - 1)
#define MAX_KMER_OCC 128
#define MAX_READ_LEN 2048
#define MAX_CANDS 32
#define HASH_BITS 24
#define HASH_SIZE (1u << HASH_BITS)
#define HASH_MASK (HASH_SIZE - 1u)

/* Dinoflagellate 22-nt spliced leader: TCCGTAGCCATTTTGGCTCAAG */
static const char SL_PREFIX[] = "TCCGTAGCCATTTTGG"; /* 16 nt immediately upstream of CTCAAG */
static const int SL_PREFIX_LEN = 16;

static uint8_t BASE2INT[256];
static char COMP_BASE[256];

static void init_tables(void) {
    memset(BASE2INT, 4, sizeof(BASE2INT));
    BASE2INT['A'] = BASE2INT['a'] = 0;
    BASE2INT['C'] = BASE2INT['c'] = 1;
    BASE2INT['G'] = BASE2INT['g'] = 2;
    BASE2INT['T'] = BASE2INT['t'] = 3;
    for (int i = 0; i < 256; i++) COMP_BASE[i] = 'N';
    COMP_BASE['A'] = COMP_BASE['a'] = 'T';
    COMP_BASE['C'] = COMP_BASE['c'] = 'G';
    COMP_BASE['G'] = COMP_BASE['g'] = 'C';
    COMP_BASE['T'] = COMP_BASE['t'] = 'A';
    COMP_BASE['N'] = COMP_BASE['n'] = 'N';
}

static inline uint32_t hash64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return (uint32_t)(x & HASH_MASK);
}

typedef struct {
    char *name;
    char *seq;
    int len;
    int pos5; /* position of CTCAAG in first 60 bp, or -1 */
    int pos3; /* position of CTTGAG in last 60 bp, or -1 */
    /* Counts */
    uint64_t r1_fwd, r1_rev, r2_fwd, r2_rev;
    uint64_t frag_rf, frag_fr, frag_ambig;
    uint64_t uniq_rf, uniq_fr;
    /* 5' end forensics (RF = R1_rev/R2_fwd, FR = R1_fwd/R2_rev) */
    uint64_t end5_rf_sl, end5_rf_ctcaag, end5_rf_other;
    uint64_t end5_fr_sl, end5_fr_ctcaag, end5_fr_other;
    /* 5' end specifically where physical read 5' start (pos 0) lands near CTCAAG */
    uint64_t end5_rf_r2start_sl, end5_rf_r2start_ctcaag;
    uint64_t end5_fr_r1start_sl, end5_fr_r1start_ctcaag;
    /* 3' end forensics */
    uint64_t end3_rf_polyg, end3_rf_polya, end3_rf_polyg_polya, end3_rf_clean;
    uint64_t end3_fr_polyg, end3_fr_polya, end3_fr_polyg_polya, end3_fr_clean;
    /* Antisense read starting right at 3' end (R2_rev read pos 0 near CTTGAG+polyG, or R1_fwd) */
    uint64_t end3_fr_start_at_3end, end3_fr_start_polyu;
    uint64_t end3_rf_slrc, end3_fr_slrc; /* extends past CTTGAG into CCAAA... (rc of SL) */
    /* Any read anywhere on target carrying a >=8 bp soft-clipped polyA tail */
    uint64_t any_polya_rf, any_polya_fr;
    /* 10-bin position profile */
    uint64_t bins_rf[10], bins_fr[10];
} Target;

typedef struct {
    uint64_t kmer;
    uint32_t offset;
    uint32_t count;
} KmerSlot;

typedef struct {
    uint32_t tid;
    uint32_t pos;
} KmerHit;

static Target *targets = NULL;
static int n_targets = 0, cap_targets = 0;

static KmerSlot *htable = NULL;
static KmerHit *hits = NULL;
static uint64_t n_hits = 0;

static int find_motif_first(const char *seq, int len, const char *m, int max_end) {
    int mlen = (int)strlen(m);
    int lim = max_end < len - mlen + 1 ? max_end : len - mlen + 1;
    for (int i = 0; i < lim; i++) {
        if (memcmp(seq + i, m, mlen) == 0) return i;
    }
    return -1;
}

static int find_motif_last(const char *seq, int len, const char *m, int min_start) {
    int mlen = (int)strlen(m);
    int start = min_start > 0 ? min_start : 0;
    for (int i = len - mlen; i >= start; i--) {
        if (memcmp(seq + i, m, mlen) == 0) return i;
    }
    return -1;
}

static void load_fasta(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open ref %s\n", path); exit(1); }
    char line[65536];
    char *buf = NULL;
    int blen = 0, bcap = 0;
    char cur_name[512] = "";

    auto_flush:;
    while (fgets(line, sizeof(line), fp)) {
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = '\0';
        if (line[0] == '>') {
            if (cur_name[0] && blen > 0) {
                if (n_targets == cap_targets) {
                    cap_targets = cap_targets ? cap_targets * 2 : 1024;
                    targets = (Target *)realloc(targets, (size_t)cap_targets * sizeof(Target));
                }
                Target *t = &targets[n_targets++];
                memset(t, 0, sizeof(Target));
                t->name = strdup(cur_name);
                t->seq = (char *)malloc((size_t)blen + 1);
                memcpy(t->seq, buf, (size_t)blen);
                t->seq[blen] = '\0';
                t->len = blen;
                t->pos5 = find_motif_first(t->seq, t->len, "CTCAAG", 60);
                t->pos3 = find_motif_last(t->seq, t->len, "CTTGAG", t->len - 60);
            }
            /* Extract first token after '>' */
            char *p = line + 1;
            int ni = 0;
            while (*p && !isspace((unsigned char)*p) && ni < 500) cur_name[ni++] = *p++;
            cur_name[ni] = '\0';
            blen = 0;
        } else {
            if (blen + (int)l + 1 > bcap) {
                bcap = (blen + (int)l + 1) * 2;
                buf = (char *)realloc(buf, (size_t)bcap);
            }
            for (size_t i = 0; i < l; i++) {
                buf[blen++] = (char)toupper((unsigned char)line[i]);
            }
        }
    }
    if (cur_name[0] && blen > 0) {
        if (n_targets == cap_targets) {
            cap_targets = cap_targets ? cap_targets * 2 : 1024;
            targets = (Target *)realloc(targets, (size_t)cap_targets * sizeof(Target));
        }
        Target *t = &targets[n_targets++];
        memset(t, 0, sizeof(Target));
        t->name = strdup(cur_name);
        t->seq = (char *)malloc((size_t)blen + 1);
        memcpy(t->seq, buf, (size_t)blen);
        t->seq[blen] = '\0';
        t->len = blen;
        t->pos5 = find_motif_first(t->seq, t->len, "CTCAAG", 60);
        t->pos3 = find_motif_last(t->seq, t->len, "CTTGAG", t->len - 60);
    }
    free(buf);
    fclose(fp);
    (void)&&auto_flush;
}

static void build_index(void) {
    htable = (KmerSlot *)calloc(HASH_SIZE, sizeof(KmerSlot));
    if (!htable) { fprintf(stderr, "OOM htable\n"); exit(1); }

    /* Pass 1: count occurrences */
    for (int tid = 0; tid < n_targets; tid++) {
        const char *s = targets[tid].seq;
        int len = targets[tid].len;
        uint64_t kmer = 0;
        int valid = 0;
        for (int i = 0; i < len; i++) {
            uint8_t b = BASE2INT[(unsigned char)s[i]];
            if (b > 3) { valid = 0; kmer = 0; continue; }
            kmer = ((kmer << 2) | b) & KMER_MASK;
            valid++;
            if (valid >= KMER_K) {
                uint64_t key = kmer + 1ULL; /* 0 means empty */
                uint32_t h = hash64(key);
                while (htable[h].kmer != 0 && htable[h].kmer != key) {
                    h = (h + 1u) & HASH_MASK;
                }
                if (htable[h].kmer == 0) htable[h].kmer = key;
                if (htable[h].count < MAX_KMER_OCC + 1) htable[h].count++;
            }
        }
    }

    /* Prefix sum for offsets (skipping over-represented k-mers > MAX_KMER_OCC) */
    uint64_t total = 0;
    uint64_t distinct = 0, skipped = 0;
    for (uint32_t h = 0; h < HASH_SIZE; h++) {
        if (htable[h].kmer != 0) {
            distinct++;
            if (htable[h].count <= MAX_KMER_OCC) {
                htable[h].offset = (uint32_t)total;
                total += htable[h].count;
                htable[h].count = 0; /* reuse as write cursor */
            } else {
                htable[h].offset = UINT32_MAX;
                skipped++;
            }
        }
    }
    n_hits = total;
    hits = (KmerHit *)malloc((size_t)(n_hits + 1) * sizeof(KmerHit));
    if (!hits) { fprintf(stderr, "OOM hits\n"); exit(1); }

    /* Pass 2: fill hits */
    for (int tid = 0; tid < n_targets; tid++) {
        const char *s = targets[tid].seq;
        int len = targets[tid].len;
        uint64_t kmer = 0;
        int valid = 0;
        for (int i = 0; i < len; i++) {
            uint8_t b = BASE2INT[(unsigned char)s[i]];
            if (b > 3) { valid = 0; kmer = 0; continue; }
            kmer = ((kmer << 2) | b) & KMER_MASK;
            valid++;
            if (valid >= KMER_K) {
                uint64_t key = kmer + 1ULL;
                uint32_t h = hash64(key);
                while (htable[h].kmer != key) h = (h + 1u) & HASH_MASK;
                if (htable[h].offset != UINT32_MAX) {
                    uint32_t idx = htable[h].offset + htable[h].count++;
                    hits[idx].tid = (uint32_t)tid;
                    hits[idx].pos = (uint32_t)(i - KMER_K + 1);
                }
            }
        }
    }
    fprintf(stderr, "[index] %d targets, %llu distinct %d-mers (%llu high-freq skipped), %llu hits\n",
            n_targets, (unsigned long long)distinct, KMER_K, (unsigned long long)skipped, (unsigned long long)n_hits);
}

typedef struct {
    int tid;
    int aln_start; /* target coordinate corresponding to read_oriented[0] */
    int is_rc;
    int matches;
    int mismatches;
    int ov_len;
    int multi;
} Aln;

static void revcomp(const char *src, char *dst, int len) {
    for (int i = 0; i < len; i++) dst[i] = COMP_BASE[(unsigned char)src[len - 1 - i]];
    dst[len] = '\0';
}

static int map_one_read(const char *seq, const char *rc_seq, int rlen,
                        double max_mm_rate, int min_ov, Aln *best_out) {
    typedef struct { int tid; int start; int is_rc; } Cand;
    Cand cands[MAX_CANDS];
    int nc = 0;

    int stride = rlen >= 120 ? 9 : (rlen >= 80 ? 7 : 6);
    for (int dir = 0; dir < 2; dir++) {
        const char *q = dir == 0 ? seq : rc_seq;
        for (int p = 0; p + KMER_K <= rlen; p += stride) {
            uint64_t kmer = 0;
            int ok = 1;
            for (int j = 0; j < KMER_K; j++) {
                uint8_t b = BASE2INT[(unsigned char)q[p + j]];
                if (b > 3) { ok = 0; break; }
                kmer = (kmer << 2) | b;
            }
            if (!ok) continue;
            uint64_t key = kmer + 1ULL;
            uint32_t h = hash64(key);
            while (htable[h].kmer != 0 && htable[h].kmer != key) h = (h + 1u) & HASH_MASK;
            if (htable[h].kmer == key && htable[h].offset != UINT32_MAX) {
                uint32_t off = htable[h].offset;
                uint32_t cnt = htable[h].count;
                for (uint32_t c = 0; c < cnt; c++) {
                    int tid = (int)hits[off + c].tid;
                    int st = (int)hits[off + c].pos - p;
                    int dup = 0;
                    for (int k = 0; k < nc; k++) {
                        if (cands[k].tid == tid && cands[k].start == st && cands[k].is_rc == dir) {
                            dup = 1; break;
                        }
                    }
                    if (!dup && nc < MAX_CANDS) {
                        cands[nc].tid = tid;
                        cands[nc].start = st;
                        cands[nc].is_rc = dir;
                        nc++;
                    }
                }
            }
        }
    }
    if (nc == 0) return 0;

    int best_score = -1000000;
    int second_score = -1000000;
    Aln best;
    memset(&best, 0, sizeof(best));
    int found = 0;

    for (int k = 0; k < nc; k++) {
        int tid = cands[k].tid;
        int st = cands[k].start;
        int dir = cands[k].is_rc;
        const char *q = dir == 0 ? seq : rc_seq;
        const char *ref = targets[tid].seq;
        int tlen = targets[tid].len;

        int ov_s = st > 0 ? st : 0;
        int ov_e = (st + rlen) < tlen ? (st + rlen) : tlen;
        int ov = ov_e - ov_s;
        if (ov < min_ov) continue;

        /* Trim soft-clipped mismatched ends (e.g. polyA tail or adapter or SL overhang)
           by finding best-scoring local ungapped interval within [ov_s, ov_e) */
        int cur = 0, max_s = 0, cur_l = ov_s, best_l = ov_s, best_r = ov_s;
        for (int pos = ov_s; pos < ov_e; pos++) {
            char rb = ref[pos];
            char qb = q[pos - st];
            int sc = 0;
            if (qb == 'N' || rb == 'N') sc = 0;
            else if (qb == rb) sc = 1;
            else sc = -3;
            if (cur + sc <= 0) {
                cur = 0;
                cur_l = pos + 1;
            } else {
                cur += sc;
                if (cur > max_s) {
                    max_s = cur;
                    best_l = cur_l;
                    best_r = pos + 1;
                }
            }
        }
        int matched = 0, mm = 0;
        for (int pos = best_l; pos < best_r; pos++) {
            char rb = ref[pos];
            char qb = q[pos - st];
            if (qb == 'N' || rb == 'N') continue;
            if (qb == rb) matched++; else mm++;
        }
        int non_n = matched + mm;
        if (non_n < min_ov) continue;
        if ((double)mm / (double)non_n > max_mm_rate) continue;

        int score = matched - 4 * mm;
        if (!found || score > best_score) {
            if (found) second_score = best_score;
            best_score = score;
            best.tid = tid;
            best.aln_start = st;
            best.is_rc = dir;
            best.matches = matched;
            best.mismatches = mm;
            best.ov_len = non_n;
            best.multi = 0;
            found = 1;
        } else if (score > second_score) {
            second_score = score;
        }
    }
    if (!found) return 0;
    if (second_score >= best_score - 2) best.multi = 1;
    *best_out = best;
    return 1;
}

static int check_sl_match(const char *up, int up_len) {
    /* Compare the rightmost min(up_len, SL_PREFIX_LEN) bases of `up` against suffix of SL_PREFIX */
    int cmp = up_len < SL_PREFIX_LEN ? up_len : SL_PREFIX_LEN;
    if (cmp < 4) return 0;
    int mm = 0;
    for (int i = 0; i < cmp; i++) {
        char a = up[up_len - cmp + i];
        char b = SL_PREFIX[SL_PREFIX_LEN - cmp + i];
        if (a != b) mm++;
    }
    int max_mm = cmp >= 10 ? 2 : (cmp >= 6 ? 1 : 0);
    return mm <= max_mm;
}

static int has_run(const char *s, int len, char base, int min_run) {
    int run = 0;
    for (int i = 0; i < len; i++) {
        if (s[i] == base) {
            if (++run >= min_run) return 1;
        } else {
            run = 0;
        }
    }
    return 0;
}

static int ends_dump_count = 0;
static const int MAX_ENDS_DUMP = 6000;

static void analyze_read_ends(const Aln *a, const char *q_sense, int rlen,
                              int mate, int is_rf, FILE *ends_fp) {
    Target *t = &targets[a->tid];
    int st = a->aln_start;
    int en = st + rlen;

    /* Bin coverage (midpoint of aligned read on target) */
    int mid = st + rlen / 2;
    if (mid < 0) mid = 0;
    if (mid >= t->len) mid = t->len - 1;
    int bin = (int)((long long)mid * 10 / t->len);
    if (bin < 0) bin = 0;
    if (bin > 9) bin = 9;
    if (is_rf) t->bins_rf[bin]++; else t->bins_fr[bin]++;

    /* Check for soft-clipped poly(A) tail anywhere at the 3' end of q_sense (>=8 A's in last 15 bp,
       NOT encoded in the reference at that position) */
    if (rlen >= 20) {
        int a_run = 0, max_a = 0;
        for (int i = rlen - 15; i < rlen; i++) {
            if (q_sense[i] == 'A') { if (++a_run > max_a) max_a = a_run; }
            else a_run = 0;
        }
        if (max_a >= 8) {
            /* Verify it's not matching A's in the reference */
            int ref_a = 0;
            for (int i = rlen - 15; i < rlen; i++) {
                int rp = st + i;
                if (rp >= 0 && rp < t->len && t->seq[rp] == 'A') ref_a++;
            }
            if (ref_a < 6) {
                if (is_rf) t->any_polya_rf++; else t->any_polya_fr++;
                if (ends_fp && ends_dump_count < MAX_ENDS_DUMP) {
                    ends_dump_count++;
                    int s0 = rlen > 40 ? rlen - 40 : 0;
                    fprintf(ends_fp, "%s\tR%d\t%s\t%d\t%d\t%d\t%d\t%d\tPOLYA_SOFTCLIP\t%.*s\n",
                            t->name, mate, is_rf ? "RF" : "FR", a->is_rc, st, en, rlen, a->mismatches,
                            rlen - s0, q_sense + s0);
                }
            }
        }
    }

    /* 5' END FORENSICS (around pos5 = CTCAAG) */
    if (t->pos5 >= 0 && st <= t->pos5 + 3 && en >= t->pos5 + 20) {
        int up_len = t->pos5 - st; /* bases in q_sense upstream of CTCAAG */
        int cls = 0; /* 1=SL, 2=stops_at_CTCAAG, 3=other_up */
        if (up_len >= 4) {
            if (check_sl_match(q_sense, up_len)) cls = 1;
            else cls = 3;
        } else if (up_len >= -3 && up_len <= 3) {
            cls = 2;
        }
        if (cls > 0) {
            if (is_rf) {
                if (cls == 1) t->end5_rf_sl++;
                else if (cls == 2) t->end5_rf_ctcaag++;
                else t->end5_rf_other++;
                /* Physical 5' end of sense RNA = R2_fwd (mate==2, is_rc==0) */
                if (mate == 2 && a->is_rc == 0) {
                    if (cls == 1) t->end5_rf_r2start_sl++;
                    else if (cls == 2) t->end5_rf_r2start_ctcaag++;
                }
            } else {
                if (cls == 1) t->end5_fr_sl++;
                else if (cls == 2) t->end5_fr_ctcaag++;
                else t->end5_fr_other++;
                /* Physical 3' end of antisense RNA = R1_fwd (mate==1, is_rc==0) */
                if (mate == 1 && a->is_rc == 0) {
                    if (cls == 1) t->end5_fr_r1start_sl++;
                    else if (cls == 2) t->end5_fr_r1start_ctcaag++;
                }
            }
            if (ends_fp && ends_dump_count < MAX_ENDS_DUMP) {
                ends_dump_count++;
                int show = rlen < 45 ? rlen : 45;
                const char *tag = cls == 1 ? "5END_SL" : (cls == 2 ? "5END_CTCAAG" : "5END_OTHER");
                fprintf(ends_fp, "%s\tR%d\t%s\t%d\t%d\t%d\t%d\t%d\t%s\t%.*s\n",
                        t->name, mate, is_rf ? "RF" : "FR", a->is_rc, st, en, rlen, a->mismatches,
                        tag, show, q_sense);
            }
        }
    }

    /* 3' END FORENSICS (around pos3 = CTTGAG) */
    if (t->pos3 >= 0 && st <= t->pos3 - 15 && en >= t->pos3 + 6) {
        int q_pos3 = t->pos3 - st; /* index in q_sense where CTTGAG starts */
        int tail_len = rlen - (q_pos3 + 6);
        const char *tail = q_sense + q_pos3 + 6;
        /* Count leading G's immediately after CTTGAG */
        int g_lead = 0;
        while (g_lead < tail_len && tail[g_lead] == 'G') g_lead++;
        int has_polyg = (g_lead >= 3);
        int has_polya = has_run(tail, tail_len, 'A', 6);
        int has_slrc = (tail_len >= 5 && memcmp(tail, "CCAAA", 5) == 0);

        if (is_rf) {
            if (has_slrc) t->end3_rf_slrc++;
            if (has_polyg && has_polya) t->end3_rf_polyg_polya++;
            else if (has_polyg) t->end3_rf_polyg++;
            else if (has_polya) t->end3_rf_polya++;
            else t->end3_rf_clean++;
        } else {
            if (has_slrc) t->end3_fr_slrc++;
            if (has_polyg && has_polya) t->end3_fr_polyg_polya++;
            else if (has_polyg) t->end3_fr_polyg++;
            else if (has_polya) t->end3_fr_polya++;
            else t->end3_fr_clean++;
            /* Check if antisense physical 5' start (R2_rev: mate==2, is_rc==1) starts right at 3' end */
            if (mate == 2 && a->is_rc == 1) {
                t->end3_fr_start_at_3end++;
                if (has_polya) t->end3_fr_start_polyu++;
            }
        }
        if (ends_fp && ends_dump_count < MAX_ENDS_DUMP) {
            ends_dump_count++;
            int s0 = q_pos3 - 10;
            if (s0 < 0) s0 = 0;
            const char *tag = (has_polyg && has_polya) ? "3END_POLYG_POLYA" :
                              (has_polyg ? "3END_POLYG" : (has_polya ? "3END_POLYA" : "3END_CLEAN"));
            fprintf(ends_fp, "%s\tR%d\t%s\t%d\t%d\t%d\t%d\t%d\t%s\t%.*s\n",
                    t->name, mate, is_rf ? "RF" : "FR", a->is_rc, st, en, rlen, a->mismatches,
                    tag, rlen - s0, q_sense + s0);
        }
    }
}

static int read_fastq_rec(gzFile gz, char *seq, int *rlen) {
    char buf[MAX_READ_LEN + 64];
    if (!gzgets(gz, buf, sizeof(buf))) return 0; /* @header */
    if (buf[0] != '@') return 0;
    if (!gzgets(gz, seq, MAX_READ_LEN)) return 0; /* seq */
    int l = (int)strlen(seq);
    while (l > 0 && (seq[l-1] == '\n' || seq[l-1] == '\r')) seq[--l] = '\0';
    if (!gzgets(gz, buf, sizeof(buf))) return 0; /* + */
    if (!gzgets(gz, buf, sizeof(buf))) return 0; /* qual */
    /* Make sure qual wasn't truncated at EOF */
    int ql = (int)strlen(buf);
    while (ql > 0 && (buf[ql-1] == '\n' || buf[ql-1] == '\r')) buf[--ql] = '\0';
    if (ql < l) return 0;
    *rlen = l;
    return 1;
}

int main(int argc, char **argv) {
    const char *ref_path = NULL, *r1_path = NULL, *r2_path = NULL;
    const char *out_path = NULL, *ends_path = NULL;
    uint64_t max_reads = 0;
    double max_mm = 0.10;
    int min_ov = 45;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref_path = argv[++i];
        else if (!strcmp(argv[i], "--r1") && i + 1 < argc) r1_path = argv[++i];
        else if (!strcmp(argv[i], "--r2") && i + 1 < argc) r2_path = argv[++i];
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) out_path = argv[++i];
        else if (!strcmp(argv[i], "--ends") && i + 1 < argc) ends_path = argv[++i];
        else if (!strcmp(argv[i], "--max-reads") && i + 1 < argc) max_reads = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--max-mm") && i + 1 < argc) max_mm = atof(argv[++i]);
        else if (!strcmp(argv[i], "--min-ov") && i + 1 < argc) min_ov = atoi(argv[++i]);
    }
    if (!ref_path || !r1_path || !out_path) {
        fprintf(stderr, "Usage: strand_map --ref <fa> --r1 <fq.gz> [--r2 <fq.gz|NONE>] --out <tsv> [--ends <tsv>] [--max-reads N] [--max-mm 0.10] [--min-ov 45]\n");
        return 1;
    }

    init_tables();
    load_fasta(ref_path);
    build_index();

    gzFile gz1 = gzopen(r1_path, "rb");
    if (!gz1) { fprintf(stderr, "Cannot open %s\n", r1_path); return 1; }
    gzbuffer(gz1, 1 << 20);

    int has_r2 = (r2_path && strcmp(r2_path, "NONE") != 0);
    gzFile gz2 = NULL;
    if (has_r2) {
        gz2 = gzopen(r2_path, "rb");
        if (!gz2) { fprintf(stderr, "Cannot open %s\n", r2_path); return 1; }
        gzbuffer(gz2, 1 << 20);
    }

    FILE *ends_fp = NULL;
    if (ends_path) {
        ends_fp = fopen(ends_path, "w");
        if (ends_fp) fprintf(ends_fp, "target\tmate\torient\tis_rc\taln_start\taln_end\tread_len\tmm\ttag\tseq_sense\n");
    }

    char s1[MAX_READ_LEN], rc1[MAX_READ_LEN];
    char s2[MAX_READ_LEN], rc2[MAX_READ_LEN];
    int l1 = 0, l2 = 0;
    uint64_t n_pairs = 0, n_mapped_frags = 0;

    while (1) {
        if (max_reads && n_pairs >= max_reads) break;
        if (!read_fastq_rec(gz1, s1, &l1)) break;
        if (has_r2) {
            if (!read_fastq_rec(gz2, s2, &l2)) break;
        }
        n_pairs++;

        revcomp(s1, rc1, l1);
        Aln a1, a2;
        int m1 = map_one_read(s1, rc1, l1, max_mm, min_ov, &a1);
        int m2 = 0;
        if (has_r2) {
            revcomp(s2, rc2, l2);
            m2 = map_one_read(s2, rc2, l2, max_mm, min_ov, &a2);
        }
        if (!m1 && !m2) continue;
        n_mapped_frags++;

        if (m1) {
            Target *t = &targets[a1.tid];
            if (a1.is_rc) t->r1_rev++; else t->r1_fwd++;
            int is_rf = (a1.is_rc == 1);
            analyze_read_ends(&a1, a1.is_rc ? rc1 : s1, l1, 1, is_rf, ends_fp);
        }
        if (m2) {
            Target *t = &targets[a2.tid];
            if (a2.is_rc) t->r2_rev++; else t->r2_fwd++;
            int is_rf = (a2.is_rc == 0);
            analyze_read_ends(&a2, a2.is_rc ? rc2 : s2, l2, 2, is_rf, ends_fp);
        }

        /* Fragment-level strand assignment */
        if (m1 && m2 && a1.tid == a2.tid) {
            Target *t = &targets[a1.tid];
            int rf1 = (a1.is_rc == 1), rf2 = (a2.is_rc == 0);
            if (rf1 && rf2) {
                t->frag_rf++;
                if (!a1.multi && !a2.multi) t->uniq_rf++;
            } else if (!rf1 && !rf2) {
                t->frag_fr++;
                if (!a1.multi && !a2.multi) t->uniq_fr++;
            } else {
                t->frag_ambig++;
            }
        } else if (m1) {
            Target *t = &targets[a1.tid];
            if (a1.is_rc == 1) { t->frag_rf++; if (!a1.multi) t->uniq_rf++; }
            else { t->frag_fr++; if (!a1.multi) t->uniq_fr++; }
        } else if (m2) {
            Target *t = &targets[a2.tid];
            if (a2.is_rc == 0) { t->frag_rf++; if (!a2.multi) t->uniq_rf++; }
            else { t->frag_fr++; if (!a2.multi) t->uniq_fr++; }
        }
    }

    gzclose(gz1);
    if (gz2) gzclose(gz2);
    if (ends_fp) fclose(ends_fp);

    FILE *out = fopen(out_path, "w");
    if (!out) { fprintf(stderr, "Cannot open out %s\n", out_path); return 1; }
    fprintf(out, "target\tlen\tpos5\tpos3\tr1_fwd\tr1_rev\tr2_fwd\tr2_rev\tfrag_rf\tfrag_fr\tfrag_ambig\tuniq_rf\tuniq_fr\t"
                 "end5_rf_sl\tend5_rf_ctcaag\tend5_rf_other\tend5_fr_sl\tend5_fr_ctcaag\tend5_fr_other\t"
                 "end5_rf_r2_sl\tend5_rf_r2_ctcaag\tend5_fr_r1_sl\tend5_fr_r1_ctcaag\t"
                 "end3_rf_polyg\tend3_rf_polya\tend3_rf_polyg_polya\tend3_rf_clean\t"
                 "end3_fr_polyg\tend3_fr_polya\tend3_fr_polyg_polya\tend3_fr_clean\t"
                 "end3_fr_r2start\tend3_fr_r2start_polyu\tend3_rf_slrc\tend3_fr_slrc\tany_polya_rf\tany_polya_fr\tbins_rf\tbins_fr\n");
    for (int i = 0; i < n_targets; i++) {
        Target *t = &targets[i];
        fprintf(out, "%s\t%d\t%d\t%d\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t"
                     "%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t"
                     "%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t",
                t->name, t->len, t->pos5, t->pos3,
                (unsigned long long)t->r1_fwd, (unsigned long long)t->r1_rev,
                (unsigned long long)t->r2_fwd, (unsigned long long)t->r2_rev,
                (unsigned long long)t->frag_rf, (unsigned long long)t->frag_fr, (unsigned long long)t->frag_ambig,
                (unsigned long long)t->uniq_rf, (unsigned long long)t->uniq_fr,
                (unsigned long long)t->end5_rf_sl, (unsigned long long)t->end5_rf_ctcaag, (unsigned long long)t->end5_rf_other,
                (unsigned long long)t->end5_fr_sl, (unsigned long long)t->end5_fr_ctcaag, (unsigned long long)t->end5_fr_other,
                (unsigned long long)t->end5_rf_r2start_sl, (unsigned long long)t->end5_rf_r2start_ctcaag,
                (unsigned long long)t->end5_fr_r1start_sl, (unsigned long long)t->end5_fr_r1start_ctcaag,
                (unsigned long long)t->end3_rf_polyg, (unsigned long long)t->end3_rf_polya,
                (unsigned long long)t->end3_rf_polyg_polya, (unsigned long long)t->end3_rf_clean,
                (unsigned long long)t->end3_fr_polyg, (unsigned long long)t->end3_fr_polya,
                (unsigned long long)t->end3_fr_polyg_polya, (unsigned long long)t->end3_fr_clean,
                (unsigned long long)t->end3_fr_start_at_3end, (unsigned long long)t->end3_fr_start_polyu,
                (unsigned long long)t->end3_rf_slrc, (unsigned long long)t->end3_fr_slrc,
                (unsigned long long)t->any_polya_rf, (unsigned long long)t->any_polya_fr);
        for (int b = 0; b < 10; b++) fprintf(out, "%s%llu", b ? "," : "", (unsigned long long)t->bins_rf[b]);
        fprintf(out, "\t");
        for (int b = 0; b < 10; b++) fprintf(out, "%s%llu", b ? "," : "", (unsigned long long)t->bins_fr[b]);
        fprintf(out, "\n");
    }
    fclose(out);
    fprintf(stderr, "[done] processed %llu pairs, %llu mapped fragments\n",
            (unsigned long long)n_pairs, (unsigned long long)n_mapped_frags);
    return 0;
}
