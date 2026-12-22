#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define K 19
#define KMASK ((1ULL << (2 * K)) - 1ULL)
#define MAX_OCC 64

typedef struct {
    char *name;
    char *seq;
    int len;
} Target;

typedef struct {
    int tid;
    int pos;
    int next;
} Occ;

typedef struct {
    uint64_t kmer;
    int head;
    int count;
} Slot;

static inline int b2_ag(char c) {
    switch (c) {
        case 'A': case 'a': return 2; // collapse A -> G
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static int is_low_comp_ag(uint64_t k) {
    int cnt[4] = {0, 0, 0, 0};
    for (int i = 0; i < K; i++) {
        cnt[k & 3]++;
        k >>= 2;
    }
    if (cnt[1] >= 14 || cnt[2] >= 14 || cnt[3] >= 14) return 1;
    // require at least 2 bases with count >= 3
    int n3 = (cnt[1] >= 3) + (cnt[2] >= 3) + (cnt[3] >= 3);
    return n3 < 2;
}

static int verify_hit(const char *tseq, int tlen, const char *rseq, int rlen, int diag, int max_non_ag) {
    // rseq[i] aligns to tseq[diag + i] in sense orientation (A->G allowed)
    int start = (diag < 0) ? -diag : 0;
    int end = (diag + rlen > tlen) ? (tlen - diag) : rlen;
    int aln = end - start;
    if (aln < 45) return 0;
    int non_ag = 0;
    for (int i = start; i < end; i++) {
        char rb = rseq[i];
        char tb = tseq[diag + i];
        if (rb >= 'a') rb -= 32;
        if (tb >= 'a') tb -= 32;
        if (rb == tb) continue;
        if (tb == 'A' && rb == 'G') continue; // ADAR edit allowed
        non_ag++;
        if (non_ag > max_non_ag) return 0;
    }
    return 1;
}

typedef struct { int tid; int diag; int votes; } DiagVote;

static int check_read_orient(const char *seq, int len, const Target *targets,
                             const Slot *ht, size_t hmask, const Occ *occs) {
    if (len < 45) return 0;
    DiagVote dv[32];
    int ndv = 0;
    uint64_t k = 0;
    int valid = 0;
    for (int i = 0; i < len; i++) {
        int b = b2_ag(seq[i]);
        if (b < 0) { valid = 0; k = 0; continue; }
        k = ((k << 2) | (uint64_t)b) & KMASK;
        valid++;
        if (valid >= K && ((i - K + 1) % 3 == 0)) {
            if (is_low_comp_ag(k)) continue;
            size_t idx = (size_t)mix64(k) & hmask;
            while (ht[idx].kmer != UINT64_MAX) {
                if (ht[idx].kmer == k) {
                    if (ht[idx].count <= MAX_OCC) {
                        int rpos = i - K + 1;
                        for (int oi = ht[idx].head; oi >= 0; oi = occs[oi].next) {
                            int tid = occs[oi].tid;
                            int diag = occs[oi].pos - rpos;
                            int found = 0;
                            for (int d = 0; d < ndv; d++) {
                                if (dv[d].tid == tid && abs(dv[d].diag - diag) <= 2) {
                                    dv[d].votes++;
                                    if (dv[d].votes == 2) {
                                        if (verify_hit(targets[tid].seq, targets[tid].len, seq, len, dv[d].diag, 4))
                                            return 1;
                                        if (dv[d].diag != diag && verify_hit(targets[tid].seq, targets[tid].len, seq, len, diag, 4))
                                            return 1;
                                    }
                                    found = 1;
                                    break;
                                }
                            }
                            if (!found && ndv < 32) {
                                dv[ndv].tid = tid; dv[ndv].diag = diag; dv[ndv].votes = 1;
                                ndv++;
                            }
                        }
                    }
                    break;
                }
                idx = (idx + 1) & hmask;
            }
        }
    }
    return 0;
}

static int check_read(const char *seq, int len, char *rcbuf, const Target *targets,
                      const Slot *ht, size_t hmask, const Occ *occs) {
    if (check_read_orient(seq, len, targets, ht, hmask, occs)) return 1;
    for (int i = 0; i < len; i++) rcbuf[i] = comp_base(seq[len - 1 - i]);
    rcbuf[len] = 0;
    return check_read_orient(rcbuf, len, targets, ht, hmask, occs);
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <targets.fa> <is_paired:0|1> <out_r1.fq> [out_r2.fq]\n", argv[0]);
        return 1;
    }
    int is_paired = atoi(argv[2]);
    FILE *ft = fopen(argv[1], "r");
    if (!ft) { perror("fopen targets"); return 1; }

    int tcap = 1024, nt = 0;
    Target *targets = malloc(sizeof(Target) * tcap);
    char line[65536];
    size_t scap = 65536, slen = 0;
    char *sbuf = malloc(scap);
    char cur_name[256] = "";
    long total_bp = 0;

    while (fgets(line, sizeof(line), ft)) {
        if (line[0] == '>') {
            if (cur_name[0] && slen > 0) {
                if (nt >= tcap) { tcap *= 2; targets = realloc(targets, sizeof(Target) * tcap); }
                targets[nt].name = strdup(cur_name);
                targets[nt].seq = malloc(slen + 1);
                memcpy(targets[nt].seq, sbuf, slen);
                targets[nt].seq[slen] = 0;
                targets[nt].len = (int)slen;
                total_bp += (long)slen;
                nt++;
            }
            char *nl = strpbrk(line + 1, " \t\r\n");
            if (nl) *nl = 0;
            strncpy(cur_name, line + 1, 255); cur_name[255] = 0;
            slen = 0;
        } else {
            size_t l = strlen(line);
            while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) l--;
            if (slen + l + 1 > scap) {
                while (slen + l + 1 > scap) scap *= 2;
                sbuf = realloc(sbuf, scap);
            }
            memcpy(sbuf + slen, line, l);
            slen += l;
        }
    }
    if (cur_name[0] && slen > 0) {
        if (nt >= tcap) { tcap *= 2; targets = realloc(targets, sizeof(Target) * tcap); }
        targets[nt].name = strdup(cur_name);
        targets[nt].seq = malloc(slen + 1);
        memcpy(targets[nt].seq, sbuf, slen);
        targets[nt].seq[slen] = 0;
        targets[nt].len = (int)slen;
        total_bp += (long)slen;
        nt++;
    }
    fclose(ft);
    free(sbuf);

    size_t hsz = 1;
    while (hsz < (size_t)total_bp * 2) hsz <<= 1;
    if (hsz < (1 << 18)) hsz = 1 << 18;
    size_t hmask = hsz - 1;
    Slot *ht = malloc(sizeof(Slot) * hsz);
    for (size_t i = 0; i < hsz; i++) { ht[i].kmer = UINT64_MAX; ht[i].head = -1; ht[i].count = 0; }
    size_t ocap = (size_t)total_bp + 1024, nocc = 0;
    Occ *occs = malloc(sizeof(Occ) * ocap);

    for (int t = 0; t < nt; t++) {
        uint64_t k = 0;
        int valid = 0;
        for (int i = 0; i < targets[t].len; i++) {
            int b = b2_ag(targets[t].seq[i]);
            if (b < 0) { valid = 0; k = 0; continue; }
            k = ((k << 2) | (uint64_t)b) & KMASK;
            valid++;
            if (valid >= K && ((i - K + 1) % 2 == 0)) {
                if (is_low_comp_ag(k)) continue;
                size_t idx = (size_t)mix64(k) & hmask;
                while (ht[idx].kmer != UINT64_MAX) {
                    if (ht[idx].kmer == k) break;
                    idx = (idx + 1) & hmask;
                }
                if (ht[idx].kmer == UINT64_MAX) {
                    ht[idx].kmer = k;
                    ht[idx].head = -1;
                    ht[idx].count = 0;
                }
                ht[idx].count++;
                if (ht[idx].count <= MAX_OCC) {
                    if (nocc >= ocap) { ocap *= 2; occs = realloc(occs, sizeof(Occ) * ocap); }
                    occs[nocc].tid = t;
                    occs[nocc].pos = i - K + 1;
                    occs[nocc].next = ht[idx].head;
                    ht[idx].head = (int)nocc++;
                }
            }
        }
    }
    fprintf(stderr, "Indexed %d targets (%ld bp), %zu seed occs in %zu hash slots\n", nt, total_bp, nocc, hsz);

    FILE *fo1 = fopen(argv[3], "w");
    FILE *fo2 = (is_paired && argc >= 5) ? fopen(argv[4], "w") : NULL;
    if (!fo1 || (is_paired && !fo2)) { perror("fopen out"); return 1; }

    char h1[2048], s1[4096], p1[2048], q1[4096];
    char h2[2048], s2[4096], p2[2048], q2[4096];
    char rcbuf[4096];
    long n_spots = 0, n_emitted = 0;

    while (fgets(h1, sizeof(h1), stdin)) {
        if (!fgets(s1, sizeof(s1), stdin)) break;
        if (!fgets(p1, sizeof(p1), stdin)) break;
        if (!fgets(q1, sizeof(q1), stdin)) break;
        int l1 = (int)strlen(s1);
        while (l1 > 0 && (s1[l1-1] == '\n' || s1[l1-1] == '\r')) s1[--l1] = 0;
        if (is_paired) {
            if (!fgets(h2, sizeof(h2), stdin)) break;
            if (!fgets(s2, sizeof(s2), stdin)) break;
            if (!fgets(p2, sizeof(p2), stdin)) break;
            if (!fgets(q2, sizeof(q2), stdin)) break;
            int l2 = (int)strlen(s2);
            while (l2 > 0 && (s2[l2-1] == '\n' || s2[l2-1] == '\r')) s2[--l2] = 0;
            n_spots++;
            if (check_read(s1, l1, rcbuf, targets, ht, hmask, occs) ||
                check_read(s2, l2, rcbuf, targets, ht, hmask, occs)) {
                fprintf(fo1, "%s%s\n%s%s", h1, s1, p1, q1);
                fprintf(fo2, "%s%s\n%s%s", h2, s2, p2, q2);
                n_emitted++;
            }
        } else {
            n_spots++;
            if (check_read(s1, l1, rcbuf, targets, ht, hmask, occs)) {
                fprintf(fo1, "%s%s\n%s%s", h1, s1, p1, q1);
                n_emitted++;
            }
        }
    }
    fclose(fo1);
    if (fo2) fclose(fo2);
    fprintf(stderr, "Scanned %ld spots, emitted %ld candidate spots\n", n_spots, n_emitted);
    return 0;
}
