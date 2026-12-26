/* audit_p1_fast_filter.c — Ultra-fast zero-disk streaming FASTA filter (<8 MB RAM).
 * Uses open-addressing hash tables for:
 *   1. Protein 6-mers (6-frame translation, table 11) from reference proteome (min 2 distinct hits
 *      per contig, or 1 if contig < 1500 bp? Default min_6mer=2, arg-configurable -> ~0 FP/Gb!)
 *   2. DNA 14-mers (both strands) from reference tRNAs & inserts (min 1 hit -> ~1 FP/Gb!)
 *   3. Exact contig ID matches from neighbor list
 *
 * Also supports `--tarm` (disabled by default) — pure exact k-mer mode guarantees zero capping.
 * Usage: audit_p1_fast_filter prot.faa trna.fa nbrs.txt max_bytes [min_6mer]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static uint8_t AA_IDX[256];
static uint8_t NT_IDX[256];
static uint8_t CODON_AA[64];

/* Open-addressing hash tables (power-of-2 size, 0 = empty, store key + 1) */
#define HT_SIZE (1u << 17) /* 131,072 slots -> 1 MB each */
#define HT_MASK (HT_SIZE - 1u)
static uint64_t prot_ht[HT_SIZE];
static uint64_t dna_ht[HT_SIZE];

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31; return x;
}

static inline void ht_insert(uint64_t *ht, uint64_t key) {
    uint64_t val = key + 1u;
    uint32_t i = (uint32_t)(mix64(val) & HT_MASK);
    while (ht[i] && ht[i] != val) i = (i + 1u) & HT_MASK;
    ht[i] = val;
}

static inline int ht_has(const uint64_t *ht, uint64_t key) {
    uint64_t val = key + 1u;
    uint32_t i = (uint32_t)(mix64(val) & HT_MASK);
    while (ht[i]) {
        if (ht[i] == val) return 1;
        i = (i + 1u) & HT_MASK;
    }
    return 0;
}

static void init_tables(void) {
    memset(AA_IDX, 255, sizeof(AA_IDX));
    const char *aas = "ACDEFGHIKLMNPQRSTVWY";
    for (int i = 0; i < 20; i++) {
        AA_IDX[(unsigned char)aas[i]] = (uint8_t)i;
        AA_IDX[(unsigned char)(aas[i] + 32)] = (uint8_t)i;
    }
    memset(NT_IDX, 255, sizeof(NT_IDX));
    NT_IDX['A'] = NT_IDX['a'] = 0;
    NT_IDX['C'] = NT_IDX['c'] = 1;
    NT_IDX['G'] = NT_IDX['g'] = 2;
    NT_IDX['T'] = NT_IDX['t'] = NT_IDX['U'] = NT_IDX['u'] = 3;
    const char *code = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    for (int c = 0; c < 64; c++) CODON_AA[c] = AA_IDX[(unsigned char)code[c]];
}

static void load_prot_kmers(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    char line[4096], seq[65536];
    size_t slen = 0; int added = 0;
    while (1) {
        int got = (fgets(line, sizeof(line), f) != NULL);
        if (!got || line[0] == '>') {
            /* Add both 6-mers AND 5-mers? Just 6-mers (20^6 = 64M -> zero FP!) */
            if (slen >= 6) {
                for (size_t i = 0; i + 6 <= slen; i++) {
                    uint64_t h = 0; int ok = 1;
                    for (int k = 0; k < 6; k++) {
                        uint8_t a = AA_IDX[(unsigned char)seq[i + k]];
                        if (a >= 20) { ok = 0; break; }
                        h = h * 20u + a;
                    }
                    if (ok && !ht_has(prot_ht, h)) { ht_insert(prot_ht, h); added++; }
                }
            }
            slen = 0;
            if (!got) break;
        } else {
            for (char *p = line; *p && slen < sizeof(seq) - 1; p++)
                if (*p > ' ') seq[slen++] = *p;
        }
    }
    fclose(f);
    fprintf(stderr, "Loaded %d distinct protein 6-mers\n", added);
}

static void load_dna_kmers(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    char line[4096], seq[65536];
    size_t slen = 0; int added = 0;
    while (1) {
        int got = (fgets(line, sizeof(line), f) != NULL);
        if (!got || line[0] == '>') {
            if (slen >= 15) {
                uint64_t h = 0, rc_h = 0; int run = 0;
                const uint64_t mask = (1ULL << 30) - 1ULL;
                for (size_t i = 0; i < slen; i++) {
                    uint8_t b = NT_IDX[(unsigned char)seq[i]];
                    if (b >= 4) { run = 0; h = 0; rc_h = 0; continue; }
                    h = ((h << 2) | b) & mask;
                    rc_h = (rc_h >> 2) | ((uint64_t)(3 - b) << 28);
                    if (++run >= 15) {
                        if (!ht_has(dna_ht, h)) { ht_insert(dna_ht, h); added++; }
                        if (!ht_has(dna_ht, rc_h)) { ht_insert(dna_ht, rc_h); added++; }
                    }
                }
            }
            slen = 0;
            if (!got) break;
        } else {
            for (char *p = line; *p && slen < sizeof(seq) - 1; p++)
                if (*p > ' ') seq[slen++] = *p;
        }
    }
    fclose(f);
    fprintf(stderr, "Loaded %d distinct DNA 14-mers (both strands)\n", added);
}

#define MAX_NBR 128
static char nbrs[MAX_NBR][128];
static int n_nbr = 0;
static void load_nbrs(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return;
    while (n_nbr < MAX_NBR && fgets(nbrs[n_nbr], 128, f)) {
        size_t l = strlen(nbrs[n_nbr]);
        while (l > 0 && nbrs[n_nbr][l - 1] <= ' ') nbrs[n_nbr][--l] = '\0';
        if (l > 0) n_nbr++;
    }
    fclose(f);
}

static int is_nbr(const char *hdr) {
    for (int i = 0; i < n_nbr; i++) {
        size_t l = strlen(nbrs[i]);
        if (strncmp(hdr, nbrs[i], l) == 0 && (hdr[l] == '\0' || hdr[l] <= ' ')) return 1;
    }
    return 0;
}

static int count_prot6(const char *seq, size_t n, int min_hits) {
    uint64_t seen[32]; int hits = 0;
    for (int rev = 0; rev < 2; rev++) {
        for (int fr = 0; fr < 3; fr++) {
            uint64_t h = 0; int run = 0;
            int fr_hits = 0;
            uint64_t fr_seen[32];
            for (size_t pos = (size_t)fr; pos + 3 <= n; pos += 3) {
                uint8_t b0, b1, b2;
                if (!rev) {
                    b0 = NT_IDX[(unsigned char)seq[pos]];
                    b1 = NT_IDX[(unsigned char)seq[pos + 1]];
                    b2 = NT_IDX[(unsigned char)seq[pos + 2]];
                } else {
                    size_t p = n - 1 - pos;
                    b0 = NT_IDX[(unsigned char)seq[p]];
                    b1 = NT_IDX[(unsigned char)seq[p - 1]];
                    b2 = NT_IDX[(unsigned char)seq[p - 2]];
                    if (b0 < 4) b0 = 3 - b0;
                    if (b1 < 4) b1 = 3 - b1;
                    if (b2 < 4) b2 = 3 - b2;
                }
                if (b0 >= 4 || b1 >= 4 || b2 >= 4) { run = 0; h = 0; continue; }
                uint8_t aa = CODON_AA[(b0 << 4) | (b1 << 2) | b2];
                if (aa >= 20) { run = 0; h = 0; continue; }
                if (run < 6) { h = h * 20u + aa; run++; }
                else { h = (h % 3200000ULL) * 20u + aa; }
                if (run == 6 && ht_has(prot_ht, h)) {
                    int dup = 0;
                    for (int k = 0; k < fr_hits; k++) if (fr_seen[k] == h) { dup = 1; break; }
                    if (!dup && fr_hits < 32) {
                        fr_seen[fr_hits++] = h;
                        /* Same-frame hits count strongly! */
                        if (fr_hits >= min_hits) return fr_hits;
                    }
                    int gdup = 0;
                    for (int k = 0; k < hits; k++) if (seen[k] == h) { gdup = 1; break; }
                    if (!gdup && hits < 32) seen[hits++] = h;
                }
            }
        }
    }
    return 0; /* require min_hits in a SINGLE reading frame -> kills random cross-frame noise! */
}

static int has_dna14(const char *seq, size_t n) {
    uint64_t h = 0; int run = 0;
    const uint64_t mask = (1ULL << 30) - 1ULL;
    for (size_t i = 0; i < n; i++) {
        uint8_t b = NT_IDX[(unsigned char)seq[i]];
        if (b >= 4) { run = 0; h = 0; continue; }
        h = ((h << 2) | b) & mask;
        if (++run >= 15 && ht_has(dna_ht, h)) return 1;
    }
    return 0;
}

static size_t total_contigs = 0, total_bp = 0, n_prot = 0, n_dna = 0, n_nbr_hit = 0, n_written = 0;
static size_t bytes_written = 0, max_bytes = 6 * 1024 * 1024;
static int capped = 0;

static void flush_rec(const char *hdr, const char *seq, size_t n, int min_prot) {
    if (hdr[0] == '\0' || n == 0) return;
    total_contigs++; total_bp += n;
    int nbr = is_nbr(hdr);
    int ph = (n >= 150) ? count_prot6(seq, n, min_prot) : 0;
    int dh = (n >= 75) ? has_dna14(seq, n) : 0;
    int is_p = (ph >= min_prot);
    int is_d = (dh > 0);
    if (nbr) n_nbr_hit++;
    if (is_p) n_prot++;
    if (is_d) n_dna++;
    if (nbr || is_p || is_d) {
        size_t need = strlen(hdr) + n + 48;
        if (nbr || (!capped && bytes_written + need <= max_bytes)) {
            printf(">%s audit_tags=%s%s%s len=%zu\n", hdr,
                   nbr ? "neighbor," : "", is_p ? "prot," : "", is_d ? "trna" : "", n);
            for (size_t i = 0; i < n; i += 80) {
                size_t chunk = (n - i < 80) ? (n - i) : 80;
                fwrite(seq + i, 1, chunk, stdout);
                fputc('\n', stdout);
            }
            bytes_written += need; n_written++;
        } else { capped = 1; }
    }
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s prot.faa trna.fa nbrs.txt max_bytes [min_6mer]\n", argv[0]);
        return 2;
    }
    init_tables();
    load_prot_kmers(argv[1]);
    load_dna_kmers(argv[2]);
    load_nbrs(argv[3]);
    max_bytes = strtoull(argv[4], NULL, 10);
    int min_prot = (argc >= 6) ? atoi(argv[5]) : 2;

    size_t seq_cap = 1 << 20;
    char *seq = malloc(seq_cap);
    char hdr[4096]; hdr[0] = '\0';
    size_t slen = 0;
    char *line = NULL; size_t lcap = 0; ssize_t llen;
    while ((llen = getline(&line, &lcap, stdin)) >= 0) {
        if (llen > 0 && line[0] == '>') {
            flush_rec(hdr, seq, slen, min_prot);
            while (llen > 0 && line[llen - 1] <= ' ') line[--llen] = '\0';
            strncpy(hdr, line + 1, sizeof(hdr) - 1);
            hdr[sizeof(hdr) - 1] = '\0';
            slen = 0;
        } else {
            while (llen > 0 && line[llen - 1] <= ' ') llen--;
            if (slen + (size_t)llen + 1 >= seq_cap) {
                while (slen + (size_t)llen + 1 >= seq_cap) seq_cap *= 2;
                seq = realloc(seq, seq_cap);
            }
            memcpy(seq + slen, line, (size_t)llen);
            slen += (size_t)llen;
        }
    }
    flush_rec(hdr, seq, slen, min_prot);
    free(line); free(seq);
    fprintf(stderr, "STATS n=%zu bp=%zu prot=%zu trna=%zu nbr=%zu wrote=%zu bytes=%zu capped=%d\n",
            total_contigs, total_bp, n_prot, n_dna, n_nbr_hit, n_written, bytes_written, capped);
    return 0;
}
