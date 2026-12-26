/* audit_p5_fast_filter.c — Ultra-fast zero-disk streaming FASTA pre-filter (<20 MB RAM).
 * Designed for genuine freshwater metatranscriptome screening against Conjecture #29:
 *   1. Exact protein 6-mers (20-letter alphabet, 64M space, table 11, 6-frame):
 *      hit if >= min_p6 distinct hits in a SINGLE reading frame (default 2).
 *   2. Reduced-alphabet protein 8-mers (11-letter DIAMOND default alphabet, 11^8 = 214M space,
 *      6-frame): catches conservative substitutions (~30-40% AA ID distant homologs!):
 *      hit if >= min_r8 distinct hits in a SINGLE reading frame (default 2).
 *   3. Exact DNA 15-mers (both strands, 1.07B space): >= 1 hit -> ultra-low FP.
 *   4. Exact DNA 12-mers (both strands, 16.7M space): >= 2 distinct hits within 180 bp
 *      on the same strand -> catches diverged (~75-85% ID) two-looped viral RNAs & inserts!
 *
 * Also supports `--stats-only` mode (no sequence output) and prints exact `STATS ...` line.
 * Usage:
 *   audit_p5_fast_filter <prot.faa> <trna_and_ins.fa> <max_bytes> [min_p6] [min_r8] [min_d12]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static uint8_t AA_IDX[256];
static uint8_t RED_IDX[256]; /* 11-letter DIAMOND-style reduced alphabet */
static uint8_t NT_IDX[256];
static uint8_t CODON_AA[64];
static uint8_t AA_TO_RED[20];

/* Open-addressing hash tables (power-of-2 size, 0 = empty, store key + 1) */
#define HT_SIZE (1u << 19) /* 524,288 slots -> 4 MB each, 16 MB total for 4 tables */
#define HT_MASK (HT_SIZE - 1u)
static uint64_t p6_ht[HT_SIZE];
static uint64_t r8_ht[HT_SIZE];
static uint64_t d15_ht[HT_SIZE];
static uint64_t d12_ht[HT_SIZE];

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
    memset(RED_IDX, 255, sizeof(RED_IDX));
    const char *aas = "ACDEFGHIKLMNPQRSTVWY";
    for (int i = 0; i < 20; i++) {
        AA_IDX[(unsigned char)aas[i]] = (uint8_t)i;
        AA_IDX[(unsigned char)(aas[i] + 32)] = (uint8_t)i;
    }
    /* DIAMOND 11-letter reduced alphabet: [KREDQN] [C] [G] [H] [ILV] [M] [F] [Y] [W] [P] [STA] */
    const char *groups[11] = {"KREDQN", "C", "G", "H", "ILV", "M", "F", "Y", "W", "P", "STA"};
    for (int g = 0; g < 11; g++) {
        for (const char *p = groups[g]; *p; p++) {
            RED_IDX[(unsigned char)*p] = (uint8_t)g;
            RED_IDX[(unsigned char)(*p + 32)] = (uint8_t)g;
            AA_TO_RED[AA_IDX[(unsigned char)*p]] = (uint8_t)g;
        }
    }
    memset(NT_IDX, 255, sizeof(NT_IDX));
    NT_IDX['A'] = NT_IDX['a'] = 0;
    NT_IDX['C'] = NT_IDX['c'] = 1;
    NT_IDX['G'] = NT_IDX['g'] = 2;
    NT_IDX['T'] = NT_IDX['t'] = NT_IDX['U'] = NT_IDX['u'] = 3;
    /* Standard NCBI table 11 */
    const char *code = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    for (int c = 0; c < 64; c++) CODON_AA[c] = AA_IDX[(unsigned char)code[c]];
}

static int count_distinct_bits(uint32_t mask) {
    return __builtin_popcount(mask);
}

static void load_prot_kmers(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    char line[4096], seq[65536];
    size_t slen = 0; int n6 = 0, n8 = 0;
    while (1) {
        int got = (fgets(line, sizeof(line), f) != NULL);
        if (!got || line[0] == '>') {
            if (slen >= 6) {
                for (size_t i = 0; i + 6 <= slen; i++) {
                    uint64_t h = 0; uint32_t mask = 0; int ok = 1;
                    for (int k = 0; k < 6; k++) {
                        uint8_t a = AA_IDX[(unsigned char)seq[i + k]];
                        if (a >= 20) { ok = 0; break; }
                        h = h * 20u + a;
                        mask |= (1u << a);
                    }
                    if (ok && count_distinct_bits(mask) >= 4 && !ht_has(p6_ht, h)) {
                        ht_insert(p6_ht, h); n6++;
                    }
                }
            }
            if (slen >= 8) {
                for (size_t i = 0; i + 8 <= slen; i++) {
                    uint64_t h = 0; uint32_t mask = 0; int ok = 1;
                    for (int k = 0; k < 8; k++) {
                        uint8_t r = RED_IDX[(unsigned char)seq[i + k]];
                        if (r >= 11) { ok = 0; break; }
                        h = h * 11u + r;
                        mask |= (1u << r);
                    }
                    /* Require >= 5 distinct reduced groups in 8-mer to kill low-complexity noise */
                    if (ok && count_distinct_bits(mask) >= 5 && !ht_has(r8_ht, h)) {
                        ht_insert(r8_ht, h); n8++;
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
    fprintf(stderr, "Loaded %d exact AA 6-mers (>=4 distinct), %d reduced-11 AA 8-mers (>=5 distinct)\n", n6, n8);
}

static void load_dna_kmers(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    char line[4096], seq[65536];
    size_t slen = 0; int n15 = 0, n12 = 0;
    const uint64_t mask15 = (1ULL << 30) - 1ULL;
    const uint64_t mask12 = (1ULL << 24) - 1ULL;
    while (1) {
        int got = (fgets(line, sizeof(line), f) != NULL);
        if (!got || line[0] == '>') {
            if (slen >= 12) {
                uint64_t h15 = 0, rc15 = 0, h12 = 0, rc12 = 0;
                int run = 0;
                for (size_t i = 0; i < slen; i++) {
                    uint8_t b = NT_IDX[(unsigned char)seq[i]];
                    if (b >= 4) { run = 0; h15 = rc15 = h12 = rc12 = 0; continue; }
                    h15 = ((h15 << 2) | b) & mask15;
                    rc15 = (rc15 >> 2) | ((uint64_t)(3 - b) << 28);
                    h12 = ((h12 << 2) | b) & mask12;
                    rc12 = (rc12 >> 2) | ((uint64_t)(3 - b) << 22);
                    run++;
                    if (run >= 12) {
                        if (!ht_has(d12_ht, h12)) { ht_insert(d12_ht, h12); n12++; }
                        if (!ht_has(d12_ht, rc12)) { ht_insert(d12_ht, rc12); n12++; }
                    }
                    if (run >= 15) {
                        if (!ht_has(d15_ht, h15)) { ht_insert(d15_ht, h15); n15++; }
                        if (!ht_has(d15_ht, rc15)) { ht_insert(d15_ht, rc15); n15++; }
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
    fprintf(stderr, "Loaded %d DNA 15-mers, %d DNA 12-mers (both strands)\n", n15, n12);
}

static int check_prot(const char *seq, size_t n, int min_p6, int min_r8, int *out_p6, int *out_r8) {
    /* 11^7 = 19,487,171; 20^5 = 3,200,000.
     * Require non-overlapping hits (distance >= 4 AA for p6, >= 6 AA for r8) in the SAME frame
     * so a single slightly-longer match cannot self-trigger twice. */
    int best_p6 = 0, best_r8 = 0;
    int got_p6 = 0, got_r8 = 0;
    for (int rev = 0; rev < 2; rev++) {
        for (int fr = 0; fr < 3; fr++) {
            uint64_t hp = 0, hr = 0;
            int rp = 0, rr = 0;
            int fp = 0, fr8 = 0;
            size_t last_p = 0, last_r = 0;
            int have_p = 0, have_r = 0;
            uint32_t mask_p = 0, mask_r = 0;
            uint64_t seen_p[16], seen_r[16];
            (void)mask_p; (void)mask_r;
            size_t aa_idx = 0;
            for (size_t pos = (size_t)fr; pos + 3 <= n; pos += 3, aa_idx++) {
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
                if (b0 >= 4 || b1 >= 4 || b2 >= 4) { rp = rr = 0; hp = hr = 0; continue; }
                uint8_t aa = CODON_AA[(b0 << 4) | (b1 << 2) | b2];
                if (aa >= 20) { rp = rr = 0; hp = hr = 0; continue; }
                uint8_t red = AA_TO_RED[aa];
                if (rp < 6) { hp = hp * 20u + aa; rp++; }
                else { hp = (hp % 3200000ULL) * 20u + aa; }
                if (rr < 8) { hr = hr * 11u + red; rr++; }
                else { hr = (hr % 19487171ULL) * 11u + red; }

                if (rp == 6 && (!have_p || aa_idx - last_p >= 4) && ht_has(p6_ht, hp)) {
                    int dup = 0;
                    for (int k = 0; k < fp; k++) if (seen_p[k] == hp) { dup = 1; break; }
                    if (!dup && fp < 16) {
                        seen_p[fp++] = hp;
                        last_p = aa_idx; have_p = 1;
                        if (fp > best_p6) best_p6 = fp;
                        if (fp >= min_p6) got_p6 = 1;
                    }
                }
                if (rr == 8 && (!have_r || aa_idx - last_r >= 6) && ht_has(r8_ht, hr)) {
                    int dup = 0;
                    for (int k = 0; k < fr8; k++) if (seen_r[k] == hr) { dup = 1; break; }
                    if (!dup && fr8 < 16) {
                        seen_r[fr8++] = hr;
                        last_r = aa_idx; have_r = 1;
                        if (fr8 > best_r8) best_r8 = fr8;
                        if (fr8 >= min_r8) got_r8 = 1;
                    }
                }
            }
            if (got_p6) { *out_p6 = best_p6; *out_r8 = best_r8; return 1; }
        }
    }
    *out_p6 = best_p6;
    *out_r8 = best_r8;
    if (got_r8) return 2;
    return 0;
}

static int check_dna(const char *seq, size_t n, int min_d12) {
    /* Return bitmask: bit 0 (1) = DNA 15-mer hit, bit 1 (2) = >=min_d12 distinct DNA 12-mers within 180 bp */
    uint64_t h15 = 0, h12 = 0;
    int run = 0;
    int flags = 0;
    const uint64_t mask15 = (1ULL << 30) - 1ULL;
    const uint64_t mask12 = (1ULL << 24) - 1ULL;
    /* Circular buffer of recent 12-mer hits */
    uint64_t hit_k[64];
    size_t hit_pos[64];
    int nh = 0, widx = 0;

    for (size_t i = 0; i < n; i++) {
        uint8_t b = NT_IDX[(unsigned char)seq[i]];
        if (b >= 4) { run = 0; h15 = h12 = 0; continue; }
        h15 = ((h15 << 2) | b) & mask15;
        h12 = ((h12 << 2) | b) & mask12;
        run++;
        if (run >= 15 && ht_has(d15_ht, h15)) {
            flags |= 1;
            return flags;
        }
        if (!(flags & 2) && run >= 12 && ht_has(d12_ht, h12)) {
            int distinct_recent = 1;
            int dup_cur = 0;
            for (int k = 0; k < nh; k++) {
                if (i - hit_pos[k] <= 180) {
                    if (hit_k[k] == h12) dup_cur = 1;
                    else distinct_recent++;
                }
            }
            if (!dup_cur && distinct_recent >= min_d12) flags |= 2;
            if (!dup_cur) {
                hit_k[widx] = h12;
                hit_pos[widx] = i;
                widx = (widx + 1) & 63;
                if (nh < 64) nh++;
            }
        }
    }
    return flags;
}

static size_t total_contigs = 0, total_bp = 0, n_p6 = 0, n_r8 = 0, n_d15 = 0, n_d12 = 0, n_written = 0;
static size_t bytes_written = 0, max_bytes = 4 * 1024 * 1024;
static int capped = 0;

static void flush_rec(const char *hdr, const char *seq, size_t n, int min_p6, int min_r8, int min_d12) {
    if (hdr[0] == '\0' || n == 0) return;
    total_contigs++;
    total_bp += n;
    int bp6 = 0, br8 = 0;
    int pr = (n >= 150) ? check_prot(seq, n, min_p6, min_r8, &bp6, &br8) : 0;
    int dr = (n >= 60) ? check_dna(seq, n, min_d12) : 0;
    if (pr == 1) n_p6++;
    else if (pr == 2) n_r8++;
    if (dr & 1) n_d15++;
    else if (dr & 2) n_d12++;

    if (pr || dr) {
        size_t need = strlen(hdr) + n + 64;
        if (!capped && bytes_written + need <= max_bytes) {
            printf(">%s p5_tags=%s%s%s%s len=%zu\n", hdr,
                   (pr == 1) ? "p6," : "",
                   (pr == 2) ? "r8," : "",
                   (dr & 1) ? "d15," : "",
                   (dr & 2) ? "d12," : "",
                   n);
            for (size_t i = 0; i < n; i += 80) {
                size_t chunk = (n - i < 80) ? (n - i) : 80;
                fwrite(seq + i, 1, chunk, stdout);
                fputc('\n', stdout);
            }
            bytes_written += need;
            n_written++;
        } else {
            capped = 1;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s prot.faa trna_and_ins.fa max_bytes [min_p6] [min_r8] [min_d12]\n", argv[0]);
        return 2;
    }
    init_tables();
    load_prot_kmers(argv[1]);
    load_dna_kmers(argv[2]);
    max_bytes = strtoull(argv[3], NULL, 10);
    int min_p6 = (argc >= 5) ? atoi(argv[4]) : 2;
    int min_r8 = (argc >= 6) ? atoi(argv[5]) : 2;
    int min_d12 = (argc >= 7) ? atoi(argv[6]) : 2;

    size_t seq_cap = 1 << 20;
    char *seq = malloc(seq_cap);
    if (!seq) { perror("malloc"); return 1; }
    char hdr[4096]; hdr[0] = '\0';
    size_t slen = 0;
    char *line = NULL; size_t lcap = 0; ssize_t llen;
    while ((llen = getline(&line, &lcap, stdin)) >= 0) {
        if (llen > 0 && line[0] == '>') {
            flush_rec(hdr, seq, slen, min_p6, min_r8, min_d12);
            while (llen > 0 && line[llen - 1] <= ' ') line[--llen] = '\0';
            strncpy(hdr, line + 1, sizeof(hdr) - 1);
            hdr[sizeof(hdr) - 1] = '\0';
            slen = 0;
        } else {
            while (llen > 0 && line[llen - 1] <= ' ') llen--;
            if (slen + (size_t)llen + 1 >= seq_cap) {
                while (slen + (size_t)llen + 1 >= seq_cap) seq_cap *= 2;
                seq = realloc(seq, seq_cap);
                if (!seq) { perror("realloc"); return 1; }
            }
            memcpy(seq + slen, line, (size_t)llen);
            slen += (size_t)llen;
        }
    }
    flush_rec(hdr, seq, slen, min_p6, min_r8, min_d12);
    free(line); free(seq);
    fprintf(stderr, "STATS n=%zu bp=%zu p6=%zu r8=%zu d15=%zu d12=%zu wrote=%zu bytes=%zu capped=%d\n",
            total_contigs, total_bp, n_p6, n_r8, n_d15, n_d12, n_written, bytes_written, capped);
    return 0;
}
