#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef struct {
    uint64_t kmer;
    int gene_id;
    int junc_id;
} JSlot;

static inline int b2(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static uint64_t rc30(uint64_t k) {
    uint64_t r = 0;
    for (int i = 0; i < 30; i++) {
        r = (r << 2) | (3ULL ^ (k & 3ULL));
        k >>= 2;
    }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <juncs_30mer.tsv> <out_hits.fa> [min_juncs=2]\n", argv[0]);
        return 1;
    }
    int min_juncs = (argc >= 4) ? atoi(argv[3]) : 2;
    FILE *fj = fopen(argv[1], "r");
    if (!fj) { perror("fopen juncs"); return 1; }

    // gene name table
    int gcap = 65536, ng = 0;
    char **gnames = malloc(sizeof(char*) * gcap);
    // simple open-address hash for gene names
    size_t ght_sz = 1 << 17;
    int *ght = malloc(sizeof(int) * ght_sz);
    memset(ght, -1, sizeof(int) * ght_sz);

    // 30-mer hash table: 220k * 2 strands = 440k -> 2^21 = 2M slots
    size_t hsz = 1 << 21;
    size_t hmask = hsz - 1;
    JSlot *ht = malloc(sizeof(JSlot) * hsz);
    for (size_t i = 0; i < hsz; i++) { ht[i].kmer = UINT64_MAX; ht[i].gene_id = -1; ht[i].junc_id = -1; }

    char line[1024];
    int nj = 0;
    while (fgets(line, sizeof(line), fj)) {
        char *seq = strtok(line, "\t\r\n");
        char *gn = strtok(NULL, "\t\r\n");
        if (!seq || !gn || strlen(seq) != 30) continue;
        uint64_t k = 0;
        int ok = 1;
        for (int i = 0; i < 30; i++) {
            int b = b2(seq[i]);
            if (b < 0) { ok = 0; break; }
            k = (k << 2) | (uint64_t)b;
        }
        if (!ok) continue;
        // lookup/insert gene_id
        uint64_t gh = 1469598103934665603ULL;
        for (const unsigned char *p = (const unsigned char *)gn; *p; p++) { gh ^= *p; gh *= 1099511628211ULL; }
        size_t gi = gh & (ght_sz - 1);
        int gid = -1;
        while (ght[gi] != -1) {
            if (strcmp(gnames[ght[gi]], gn) == 0) { gid = ght[gi]; break; }
            gi = (gi + 1) & (ght_sz - 1);
        }
        if (gid < 0) {
            if (ng >= gcap) { gcap *= 2; gnames = realloc(gnames, sizeof(char*) * gcap); }
            gid = ng++;
            gnames[gid] = strdup(gn);
            ght[gi] = gid;
        }
        uint64_t keys[2] = { k, rc30(k) };
        for (int s = 0; s < 2; s++) {
            size_t idx = (size_t)mix64(keys[s]) & hmask;
            while (ht[idx].kmer != UINT64_MAX) {
                if (ht[idx].kmer == keys[s]) goto next_s;
                idx = (idx + 1) & hmask;
            }
            ht[idx].kmer = keys[s];
            ht[idx].gene_id = gid;
            ht[idx].junc_id = nj;
            next_s:;
        }
        nj++;
    }
    fclose(fj);
    fprintf(stderr, "Loaded %d splice junctions across %d genes\n", nj, ng);

    FILE *fo = fopen(argv[2], "w");
    if (!fo) { perror("fopen out"); return 1; }

    size_t bcap = 1 << 20;
    char *hdr = malloc(4096);
    char *seq = malloc(bcap);
    char *plus = malloc(4096);
    char *qual = malloc(bcap);
    int hit_genes[256], hit_juncs[256];
    const uint64_t KMASK = (1ULL << 60) - 1;
    long n_reads = 0, n_hits = 0;

    while (fgets(hdr, 4096, stdin)) {
        if (hdr[0] != '@' && hdr[0] != '>') continue;
        int is_fq = (hdr[0] == '@');
        if (!fgets(seq, (int)bcap, stdin)) break;
        size_t slen = strlen(seq);
        while (slen > 0 && (seq[slen-1] == '\n' || seq[slen-1] == '\r')) seq[--slen] = 0;
        if (is_fq) {
            if (!fgets(plus, 4096, stdin)) break;
            if (!fgets(qual, (int)bcap, stdin)) break;
        }
        n_reads++;
        int nh = 0;
        uint64_t k = 0;
        int valid = 0;
        for (size_t i = 0; i < slen; i++) {
            int b = b2(seq[i]);
            if (b < 0) { valid = 0; k = 0; continue; }
            k = ((k << 2) | (uint64_t)b) & KMASK;
            valid++;
            if (valid >= 30) {
                size_t idx = (size_t)mix64(k) & hmask;
                while (ht[idx].kmer != UINT64_MAX) {
                    if (ht[idx].kmer == k) {
                        int jid = ht[idx].junc_id;
                        int gid = ht[idx].gene_id;
                        int dup = 0;
                        for (int t = 0; t < nh; t++) if (hit_juncs[t] == jid) { dup = 1; break; }
                        if (!dup && nh < 256) {
                            hit_genes[nh] = gid;
                            hit_juncs[nh] = jid;
                            nh++;
                        }
                        break;
                    }
                    idx = (idx + 1) & hmask;
                }
            }
        }
        if (nh >= min_juncs) {
            // Find gene with max distinct junctions
            int best_g = -1, best_c = 0;
            for (int i = 0; i < nh; i++) {
                int c = 1;
                for (int j = i + 1; j < nh; j++) if (hit_genes[j] == hit_genes[i]) c++;
                if (c > best_c) { best_c = c; best_g = hit_genes[i]; }
            }
            if (best_c >= min_juncs) {
                char *nl = strpbrk(hdr, "\r\n ");
                if (nl) *nl = 0;
                fprintf(fo, ">%s gene=%s n_junc=%d len=%zu\n%s\n", hdr + 1, gnames[best_g], best_c, slen, seq);
                n_hits++;
            }
        }
    }
    fclose(fo);
    fprintf(stderr, "Scanned %ld PacBio reads, emitted %ld multi-junction spliced reads\n", n_reads, n_hits);
    return 0;
}
