#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>

/*
 * Ultra-fast C extractor V2:
 * 1. Extracts 8,000 bp left/right genomic flanks and edited repeat body.
 * 2. In ONE pass over the entire genome (both strands):
 *    (a) Finds up to 32 homologous unedited copies to pinpoint exact A->G / T->C edited sites.
 *    (b) Counts exact genome-wide copy number of every 15-mer (step 6) in left/right flanks
 *        so ONLY strictly single-copy (genome_freq == 1) unique flanking DNA seeds are emitted!
 */

#define MAX_LOCI 64
#define MAX_COPIES 32
#define FLANK_LEN 8000
#define SEED_K 20
#define FK 15
#define FK_MASK ((1u << (2 * FK)) - 1u)
#define HSIZE (1u << 19)
#define HMASK (HSIZE - 1u)

static inline uint8_t enc(char c) {
    if (c=='A'||c=='a') return 0;
    if (c=='C'||c=='c') return 1;
    if (c=='G'||c=='g') return 2;
    if (c=='T'||c=='t') return 3;
    return 4;
}
static inline uint8_t comp(uint8_t b) { return b < 4 ? (3 - b) : 4; }
static const char BCHAR[5] = {'A','C','G','T','N'};

typedef struct {
    char ctg[128];
    uint32_t start, end;
    int is_pyr;
    uint8_t *lflank, *body, *rflank;
    int llen, blen, rlen;
    int loaded;
    uint8_t *copies[MAX_COPIES];
    int n_copies;
} Target;

typedef struct { uint64_t key; uint16_t li; uint16_t off; uint8_t is_pyr; int32_t next; } SNode;
typedef struct { uint32_t key; uint16_t li; uint16_t off; uint8_t side; uint16_t cnt; int32_t next; } FNode;

static Target T[MAX_LOCI];
static int nT = 0;
static int32_t shead[HSIZE], fhead[HSIZE];
static SNode *snodes = NULL; static int32_t n_sn = 0, cap_sn = 0;
static FNode *fnodes = NULL; static int32_t n_fn = 0, cap_fn = 0;

static void add_seed(uint64_t key, uint16_t li, uint16_t off, uint8_t is_pyr) {
    if (n_sn == cap_sn) { cap_sn = cap_sn ? cap_sn * 2 : 8192; snodes = realloc(snodes, (size_t)cap_sn * sizeof(SNode)); }
    uint32_t h = (uint32_t)((key ^ (key >> 17) ^ (key >> 33)) & HMASK);
    snodes[n_sn] = (SNode){key, li, off, is_pyr, shead[h]};
    shead[h] = n_sn++;
}

static void add_fseed(uint32_t key, uint16_t li, uint16_t off, uint8_t side) {
    if (n_fn == cap_fn) { cap_fn = cap_fn ? cap_fn * 2 : 65536; fnodes = realloc(fnodes, (size_t)cap_fn * sizeof(FNode)); }
    uint32_t h = (key ^ (key >> 11) ^ (key >> 19)) & HMASK;
    fnodes[n_fn] = (FNode){key, li, off, side, 0, fhead[h]};
    fhead[h] = n_fn++;
}

static inline uint64_t code3(uint8_t b, int is_pyr) {
    return is_pyr ? ((b==1||b==3)?2:(b==0?0:1)) : ((b==0||b==2)?2:(b==1?0:1));
}

static void index_targets(void) {
    for (uint32_t i = 0; i < HSIZE; i++) { shead[i] = -1; fhead[i] = -1; }
    for (int i = 0; i < nT; i++) {
        if (!T[i].loaded) continue;
        int step = T[i].blen > 200 ? T[i].blen / 10 : 12;
        if (step < 8) step = 8;
        for (int off = 0; off + SEED_K <= T[i].blen; off += step) {
            uint64_t k = 0; int ok = 1;
            for (int j = 0; j < SEED_K; j++) {
                uint8_t b = T[i].body[off + j];
                if (b >= 4) { ok = 0; break; }
                k = k * 3 + code3(b, T[i].is_pyr);
            }
            if (ok) add_seed(k, (uint16_t)i, (uint16_t)off, (uint8_t)T[i].is_pyr);
        }
        /* Index flank 15-mers (step 6) to count exact genome-wide copy number */
        for (int side = 0; side < 2; side++) {
            uint8_t *fseq = (side == 0) ? T[i].lflank : T[i].rflank;
            int flen = (side == 0) ? T[i].llen : T[i].rlen;
            for (int off = 0; off + FK <= flen; off += 6) {
                uint32_t k = 0; int ok = 1;
                for (int j = 0; j < FK; j++) {
                    if (fseq[off + j] >= 4) { ok = 0; break; }
                    k = (k << 2) | fseq[off + j];
                }
                if (ok) add_fseed(k, (uint16_t)i, (uint16_t)off, (uint8_t)side);
            }
        }
    }
}

static void scan_contig(const char *cname, const uint8_t *seq, uint32_t len, int pass) {
    if (pass == 0) {
        for (int i = 0; i < nT; i++) {
            if (strcmp(cname, T[i].ctg) != 0) continue;
            if (T[i].start < 2000 || T[i].end + 2000 > len) continue;
            int bl = (int)(T[i].end - T[i].start);
            if (bl < 40 || bl > 3500) continue;
            int ll = (T[i].start >= FLANK_LEN) ? FLANK_LEN : (int)T[i].start;
            int rl = (T[i].end + FLANK_LEN <= len) ? FLANK_LEN : (int)(len - T[i].end);
            T[i].llen = ll; T[i].blen = bl; T[i].rlen = rl;
            T[i].lflank = malloc((size_t)ll); memcpy(T[i].lflank, seq + T[i].start - ll, (size_t)ll);
            T[i].body   = malloc((size_t)bl); memcpy(T[i].body, seq + T[i].start, (size_t)bl);
            T[i].rflank = malloc((size_t)rl); memcpy(T[i].rflank, seq + T[i].end, (size_t)rl);
            T[i].loaded = 1;
        }
        return;
    }

    uint64_t pow3 = 1;
    for (int j = 0; j < SEED_K - 1; j++) pow3 *= 3;

    for (int strand = 0; strand < 2; strand++) {
        /* 1. Count exact genome-wide copy number of flank 15-mers */
        uint32_t fk = 0; int fval = 0;
        for (uint32_t p = 0; p < len; p++) {
            uint8_t b = (strand == 0) ? seq[p] : comp(seq[len - 1 - p]);
            if (b >= 4) { fval = 0; fk = 0; continue; }
            fk = ((fk << 2) | b) & FK_MASK;
            if (++fval < FK) continue;
            uint32_t h = (fk ^ (fk >> 11) ^ (fk >> 19)) & HMASK;
            for (int32_t fi = fhead[h]; fi != -1; fi = fnodes[fi].next) {
                if (fnodes[fi].key == fk && fnodes[fi].cnt < 65000) fnodes[fi].cnt++;
            }
        }
        /* 2. Find homologous unedited repeat copies */
        for (int is_pyr = 0; is_pyr < 2; is_pyr++) {
            uint64_t key = 0; int valid = 0;
            for (uint32_t p = 0; p < len; p++) {
                uint8_t b = (strand == 0) ? seq[p] : comp(seq[len - 1 - p]);
                if (b >= 4) { valid = 0; key = 0; continue; }
                if (valid == SEED_K) {
                    uint8_t old_b = (strand == 0) ? seq[p - SEED_K] : comp(seq[len - 1 - (p - SEED_K)]);
                    key -= code3(old_b, is_pyr) * pow3;
                } else valid++;
                key = key * 3 + code3(b, is_pyr);
                if (valid < SEED_K) continue;
                uint32_t h = (uint32_t)((key ^ (key >> 17) ^ (key >> 33)) & HMASK);
                for (int32_t si = shead[h]; si != -1; si = snodes[si].next) {
                    if (snodes[si].key != key || snodes[si].is_pyr != is_pyr) continue;
                    int li = snodes[si].li;
                    if (T[li].n_copies >= MAX_COPIES) continue;
                    int64_t bstart = (int64_t)(p - SEED_K + 1) - snodes[si].off;
                    int64_t bend = bstart + T[li].blen;
                    if (bstart < 0 || bend > (int64_t)len) continue;
                    if (strand == 0 && strcmp(cname, T[li].ctg) == 0 && llabs(bstart - (int64_t)T[li].start) < 200) continue;
                    uint8_t ed_b = is_pyr ? 1 : 2, anc_b = is_pyr ? 3 : 0;
                    int mm = 0, max_mm = T[li].blen / 16 + 4;
                    for (int k = 0; k < T[li].blen; k++) {
                        uint8_t qb = (strand == 0) ? seq[bstart + k] : comp(seq[len - 1 - (bstart + k)]);
                        uint8_t rb = T[li].body[k];
                        if (qb != rb && !((rb == ed_b && qb == anc_b) || (rb == anc_b && qb == ed_b))) {
                            if (++mm > max_mm) break;
                        }
                    }
                    if (mm <= max_mm) {
                        uint8_t *cp = malloc((size_t)T[li].blen);
                        for (int k = 0; k < T[li].blen; k++)
                            cp[k] = (strand == 0) ? seq[bstart + k] : comp(seq[len - 1 - (bstart + k)]);
                        int dup = 0;
                        if (T[li].n_copies > 0 && memcmp(cp, T[li].copies[T[li].n_copies - 1], (size_t)T[li].blen) == 0) dup = 1;
                        if (!dup) T[li].copies[T[li].n_copies++] = cp;
                        else free(cp);
                    }
                }
            }
        }
    }
}

static void stream_fasta(const char *path, int pass) {
    gzFile fp = gzopen(path, "rb");
    if (!fp) exit(1);
    char buf[65536], cname[256] = "";
    uint8_t *seq = NULL; uint32_t len = 0, cap = 0;
    while (gzgets(fp, buf, sizeof(buf))) {
        if (buf[0] == '>') {
            if (seq && len > 0) scan_contig(cname, seq, len, pass);
            char *p = buf + 1; int i = 0;
            while (*p && *p > ' ' && i < 250) cname[i++] = *p++;
            cname[i] = '\0'; len = 0;
        } else {
            for (char *p = buf; *p; p++) {
                if (*p <= ' ') continue;
                if (len == cap) { cap = cap ? (cap < (1u<<24) ? cap*2 : cap+(1u<<23)) : 65536; seq = realloc(seq, cap); }
                seq[len++] = enc(*p);
            }
        }
    }
    if (seq && len > 0) scan_contig(cname, seq, len, pass);
    free(seq);
    gzclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    FILE *in = fopen(argv[2], "r");
    char line[512];
    while (fgets(line, sizeof(line), in) && nT < MAX_LOCI) {
        char ch[8];
        if (sscanf(line, "%127s %u %u %7s", T[nT].ctg, &T[nT].start, &T[nT].end, ch) == 4) {
            T[nT].is_pyr = (ch[0] == 'T') ? 1 : 0;
            nT++;
        }
    }
    fclose(in);
    stream_fasta(argv[1], 0);
    index_targets();
    stream_fasta(argv[1], 1);

    /* Group unique (cnt == 1) flank 15-mer offsets per locus */
    uint16_t l_offs[MAX_LOCI][2048], r_offs[MAX_LOCI][2048];
    int nl[MAX_LOCI] = {0}, nr[MAX_LOCI] = {0};
    for (int32_t i = 0; i < n_fn; i++) {
        if (fnodes[i].cnt == 1) {
            int li = fnodes[i].li;
            if (fnodes[i].side == 0 && nl[li] < 2048) l_offs[li][nl[li]++] = fnodes[i].off;
            else if (fnodes[i].side == 1 && nr[li] < 2048) r_offs[li][nr[li]++] = fnodes[i].off;
        }
    }

    FILE *out = fopen(argv[3], "w");
    fprintf(out, "locus_id\tchannel\tlflank\tbody\trflank\tsites_csv\tluniq_csv\truniq_csv\n");
    int emitted = 0;
    for (int i = 0; i < nT; i++) {
        if (!T[i].loaded || T[i].n_copies < 3) continue;
        if (nl[i] < 15 || nr[i] < 15) continue; /* require >=15 unique single-copy 15-mers on BOTH flanks! */
        uint8_t ed_b = T[i].is_pyr ? 1 : 2, anc_b = T[i].is_pyr ? 3 : 0;
        int sites[512], ns = 0;
        for (int k = 0; k < T[i].blen && ns < 512; k++) {
            if (T[i].body[k] != ed_b) continue;
            int ac = 0;
            for (int c = 0; c < T[i].n_copies; c++) if (T[i].copies[c][k] == anc_b) ac++;
            if (ac * 100 >= T[i].n_copies * 65) sites[ns++] = k;
        }
        if (ns < 8) continue;
        fprintf(out, "%s:%u-%u_%s\t%s\t", T[i].ctg, T[i].start, T[i].end, T[i].is_pyr?"TC":"AG", T[i].is_pyr?"TC":"AG");
        for (int k = 0; k < T[i].llen; k++) fputc(BCHAR[T[i].lflank[k]], out);
        fputc('\t', out);
        for (int k = 0; k < T[i].blen; k++) fputc(BCHAR[T[i].body[k]], out);
        fputc('\t', out);
        for (int k = 0; k < T[i].rlen; k++) fputc(BCHAR[T[i].rflank[k]], out);
        fputc('\t', out);
        for (int s = 0; s < ns; s++) fprintf(out, "%s%d", s?",":"", sites[s]);
        fputc('\t', out);
        for (int s = 0; s < nl[i]; s++) fprintf(out, "%s%u", s?",":"", l_offs[i][s]);
        fputc('\t', out);
        for (int s = 0; s < nr[i]; s++) fprintf(out, "%s%u", s?",":"", r_offs[i][s]);
        fputc('\n', out);
        emitted++;
    }
    fclose(out);
    fprintf(stderr, "Extracted %d/%d loci with strictly unique (freq==1) flanks & edited sites\n", emitted, nT);
    return 0;
}
