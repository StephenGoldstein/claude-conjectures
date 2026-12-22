/*
 * ms_search.c - Ultra-fast multithreaded blind peptide-spectrum matching engine
 * for Anthropic Conjecture #4 audit (Solirubrobacterales GAA -> homocysteate +35.966986 Da).
 *
 * Completely blind to codon identity (GAA vs GAG) and taxonomy during search & scoring.
 * Supports:
 *  - Fixed Carbamidomethyl Cys (+57.021464 Da) baked into peptide mass
 *  - Competing unmodified search with variable Met-oxidation (+15.994915 Da)
 *    and C13 isotope pick tolerance (0 and -1.003355 Da) so modified hits never
 *    falsely beat unmodified peptides via C13 offset
 *  - Symmetric blind search across N mass shifts (target +35.966986 Da on E,
 *    22+ control shifts on E, plus exact chemical confounds: E+HCl, E+K, D->cysteate,
 *    M->homocysteate, C->cysteate, C->sulfinic) with 1..max_mods sites per peptide
 *  - Exact combinatorial site localization + localization margin (best - 2nd best site)
 *  - High-resolution MS2 y1 free-homocysteate (m/z 184.027420) and -SO3/-H2SO3
 *    neutral-loss forensics on full unpruned spectra
 *
 * Compile: clang -O3 -pthread -lm -o scripts/ms_search scripts/ms_search.c
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>

#define PROTON_MASS   1.007276466812
#define H2O_MASS      18.010564684
#define C13_DIFF      1.0033548378
#define MET_OX_MASS   15.994914620
#define Y1_HCY_MZ     184.027420034
#define Y1_GLU_MZ     148.060434240
#define NL_SO3_MASS   79.956815034
#define NL_H2SO3_MASS 81.972465098

#define MAX_PEAKS_RAW  4096
#define MAX_PEAKS_FILT 160
#define MAX_PEP_LEN    64
#define MAX_SHIFTS     64
#define MAX_MOD_SITES  4
#define BIN_SCALE      20.0   /* 0.05 Da bins -> +-0.025 Da (+-1 neighbor = +-0.05 Da fast prefilter) */
#define N_MZ_BINS      44000  /* covers 0..2200 Da */

static double AA_MASS[128];

static void init_aa_masses(void) {
    for (int i = 0; i < 128; i++) AA_MASS[i] = 0.0;
    AA_MASS['G'] = 57.021463723;
    AA_MASS['A'] = 71.037113787;
    AA_MASS['S'] = 87.032028407;
    AA_MASS['P'] = 97.052763851;
    AA_MASS['V'] = 99.068413915;
    AA_MASS['T'] = 101.047678471;
    AA_MASS['C'] = 103.009184505 + 57.021463723; /* fixed Carbamidomethyl C */
    AA_MASS['I'] = 113.084063979;
    AA_MASS['L'] = 113.084063979;
    AA_MASS['N'] = 114.042927446;
    AA_MASS['D'] = 115.026943031;
    AA_MASS['Q'] = 128.058577510;
    AA_MASS['K'] = 128.094963018;
    AA_MASS['E'] = 129.042593095;
    AA_MASS['M'] = 131.040484633;
    AA_MASS['H'] = 137.058911862;
    AA_MASS['F'] = 147.068413915;
    AA_MASS['R'] = 156.101111028;
    AA_MASS['Y'] = 163.063328535;
    AA_MASS['W'] = 186.079312954;
}

typedef struct {
    double mass;       /* neutral monoisotopic mass */
    uint32_t pep_id;   /* original peptide ID */
    uint32_t seq_off;  /* offset into seq_arena */
    uint8_t len;
    uint8_t is_decoy;
    uint8_t n_E;
    uint8_t n_D;
    uint8_t n_M;
    uint8_t n_C;
} Peptide;

typedef struct {
    int id;
    char name[48];
    char target_aa;
    double delta_mass;
    int max_mods;
} ShiftDef;

typedef struct {
    double mz;
    float rel_int;     /* normalized to base peak (0..1) */
    float sqrt_int;    /* sqrt(rel_int) */
} Peak;

typedef struct {
    char file_tag[128];
    int scan;
    int charge;
    double pepmass;
    double obs_neutral;
    int n_raw;
    int n_filt;
    Peak *raw_peaks;
    Peak *filt_peaks;
} Spectrum;

typedef struct {
    double hyperscore;
    double loc_margin;
    int matched_ions;
    int matched_b;
    int matched_y;
    int backbone_cov;
    uint32_t pep_idx;      /* index into sorted peptides[] */
    uint32_t pep_id;
    uint8_t is_decoy;
    uint8_t n_mods;
    uint8_t mod_pos[MAX_MOD_SITES];
    double ppm_err;
    int met_ox_pos;        /* -1 if none */
} MatchResult;

/* Global read-only search structures */
static Peptide *g_peps = NULL;
static size_t g_n_peps = 0;
static char *g_seq_arena = NULL;
static ShiftDef g_shifts[MAX_SHIFTS];
static int g_n_shifts = 0;
static Spectrum *g_specs = NULL;
static size_t g_n_specs = 0;

/* Search parameters */
static double g_prec_ppm = 10.0;
static double g_frag_ppm = 20.0;
static double g_frag_min_da = 0.015;
static double g_min_report_score = 12.0;
static double g_min_unmod_report_score = 16.0;
static int g_n_threads = 8;

static int cmp_peptide_mass(const void *a, const void *b) {
    double ma = ((const Peptide *)a)->mass;
    double mb = ((const Peptide *)b)->mass;
    return (ma < mb) ? -1 : (ma > mb) ? 1 : 0;
}

static int cmp_peak_mz(const void *a, const void *b) {
    double ma = ((const Peak *)a)->mz;
    double mb = ((const Peak *)b)->mz;
    return (ma < mb) ? -1 : (ma > mb) ? 1 : 0;
}

static int cmp_peak_int_desc(const void *a, const void *b) {
    float ia = ((const Peak *)a)->rel_int;
    float ib = ((const Peak *)b)->rel_int;
    return (ia > ib) ? -1 : (ia < ib) ? 1 : 0;
}

/* Binary search for first peptide with mass >= target */
static size_t lower_bound_mass(double target) {
    size_t lo = 0, hi = g_n_peps;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        if (g_peps[mid].mass < target) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* Binary search for closest peak in sorted Peak array within tolerance */
static inline int match_peak(const Peak *peaks, int n, double target_mz, double tol_ppm, double min_da, float *out_sqrt_int, double *out_ppm) {
    if (n <= 0) return 0;
    double tol = target_mz * tol_ppm * 1e-6;
    if (tol < min_da) tol = min_da;
    double lo_mz = target_mz - tol;
    double hi_mz = target_mz + tol;

    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) >> 1;
        if (peaks[mid].mz < lo_mz) lo = mid + 1;
        else hi = mid;
    }
    int best = -1;
    float best_int = -1.0f;
    for (int i = lo; i < n && peaks[i].mz <= hi_mz; i++) {
        if (peaks[i].rel_int > best_int) {
            best_int = peaks[i].rel_int;
            best = i;
        }
    }
    if (best >= 0) {
        if (out_sqrt_int) *out_sqrt_int = peaks[best].sqrt_int;
        if (out_ppm) *out_ppm = (peaks[best].mz - target_mz) / target_mz * 1e6;
        return 1;
    }
    return 0;
}

/* Precomputed per-spectrum O(1) fragment-bin table (stack/thread-local, 44 KB -> fits in L1 cache!) */
static void build_spec_bitmap(const Spectrum *sp, uint8_t *bmap) {
    memset(bmap, 0, N_MZ_BINS);
    for (int i = 0; i < sp->n_filt; i++) {
        int b = (int)(sp->filt_peaks[i].mz * BIN_SCALE + 0.5);
        if (b >= 1 && b < N_MZ_BINS - 1) {
            bmap[b - 1] = 1;
            bmap[b] = 1;
            bmap[b + 1] = 1;
        }
    }
}

/* Score a peptide sequence with given per-residue delta array using O(1) bitmap prefilter + exact ppm refinement */
static void score_peptide_config(
    const Spectrum *sp,
    const uint8_t *bmap,
    const char *seq,
    int len,
    const double *base_prefix,
    const double *res_delta,
    double min_beat_score,
    double *out_hyper,
    int *out_ions,
    int *out_nb,
    int *out_ny,
    int *out_cov
) {
    (void)seq;
    double prefix[MAX_PEP_LEN];
    double cum_d = 0.0;
    if (res_delta) {
        for (int i = 0; i < len; i++) {
            cum_d += res_delta[i];
            prefix[i] = base_prefix[i] + cum_d;
        }
    } else {
        memcpy(prefix, base_prefix, (size_t)len * sizeof(double));
    }
    double total_res = prefix[len - 1];

    /* Fast O(1) bitmap ion count prefilter (superset of exact +-20 ppm matches!) */
    int use_z2 = (sp->charge >= 3);
    int approx_b = 0, approx_y = 0;
    for (int i = 0; i < len - 1; i++) {
        double bm1 = prefix[i] + PROTON_MASS;
        int bb = (int)(bm1 * BIN_SCALE + 0.5);
        if ((unsigned)bb < N_MZ_BINS && bmap[bb]) approx_b++;
        double ym1 = (total_res - prefix[i]) + H2O_MASS + PROTON_MASS;
        int yb = (int)(ym1 * BIN_SCALE + 0.5);
        if ((unsigned)yb < N_MZ_BINS && bmap[yb]) approx_y++;
        if (use_z2) {
            if (i >= 1) {
                double bm2 = (prefix[i] + 2.0 * PROTON_MASS) * 0.5;
                int bb2 = (int)(bm2 * BIN_SCALE + 0.5);
                if ((unsigned)bb2 < N_MZ_BINS && bmap[bb2]) approx_b++;
            }
            if (len - 1 - i >= 2) {
                double ym2 = ((total_res - prefix[i]) + H2O_MASS + 2.0 * PROTON_MASS) * 0.5;
                int yb2 = (int)(ym2 * BIN_SCALE + 0.5);
                if ((unsigned)yb2 < N_MZ_BINS && bmap[yb2]) approx_y++;
            }
        }
    }
    if (approx_b + approx_y < 4) {
        *out_hyper = 0.0; *out_ions = 0; *out_nb = 0; *out_ny = 0; *out_cov = 0;
        return;
    }
    /* Upper-bound hyperscore pruning: max possible sum_int <= approx_b + approx_y */
    double upper_h = log(1.0 + 100.0 * (double)(approx_b + approx_y)) + lgamma((double)approx_b + 1.0) + lgamma((double)approx_y + 1.0);
    if (upper_h <= min_beat_score) {
        *out_hyper = 0.0; *out_ions = 0; *out_nb = 0; *out_ny = 0; *out_cov = 0;
        return;
    }

    int nb = 0, ny = 0;
    double sum_int = 0.0;
    uint8_t cov[MAX_PEP_LEN];
    memset(cov, 0, (size_t)len);

    const Peak *peaks = sp->filt_peaks;
    int np = sp->n_filt;

    for (int i = 0; i < len - 1; i++) {
        double bm1 = prefix[i] + PROTON_MASS;
        float si = 0.0f;
        int bb = (int)(bm1 * BIN_SCALE + 0.5);
        if ((unsigned)bb < N_MZ_BINS && bmap[bb] && match_peak(peaks, np, bm1, g_frag_ppm, g_frag_min_da, &si, NULL)) {
            nb++;
            sum_int += si;
            cov[i] = 1;
        }
        double ym1 = (total_res - prefix[i]) + H2O_MASS + PROTON_MASS;
        int yb = (int)(ym1 * BIN_SCALE + 0.5);
        if ((unsigned)yb < N_MZ_BINS && bmap[yb] && match_peak(peaks, np, ym1, g_frag_ppm, g_frag_min_da, &si, NULL)) {
            ny++;
            sum_int += si;
            cov[i] = 1;
        }
        if (use_z2) {
            if (i >= 1) {
                double bm2 = (prefix[i] + 2.0 * PROTON_MASS) * 0.5;
                int bb2 = (int)(bm2 * BIN_SCALE + 0.5);
                if ((unsigned)bb2 < N_MZ_BINS && bmap[bb2] && match_peak(peaks, np, bm2, g_frag_ppm, g_frag_min_da, &si, NULL)) {
                    nb++;
                    sum_int += si * 0.7;
                    cov[i] = 1;
                }
            }
            if (len - 1 - i >= 2) {
                double ym2 = ((total_res - prefix[i]) + H2O_MASS + 2.0 * PROTON_MASS) * 0.5;
                int yb2 = (int)(ym2 * BIN_SCALE + 0.5);
                if ((unsigned)yb2 < N_MZ_BINS && bmap[yb2] && match_peak(peaks, np, ym2, g_frag_ppm, g_frag_min_da, &si, NULL)) {
                    ny++;
                    sum_int += si * 0.7;
                    cov[i] = 1;
                }
            }
        }
    }

    int ncov = 0;
    for (int i = 0; i < len - 1; i++) ncov += cov[i];

    double hyper = 0.0;
    if (nb + ny > 0) {
        hyper = log(1.0 + 100.0 * sum_int) + lgamma((double)nb + 1.0) + lgamma((double)ny + 1.0);
    }
    *out_hyper = hyper;
    *out_ions = nb + ny;
    *out_nb = nb;
    *out_ny = ny;
    *out_cov = ncov;
}

/* Check y1 free homocysteate and -SO3 / -H2SO3 neutral losses on RAW unpruned spectrum */
static void check_forensics(
    const Spectrum *sp,
    const char *seq,
    int len,
    const uint8_t *mod_pos,
    int n_mods,
    double delta_mass,
    int *out_y1_hcy,
    double *out_y1_hcy_ppm,
    double *out_y1_hcy_relint,
    int *out_y1_glu,
    int *out_nl_so3,
    int *out_nl_h2so3,
    int *out_nl_tested
) {
    *out_y1_hcy = 0; *out_y1_hcy_ppm = 999.0; *out_y1_hcy_relint = 0.0;
    *out_y1_glu = 0; *out_nl_so3 = 0; *out_nl_h2so3 = 0; *out_nl_tested = 0;

    float si = 0.0f;
    double ppm = 0.0;
    if (match_peak(sp->raw_peaks, sp->n_raw, Y1_HCY_MZ, 15.0, 0.005, &si, &ppm)) {
        *out_y1_hcy = 1;
        *out_y1_hcy_ppm = ppm;
        *out_y1_hcy_relint = (double)(si * si);
    }
    if (match_peak(sp->raw_peaks, sp->n_raw, Y1_GLU_MZ, 15.0, 0.005, &si, &ppm)) {
        *out_y1_glu = 1;
    }

    double res_delta[MAX_PEP_LEN];
    uint8_t is_mod[MAX_PEP_LEN];
    memset(res_delta, 0, sizeof(res_delta));
    memset(is_mod, 0, sizeof(is_mod));
    for (int k = 0; k < n_mods; k++) {
        res_delta[mod_pos[k]] = delta_mass;
        is_mod[mod_pos[k]] = 1;
    }

    double prefix[MAX_PEP_LEN];
    int mod_pref[MAX_PEP_LEN];
    double m = 0.0;
    int mc = 0;
    for (int i = 0; i < len; i++) {
        m += AA_MASS[(unsigned char)seq[i]] + res_delta[i];
        mc += is_mod[i];
        prefix[i] = m;
        mod_pref[i] = mc;
    }
    double total_res = m;

    int nl_so3 = 0, nl_h2so3 = 0, tested = 0;
    /* Check precursor neutral loss */
    if (sp->charge >= 1) {
        double p_so3 = (sp->obs_neutral - NL_SO3_MASS + sp->charge * PROTON_MASS) / sp->charge;
        double p_h2so3 = (sp->obs_neutral - NL_H2SO3_MASS + sp->charge * PROTON_MASS) / sp->charge;
        tested++;
        if (match_peak(sp->raw_peaks, sp->n_raw, p_so3, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_so3++;
        if (match_peak(sp->raw_peaks, sp->n_raw, p_h2so3, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_h2so3++;
    }
    /* Check fragment b+/y+ neutral losses ONLY for matched modified fragment ions */
    for (int i = 0; i < len - 1; i++) {
        if (mod_pref[i] > 0) {
            double bm1 = prefix[i] + PROTON_MASS;
            if (match_peak(sp->raw_peaks, sp->n_raw, bm1, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) {
                tested++;
                if (bm1 - NL_SO3_MASS > 100.0 && match_peak(sp->raw_peaks, sp->n_raw, bm1 - NL_SO3_MASS, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_so3++;
                if (bm1 - NL_H2SO3_MASS > 100.0 && match_peak(sp->raw_peaks, sp->n_raw, bm1 - NL_H2SO3_MASS, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_h2so3++;
            }
        }
        if (n_mods - mod_pref[i] > 0) {
            double ym1 = (total_res - prefix[i]) + H2O_MASS + PROTON_MASS;
            if (match_peak(sp->raw_peaks, sp->n_raw, ym1, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) {
                tested++;
                if (ym1 - NL_SO3_MASS > 100.0 && match_peak(sp->raw_peaks, sp->n_raw, ym1 - NL_SO3_MASS, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_so3++;
                if (ym1 - NL_H2SO3_MASS > 100.0 && match_peak(sp->raw_peaks, sp->n_raw, ym1 - NL_H2SO3_MASS, g_frag_ppm, g_frag_min_da, &si, NULL) && si * si >= 0.02f) nl_h2so3++;
            }
        }
    }
    *out_nl_so3 = nl_so3;
    *out_nl_h2so3 = nl_h2so3;
    *out_nl_tested = tested;
}

/* Enumerate combinations of n_mods sites out of n_sites */
static void eval_peptide_mods(
    const Spectrum *sp,
    const uint8_t *bmap,
    size_t pep_idx,
    char target_aa,
    double delta_mass,
    int n_mods,
    double ppm_err,
    MatchResult *best
) {
    const Peptide *p = &g_peps[pep_idx];
    const char *seq = g_seq_arena + p->seq_off;
    int len = p->len;

    uint8_t sites[MAX_PEP_LEN];
    double base_prefix[MAX_PEP_LEN];
    int ns = 0;
    double bm = 0.0;
    for (int i = 0; i < len; i++) {
        bm += AA_MASS[(unsigned char)seq[i]];
        base_prefix[i] = bm;
        if (seq[i] == target_aa) sites[ns++] = (uint8_t)i;
    }
    if (ns < n_mods) return;
    if (ns > 7 && n_mods >= 3) return;

    double res_delta[MAX_PEP_LEN];
    memset(res_delta, 0, (size_t)len * sizeof(double));

    double prune = (best->hyperscore > 8.0) ? (best->hyperscore - 5.0) : 0.0;
    double pep_best = -1.0, pep_second = -1.0;
    int best_ions = 0, best_nb = 0, best_ny = 0, best_cov = 0;
    uint8_t best_pos[MAX_MOD_SITES] = {0, 0, 0, 0};

    if (n_mods == 1) {
        for (int a = 0; a < ns; a++) {
            res_delta[sites[a]] = delta_mass;
            double h; int ions, nb, ny, cov;
            score_peptide_config(sp, bmap, seq, len, base_prefix, res_delta, prune, &h, &ions, &nb, &ny, &cov);
            res_delta[sites[a]] = 0.0;
            if (h > pep_best) {
                pep_second = pep_best;
                pep_best = h; best_ions = ions; best_nb = nb; best_ny = ny; best_cov = cov;
                best_pos[0] = sites[a];
            } else if (h > pep_second) {
                pep_second = h;
            }
        }
    } else if (n_mods == 2) {
        for (int a = 0; a < ns; a++) {
            res_delta[sites[a]] = delta_mass;
            for (int b = a + 1; b < ns; b++) {
                res_delta[sites[b]] = delta_mass;
                double h; int ions, nb, ny, cov;
                score_peptide_config(sp, bmap, seq, len, base_prefix, res_delta, prune, &h, &ions, &nb, &ny, &cov);
                res_delta[sites[b]] = 0.0;
                if (h > pep_best) {
                    pep_second = pep_best;
                    pep_best = h; best_ions = ions; best_nb = nb; best_ny = ny; best_cov = cov;
                    best_pos[0] = sites[a]; best_pos[1] = sites[b];
                } else if (h > pep_second) {
                    pep_second = h;
                }
            }
            res_delta[sites[a]] = 0.0;
        }
    } else if (n_mods == 3) {
        for (int a = 0; a < ns; a++) {
            res_delta[sites[a]] = delta_mass;
            for (int b = a + 1; b < ns; b++) {
                res_delta[sites[b]] = delta_mass;
                for (int c = b + 1; c < ns; c++) {
                    res_delta[sites[c]] = delta_mass;
                    double h; int ions, nb, ny, cov;
                    score_peptide_config(sp, bmap, seq, len, base_prefix, res_delta, prune, &h, &ions, &nb, &ny, &cov);
                    res_delta[sites[c]] = 0.0;
                    if (h > pep_best) {
                        pep_second = pep_best;
                        pep_best = h; best_ions = ions; best_nb = nb; best_ny = ny; best_cov = cov;
                        best_pos[0] = sites[a]; best_pos[1] = sites[b]; best_pos[2] = sites[c];
                    } else if (h > pep_second) {
                        pep_second = h;
                    }
                }
                res_delta[sites[b]] = 0.0;
            }
            res_delta[sites[a]] = 0.0;
        }
    } else if (n_mods == 4) {
        for (int a = 0; a < ns; a++) {
            res_delta[sites[a]] = delta_mass;
            for (int b = a + 1; b < ns; b++) {
                res_delta[sites[b]] = delta_mass;
                for (int c = b + 1; c < ns; c++) {
                    res_delta[sites[c]] = delta_mass;
                    for (int d = c + 1; d < ns; d++) {
                        res_delta[sites[d]] = delta_mass;
                        double h; int ions, nb, ny, cov;
                        score_peptide_config(sp, bmap, seq, len, base_prefix, res_delta, prune, &h, &ions, &nb, &ny, &cov);
                        res_delta[sites[d]] = 0.0;
                        if (h > pep_best) {
                            pep_second = pep_best;
                            pep_best = h; best_ions = ions; best_nb = nb; best_ny = ny; best_cov = cov;
                            best_pos[0] = sites[a]; best_pos[1] = sites[b]; best_pos[2] = sites[c]; best_pos[3] = sites[d];
                        } else if (h > pep_second) {
                            pep_second = h;
                        }
                    }
                    res_delta[sites[c]] = 0.0;
                }
                res_delta[sites[b]] = 0.0;
            }
            res_delta[sites[a]] = 0.0;
        }
    }

    if (pep_best > best->hyperscore) {
        best->hyperscore = pep_best;
        best->loc_margin = (pep_second >= 0.0) ? (pep_best - pep_second) : pep_best;
        best->matched_ions = best_ions;
        best->matched_b = best_nb;
        best->matched_y = best_ny;
        best->backbone_cov = best_cov;
        best->pep_idx = (uint32_t)pep_idx;
        best->pep_id = p->pep_id;
        best->is_decoy = p->is_decoy;
        best->n_mods = (uint8_t)n_mods;
        memcpy(best->mod_pos, best_pos, MAX_MOD_SITES);
        best->ppm_err = ppm_err;
        best->met_ox_pos = -1;
    }
}

static inline int has_enough_aa(const Peptide *p, char aa, int n) {
    if (aa == 'E') return p->n_E >= n;
    if (aa == 'D') return p->n_D >= n;
    if (aa == 'M') return p->n_M >= n;
    if (aa == 'C') return p->n_C >= n;
    return 1;
}

typedef struct {
    int tid;
    size_t start_idx;
    size_t end_idx;
    FILE *out_mod;
    FILE *out_unmod;
    /* Per-shift histogram: [shift][is_decoy][score_bin 0..99] for fast FDR without giant I/O */
    uint32_t hist_all[MAX_SHIFTS + 1][2][100];
    uint32_t hist_delta3[MAX_SHIFTS + 1][2][100];
} WorkerArgs;

static void *worker_fn(void *arg) {
    WorkerArgs *wa = (WorkerArgs *)arg;
    memset(wa->hist_all, 0, sizeof(wa->hist_all));
    memset(wa->hist_delta3, 0, sizeof(wa->hist_delta3));
    uint8_t bmap[N_MZ_BINS];

    for (size_t si = wa->start_idx; si < wa->end_idx; si++) {
        if (wa->tid == 0 && (si - wa->start_idx) % 5000 == 0 && si > wa->start_idx) {
            fprintf(stderr, "[ms_search] T0 progress: %zu / %zu spectra\n", si - wa->start_idx, wa->end_idx - wa->start_idx);
        }
        const Spectrum *sp = &g_specs[si];
        if (sp->n_filt < 6 || sp->obs_neutral < 500.0 || sp->obs_neutral > 5000.0) continue;
        build_spec_bitmap(sp, bmap);

        double prec_tol_da = sp->obs_neutral * g_prec_ppm * 1e-6;

        /* 1. Competing unmodified search: 0 mod + C13 isotope error (-1.003355) + 1x Met-Ox (+15.994915) */
        MatchResult best_unmod;
        memset(&best_unmod, 0, sizeof(best_unmod));
        best_unmod.hyperscore = -1.0;
        best_unmod.met_ox_pos = -1;

        double unmod_targets[3] = {
            sp->obs_neutral,
            sp->obs_neutral - C13_DIFF,
            sp->obs_neutral - MET_OX_MASS
        };
        for (int ut = 0; ut < 3; ut++) {
            double tm = unmod_targets[ut];
            size_t idx = lower_bound_mass(tm - prec_tol_da);
            for (; idx < g_n_peps && g_peps[idx].mass <= tm + prec_tol_da; idx++) {
                const Peptide *p = &g_peps[idx];
                if (ut == 2 && p->n_M == 0) continue;
                const char *seq = g_seq_arena + p->seq_off;
                double base_prefix[MAX_PEP_LEN];
                double bm = 0.0;
                for (int i = 0; i < p->len; i++) { bm += AA_MASS[(unsigned char)seq[i]]; base_prefix[i] = bm; }
                double ppm_err = (tm - p->mass) / sp->obs_neutral * 1e6;
                if (ut < 2) {
                    double h; int ions, nb, ny, cov;
                    score_peptide_config(sp, bmap, seq, p->len, base_prefix, NULL, best_unmod.hyperscore, &h, &ions, &nb, &ny, &cov);
                    if (h > best_unmod.hyperscore) {
                        best_unmod.hyperscore = h;
                        best_unmod.matched_ions = ions;
                        best_unmod.matched_b = nb;
                        best_unmod.matched_y = ny;
                        best_unmod.backbone_cov = cov;
                        best_unmod.pep_idx = (uint32_t)idx;
                        best_unmod.pep_id = p->pep_id;
                        best_unmod.is_decoy = p->is_decoy;
                        best_unmod.ppm_err = ppm_err;
                        best_unmod.met_ox_pos = (ut == 1) ? -2 : -1;
                    }
                } else {
                    double res_delta[MAX_PEP_LEN];
                    memset(res_delta, 0, (size_t)p->len * sizeof(double));
                    for (int mpos = 0; mpos < p->len; mpos++) {
                        if (seq[mpos] == 'M') {
                            res_delta[mpos] = MET_OX_MASS;
                            double h; int ions, nb, ny, cov;
                            score_peptide_config(sp, bmap, seq, p->len, base_prefix, res_delta, best_unmod.hyperscore, &h, &ions, &nb, &ny, &cov);
                            res_delta[mpos] = 0.0;
                            if (h > best_unmod.hyperscore) {
                                best_unmod.hyperscore = h;
                                best_unmod.matched_ions = ions;
                                best_unmod.matched_b = nb;
                                best_unmod.matched_y = ny;
                                best_unmod.backbone_cov = cov;
                                best_unmod.pep_idx = (uint32_t)idx;
                                best_unmod.pep_id = p->pep_id;
                                best_unmod.is_decoy = p->is_decoy;
                                best_unmod.ppm_err = ppm_err;
                                best_unmod.met_ox_pos = mpos;
                            }
                        }
                    }
                }
            }
        }

        if (best_unmod.hyperscore > 0.0) {
            int bin = (int)best_unmod.hyperscore;
            if (bin < 0) bin = 0;
            if (bin > 99) bin = 99;
            wa->hist_all[0][best_unmod.is_decoy][bin]++;
            if (best_unmod.hyperscore >= g_min_unmod_report_score && wa->out_unmod) {
                const Peptide *up = &g_peps[best_unmod.pep_idx];
                fprintf(wa->out_unmod, "%s\t%d\t%d\t%.6f\t%u\t%.*s\t%u\t%.3f\t%.3f\t%d\t%d\t%d\n",
                        sp->file_tag, sp->scan, sp->charge, sp->pepmass,
                        best_unmod.pep_id, up->len, g_seq_arena + up->seq_off,
                        best_unmod.is_decoy, best_unmod.ppm_err, best_unmod.hyperscore,
                        best_unmod.matched_ions, best_unmod.backbone_cov, best_unmod.met_ox_pos);
            }
        }

        double unmod_base = (best_unmod.hyperscore > 0.0) ? best_unmod.hyperscore : 0.0;

        /* 2. Blind search across ALL shifts (target + controls + chemical confounds) */
        for (int sh = 0; sh < g_n_shifts; sh++) {
            const ShiftDef *sd = &g_shifts[sh];
            MatchResult best_mod;
            memset(&best_mod, 0, sizeof(best_mod));
            best_mod.hyperscore = -1.0;

            for (int nm = 1; nm <= sd->max_mods; nm++) {
                double tm = sp->obs_neutral - nm * sd->delta_mass;
                if (tm < 450.0) continue;
                size_t idx = lower_bound_mass(tm - prec_tol_da);
                for (; idx < g_n_peps && g_peps[idx].mass <= tm + prec_tol_da; idx++) {
                    const Peptide *p = &g_peps[idx];
                    if (!has_enough_aa(p, sd->target_aa, nm)) continue;
                    double ppm_err = (tm - p->mass) / sp->obs_neutral * 1e6;
                    eval_peptide_mods(sp, bmap, idx, sd->target_aa, sd->delta_mass, nm, ppm_err, &best_mod);
                }
            }

            if (best_mod.hyperscore > 0.0) {
                double delta_u = best_mod.hyperscore - unmod_base;
                int bin = (int)best_mod.hyperscore;
                if (bin < 0) bin = 0;
                if (bin > 99) bin = 99;
                wa->hist_all[sh + 1][best_mod.is_decoy][bin]++;
                if (delta_u >= 3.0) {
                    wa->hist_delta3[sh + 1][best_mod.is_decoy][bin]++;
                }
                if (best_mod.hyperscore >= g_min_report_score && delta_u >= 1.5 && wa->out_mod) {
                    const Peptide *mp = &g_peps[best_mod.pep_idx];
                    const char *mseq = g_seq_arena + mp->seq_off;
                    int y1_hcy = 0, y1_glu = 0, nl_so3 = 0, nl_h2so3 = 0, nl_tested = 0;
                    double y1_ppm = 999.0, y1_rel = 0.0;
                    check_forensics(sp, mseq, mp->len, best_mod.mod_pos, best_mod.n_mods, sd->delta_mass,
                                    &y1_hcy, &y1_ppm, &y1_rel, &y1_glu, &nl_so3, &nl_h2so3, &nl_tested);
                    char pos_buf[32];
                    pos_buf[0] = '\0';
                    for (int k = 0; k < best_mod.n_mods; k++) {
                        char tmp[8];
                        snprintf(tmp, sizeof(tmp), "%s%u", (k > 0 ? "," : ""), best_mod.mod_pos[k]);
                        strcat(pos_buf, tmp);
                    }
                    const char *useq = (best_unmod.hyperscore > 0.0) ? (g_seq_arena + g_peps[best_unmod.pep_idx].seq_off) : "-";
                    int ulen = (best_unmod.hyperscore > 0.0) ? g_peps[best_unmod.pep_idx].len : 1;
                    fprintf(wa->out_mod,
                            "%s\t%d\t%d\t%.6f\t%.6f\t%s\t%u\t%.*s\t%u\t%u\t%s\t%.3f\t%.3f\t%d\t%d\t%d\t%d\t%.3f\t%.3f\t%.*s\t%u\t%.3f\t%d\t%.2f\t%.4f\t%d\t%d\t%d\t%d\n",
                            sp->file_tag, sp->scan, sp->charge, sp->pepmass, sp->obs_neutral,
                            sd->name, best_mod.pep_id, mp->len, mseq, best_mod.is_decoy,
                            best_mod.n_mods, pos_buf, best_mod.ppm_err, best_mod.hyperscore,
                            best_mod.matched_ions, best_mod.matched_b, best_mod.matched_y,
                            best_mod.backbone_cov, best_mod.loc_margin,
                            unmod_base, ulen, useq, best_unmod.is_decoy, delta_u,
                            y1_hcy, y1_ppm, y1_rel, y1_glu, nl_so3, nl_h2so3, nl_tested);
                }
            }
        }
    }
    return NULL;
}

static void filter_spectrum(Spectrum *sp, Peak *raw_buf, int n_raw) {
    if (n_raw <= 0) { sp->n_raw = 0; sp->n_filt = 0; return; }
    float max_int = 0.0f;
    for (int i = 0; i < n_raw; i++) {
        if (raw_buf[i].rel_int > max_int) max_int = raw_buf[i].rel_int;
    }
    if (max_int <= 0.0f) { sp->n_raw = 0; sp->n_filt = 0; return; }
    for (int i = 0; i < n_raw; i++) {
        raw_buf[i].rel_int /= max_int;
        raw_buf[i].sqrt_int = sqrtf(raw_buf[i].rel_int);
    }
    qsort(raw_buf, (size_t)n_raw, sizeof(Peak), cmp_peak_mz);
    sp->n_raw = n_raw;
    sp->raw_peaks = (Peak *)malloc((size_t)n_raw * sizeof(Peak));
    memcpy(sp->raw_peaks, raw_buf, (size_t)n_raw * sizeof(Peak));

    /* Top 12 peaks per 100 Da window, capped at MAX_PEAKS_FILT */
    Peak filt[MAX_PEAKS_RAW];
    int nf = 0;
    int i = 0;
    while (i < n_raw) {
        int bin = (int)(raw_buf[i].mz / 100.0);
        int j = i + 1;
        while (j < n_raw && (int)(raw_buf[j].mz / 100.0) == bin) j++;
        int cnt = j - i;
        Peak tmp[512];
        int take_raw = (cnt > 512) ? 512 : cnt;
        memcpy(tmp, raw_buf + i, (size_t)take_raw * sizeof(Peak));
        qsort(tmp, (size_t)take_raw, sizeof(Peak), cmp_peak_int_desc);
        int keep = (take_raw > 12) ? 12 : take_raw;
        for (int k = 0; k < keep && nf < MAX_PEAKS_RAW; k++) filt[nf++] = tmp[k];
        i = j;
    }
    if (nf > MAX_PEAKS_FILT) {
        qsort(filt, (size_t)nf, sizeof(Peak), cmp_peak_int_desc);
        nf = MAX_PEAKS_FILT;
    }
    qsort(filt, (size_t)nf, sizeof(Peak), cmp_peak_mz);
    sp->n_filt = nf;
    sp->filt_peaks = (Peak *)malloc((size_t)nf * sizeof(Peak));
    memcpy(sp->filt_peaks, filt, (size_t)nf * sizeof(Peak));
}

static int load_peptides(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror("open peptides"); return -1; }
    size_t cap_peps = 1 << 20;
    size_t cap_arena = 1 << 24;
    g_peps = (Peptide *)malloc(cap_peps * sizeof(Peptide));
    g_seq_arena = (char *)malloc(cap_arena);
    size_t arena_used = 0;
    g_n_peps = 0;

    char line[512];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        uint32_t pid = 0;
        char seq[MAX_PEP_LEN];
        int is_decoy = 0;
        if (sscanf(line, "%u\t%63s\t%d", &pid, seq, &is_decoy) != 3) continue;
        int len = (int)strlen(seq);
        if (len < 6 || len >= MAX_PEP_LEN - 1) continue;
        double mass = H2O_MASS;
        uint8_t nE = 0, nD = 0, nM = 0, nC = 0;
        int ok = 1;
        for (int i = 0; i < len; i++) {
            double am = AA_MASS[(unsigned char)seq[i]];
            if (am <= 0.0) { ok = 0; break; }
            mass += am;
            if (seq[i] == 'E') nE++;
            else if (seq[i] == 'D') nD++;
            else if (seq[i] == 'M') nM++;
            else if (seq[i] == 'C') nC++;
        }
        if (!ok) continue;
        if (g_n_peps == cap_peps) {
            cap_peps *= 2;
            g_peps = (Peptide *)realloc(g_peps, cap_peps * sizeof(Peptide));
        }
        if (arena_used + (size_t)len + 1 >= cap_arena) {
            cap_arena *= 2;
            g_seq_arena = (char *)realloc(g_seq_arena, cap_arena);
        }
        Peptide *p = &g_peps[g_n_peps++];
        p->mass = mass;
        p->pep_id = pid;
        p->seq_off = (uint32_t)arena_used;
        p->len = (uint8_t)len;
        p->is_decoy = (uint8_t)is_decoy;
        p->n_E = nE; p->n_D = nD; p->n_M = nM; p->n_C = nC;
        memcpy(g_seq_arena + arena_used, seq, (size_t)len + 1);
        arena_used += (size_t)len + 1;
    }
    fclose(f);
    qsort(g_peps, g_n_peps, sizeof(Peptide), cmp_peptide_mass);
    fprintf(stderr, "[ms_search] Loaded & sorted %zu peptides (%.1f MB arena)\n", g_n_peps, arena_used / 1e6);
    return 0;
}

static int load_shifts(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror("open shifts"); return -1; }
    char line[256];
    g_n_shifts = 0;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        ShiftDef *sd = &g_shifts[g_n_shifts];
        char aa_str[8];
        if (sscanf(line, "%47s\t%7s\t%lf\t%d", sd->name, aa_str, &sd->delta_mass, &sd->max_mods) != 4) continue;
        sd->id = g_n_shifts;
        sd->target_aa = aa_str[0];
        if (sd->max_mods > MAX_MOD_SITES) sd->max_mods = MAX_MOD_SITES;
        g_n_shifts++;
        if (g_n_shifts >= MAX_SHIFTS) break;
    }
    fclose(f);
    fprintf(stderr, "[ms_search] Loaded %d mass-shift channels\n", g_n_shifts);
    return 0;
}

/* Load spectra from a simple stream/file format: MGF (possibly multiple concatenated with #FILE <tag>) */
static int load_spectra_mgf(const char *mgf_list_path) {
    FILE *fl = fopen(mgf_list_path, "r");
    if (!fl) { perror("open mgf_list"); return -1; }
    size_t cap = 65536;
    g_specs = (Spectrum *)malloc(cap * sizeof(Spectrum));
    g_n_specs = 0;

    Peak raw_buf[MAX_PEAKS_RAW];
    char entry[512];
    while (fgets(entry, sizeof(entry), fl)) {
        char *nl = strchr(entry, '\n'); if (nl) *nl = '\0';
        if (entry[0] == '\0' || entry[0] == '#') continue;
        char fpath[384], ftag[128];
        if (sscanf(entry, "%127s\t%383s", ftag, fpath) != 2) continue;

        int is_gz = (strlen(fpath) > 3 && strcmp(fpath + strlen(fpath) - 3, ".gz") == 0);
        FILE *f = NULL;
        if (is_gz) {
            char cmd[512];
            snprintf(cmd, sizeof(cmd), "gzip -dc '%s'", fpath);
            f = popen(cmd, "r");
        } else {
            f = fopen(fpath, "r");
        }
        if (!f) { fprintf(stderr, "WARN: cannot open %s\n", fpath); continue; }

        char line[1024];
        int in_ions = 0;
        int scan = 0, charge = 2, n_raw = 0;
        double pepmass = 0.0;
        int fallback_scan = 0;

        while (fgets(line, sizeof(line), f)) {
            if (strncmp(line, "BEGIN IONS", 10) == 0) {
                in_ions = 1; scan = 0; charge = 2; pepmass = 0.0; n_raw = 0; fallback_scan++;
            } else if (strncmp(line, "END IONS", 8) == 0) {
                if (in_ions && pepmass > 0.0 && charge >= 2 && charge <= 5 && n_raw >= 6) {
                    if (g_n_specs == cap) {
                        cap *= 2;
                        g_specs = (Spectrum *)realloc(g_specs, cap * sizeof(Spectrum));
                    }
                    Spectrum *sp = &g_specs[g_n_specs++];
                    strncpy(sp->file_tag, ftag, sizeof(sp->file_tag) - 1);
                    sp->file_tag[sizeof(sp->file_tag) - 1] = '\0';
                    sp->scan = (scan > 0) ? scan : fallback_scan;
                    sp->charge = charge;
                    sp->pepmass = pepmass;
                    sp->obs_neutral = (pepmass - PROTON_MASS) * charge;
                    filter_spectrum(sp, raw_buf, n_raw);
                }
                in_ions = 0;
            } else if (in_ions) {
                if (strncmp(line, "TITLE=", 6) == 0) {
                    char *sc = strstr(line, "scan=");
                    if (sc) scan = atoi(sc + 5);
                    else {
                        /* PXD019912 MGF format: TITLE=... .1234.1234.2 or Scan:1234 */
                        char *dot = strrchr(line, '.');
                        if (dot) {
                            char *p = dot - 1;
                            while (p > line && *p != '.') p--;
                            if (*p == '.') scan = atoi(p + 1);
                        }
                    }
                } else if (strncmp(line, "SCANS=", 6) == 0) {
                    scan = atoi(line + 6);
                } else if (strncmp(line, "PEPMASS=", 8) == 0) {
                    pepmass = atof(line + 8);
                } else if (strncmp(line, "CHARGE=", 7) == 0) {
                    charge = atoi(line + 7);
                } else if (line[0] >= '0' && line[0] <= '9') {
                    if (n_raw < MAX_PEAKS_RAW) {
                        double mz = 0.0, inten = 0.0;
                        if (sscanf(line, "%lf %lf", &mz, &inten) == 2 && inten > 0.0) {
                            raw_buf[n_raw].mz = mz;
                            raw_buf[n_raw].rel_int = (float)inten;
                            n_raw++;
                        }
                    }
                }
            }
        }
        if (is_gz) pclose(f); else fclose(f);
    }
    fclose(fl);
    fprintf(stderr, "[ms_search] Loaded %zu MS2 spectra\n", g_n_specs);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <peptides.tsv> <shifts.tsv> <mgf_list.tsv> <out_mod.tsv> <out_unmod.tsv> <out_hist.tsv> [prec_ppm=10] [frag_ppm=20] [frag_min_da=0.015] [min_score=12] [threads=8]\n", argv[0]);
        return 1;
    }
    init_aa_masses();
    const char *pep_path = argv[1];
    const char *shift_path = argv[2];
    const char *mgf_list = argv[3];
    const char *out_mod_path = argv[4];
    const char *out_unmod_path = argv[5];
    const char *out_hist_path = argv[6];
    if (argc > 7) g_prec_ppm = atof(argv[7]);
    if (argc > 8) g_frag_ppm = atof(argv[8]);
    if (argc > 9) g_frag_min_da = atof(argv[9]);
    if (argc > 10) g_min_report_score = atof(argv[10]);
    if (argc > 11) g_n_threads = atoi(argv[11]);

    if (load_peptides(pep_path) != 0) return 1;
    if (load_shifts(shift_path) != 0) return 1;
    if (load_spectra_mgf(mgf_list) != 0) return 1;

    pthread_t threads[32];
    WorkerArgs args[32];
    char mod_tmp[32][256], unmod_tmp[32][256];
    if (g_n_threads > 32) g_n_threads = 32;
    size_t chunk = (g_n_specs + (size_t)g_n_threads - 1) / (size_t)g_n_threads;

    for (int t = 0; t < g_n_threads; t++) {
        args[t].tid = t;
        args[t].start_idx = (size_t)t * chunk;
        args[t].end_idx = ((size_t)(t + 1) * chunk < g_n_specs) ? (size_t)(t + 1) * chunk : g_n_specs;
        snprintf(mod_tmp[t], sizeof(mod_tmp[t]), "%s.part%d", out_mod_path, t);
        snprintf(unmod_tmp[t], sizeof(unmod_tmp[t]), "%s.part%d", out_unmod_path, t);
        args[t].out_mod = fopen(mod_tmp[t], "w");
        args[t].out_unmod = fopen(unmod_tmp[t], "w");
        pthread_create(&threads[t], NULL, worker_fn, &args[t]);
    }

    uint32_t tot_all[MAX_SHIFTS + 1][2][100];
    uint32_t tot_d3[MAX_SHIFTS + 1][2][100];
    memset(tot_all, 0, sizeof(tot_all));
    memset(tot_d3, 0, sizeof(tot_d3));

    for (int t = 0; t < g_n_threads; t++) {
        pthread_join(threads[t], NULL);
        fclose(args[t].out_mod);
        fclose(args[t].out_unmod);
        for (int s = 0; s <= g_n_shifts; s++) {
            for (int d = 0; d < 2; d++) {
                for (int b = 0; b < 100; b++) {
                    tot_all[s][d][b] += args[t].hist_all[s][d][b];
                    tot_d3[s][d][b] += args[t].hist_delta3[s][d][b];
                }
            }
        }
    }

    /* Merge output TSVs */
    FILE *fm = fopen(out_mod_path, "w");
    fprintf(fm, "file\tscan\tcharge\tpepmass\tobs_neutral\tshift\tpep_id\tseq\tis_decoy\tn_mods\tmod_pos\tppm_err\thyperscore\tmatched_ions\tmatched_b\tmatched_y\tbackbone_cov\tloc_margin\tbest_unmod_score\tbest_unmod_seq\tbest_unmod_decoy\tdelta_vs_unmod\ty1_hcy\ty1_hcy_ppm\ty1_hcy_relint\ty1_glu\tnl_so3\tnl_h2so3\tnl_tested\n");
    FILE *fu = fopen(out_unmod_path, "w");
    fprintf(fu, "file\tscan\tcharge\tpepmass\tpep_id\tseq\tis_decoy\tppm_err\thyperscore\tmatched_ions\tbackbone_cov\tmet_ox_pos\n");

    char buf[65536];
    for (int t = 0; t < g_n_threads; t++) {
        FILE *pm = fopen(mod_tmp[t], "r");
        size_t n;
        while ((n = fread(buf, 1, sizeof(buf), pm)) > 0) fwrite(buf, 1, n, fm);
        fclose(pm); remove(mod_tmp[t]);

        FILE *pu = fopen(unmod_tmp[t], "r");
        while ((n = fread(buf, 1, sizeof(buf), pu)) > 0) fwrite(buf, 1, n, fu);
        fclose(pu); remove(unmod_tmp[t]);
    }
    fclose(fm);
    fclose(fu);

    /* Write cumulative histogram table */
    FILE *fh = fopen(out_hist_path, "w");
    fprintf(fh, "shift\tmode\tscore_bin\ttarget_cnt\tdecoy_cnt\n");
    for (int s = 0; s <= g_n_shifts; s++) {
        const char *sname = (s == 0) ? "unmodified" : g_shifts[s - 1].name;
        for (int b = 0; b < 100; b++) {
            if (tot_all[s][0][b] || tot_all[s][1][b])
                fprintf(fh, "%s\tall\t%d\t%u\t%u\n", sname, b, tot_all[s][0][b], tot_all[s][1][b]);
            if (s > 0 && (tot_d3[s][0][b] || tot_d3[s][1][b]))
                fprintf(fh, "%s\tdelta3\t%d\t%u\t%u\n", sname, b, tot_d3[s][0][b], tot_d3[s][1][b]);
        }
    }
    fclose(fh);
    fprintf(stderr, "[ms_search] Done!\n");
    return 0;
}
