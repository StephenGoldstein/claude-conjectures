#!/usr/bin/env python3
"""Pillar 3 (part A): Complete statistical & transparency audit of Conjecture #29.

Recomputes every quantitative claim, sensitivity scenario, exact permutation
partition multiplicity, multiple-testing erosion, power calculation, and
random-baseline check directly from verbatim figures in:
  data/conjecture_29_snapshot_2026-12-26.txt
  data/conjecture_29_figure_text_2026-12-26.txt

Writes:
  data/p3_statistical_audit.json
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.stats.contingency import odds_ratio as scipy_odds_ratio

from _paths import DATA_DIR, pillar_cache


def clean_float(x: float | np.floating | None) -> float | None:
    if x is None:
        return None
    v = float(x)
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def wilson_ci(k: int, n: int, alpha: float = 0.05) -> dict[str, Any]:
    if n <= 0:
        return {"k": k, "n": n, "prop": None, "low": None, "high": None}
    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return {
        "k": k,
        "n": n,
        "prop": round(p, 6),
        "low": round(max(0.0, center - half), 6),
        "high": round(min(1.0, center + half), 6),
    }


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> dict[str, Any]:
    if n <= 0:
        return {"k": k, "n": n, "prop": None, "low": None, "high": None}
    low = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    high = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return {
        "k": k,
        "n": n,
        "prop": round(k / n, 6),
        "low": round(low, 6),
        "high": round(high, 6),
    }


def mid_p_fisher_greater(table: list[list[int]]) -> float:
    a, b = table[0]
    c, d = table[1]
    n1, n2 = a + b, c + d
    k = a + c
    rv = stats.hypergeom(n1 + n2, n1, k)
    return float(rv.sf(a - 1) - 0.5 * rv.pmf(a))


def analyze_2x2(label: str, a: int, b: int, c: int, d: int, note: str = "") -> dict[str, Any]:
    """Table [[a, b], [c, d]]: row 1 = group 1 (a/(a+b)), row 2 = group 2 (c/(c+d))."""
    table = np.array([[a, b], [c, d]], dtype=int)
    n1, n2 = a + b, c + d
    if n1 == 0 or n2 == 0:
        return {
            "label": label,
            "table": [[a, b], [c, d]],
            "note": note,
            "status": "undefined_zero_margin",
        }

    f_two = stats.fisher_exact(table, alternative="two-sided")
    f_gt = stats.fisher_exact(table, alternative="greater")
    f_lt = stats.fisher_exact(table, alternative="less")

    barn_two = stats.barnard_exact(table, alternative="two-sided", pooled=True)
    barn_gt = stats.barnard_exact(table, alternative="greater", pooled=True)

    bosch_two = stats.boschloo_exact(table, alternative="two-sided")
    bosch_gt = stats.boschloo_exact(table, alternative="greater")

    midp_gt = mid_p_fisher_greater([[a, b], [c, d]])

    # Odds ratios: Haldane-Anscombe (+0.5) if any zero cell, plus exact conditional MLE CI
    if min(a, b, c, d) == 0:
        or_haldane = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        se_log = math.sqrt(1 / (a + 0.5) + 1 / (b + 0.5) + 1 / (c + 0.5) + 1 / (d + 0.5))
        or_haldane_ci = [
            round(math.exp(math.log(or_haldane) - 1.959964 * se_log), 4),
            round(math.exp(math.log(or_haldane) + 1.959964 * se_log), 4),
        ]
    else:
        or_haldane = (a * d) / (b * c)
        se_log = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        or_haldane_ci = [
            round(math.exp(math.log(or_haldane) - 1.959964 * se_log), 4),
            round(math.exp(math.log(or_haldane) + 1.959964 * se_log), 4),
        ]

    cond_res = scipy_odds_ratio(table, kind="conditional")
    cond_ci = cond_res.confidence_interval(confidence_level=0.95)
    cond_stat = float(cond_res.statistic)

    return {
        "label": label,
        "table": [[a, b], [c, d]],
        "group1_wilson95": wilson_ci(a, n1),
        "group1_clopper_pearson95": clopper_pearson_ci(a, n1),
        "group2_wilson95": wilson_ci(c, n2),
        "group2_clopper_pearson95": clopper_pearson_ci(c, n2),
        "risk_diff": round(a / n1 - c / n2, 6),
        "fisher_two_sided_p": float(f_two.pvalue),
        "fisher_greater_p": float(f_gt.pvalue),
        "fisher_less_p": float(f_lt.pvalue),
        "fisher_midp_greater_p": midp_gt,
        "barnard_pooled_two_sided_p": float(barn_two.pvalue),
        "barnard_pooled_greater_p": float(barn_gt.pvalue),
        "boschloo_two_sided_p": float(bosch_two.pvalue),
        "boschloo_greater_p": float(bosch_gt.pvalue),
        "odds_ratio_conditional_mle": clean_float(cond_stat),
        "odds_ratio_conditional_mle_str": "inf" if math.isinf(cond_stat) else ("nan" if math.isnan(cond_stat) else f"{cond_stat:.4f}"),
        "odds_ratio_conditional_ci95_low": clean_float(cond_ci.low),
        "odds_ratio_conditional_ci95_high": clean_float(cond_ci.high),
        "odds_ratio_conditional_ci95_high_str": "inf" if math.isinf(cond_ci.high) else f"{cond_ci.high:.4f}",
        "odds_ratio_haldane_0p5": round(or_haldane, 4),
        "odds_ratio_haldane_0p5_ci95": or_haldane_ci,
        "note": note,
    }


def integer_partitions(n: int, max_part: int | None = None) -> list[tuple[int, ...]]:
    if max_part is None:
        max_part = n
    if n == 0:
        return [()]
    parts: list[tuple[int, ...]] = []
    for first in range(min(n, max_part), 0, -1):
        for rest in integer_partitions(n - first, first):
            parts.append((first,) + rest)
    return parts


def exact_multiset_fixed_prob(part: tuple[int, ...]) -> dict[str, Any]:
    n = sum(part)
    num = 1
    for m in part:
        num *= math.factorial(m)
    den = math.factorial(n)
    return {
        "n": n,
        "partition": list(part),
        "distinct_labels": len(part),
        "exact_fraction": f"{num}/{den}",
        "exact_p_all_match": num / den,
    }


def permanent_exact(mat: list[list[int]]) -> int:
    n = len(mat)
    total = 0
    for perm in itertools.permutations(range(n)):
        prod = 1
        for i, j in enumerate(perm):
            if mat[i][j] == 0:
                prod = 0
                break
            prod *= mat[i][j]
        total += prod
    return total


def multiple_testing_profile(p: float, label: str) -> dict[str, Any]:
    def m_star(alpha: float, method: str) -> int:
        if p >= alpha:
            return 1
        if method == "bonferroni":
            return int(math.floor(alpha / p)) + 1
        # Sidak: 1 - (1-p)^M >= alpha => M >= log(1-alpha)/log(1-p)
        return int(math.ceil(math.log(1.0 - alpha) / math.log(1.0 - p)))

    tests_grid = [1, 2, 3, 6, 9, 12, 18, 24, 36, 48]
    grid = {
        str(m): {
            "bonferroni": round(min(1.0, p * m), 6),
            "sidak": round(1.0 - (1.0 - p) ** m, 6),
        }
        for m in tests_grid
    }
    return {
        "label": label,
        "nominal_p": p,
        "bonferroni_m_to_exceed_0.05": m_star(0.05, "bonferroni"),
        "sidak_m_to_exceed_0.05": m_star(0.05, "sidak"),
        "bonferroni_m_to_exceed_0.10": m_star(0.10, "bonferroni"),
        "sidak_m_to_exceed_0.10": m_star(0.10, "sidak"),
        "adjusted_grid": grid,
    }


def fragility_index_controls(a: int, b: int, c: int, d: int, alpha: float = 0.05) -> int:
    """How many controls flip from negative->positive until two-sided Fisher >= alpha."""
    flips = 0
    while flips <= d:
        p = stats.fisher_exact([[a, b], [c + flips, d - flips]], alternative="two-sided").pvalue
        if p >= alpha:
            return flips
        flips += 1
    return -1


def fragility_index_cases(a: int, b: int, c: int, d: int, alpha: float = 0.05) -> int:
    """How many cases flip from positive->negative until two-sided Fisher >= alpha."""
    flips = 0
    while flips <= a:
        p = stats.fisher_exact([[a - flips, b + flips], [c, d]], alternative="two-sided").pvalue
        if p >= alpha:
            return flips
        flips += 1
    return -1


def two_prop_sample_size_80(p1: float, p2: float, alpha: float = 0.05, power: float = 0.80) -> int:
    """Normal-approx per-group sample size (two-sided) for 80% power."""
    z_a = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    p_bar = 0.5 * (p1 + p2)
    num = (z_a * math.sqrt(2.0 * p_bar * (1.0 - p_bar)) + z_b * math.sqrt(p1 * (1.0 - p1) + p2 * (1.0 - p2))) ** 2
    return int(math.ceil(num / ((p1 - p2) ** 2)))


def hop_repeat_null_analysis() -> dict[str, Any]:
    """Exact math for 38/45 lacking an in-frame 2-nt repeat of preceding codon."""
    n = 45
    obs_no_repeat = 38
    obs_repeat = n - obs_no_repeat  # 7

    # Standard 2 downstream in-frame triplets after the stop codon (positions 4-5 and 7-8 of 9-nt insert)
    p_match_uniform_2 = 1.0 - (15.0 / 16.0) ** 2  # 31/256
    p_nomatch_uniform_2 = (15.0 / 16.0) ** 2      # 225/256
    binom_two = stats.binomtest(obs_repeat, n, p_match_uniform_2, alternative="two-sided")
    binom_gt = stats.binomtest(obs_repeat, n, p_match_uniform_2, alternative="greater")
    binom_lt = stats.binomtest(obs_repeat, n, p_match_uniform_2, alternative="less")

    # Also check if stop codon itself (triplet 1) were included (3 triplets) or any sliding dinucleotide (5 offsets in 6 nt)
    p_match_uniform_3 = 1.0 - (15.0 / 16.0) ** 3
    p_match_sliding_5 = 1.0 - (15.0 / 16.0) ** 5  # approximate independence benchmark
    # Exact Monte Carlo / Markov for 5 overlapping dinucleotides in 6 random bases (4^6 = 4096 states, exact!)
    bases = ("A", "C", "G", "U")
    sixmers = ["".join(t) for t in itertools.product(bases, repeat=6)]
    exact_hits_sliding5 = 0
    for d1, d2 in itertools.product(bases, repeat=2):
        dinuc = d1 + d2
        for sm in sixmers:
            if any(sm[i : i + 2] == dinuc for i in range(5)):
                exact_hits_sliding5 += 1
    p_match_sliding_5_exact = exact_hits_sliding5 / (16 * 4096)

    # GC-content sensitivity (independent nucleotide frequencies, same GC for preceding codon[0:2] and insert)
    gc_sensitivity = []
    for gc in (0.30, 0.35, 0.40, 0.50, 0.60, 0.65, 0.70):
        probs = {"A": (1 - gc) / 2, "U": (1 - gc) / 2, "G": gc / 2, "C": gc / 2}
        dinuc_probs = [probs[a] * probs[b] for a in bases for b in bases]
        p_match_gc = sum(p * (1.0 - (1.0 - p) ** 2) for p in dinuc_probs)
        gc_sensitivity.append({
            "gc": gc,
            "p_match_2_triplets": round(p_match_gc, 6),
            "expected_repeat_of_45": round(n * p_match_gc, 3),
            "expected_no_repeat_of_45": round(n * (1.0 - p_match_gc), 3),
            "binom_two_sided_p_obs_7": round(float(stats.binomtest(obs_repeat, n, p_match_gc).pvalue), 6),
        })

    # If preceding codon is specifically constrained to be U-ending: doesn't alter positions 1-2 directly,
    # except via amino-acid composition. Check Alanine (GCN: GC) self-check as illustration:
    # if both preceding & downstream were GC-rich (e.g., Ala-encoding G+C bias in first 2 codon positions).
    return {
        "observed_no_repeat": obs_no_repeat,
        "observed_repeat": obs_repeat,
        "n": n,
        "observed_repeat_wilson95": wilson_ci(obs_repeat, n),
        "observed_repeat_cp95": clopper_pearson_ci(obs_repeat, n),
        "uniform_2_inframe_triplets_after_stop": {
            "exact_p_no_repeat": "225/256",
            "p_no_repeat": round(p_nomatch_uniform_2, 6),
            "p_repeat": round(p_match_uniform_2, 6),
            "expected_no_repeat_of_45": round(n * p_nomatch_uniform_2, 4),
            "expected_repeat_of_45": round(n * p_match_uniform_2, 4),
            "binom_two_sided_p": float(binom_two.pvalue),
            "binom_greater_p_enrichment": float(binom_gt.pvalue),
            "binom_less_p_depletion": float(binom_lt.pvalue),
            "observed_over_expected_repeats": round(obs_repeat / (n * p_match_uniform_2), 4),
        },
        "comparison_3_inframe_triplets_incl_stop": {
            "p_repeat": round(p_match_uniform_3, 6),
            "expected_repeat_of_45": round(n * p_match_uniform_3, 4),
        },
        "comparison_sliding_5_dinucs_in_6nt_exact": {
            "p_repeat_exact": round(p_match_sliding_5_exact, 6),
            "p_repeat_indep_approx": round(p_match_sliding_5, 6),
            "expected_repeat_of_45": round(n * p_match_sliding_5_exact, 4),
        },
        "gc_content_sensitivity": gc_sensitivity,
        "interpretation": (
            "Random chance alone expects 5.45/45 (12.1%) to repeat the preceding codon's first 2 nt "
            "in at least one of the 2 post-stop in-frame triplets under uniform base frequencies (and "
            "5.45–7.18/45 across 30–70% GC). Observed 7/45 (15.6%; 95% CP CI 6.5–29.5%) is completely "
            "indistinguishable from chance (two-sided binomial P = 0.4895 at 50% GC; P = 1.000 at 30%/70% GC). "
            "Fair interpretation: this does NOT refute #29's negative argument against simple hops at "
            "the 38 non-repeating sites, but shows there is zero enrichment for simple hops even among the "
            "7 repeating sites — while leaving open more complex hopping/bypassing (e.g., 3'-end "
            "take-off/landing matches, out-of-frame repeats, or single-base wobble hops, as in T4's 50-nt bypass)."
        ),
    }


def start_end_recombination_null_check() -> dict[str, Any]:
    """Explore exact null distributions for '7-8 of 9, expected 4.5, P = 0.009 for 8'."""
    out: dict[str, Any] = {}
    out["binomial_9_p0p5"] = {
        "expected": 4.5,
        "p_eq_8": round(float(stats.binom.pmf(8, 9, 0.5)), 6),
        "p_ge_8": round(float(stats.binom.sf(7, 9, 0.5)), 6),
        "p_ge_7": round(float(stats.binom.sf(6, 9, 0.5)), 6),
        "p_eq_9": round(float(stats.binom.pmf(9, 9, 0.5)), 6),
    }
    # Check hypergeometric distributions where E = 9 * K / N = 4.5 (so N = 2*K)
    hyper_hits = []
    for k in range(5, 51):
        n_pop = 2 * k
        p_ge_8 = float(stats.hypergeom.sf(7, n_pop, k, 9))
        p_ge_7 = float(stats.hypergeom.sf(6, n_pop, k, 9))
        if 0.005 <= p_ge_8 <= 0.025 or k in (5, 9, 10, 12, 18, 25, 50):
            hyper_hits.append({
                "N": n_pop, "K": k, "n": 9, "expected": 4.5,
                "p_ge_8": round(p_ge_8, 6), "p_ge_7": round(p_ge_7, 6),
            })
    out["hypergeometric_E4p5_candidates"] = hyper_hits

    # Use analytic hypergeom(9, 5, 5) for two-group (5,4) matching (5,4) permutation:
    # E = (25 + 16)/9 = 41/9 = 4.556
    tot = math.comb(9, 5)
    # If x of the 5 zeros match 0, then (5-x) match 1, and (4-(5-x)) = x-1 ones match 1 => total matches = 2x - 1
    perm_54_exact = {}
    for x in range(1, 6):
        m = 2 * x - 1
        perm_54_exact[m] = math.comb(5, x) * math.comb(4, 5 - x) / tot
    out["two_class_5_4_permutation"] = {
        "expected": round(sum(m * p for m, p in perm_54_exact.items()), 4),
        "dist": {str(m): round(p, 6) for m, p in sorted(perm_54_exact.items())},
        "note": "Exact P(M=9) = 1/126 = 0.007937 (parity forces odd counts 1,3,5,7,9; cannot hit 8).",
    }
    # What about 9 types paired with 9 binary-half-matching columns (e.g. a 3x3? E=3).
    # Note: 0.009 is very close to 1/126 (0.0079), hypergeom(N=18,K=9,n=9) P(X>=8)=0.0017, hypergeom(N=28,K=14,n=9) P(X>=8)=~0.009!
    return out


def unlinked_5of7_chance_model() -> dict[str, Any]:
    """Solve what pool size K of distinct random k-mers gives P(Binom(7, p)>=5) ~ 0.05."""
    results = {}
    for word_len in (3, 4, 5):
        space = 4 ** word_len
        closest = None
        for k_pool in range(1, space + 1):
            p_hit = k_pool / space
            p_ge5 = float(stats.binom.sf(4, 7, p_hit))
            if closest is None or abs(p_ge5 - 0.05) < abs(closest["p_ge5"] - 0.05):
                closest = {
                    "k_pool": k_pool,
                    "space": space,
                    "fraction_of_space": round(p_hit, 4),
                    "p_ge5": round(p_ge5, 6),
                }
        results[f"{word_len}mer_space_{space}"] = closest
    return results


def build_transparency_inventory() -> dict[str, Any]:
    items = [
        {"category": "dataset", "item": "Manatee Springs runs (PRJNA666620/SRP286307, PRJNA540674/SRP194404, 5 SRRs)", "status": "pinned", "detail": "Named in Data section; duplicate-study caveat noted by Anthropic."},
        {"category": "dataset", "item": "306 Logan metagenome assemblies (initial screen)", "status": "unpinned", "detail": "Only total count (306) stated; full SRR list absent."},
        {"category": "dataset", "item": "Capsid (289 aa) and decoration (141 aa) protein profiles", "status": "unpinned", "detail": "No HMM file, seed alignment, or Pfam/VOG accession given."},
        {"category": "dataset", "item": "3,414 viral assemblies + wider NCBI/JGI/IMG/VR searches", "status": "unpinned", "detail": "No accession table, release version, or query list."},
        {"category": "dataset", "item": "GTDB release 232 (199,923 representative genomes)", "status": "partially_pinned", "detail": "Database release version pinned; hit/miss log absent."},
        {"category": "dataset", "item": "Riverbank-filtration runs (PRJNA1475440; 7 of 10 runs named: SRR39021947, 49-53, 56)", "status": "partially_pinned", "detail": "7 positive runs pinned; remaining 3 of 10 negative runs not individually listed (resolvable via PRJNA1475440 if public)."},
        {"category": "dataset", "item": "1,012 related capsid homologs (Fig. 1c control)", "status": "unpinned", "detail": "No accession list, FASTA, or flanking motif sequence given."},
        {"category": "dataset", "item": "Denmark nanopore read (ERR17627338) & 2 creek runs (SRR34066007, SRR34066069)", "status": "pinned", "detail": "Run accessions named; specific read ID in ERR17627338 not given."},
        {"category": "dataset", "item": "Gene-and-insert runs (7 runs incl. ERR17500359, SRR16110263, SRR29948366, SRR35384741, ERR3281027, SRR39021949, ERR17627338) + JGI 3300045117", "status": "pinned", "detail": "Run accessions named; note 4 contigs named in prose, 43 of 47 contigs unnamed."},
        {"category": "dataset", "item": "20 eight-nucleotide insert runs", "status": "pinned", "detail": "All 20 run accessions listed in Data section."},
        {"category": "dataset", "item": "63 raw-read runs covering 99 sites (Fig. 4a)", "status": "unpinned", "detail": "No run list or site coordinate table."},
        {"category": "dataset", "item": "Jiangxi, China pooled 9 samples (16-nt insert)", "status": "unpinned", "detail": "No BioProject or SRR/ERR accessions."},
        {"category": "dataset", "item": "Sister-virus 9 runs (reads in 7; 9/55 vs 0/35, Fig. 4b)", "status": "unpinned", "detail": "No BioProject/SRR accessions; 24-nt marker sequence and raw fragment counts omitted."},
        {"category": "dataset", "item": "10-nt and 'only 11-nt' insert runs", "status": "unpinned", "detail": "Manatee Springs cited for 10-nt insert; 11-nt insert run unpinned."},
        {"category": "dataset", "item": "More than 300 freshwater RNA runs", "status": "unpinned", "detail": "No accession list or BioProject IDs."},
        {"category": "methods_code", "item": "Custom unframed aligner (4-16 nt inserts)", "status": "unpinned", "detail": "No source code, parameters beyond 6 aa / 75% flank identity."},
        {"category": "methods_code", "item": "Custom tRNA predictor #1 (tuned on 24 candidate tRNA genes, hairpin 7-9 nt)", "status": "unpinned", "detail": "No code; exact sequences of the 24 tuning genes omitted."},
        {"category": "methods_code", "item": "Custom tRNA predictor #2 (second loops 7-12 nt, asymmetric stop/Arg retention)", "status": "unpinned", "detail": "No code, scoring weights, or 'less strict' threshold sensitivity table."},
        {"category": "curation", "item": "47 contigs / 15+4+5=24 lineages (incl. 8 manually curated, 3 >=8 nt, 1 230-nt overlap)", "status": "unpinned", "detail": "Only 4 example contig IDs given; impossible to identify which 3 >=8-nt lineages were manually curated."},
        {"category": "validation", "item": "6 pre-specified predictions (1/6 hit)", "status": "unpinned", "detail": "Neither the 6 targets nor which 1 succeeded are specified with accessions."},
        {"category": "structure_phylo", "item": "Rigid-body fitting to 9 solved ribosome states & capsid tree gain/loss counts", "status": "unpinned", "detail": "No PDB IDs, alignment, tree file, or fitted coordinates."},
        {"category": "disclosure", "item": "Patent application filed", "status": "disclosed", "detail": "Neutral COI/reproducibility note: snapshot states 'A patent application related to this conjecture has been filed.'"},
    ]
    counts: dict[str, int] = {}
    for row in items:
        s = row["status"]
        counts[s] = counts.get(s, 0) + 1
    return {
        "counts": counts,
        "total_items_audited": len(items),
        "items": items,
    }


def main() -> None:
    _ = pillar_cache("p3_stats_complementarity_validation")  # verify cache resolver

    # 1. Loop-count difference & manual-curation sensitivity
    loop_tests = [
        analyze_2x2("reported_GGCUA_3v0_vs_0v15", 3, 0, 0, 15, "#29 reports P = 0.001 assuming independent lineages"),
        analyze_2x2("reported_len9_15_5v0_vs_0v15", 5, 0, 0, 15, "5 lineages with 9- or 15-nt inserts vs 15 with 5-nt inserts"),
        analyze_2x2("reported_len8_4v0_vs_0v15", 4, 0, 0, 15, "4 lineages with 8-nt Arg-starting inserts (subject to asymmetric Arg filter!)"),
        analyze_2x2("reported_combined_ge8_9v0_vs_0v15", 9, 0, 0, 15, "All 9 lineages with >=8-nt inserts vs 15 with 5-nt inserts"),
        analyze_2x2("sens_excl_3_manual_6v0_vs_0v15", 6, 0, 0, 15, "Drop all 3 manually curated >=8-nt lineages from combined 9"),
        analyze_2x2("sens_excl_3_manual_5v0_vs_0v15", 5, 0, 0, 15, "Drop 3 manual from 8-nt subset (leaving 5 in 9/15-nt) or drop 4 from combined"),
        analyze_2x2("sens_excl_3_manual_all_in_9_15_2v0_vs_0v15", 2, 0, 0, 15, "If all 3 manually curated >=8-nt lineages are in the 5-lineage 9/15-nt group"),
        analyze_2x2("sens_excl_3_manual_all_in_8_1v0_vs_0v15", 1, 0, 0, 15, "If all 3 manually curated >=8-nt lineages are in the 4-lineage 8-nt group"),
        analyze_2x2("sens_reclass_3_manual_as_1loop_6v3_vs_0v15", 6, 3, 0, 15, "If 3 manual >=8-nt lineages were actually 1-looped / false linkages"),
        analyze_2x2("sens_worst_3v3_vs_0v15", 3, 3, 0, 15, "Worst-case 3/6 vs 0/15 requested sensitivity scenario"),
        analyze_2x2("sens_worst_2v3_vs_0v15", 2, 3, 0, 15, "Worst-case 2/5 vs 0/15"),
        analyze_2x2("sens_ggcua_drop1_2v0_vs_0v15", 2, 0, 0, 15, "GGCUA subset if 1 of 3 long-insert lineages was manually curated"),
        analyze_2x2("sens_ggcua_drop2_1v0_vs_0v15", 1, 0, 0, 15, "GGCUA subset if 2 of 3 long-insert lineages were manually curated"),
        analyze_2x2("sens_ggcua_drop5_ctrl_3v0_vs_0v10", 3, 0, 0, 10, "If the remaining 5 of 8 manual contigs were in the 15 5-nt controls"),
    ]
    fragility = {
        "ggcua_3v15": {
            "ctrl_flips_to_lose_p05": fragility_index_controls(3, 0, 0, 15),
            "case_flips_to_lose_p05": fragility_index_cases(3, 0, 0, 15),
        },
        "len9_15_5v15": {
            "ctrl_flips_to_lose_p05": fragility_index_controls(5, 0, 0, 15),
            "case_flips_to_lose_p05": fragility_index_cases(5, 0, 0, 15),
        },
        "combined_9v15": {
            "ctrl_flips_to_lose_p05": fragility_index_controls(9, 0, 0, 15),
            "case_flips_to_lose_p05": fragility_index_cases(9, 0, 0, 15),
        },
        "drop3_6v15": {
            "ctrl_flips_to_lose_p05": fragility_index_controls(6, 0, 0, 15),
            "case_flips_to_lose_p05": fragility_index_cases(6, 0, 0, 15),
        },
        "len9_15_if_all3_manual_2v15": {
            "ctrl_flips_to_lose_p05": fragility_index_controls(2, 0, 0, 15),
            "case_flips_to_lose_p05": fragility_index_cases(2, 0, 0, 15),
        },
    }

    # 2. Loop-2 complementarity permutation partition inverse problem
    partitions_5 = [exact_multiset_fixed_prob(p) for p in integer_partitions(5)]
    partitions_4 = [exact_multiset_fixed_prob(p) for p in integer_partitions(4)]
    partitions_3 = [exact_multiset_fixed_prob(p) for p in integer_partitions(3)]

    # Bipartite wobble-matrix example yielding 4/120 = 0.0333 and 24/120 = 0.2000
    wobble_mat_4 = [
        [1, 1, 0, 0, 0],
        [1, 1, 0, 0, 0],
        [0, 0, 1, 1, 0],
        [0, 0, 1, 1, 0],
        [0, 0, 0, 0, 1],
    ]
    wobble_mat_24 = [
        [1, 1, 1, 1, 0],
        [1, 1, 1, 1, 0],
        [1, 1, 1, 1, 0],
        [1, 1, 1, 1, 0],
        [0, 0, 0, 0, 1],
    ]
    # Also a non-equivalence-class wobble example: 1 extra wobble edge per pair or chain
    wobble_chain_4 = [
        [1, 1, 0, 0, 0],
        [0, 1, 1, 0, 0],
        [0, 0, 1, 1, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ]
    loop2_perm_audit = {
        "n5_all_integer_partitions": partitions_5,
        "n4_all_integer_partitions_if_1_manual_removed": partitions_4,
        "n3_all_integer_partitions_if_2_manual_removed": partitions_3,
        "exact_match_to_reported_0.03": "Partition [2, 2, 1]: 4/120 = 0.03333 (rounds to 0.03). Implies at most 3 distinct 3' ends across the 5 lineages (two duplicated pairs + one singleton), NOT 5 distinct ends (which would give 1/120 = 0.00833).",
        "exact_match_to_reported_0.20": "Partition [4, 1]: 24/120 = 0.20000 (exact!). Dropping the variable last nucleotide merges [2, 2, 1] into [4, 1] if four of five lineages share the exact same 4-nt 3'-end prefix!",
        "non_bijective_wobble_examples": {
            "equiv_2_2_1_perm_over_120": round(permanent_exact(wobble_mat_4) / 120, 6),
            "equiv_4_1_perm_over_120": round(permanent_exact(wobble_mat_24) / 120, 6),
            "chain_perm_over_120": round(permanent_exact(wobble_chain_4) / 120, 6),
        },
        "unlinked_5_of_7_pool_size_solver": unlinked_5of7_chance_model(),
        "exploratory_start_end_recombination_7_8_of_9": start_end_recombination_null_check(),
        "multiple_testing_erosion": {
            "loop2_5v5_P0.03": multiple_testing_profile(0.03, "Loop-2 exact permutation (reported P = 0.03)"),
            "loop2_5v5_exact_4_120": multiple_testing_profile(4.0 / 120.0, "Loop-2 exact 4/120 = 0.03333"),
            "loop2_5v5_ignore_last_P0.20": multiple_testing_profile(0.20, "Loop-2 ignore last nt (reported P = 0.20)"),
            "unlinked_5of7_P0.05": multiple_testing_profile(0.05, "Unlinked 5/7 ends (reported P ~ 0.05)"),
            "start_end_recomb_8of9_P0.009": multiple_testing_profile(0.009, "Exploratory start-end 8/9 (reported P = 0.009)"),
            "sister_linkage_P0.01": multiple_testing_profile(0.01, "Exploratory sister-virus linkage (reported P = 0.01)"),
            "ggcua_3v15_P0.001225": multiple_testing_profile(1.0 / 816.0, "GGCUA 3/3 vs 0/15 (exact P = 1/816 = 0.001225)"),
        },
        "caveat": (
            "Without the raw 5x5 loop-by-insert matrix, partition [2,2,1] -> [4,1] is the unique "
            "bijective-label explanation matching both 0.03 (0.0333) and 0.20 (exact). Non-bijective "
            "wobble matching could also change permanent(M)/120. Note that the text says 'second loops "
            "of 7-12 nt' (6 lengths) and 'hairpin loops of 7-9 nt' (3 lengths) tuned on 24 genes, and "
            "discloses matches 'fell to chance levels when tRNA genes were predicted less strictly.'"
        ),
    }

    # 3. 1/6 pre-specified validation vs retrospective discovery + power
    prespec_benchmarks = {}
    for p0 in (0.50, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95):
        bt_le = stats.binomtest(1, 6, p0, alternative="less")
        bt_two = stats.binomtest(1, 6, p0, alternative="two-sided")
        prespec_benchmarks[f"p0_{p0:.2f}"] = {
            "p0": p0,
            "binom_le1_p": round(float(bt_le.pvalue), 6),
            "binom_two_sided_p": round(float(bt_two.pvalue), 6),
        }
    prespec_audit = {
        "observed": "1/6",
        "wilson95": wilson_ci(1, 6),
        "clopper_pearson95": clopper_pearson_ci(1, 6),
        "binomial_tests_vs_expectations": prespec_benchmarks,
        "vs_retrospective_discovery": [
            analyze_2x2("discovery_9v9_vs_prespec_1v6", 9, 0, 1, 5, "Combined >=8-nt discovery vs pre-specified validation"),
            analyze_2x2("discovery_6v6_no_manual_vs_prespec_1v6", 6, 0, 1, 5, "Auto-linked >=8-nt discovery vs pre-specified validation"),
            analyze_2x2("discovery_5v5_9_15nt_vs_prespec_1v6", 5, 0, 1, 5, "9/15-nt discovery vs pre-specified validation"),
            analyze_2x2("discovery_4v4_8nt_vs_prespec_1v6", 4, 0, 1, 5, "8-nt discovery vs pre-specified validation"),
        ],
        "sample_size_power_10nt_11nt_caveat": {
            "n_for_80pct_power_50vs10": two_prop_sample_size_80(0.50, 0.10),
            "n_for_80pct_power_80vs20": two_prop_sample_size_80(0.80, 0.20),
            "n_for_80pct_power_40vs10": two_prop_sample_size_80(0.40, 0.10),
            "note": (
                "With n = 6, Clopper-Pearson 95% CI spans 0.4%-64.1%. Thus 1/6 strongly rejects "
                "high hit rates (>=70%, one-sided P = 0.0109; >=75%, P = 0.0046; >=80%, P = 0.0016) "
                "and sharply contrasts with 9/9 retrospective discovery (winner's curse / post-selection "
                "optimism, Fisher 2s P = 0.0020), yet cannot exclude moderate true rates (~20-60%) or "
                "metagenomic drop-out / low coverage. Similarly, the failed 10-nt and single 11-nt "
                "co-occurrence tests are underpowered to prove absence."
            ),
        },
    }

    # 4. 9/55 vs 0/35 sister-virus linkage + DEFF non-independence sensitivity
    sister_deff_rows = []
    for deff in (1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0):
        k1 = int(round(9 / deff))
        n1 = int(round(55 / deff))
        n2 = int(round(35 / deff))
        row = analyze_2x2(f"sister_DEFF_{deff:.2f}", k1, n1 - k1, 0, n2)
        row["deff"] = deff
        sister_deff_rows.append(row)
    # Also exact floor scenario for k1 at DEFF=2 (4/28 vs 0/18)
    sister_deff_floor2 = analyze_2x2("sister_DEFF_2.0_floor_4of28_vs_0of18", 4, 24, 0, 18)
    sister_audit = {
        "primary_9v55_vs_0v35": analyze_2x2(
            "sister_reported_9of55_vs_0of35", 9, 46, 0, 35,
            "Distinct start positions; raw fragment count also computed per Methods but omitted from text. Exploratory.",
        ),
        "unlinked_insert_reads": "46/55 (83.6%) of insert reads were NOT linked to the 24-nt tRNA marker (expected if fragment length < insert-to-tRNA distance).",
        "deff_sensitivity": sister_deff_rows,
        "deff_2_floor_check": sister_deff_floor2,
        "note": (
            "Keep studies distinct: 9/55 vs 0/35 comes from 'nine runs of one study (reads in seven)', "
            "NOT the 483-read riverbank-filtration virus (SRR39021947-56) and NOT the 9 pooled Jiangxi "
            "16-nt samples. Barnard pooled two-sided P = 0.0419 (already near 0.05 even without clustering). "
            "Moderate clustering across 7 runs pushes two-sided Fisher P from 0.0109 (DEFF=1.0) to "
            "0.0381 (DEFF=1.25), 0.0733 (DEFF=1.5), and 0.1442 (DEFF=2.0, 4/24 vs 0/18)."
        ),
    }

    # 5. Preceding-U avoidance (38/217 vs 81; 26/59 vs 22)
    p_exp_5 = 81.0 / 217.0
    p_exp_9 = 22.0 / 59.0
    u5_binom = stats.binomtest(38, 217, p_exp_5, alternative="two-sided")
    u9_binom = stats.binomtest(26, 59, p_exp_9, alternative="two-sided")
    u5_gt = stats.binomtest(38, 217, p_exp_5, alternative="less")
    u9_gt = stats.binomtest(26, 59, p_exp_9, alternative="greater")

    preceding_u_audit = {
        "short_5nt": {
            "observed": "38/217",
            "expected_count": 81,
            "expected_prop": round(p_exp_5, 6),
            "wilson95": wilson_ci(38, 217),
            "clopper_pearson95": clopper_pearson_ci(38, 217),
            "obs_over_exp": round(38.0 / 81.0, 4),
            "binom_two_sided_p": float(u5_binom.pvalue),
            "binom_less_p_avoidance": float(u5_gt.pvalue),
        },
        "long_9nt": {
            "observed": "26/59",
            "expected_count": 22,
            "expected_prop": round(p_exp_9, 6),
            "wilson95": wilson_ci(26, 59),
            "clopper_pearson95": clopper_pearson_ci(26, 59),
            "obs_over_exp": round(26.0 / 22.0, 4),
            "binom_two_sided_p": float(u9_binom.pvalue),
            "binom_greater_p_enrichment": float(u9_gt.pvalue),
        },
        "direct_unmatched_5nt_vs_9nt": analyze_2x2(
            "preceding_U_9nt_26of59_vs_5nt_38of217", 26, 33, 38, 179,
            "Unmatched comparison across potentially different lineages, protein sites, Ala vs non-Ala, and environments (38/45 9-nt sites are in Manatee Springs!).",
        ),
        "power_close_relatives_comparison": {
            "n_per_group_80pct_power_17p5_vs_44p1": two_prop_sample_size_80(38 / 217, 26 / 59),
            "n_per_group_80pct_power_17p5_vs_37p3": two_prop_sample_size_80(38 / 217, 81 / 217),
        },
        "caveats": [
            "Expected background U fraction is nearly identical in both sets: 81/217 = 0.3733 vs 22/59 = 0.3729.",
            "Denominator discrepancy: 9-nt inserts have n = 45 in the Ala-replacement panel (Fig. 2) vs n = 59 in the preceding-U comparison (14 additional sites not reconciled in prose).",
            "Snapshot explicitly concedes: 'Avoidance of a preceding U did not differ between 5-nt and 9-nt inserts in a small comparison of close relatives.' Thus the huge unmatched P value (~4e-5) is strongly suspected to reflect lineage/site/amino-acid confounding (and Manatee Springs clustering: 38/45 = 84.4% of 9-nt sites!).",
            "Cross-domain extrapolation: Mangkalaphiban et al. 2021 studied eukaryotic yeast (S. cerevisiae eRF1), not archaeal aRF1 termination.",
        ],
    }

    # 6. Arg/Ala replacement, <=3.4% extra residues, and 38/45 (7/45) hop repeat check
    arg_ala_audit = {
        "arg_8nt_13_of_14": {
            "wilson95": wilson_ci(13, 14),
            "clopper_pearson95": clopper_pearson_ci(13, 14),
        },
        "ala_9nt_37_of_45": {
            "wilson95": wilson_ci(37, 45),
            "clopper_pearson95": clopper_pearson_ci(37, 45),
        },
        "extra_residues_le_3p4_pct": {
            "reported_max_pct": 3.4,
            "num_positions": 15,
            "undisclosed_denominator_note": (
                "Relatives count N per position is not reported. A single relative with extra residues "
                "gives <=3.4% for N >= 30 (1/30 = 3.33%, 1/29 = 3.45%); 2/59 = 3.39%. If N = 20, <=3.4% "
                "means 0/20 (95% CP CI 0.0-16.8%)."
            ),
            "zero_obs_upper95_by_N": {
                str(nv): clopper_pearson_ci(0, nv)["high"] for nv in (20, 30, 50, 100, 200)
            },
        },
        "hop_repeat_38_of_45": hop_repeat_null_analysis(),
    }

    # 7. Exact sanity-check on Fig. 1c (483/483 vs 0/1012) & Fig. 4a (428+14 vs 12)
    raw_reads_sanity = {
        "fig1c_15nt_insert_483of483_vs_0of1012": {
            "insert_reads_cp95": clopper_pearson_ci(483, 483),
            "homologs_cp95": clopper_pearson_ci(0, 1012),
            "caveat": "483 reads all derive from ONE viral population across 7 riverbank-filtration runs (SRR39021947, 49-53, 56), confirming DNA-level presence (not misassembly) rather than independent lineages or decoding.",
        },
        "fig4a_99_sites": {
            "whole_insert_pairs": 428,
            "same_len_variant_pairs": 14,
            "ordinary_codon_sister_pairs": 12,
            "other_length_pairs": 0,
            "contig_sites": 57,
            "contig_site_whole_insert_pairs": 329,
            "read_only_sites": 42,
            "read_only_whole_insert_pairs": 99,
            "mean_pairs_per_contig_site": round(329 / 57, 2),
            "mean_pairs_per_read_only_site": round(99 / 42, 2),
        },
        "in_frame_stop_claim_note": (
            "Prose mentions 'In-frame stop codons were counted in 13-17 kb of coding sequence from viruses "
            "whose 9- or 15-nt inserts begin with a stop codon', under Method, yet NO numeric output "
            "(stop count or rate per kb!) is reported in the Supporting Evidence or Figures."
        ),
    }

    out = {
        "audit_pillar": "p3_stats_complementarity_validation",
        "part": "A_statistical_and_transparency_audit",
        "snapshot_file": "data/conjecture_29_snapshot_2026-12-26.txt",
        "loop_count_and_curation_sensitivity": {
            "tests": loop_tests,
            "fragility_indices": fragility,
            "asymmetric_retention_filter_quote": (
                "Lineages were counted with a second program (second loops of 7–12 nt), keeping only "
                "genes whose first loop was of the stop-reading type or, if two-looped, the arginine type."
            ),
            "asymmetric_retention_note": (
                "Single-looped Arg-type tRNAs are excluded by construction, whereas two-looped Arg-type "
                "tRNAs are kept. This directly affects the 4/4 (8-nt, Arg-start) comparison unless "
                "checked against unfiltered Arg tRNAs; the GGCUA subset (3/3 vs 0/15) avoids this "
                "filter asymmetry on loop 1 but has only 3 positive lineages (1 manual removal drops "
                "exact Fisher P to 0.0074; 2 removals drop P to 0.0625; fragility index = 2 case flips "
                "or 5 control flips to lose two-sided P < 0.05)."
            ),
        },
        "loop2_complementarity_and_multiple_testing": loop2_perm_audit,
        "prespecified_validation_1of6": prespec_audit,
        "sister_virus_linkage_9of55_vs_0of35": sister_audit,
        "preceding_U_avoidance": preceding_u_audit,
        "arg_ala_and_hop_repeat": arg_ala_audit,
        "raw_reads_and_omitted_outputs": raw_reads_sanity,
        "transparency_and_citation_audit": build_transparency_inventory(),
    }

    out_path = DATA_DIR / "p3_statistical_audit.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")

    # Print crisp verification summary
    print("\n=== LOOP COUNT ===")
    for t in loop_tests[:10]:
        print(f"  {t['label']}: 2s={t['fisher_two_sided_p']:.6g} 1s={t['fisher_greater_p']:.6g} barn2={t['barnard_pooled_two_sided_p']:.6g} bosch2={t['boschloo_two_sided_p']:.6g}")
    print("\n=== FRAGILITY ===")
    print(json.dumps(fragility, indent=2))
    print("\n=== LOOP-2 PARTITIONS (n=5) ===")
    for p in partitions_5:
        print(f"  {p['partition']}: {p['exact_fraction']} = {p['exact_p_all_match']:.5f}")
    print("\n=== 1/6 PRESPEC ===")
    print("  CP95:", prespec_audit["clopper_pearson95"], "Wilson95:", prespec_audit["wilson95"])
    for k, v in prespec_benchmarks.items():
        print(f"  vs {k}: le1={v['binom_le1_p']:.5f} two={v['binom_two_sided_p']:.5f}")
    print("\n=== 9/55 vs 0/35 ===")
    s0 = sister_audit["primary_9v55_vs_0v35"]
    print(f"  primary: Fisher 2s={s0['fisher_two_sided_p']:.5f} 1s={s0['fisher_greater_p']:.5f} barn2={s0['barnard_pooled_two_sided_p']:.5f} bosch2={s0['boschloo_two_sided_p']:.5f}")
    for row in sister_deff_rows:
        print(f"  DEFF={row['deff']}: {row['table']} Fisher 2s={row['fisher_two_sided_p']:.5f} 1s={row['fisher_greater_p']:.5f}")
    print("\n=== PRECEDING U ===")
    u_dir = preceding_u_audit["direct_unmatched_5nt_vs_9nt"]
    print(f"  5nt: obs/exp={preceding_u_audit['short_5nt']['obs_over_exp']} p={preceding_u_audit['short_5nt']['binom_two_sided_p']:.3e}")
    print(f"  9nt: obs/exp={preceding_u_audit['long_9nt']['obs_over_exp']} p={preceding_u_audit['long_9nt']['binom_two_sided_p']:.4f}")
    print(f"  unmatched 9v5: Fisher 2s={u_dir['fisher_two_sided_p']:.3e} OR={u_dir['odds_ratio_haldane_0p5']} CI={u_dir['odds_ratio_haldane_0p5_ci95']}")
    print(f"  power 80% per group (17.5% vs 44.1%): n={preceding_u_audit['power_close_relatives_comparison']['n_per_group_80pct_power_17p5_vs_44p1']}")
    print("\n=== HOP REPEAT 38/45 (7/45) ===")
    hr = arg_ala_audit["hop_repeat_38_of_45"]["uniform_2_inframe_triplets_after_stop"]
    print(f"  uniform 2 triplets: exp={hr['expected_repeat_of_45']}/45 ({hr['p_repeat']:.4%}), obs=7/45 (15.56%), 2s p={hr['binom_two_sided_p']:.4f}")


if __name__ == "__main__":
    main()
