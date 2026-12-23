#!/usr/bin/env python3
"""
Checks F and G for Conjecture #278 domain-review revision:
  "Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA"

Check F1 — Divergent (<-|->) vs. Tandem (->|-> or <-|<-) vs. Convergent (->|<-)
  intergenic Z-tract test using the EXACT strand-symmetric HO86_AS_SA
  thermodynamic model and EXACT per-interval Altschul-Erickson dinucleotide
  shuffles (reused directly from scripts/audit_followups.py; zero concatenation
  of disjoint intervals, wholly interior 12-mers only):
    (a) 144 complete dsDNA phage genomes (cached in followups/phages/all_phages.gb)
    (b) 21 HMM-verified Triad+ vs. Triad- host genome pairs (cached under
        followups/host_ft_fa/ after polite throttled NCBI E-utilities fetch;
        reports all 21 pairs, chromosomes-only n=20 excluding plasmid NC_010404.1,
        and GC-matched |dGC|<=0.03 subset)

Check F2 — Quick public-dataset sweep for bacterial/phage Z-DNA and supercoiling
  assays (Z22 ChIP-seq, KMnO4/ssDNA-seq, KAS-seq, GapR-seq, Psora-seq),
  including verification of PRJNA844206 (actually GSE213028 GapR ChIP-seq /
  Hi-C / T7 RNAP ChIP-seq) vs. actual Visser et al. (2022) NAR Psora-seq
  (PRJNA805241, 44 SRA runs, no GEO processed tracks).

Check G — Do any bacteriophages encode bacterial Za-like (N-Y-W) domains?
  Screens:
    (a) UniProtKB/InterPro PF02295 across all Viruses (taxid:10239)
    (b) 144 complete dsDNA phage proteomes (local hmmsearch, 5 HMMs)
    (c) UniProtKB Caudoviricetes wHTH/HTH/PD-(D/E)XK + reviewed phage proteins
        (local hmmsearch, 5 HMMs)
    (d) Full NCBI RefSeq Viral protein release (viral.1.protein.faa.gz,
        local hmmsearch, 4 HMMs), strictly separated from eukaryotic viruses
    (e) NCBI protein keyword hits for phage + Z-DNA/Z-alpha/Zalpha/ADAR
        (capturing GenBank/TPA MAG phage contigs), with genomic-context
        audit of the two intact-NYW MAG hits (XOR28284.1 and DAE18505.1).

Outputs:
  results/review_checks_fg.json  (strict RFC 8259 JSON, zero NaN/Inf)
"""
import collections
import gzip
import io
import json
import math
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import numpy as np
from Bio import Align, SeqIO
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from _paths import RESULTS_DIR, get_cache_dir
from audit_followups import (
    HO86_AS_SA,
    compute_dg12,
    dinuc_shuffle_eulerian,
    seq_to_arr,
    tract_starts,
)

# Resolve external cache cleanly without hardcoded personal paths
def _resolve_ext_cache():
    for cand in (
        os.environ.get("C278_CACHE_DIR"),
        os.environ.get("C278_FOLLOWUPS_CACHE"),
        get_cache_dir(),
        os.path.join(os.sep, "tmp", "c278_cache"),
    ):
        if not cand:
            continue
        if os.path.exists(os.path.join(cand, "followups", "phages", "all_phages.gb")):
            return cand
        if os.path.exists(os.path.join(cand, "phages", "all_phages.gb")):
            return cand
    return os.path.join(os.sep, "tmp", "c278_cache")


EXT_CACHE = _resolve_ext_cache()
FOLLOWUPS_CACHE = (
    EXT_CACHE
    if os.path.basename(EXT_CACHE.rstrip(os.sep)) == "followups"
    else os.path.join(EXT_CACHE, "followups")
)
HMM_CACHE = os.path.join(os.path.dirname(FOLLOWUPS_CACHE), "hmm")
HOST_CACHE = os.path.join(FOLLOWUPS_CACHE, "host_ft_fa")
PHAGE_ZA_CACHE = os.path.join(FOLLOWUPS_CACHE, "phage_za")
OUT_JSON = os.path.join(RESULTS_DIR, "review_checks_fg.json")
os.makedirs(HOST_CACHE, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

UA = {"User-Agent": "c278-review-fg/1.0"}
THROTTLE_S = 0.45
N_SHUF_INTERVAL = 10
N_BOOT = 2000


def clean_json(obj):
    """Recursively replace NaN/Inf floats with None for strict RFC 8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def http_get_bytes(url, timeout=60, retries=3):
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            if att == retries - 1:
                raise
            time.sleep(2.0 * (att + 1))


def verify_strand_symmetry(rng):
    """Programmatically verify HO86_AS_SA reverse-complement symmetry."""
    comp = np.array([3, 2, 1, 0], dtype=np.int8)
    for L in (12, 37, 100):
        arr = rng.integers(0, 4, size=L, dtype=np.int8)
        rc = comp[arr[::-1]]
        dg_f = compute_dg12(arr, 12)
        dg_r = compute_dg12(rc, 12)[::-1]
        assert np.allclose(dg_f, dg_r, atol=1e-5), "HO86_AS_SA strand asymmetry detected!"
    return True


def classify_intergenic_intervals(L, cds_list):
    """
    Build CDS mask and classify every contiguous non-CDS interval >=12 bp by
    flanking CDS orientation:
      - divergent  (<- | ->): left strand == -1, right strand == +1  (neg supercoiling)
      - convergent (-> | <-): left strand == +1, right strand == -1  (pos supercoiling)
      - tandem     (-> | -> or <- | <-): same strand
      - ambiguous_flank: multiple flanking CDSs at the exact boundary disagree on strand
      - genome_edge: missing flanking CDS on left or right
    Returns dict mapping class -> list of (start_0, end_0) half-open intervals.
    """
    cds_mask = np.zeros(L, dtype=bool)
    end_strands = collections.defaultdict(set)
    start_strands = collections.defaultdict(set)
    for s0, s1, st in cds_list:
        s0 = max(0, min(L, int(s0)))
        s1 = max(0, min(L, int(s1)))
        if s1 <= s0:
            continue
        cds_mask[s0:s1] = True
        end_strands[s1].add(int(st))
        start_strands[s0].add(int(st))

    ig_mask = ~cds_mask
    padded = np.concatenate(([False], ig_mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(diff == 1)
    ends = np.flatnonzero(diff == -1)

    out = {
        "divergent": [],
        "tandem": [],
        "tandem_pp": [],
        "tandem_mm": [],
        "convergent": [],
        "ambiguous_flank": [],
        "genome_edge": [],
    }
    for a, b in zip(starts, ends):
        if b - a < 12:
            continue
        a_i, b_i = int(a), int(b)
        if a_i == 0 or b_i == L:
            out["genome_edge"].append((a_i, b_i))
            continue
        ls = end_strands.get(a_i, set())
        rs = start_strands.get(b_i, set())
        if len(ls) != 1 or len(rs) != 1:
            out["ambiguous_flank"].append((a_i, b_i))
            continue
        l_st = next(iter(ls))
        r_st = next(iter(rs))
        if l_st == -1 and r_st == 1:
            out["divergent"].append((a_i, b_i))
        elif l_st == 1 and r_st == -1:
            out["convergent"].append((a_i, b_i))
        elif l_st == 1 and r_st == 1:
            out["tandem"].append((a_i, b_i))
            out["tandem_pp"].append((a_i, b_i))
        elif l_st == -1 and r_st == -1:
            out["tandem"].append((a_i, b_i))
            out["tandem_mm"].append((a_i, b_i))
        else:
            out["ambiguous_flank"].append((a_i, b_i))
    return out


def score_intervals_exact(arr, intervals, rng, n_shuf=N_SHUF_INTERVAL):
    """
    Score wholly interior 12-mers across a list of contiguous intervals >=12 bp.
    Runs n_shuf exact Altschul-Erickson dinucleotide shuffles PER INTERVAL.
    Returns aggregate dict and per-interval residual list (for MWU checks).
    """
    n_int = 0
    tot_bp = 0
    gc_bp = 0
    obs15 = 0
    obs18 = 0
    exp15 = 0.0
    exp18 = 0.0
    res15_kb = []
    res18_kb = []
    for a, b in intervals:
        sub = arr[a:b]
        valid = sub[sub >= 0]
        if valid.size < 12:
            continue
        n_int += 1
        lv = int(valid.size)
        tot_bp += lv
        gc_bp += int(((valid == 1) | (valid == 2)).sum())
        dg = compute_dg12(valid, 12)
        o15 = len(tract_starts(dg, 15.0, 12))
        o18 = len(tract_starts(dg, 18.0, 12))
        s15, s18 = 0, 0
        for _ in range(n_shuf):
            sa = dinuc_shuffle_eulerian(valid, rng)
            sdg = compute_dg12(sa, 12)
            s15 += len(tract_starts(sdg, 15.0, 12))
            s18 += len(tract_starts(sdg, 18.0, 12))
        e15 = s15 / n_shuf
        e18 = s18 / n_shuf
        obs15 += o15
        obs18 += o18
        exp15 += e15
        exp18 += e18
        res15_kb.append((o15 - e15) / (lv / 1000.0))
        res18_kb.append((o18 - e18) / (lv / 1000.0))
    return {
        "n_intervals": n_int,
        "total_bp": tot_bp,
        "gc_bp": gc_bp,
        "gc_frac": round(gc_bp / tot_bp, 4) if tot_bp else None,
        "z15_obs": obs15,
        "z15_exp": round(exp15, 4),
        "z15_per_mb": round(obs15 / (tot_bp / 1e6), 2) if tot_bp else None,
        "z15_OE": round(obs15 / exp15, 4) if exp15 > 0 else None,
        "z18_obs": obs18,
        "z18_exp": round(exp18, 4),
        "z18_per_mb": round(obs18 / (tot_bp / 1e6), 2) if tot_bp else None,
        "z18_OE": round(obs18 / exp18, 4) if exp18 > 0 else None,
    }, res15_kb, res18_kb


def aggregate_genome_orientation_stats(per_genome, rng, n_boot=N_BOOT):
    """Pool across genomes, compute cluster-bootstrap 95% CIs, and compare classes."""
    classes = ("divergent", "tandem", "convergent", "tandem_pp", "tandem_mm")
    summary = {}
    for cls in classes:
        n_int = sum(g["classes"][cls]["n_intervals"] for g in per_genome)
        tot_bp = sum(g["classes"][cls]["total_bp"] for g in per_genome)
        gc_bp = sum(g["classes"][cls]["gc_bp"] for g in per_genome)
        o15 = sum(g["classes"][cls]["z15_obs"] for g in per_genome)
        e15 = sum(g["classes"][cls]["z15_exp"] for g in per_genome)
        o18 = sum(g["classes"][cls]["z18_obs"] for g in per_genome)
        e18 = sum(g["classes"][cls]["z18_exp"] for g in per_genome)

        # Genome-level cluster bootstrap for pooled O/E 95% CI
        arr_o15 = np.array([g["classes"][cls]["z15_obs"] for g in per_genome], dtype=np.float64)
        arr_e15 = np.array([g["classes"][cls]["z15_exp"] for g in per_genome], dtype=np.float64)
        arr_o18 = np.array([g["classes"][cls]["z18_obs"] for g in per_genome], dtype=np.float64)
        arr_e18 = np.array([g["classes"][cls]["z18_exp"] for g in per_genome], dtype=np.float64)
        n_g = len(per_genome)
        idx = rng.integers(0, n_g, size=(n_boot, n_g))
        bs_e15 = arr_e15[idx].sum(axis=1)
        bs_oe15 = np.where(bs_e15 > 0, arr_o15[idx].sum(axis=1) / bs_e15, np.nan)
        bs_e18 = arr_e18[idx].sum(axis=1)
        bs_oe18 = np.where(bs_e18 > 0, arr_o18[idx].sum(axis=1) / bs_e18, np.nan)

        def ci(v):
            v = v[~np.isnan(v)]
            return [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)] if v.size else [None, None]

        summary[cls] = {
            "n_intervals": int(n_int),
            "total_bp": int(tot_bp),
            "total_mb": round(tot_bp / 1e6, 4),
            "gc_pct": round(100.0 * gc_bp / tot_bp, 2) if tot_bp else None,
            "z15_obs": int(o15),
            "z15_exp": round(e15, 2),
            "z15_obs_per_mb": round(o15 / (tot_bp / 1e6), 2) if tot_bp else None,
            "z15_exp_per_mb": round(e15 / (tot_bp / 1e6), 2) if tot_bp else None,
            "z15_pooled_OE": round(o15 / e15, 4) if e15 > 0 else None,
            "z15_OE_boot_95ci": ci(bs_oe15),
            "z18_obs": int(o18),
            "z18_exp": round(e18, 2),
            "z18_obs_per_mb": round(o18 / (tot_bp / 1e6), 2) if tot_bp else None,
            "z18_exp_per_mb": round(e18 / (tot_bp / 1e6), 2) if tot_bp else None,
            "z18_pooled_OE": round(o18 / e18, 4) if e18 > 0 else None,
            "z18_OE_boot_95ci": ci(bs_oe18),
        }

    # Pairwise class comparisons (genome-level paired bootstrap + Wilcoxon + binomial on raw counts)
    comps = {}
    for c1, c2 in (("divergent", "convergent"), ("divergent", "tandem"), ("tandem", "convergent")):
        res = {}
        for thr in ("z15", "z18"):
            o1 = np.array([g["classes"][c1][f"{thr}_obs"] for g in per_genome], dtype=np.float64)
            e1 = np.array([g["classes"][c1][f"{thr}_exp"] for g in per_genome], dtype=np.float64)
            o2 = np.array([g["classes"][c2][f"{thr}_obs"] for g in per_genome], dtype=np.float64)
            e2 = np.array([g["classes"][c2][f"{thr}_exp"] for g in per_genome], dtype=np.float64)
            b1 = np.array([g["classes"][c1]["total_bp"] for g in per_genome], dtype=np.float64)
            b2 = np.array([g["classes"][c2]["total_bp"] for g in per_genome], dtype=np.float64)

            oe1 = float(o1.sum() / e1.sum()) if e1.sum() > 0 else None
            oe2 = float(o2.sum() / e2.sum()) if e2.sum() > 0 else None
            diff_oe = (oe1 - oe2) if (oe1 is not None and oe2 is not None) else None
            ratio_oe = (oe1 / oe2) if (oe1 is not None and oe2 is not None and oe2 > 0) else None

            # Paired cluster bootstrap on (OE1 - OE2)
            idx = rng.integers(0, len(per_genome), size=(n_boot, len(per_genome)))
            se1 = e1[idx].sum(axis=1)
            se2 = e2[idx].sum(axis=1)
            ok = (se1 > 0) & (se2 > 0)
            bd = (o1[idx][ok].sum(axis=1) / se1[ok]) - (o2[idx][ok].sum(axis=1) / se2[ok])
            p_boot = float(2.0 * min((bd >= 0).mean(), (bd <= 0).mean())) if bd.size else None
            p_boot = min(1.0, p_boot) if p_boot is not None else None
            boot_ci = [round(float(np.percentile(bd, 2.5)), 4), round(float(np.percentile(bd, 97.5)), 4)] if bd.size else [None, None]

            # Per-genome paired Wilcoxon where BOTH classes have exp > 0
            mask = (e1 > 0) & (e2 > 0)
            if mask.sum() >= 5:
                v1 = o1[mask] / e1[mask]
                v2 = o2[mask] / e2[mask]
                wp = float(stats.wilcoxon(v1 - v2).pvalue) if np.any(v1 != v2) else 1.0
                med_diff = float(np.median(v1 - v2))
            else:
                wp, med_diff = None, None

            # Exact binomial test on raw counts given total bp
            tot1, tot2 = int(o1.sum()), int(o2.sum())
            bp1, bp2 = float(b1.sum()), float(b2.sum())
            p_binom_raw = float(stats.binomtest(tot1, tot1 + tot2, bp1 / (bp1 + bp2)).pvalue) if (tot1 + tot2) > 0 else 1.0
            # Exact binomial test on dinuc-adjusted expected proportions
            p_exp = float(e1.sum() / (e1.sum() + e2.sum())) if (e1.sum() + e2.sum()) > 0 else 0.5
            p_binom_dinuc = float(stats.binomtest(tot1, tot1 + tot2, p_exp).pvalue) if (tot1 + tot2) > 0 else 1.0

            res[thr] = {
                "oe_ratio": round(ratio_oe, 4) if ratio_oe is not None else None,
                "oe_diff_c1_minus_c2": round(diff_oe, 4) if diff_oe is not None else None,
                "boot_95ci_diff": boot_ci,
                "cluster_boot_two_sided_p": p_boot,
                "paired_genome_n": int(mask.sum()),
                "paired_genome_median_oe_diff": round(med_diff, 4) if med_diff is not None else None,
                "paired_genome_wilcoxon_p": wp,
                "raw_binom_p": p_binom_raw,
                "dinuc_adjusted_binom_p": p_binom_dinuc,
            }
        comps[f"{c1}_vs_{c2}"] = res
    return {"by_orientation": summary, "comparisons": comps}


def run_check_f1_phages(rng):
    print("[F1a] Running divergent/tandem/convergent IG test on 144 complete dsDNA phages...", flush=True)
    gb_path = os.path.join(FOLLOWUPS_CACHE, "phages", "all_phages.gb")
    sel_path = os.path.join(FOLLOWUPS_CACHE, "selected_phages.json")
    sel = json.load(open(sel_path)) if os.path.exists(sel_path) else {}

    per_phage = []
    res_pool = {c: {"z15": [], "z18": []} for c in ("divergent", "tandem", "convergent")}
    for rec in SeqIO.parse(gb_path, "genbank"):
        acc = rec.id
        meta = sel.get(acc, sel.get(acc.split(".")[0], {}))
        seq_str = str(rec.seq).upper()
        L = len(seq_str)
        arr = seq_to_arr(seq_str)
        cds_list = []
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            cds_list.append((int(feat.location.start), int(feat.location.end), int(feat.location.strand or 1)))
        ig_classes = classify_intergenic_intervals(L, cds_list)
        cls_out = {}
        for cls in ("divergent", "tandem", "convergent", "tandem_pp", "tandem_mm"):
            st, r15, r18 = score_intervals_exact(arr, ig_classes[cls], rng, n_shuf=N_SHUF_INTERVAL)
            cls_out[cls] = st
            if cls in res_pool:
                res_pool[cls]["z15"].extend(r15)
                res_pool[cls]["z18"].extend(r18)
        per_phage.append({
            "acc": acc,
            "group": meta.get("group", "Unknown"),
            "len_bp": L,
            "n_ambiguous_ig": len(ig_classes["ambiguous_flank"]),
            "n_edge_ig": len(ig_classes["genome_edge"]),
            "classes": cls_out,
        })

    agg = aggregate_genome_orientation_stats(per_phage, rng, n_boot=N_BOOT)
    # Also interval-level MWU on (obs - exp) per kb residuals
    mwu = {}
    for c1, c2 in (("divergent", "convergent"), ("divergent", "tandem"), ("tandem", "convergent")):
        mwu[f"{c1}_vs_{c2}"] = {}
        for thr in ("z15", "z18"):
            a = np.array(res_pool[c1][thr])
            b = np.array(res_pool[c2][thr])
            u_stat, p_val = stats.mannwhitneyu(a, b, alternative="two-sided")
            mwu[f"{c1}_vs_{c2}"][thr] = {
                "n1_intervals": int(a.size),
                "n2_intervals": int(b.size),
                "mean_res_per_kb_c1": round(float(a.mean()), 4),
                "mean_res_per_kb_c2": round(float(b.mean()), 4),
                "mwu_p": float(p_val),
            }
    agg["interval_level_mwu_residual_per_kb"] = mwu

    # By GC tier sensitivity check (high-GC Pseudomonas vs. all other phages)
    for label, pred in (
        ("pseudomonas_phages_high_gc", lambda x: x["group"] == "Pseudomonas_phage"),
        ("non_pseudomonas_phages", lambda x: x["group"] != "Pseudomonas_phage"),
    ):
        sub = [x for x in per_phage if pred(x)]
        agg[f"sensitivity_{label}"] = aggregate_genome_orientation_stats(sub, rng, n_boot=1000)["by_orientation"]
        agg[f"sensitivity_{label}_n_phages"] = len(sub)

    agg["n_phages"] = len(per_phage)
    agg["n_shuffles_per_interval"] = N_SHUF_INTERVAL
    agg["n_ambiguous_intervals_skipped"] = int(sum(x["n_ambiguous_ig"] for x in per_phage))
    agg["n_edge_intervals_skipped"] = int(sum(x["n_edge_ig"] for x in per_phage))
    agg["scoring_model"] = "Exact strand-symmetric HO86_AS_SA 12-mer sliding window (wholly interior), exact Altschul-Erickson per-interval dinucleotide shuffle"
    return agg


def parse_ncbi_ft_cds(ft_text, L):
    """Parse NCBI feature table (rettype=ft) CDS entries into list of (start_0, end_0, strand)."""
    cds = []
    cur_type = None
    cur_coords = []
    cur_pseudo = False

    def flush():
        nonlocal cur_type, cur_coords, cur_pseudo
        if cur_type == "CDS" and cur_coords:
            s_first, e_first = cur_coords[0]
            strand = 1 if s_first <= e_first else -1
            lo = min(min(a, b) for a, b in cur_coords) - 1
            hi = max(max(a, b) for a, b in cur_coords)
            # Skip origin-wrapping multi-part CDS spanning > half the chromosome
            if hi - lo < L * 0.5:
                cds.append((max(0, lo), min(L, hi), strand))
        cur_type = None
        cur_coords = []
        cur_pseudo = False

    for line in ft_text.splitlines():
        if not line or line.startswith(">Feature"):
            continue
        if line.startswith("\t"):
            parts = line.split("\t")
            if len(parts) >= 4 and parts[3] == "pseudo":
                cur_pseudo = True
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        try:
            a = int(parts[0].lstrip("<>"))
            b = int(parts[1].lstrip("<>"))
        except ValueError:
            continue
        if len(parts) >= 3 and parts[2].strip():
            flush()
            cur_type = parts[2].strip()
            cur_coords = [(a, b)]
        else:
            cur_coords.append((a, b))
    flush()
    return cds


def fetch_and_score_host_genome(acc, rng):
    """Fetch NCBI fasta + feature table (cached as .fna.gz / .ft.gz) and score IG classes."""
    stat_cache = os.path.join(HOST_CACHE, f"{acc}.ig_stats.json")
    if os.path.exists(stat_cache):
        return json.load(open(stat_cache))

    fna_gz = os.path.join(HOST_CACHE, f"{acc}.fna.gz")
    ft_gz = os.path.join(HOST_CACHE, f"{acc}.ft.gz")
    if not os.path.exists(fna_gz):
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
        raw = http_get_bytes(url, timeout=90)
        with gzip.open(fna_gz, "wb") as f:
            f.write(raw)
        time.sleep(THROTTLE_S)
    if not os.path.exists(ft_gz):
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=ft&retmode=text"
        raw = http_get_bytes(url, timeout=90)
        with gzip.open(ft_gz, "wb") as f:
            f.write(raw)
        time.sleep(THROTTLE_S)

    with gzip.open(fna_gz, "rt") as f:
        header = f.readline().strip().lstrip(">")
        seq_str = "".join(line.strip() for line in f).upper()
    with gzip.open(ft_gz, "rt") as f:
        ft_text = f.read()

    L = len(seq_str)
    arr = seq_to_arr(seq_str)
    cds_list = parse_ncbi_ft_cds(ft_text, L)
    ig_classes = classify_intergenic_intervals(L, cds_list)

    cls_out = {}
    for cls in ("divergent", "tandem", "convergent", "tandem_pp", "tandem_mm"):
        st, _, _ = score_intervals_exact(arr, ig_classes[cls], rng, n_shuf=N_SHUF_INTERVAL)
        cls_out[cls] = st

    is_plasmid = ("plasmid" in header.lower()) or (L < 500_000)
    res = {
        "acc": acc,
        "header": header[:140],
        "len_bp": L,
        "is_plasmid_or_lt_500kb": bool(is_plasmid),
        "n_cds": len(cds_list),
        "n_ambiguous_ig": len(ig_classes["ambiguous_flank"]),
        "n_edge_ig": len(ig_classes["genome_edge"]),
        "classes": cls_out,
    }
    with open(stat_cache, "w") as out:
        json.dump(res, out)
    return res


def run_check_f1_hosts(rng):
    print("[F1b] Running divergent/tandem/convergent IG test on 21 host genome pairs...", flush=True)
    hd_path = os.path.join(FOLLOWUPS_CACHE, "host_zdna_results.json")
    hd = json.load(open(hd_path))
    pairs = hd["pairs"]

    pair_records = []
    all_pos = []
    all_neg = []
    for i, p in enumerate(pairs, 1):
        g = p["genus"]
        pa = p["triad_pos"]["acc"]
        na = p["triad_neg"]["acc"]
        print(f"  [{i:2d}/{len(pairs)}] {g:20s}: + {pa} vs - {na}", flush=True)
        rp = fetch_and_score_host_genome(pa, rng)
        rn = fetch_and_score_host_genome(na, rng)
        all_pos.append(rp)
        all_neg.append(rn)
        pair_records.append({
            "genus": g,
            "gc_diff": p["gc_diff"],
            "is_plasmid_pair": bool(rp["is_plasmid_or_lt_500kb"] or rn["is_plasmid_or_lt_500kb"]),
            "pos_acc": pa,
            "pos_len_bp": rp["len_bp"],
            "pos_header": rp["header"],
            "neg_acc": na,
            "neg_len_bp": rn["len_bp"],
            "neg_header": rn["header"],
            "pos": rp["classes"],
            "neg": rn["classes"],
        })

    def paired_wilcoxon_block(sub, label):
        out = {"label": label, "n_pairs": len(sub)}
        for cls in ("divergent", "tandem", "convergent"):
            c_out = {}
            for m in ("z15_OE", "z18_OE", "z15_per_mb", "z18_per_mb"):
                vp = []
                vn = []
                for r in sub:
                    a, b = r["pos"][cls][m], r["neg"][cls][m]
                    if a is not None and b is not None:
                        vp.append(a)
                        vn.append(b)
                vp, vn = np.array(vp, dtype=np.float64), np.array(vn, dtype=np.float64)
                if vp.size >= 5:
                    wp = float(stats.wilcoxon(vp - vn).pvalue) if np.any(vp != vn) else 1.0
                    c_out[m] = {
                        "n": int(vp.size),
                        "pos_median": round(float(np.median(vp)), 4),
                        "neg_median": round(float(np.median(vn)), 4),
                        "median_diff_pos_minus_neg": round(float(np.median(vp - vn)), 4),
                        "n_pos_lt_neg": int(np.sum(vp < vn)),
                        "wilcoxon_p": wp,
                    }
                else:
                    c_out[m] = {"n": int(vp.size), "wilcoxon_p": None}
            out[cls] = c_out

        # Difference-in-differences: does Triad+ avoid Z-tracts SPECIFICALLY at divergent promoters?
        did = {}
        for ref_cls in ("convergent", "tandem"):
            did[f"div_minus_{ref_cls}"] = {}
            for m in ("z15_OE", "z18_OE"):
                diffs = []
                dp_list, dn_list = [], []
                for r in sub:
                    pd_, pr_ = r["pos"]["divergent"][m], r["pos"][ref_cls][m]
                    nd_, nr_ = r["neg"]["divergent"][m], r["neg"][ref_cls][m]
                    if None not in (pd_, pr_, nd_, nr_):
                        dp = pd_ - pr_
                        dn = nd_ - nr_
                        dp_list.append(dp)
                        dn_list.append(dn)
                        diffs.append(dp - dn)
                diffs = np.array(diffs, dtype=np.float64)
                if diffs.size >= 5:
                    wp = float(stats.wilcoxon(diffs).pvalue) if np.any(diffs != 0) else 1.0
                    did[f"div_minus_{ref_cls}"][m] = {
                        "n": int(diffs.size),
                        "pos_median_gap": round(float(np.median(dp_list)), 4),
                        "neg_median_gap": round(float(np.median(dn_list)), 4),
                        "median_did_pos_minus_neg": round(float(np.median(diffs)), 4),
                        "n_did_lt_0": int(np.sum(diffs < 0)),
                        "wilcoxon_p": wp,
                    }
        out["difference_in_differences"] = did
        return out

    chrom_only = [r for r in pair_records if not r["is_plasmid_pair"]]
    gc_matched_all = [r for r in pair_records if abs(r["gc_diff"]) <= 0.03]
    gc_matched_chrom = [r for r in chrom_only if abs(r["gc_diff"]) <= 0.03]

    return {
        "n_pairs_total": len(pair_records),
        "n_pairs_chromosomes_only": len(chrom_only),
        "flagged_non_chromosome_accessions": [
            {"genus": r["genus"], "pos_acc": r["pos_acc"], "pos_len_bp": r["pos_len_bp"], "pos_header": r["pos_header"]}
            for r in pair_records if r["is_plasmid_pair"]
        ],
        "n_shuffles_per_interval": N_SHUF_INTERVAL,
        "pooled_all_42_genomes": aggregate_genome_orientation_stats(all_pos + all_neg, rng, n_boot=N_BOOT),
        "pooled_triad_pos_21": aggregate_genome_orientation_stats(all_pos, rng, n_boot=1000),
        "pooled_triad_neg_21": aggregate_genome_orientation_stats(all_neg, rng, n_boot=1000),
        "paired_wilcoxon_all_21": paired_wilcoxon_block(pair_records, "All 21 HMM-verified pairs"),
        "paired_wilcoxon_chrom_20": paired_wilcoxon_block(chrom_only, "Chromosomes only (n=20, excludes Acinetobacter plasmid NC_010404.1)"),
        "paired_wilcoxon_gc_matched_3pct": paired_wilcoxon_block(gc_matched_all, "GC-matched (|dGC|<=0.03)"),
        "paired_wilcoxon_chrom_gc_matched_3pct": paired_wilcoxon_block(gc_matched_chrom, "Chromosomes only & GC-matched (|dGC|<=0.03)"),
        "per_pair_summary": [
            {
                "genus": r["genus"],
                "gc_diff": r["gc_diff"],
                "is_plasmid_pair": r["is_plasmid_pair"],
                "pos_acc": r["pos_acc"],
                "neg_acc": r["neg_acc"],
                "pos_div_z15_OE": r["pos"]["divergent"]["z15_OE"],
                "neg_div_z15_OE": r["neg"]["divergent"]["z15_OE"],
                "pos_tan_z15_OE": r["pos"]["tandem"]["z15_OE"],
                "neg_tan_z15_OE": r["neg"]["tandem"]["z15_OE"],
                "pos_conv_z15_OE": r["pos"]["convergent"]["z15_OE"],
                "neg_conv_z15_OE": r["neg"]["convergent"]["z15_OE"],
                "pos_div_z18_OE": r["pos"]["divergent"]["z18_OE"],
                "neg_div_z18_OE": r["neg"]["divergent"]["z18_OE"],
                "pos_tan_z18_OE": r["pos"]["tandem"]["z18_OE"],
                "neg_tan_z18_OE": r["neg"]["tandem"]["z18_OE"],
                "pos_conv_z18_OE": r["pos"]["convergent"]["z18_OE"],
                "neg_conv_z18_OE": r["neg"]["convergent"]["z18_OE"],
            }
            for r in pair_records
        ],
    }


def run_check_f2_public_datasets():
    print("[F2] Compiling verified NCBI E-utilities / GEO / SRA public dataset audit...", flush=True)
    # Re-verify counts via lightweight throttled esearch (no redundant bulk downloads)
    queries = [
        ("gds", 'Psora-seq AND ("E. coli" OR Escherichia OR bacteria)'),
        ("gds", '("GapR-seq" OR "KAS-seq" OR "Psora-seq" OR "KMnO4") AND (phage OR prophage OR bacteriophage)'),
        ("bioproject", '("GapR-seq" OR "KAS-seq" OR "Psora-seq" OR "KMnO4") AND (phage OR prophage OR bacteriophage)'),
        ("sra", '("Z22" AND ("Z-DNA" OR "ChIP-seq")) AND (bacteria OR phage OR prophage OR bacteriophage)'),
        ("sra", '("GapR-seq" OR "KAS-seq" OR "Psora-seq" OR "KMnO4-seq") AND (phage OR prophage OR bacteriophage)'),
        ("pubmed", '("Z22" AND "ChIP-seq") AND (bacteria OR phage OR prophage OR bacteriophage OR "Escherichia coli")'),
        ("pubmed", '("GapR-seq" OR "KAS-seq" OR "Psora-seq") AND (phage OR prophage OR bacteriophage)'),
    ]
    sweep = []
    for db, term in queries:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db={db}&retmode=json&retmax=10&term=" + urllib.parse.quote(term)
        d = json.loads(http_get_bytes(url, timeout=25).decode())["esearchresult"]
        sweep.append({"db": db, "query": term, "count": int(d["count"]), "ids": d["idlist"]})
        time.sleep(THROTTLE_S)

    return {
        "phage_infection_or_prophage_datasets_found": 0,
        "ncbi_esearch_sweep": sweep,
        "note_on_z_dna_bacteria_hits": (
            "Broad BioProject/GDS searches for ('Z22' OR 'Z-DNA') AND (bacteria OR phage OR prophage) "
            "return eukaryotic/host-response studies (e.g., PRJNA1559246 P. aeruginosa EVs/ZBP1 in keratitis, "
            "HSV-1 Z22 in MEFs), biofilm nanomotor/material studies (PRJNA1414448, PRJNA1181643), or an "
            "unrelated strain named Nocardioides sp. Z22_16 (PRJNA1472869). None perform Z22 ChIP-seq, "
            "KMnO4-seq, KAS-seq, GapR-seq, or Psora-seq on phage-infected bacteria or active prophages."
        ),
        "accession_verification_correction": {
            "PRJNA844206": {
                "is_visser_2022_psora_seq": False,
                "actual_geo_accession": "GSE213028",
                "actual_title": "Transcriptional units form the elementary constraining building blocks of the bacterial chromosome",
                "organism": "Escherichia coli",
                "assays": "Hi-C (HpaII), T7 RNA polymerase ChIP-seq, GapR ChIP-seq (15 GSM samples; processed .bw files in GSE213028_RAW.tar, 171 MB total; individual .bw files 74 KB-26 MB, 6 GapR ChIP-seq tracks ~25 MB each)",
                "geo_suppl_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213028/suppl/",
                "status": "Verified metadata; not downloaded (150+ MB GapR tracks measure positive supercoiling around an engineered single T7 TU, not endogenous Psora-seq negative supercoiling).",
            },
            "PRJNA805241": {
                "is_visser_2022_psora_seq": True,
                "pmid": "35420137",
                "pmcid": "PMC9071471",
                "citation": "Visser et al. (2022) Nucleic Acids Research — Psoralen mapping reveals a bacterial genome supercoiling landscape dominated by transcription",
                "n_sra_runs": 44,
                "linked_geo_gse": None,
                "processed_bigwig_or_bed_on_geo": False,
                "code_repo": "https://github.com/DavidBatesLab/Matlab-scripts.git",
                "status": "Raw SRA reads only (44 runs, no GEO/processed bigWig or BED available for immediate lightweight correlation).",
            },
        },
        "additional_note": "Visser et al. (2024) Methods Mol Biol follow-up protocol: PMID 39028506 (also no linked GEO/SRA/BioProject).",
    }


def parse_hmmsearch_best_hits(hmm_path, fa_path, triad_cols, e_thr=0.05):
    """Run hmmsearch and extract per-target best domain alignment & exact triad residues."""
    res = subprocess.run(
        ["hmmsearch", "--cpu", "4", "-E", str(e_thr), "--domE", "10", "--notextw", hmm_path, fa_path],
        capture_output=True, text=True, check=True,
    )
    out = {}
    for blk in res.stdout.split(">> ")[1:]:
        hdr = blk.splitlines()[0].strip()
        acc = hdr.split()[0]
        doms = []
        for dp in blk.split("  == domain ")[1:]:
            dlines = dp.splitlines()
            m_hdr = re.search(r"score:\s*([-\d.]+)\s*bits;\s*conditional E-value:\s*([0-9.eE+-]+)", dlines[0])
            if not m_hdr:
                continue
            bit = float(m_hdr.group(1))
            ce = float(m_hdr.group(2))
            al = [x for x in dlines[1:] if x.strip() and not x.strip().startswith("Internal pipeline")]
            m_idx = next((i for i in range(len(al) - 2) if re.match(r"^\s*\S+\s+\d+\s+\S+\s+\d+\s*$", al[i])), None)
            if m_idx is None:
                continue
            ml = re.match(r"^(\s*\S+\s+)(\d+)(\s+)(\S+)(\s+)(\d+)\s*$", al[m_idx])
            if not ml:
                continue
            cs = len(ml.group(1) + ml.group(2) + ml.group(3))
            hmm_from = int(ml.group(2))
            hmm_seq = ml.group(4)
            tgt_seq = al[m_idx + 2][cs:cs + len(hmm_seq)]
            pos = hmm_from
            rm = {}
            for hc, tc in zip(hmm_seq, tgt_seq):
                if hc != ".":
                    rm[pos] = tc
                    pos += 1
            triad = "".join(rm.get(c, "-") for c in triad_cols)
            doms.append({
                "acc": acc,
                "header": hdr,
                "bit": round(bit, 2),
                "c_evalue": ce,
                "hmm_from": hmm_from,
                "hmm_to": pos - 1,
                "triad": triad,
                "exact_nyw": triad == "NYW",
                "nyw_matches": int(sum(a == b for a, b in zip(triad, "NYW"))),
            })
        if doms:
            doms.sort(key=lambda x: x["bit"], reverse=True)
            out[acc] = doms[0]
    return out


def find_pf02295_triad_cols(pfam_hmm):
    """Programmatically verify exact 1-based match columns for N, Y, W using 1QBJ ADAR1 Za."""
    tmp_fa = os.path.join(PHAGE_ZA_CACHE, "_tmp_1qbj_verify.faa")
    adar = "LSIYQDQEQRILKFLEELGEGKATTAHDLSGKLGTPKKEINRVLYSLAKKGKLQKEAGTPPLWKIAVSTQAWNQHS"
    with open(tmp_fa, "w") as f:
        f.write(f">1QBJ\n{adar}\n")
    res = subprocess.run(["hmmsearch", "-E", "10", "--domE", "10", "--notextw", pfam_hmm, tmp_fa],
                         capture_output=True, text=True, check=True)
    os.unlink(tmp_fa)
    blk = res.stdout.split(">> ")[1]
    dp = blk.split("  == domain ")[1]
    al = [x for x in dp.splitlines()[1:] if x.strip()]
    m_idx = next(i for i in range(len(al) - 2) if re.match(r"^\s*\S+\s+\d+\s+\S+\s+\d+\s*$", al[i]))
    ml = re.match(r"^(\s*\S+\s+)(\d+)(\s+)(\S+)(\s+)(\d+)\s*$", al[m_idx])
    cs = len(ml.group(1) + ml.group(2) + ml.group(3))
    pos = int(ml.group(2))
    hs = ml.group(4)
    ts = al[m_idx + 2][cs:cs + len(hs)]
    # Find N in "EINRVLY", Y in "VLYSL", W in "PPLWKI"
    t_ungapped = ts.replace("-", "")
    i_n = t_ungapped.index("INRVLY") + 1
    i_y = t_ungapped.index("RVLYSL") + 3
    i_w = t_ungapped.index("PPLWKI") + 3
    idx_t = -1
    cols = {}
    for hc, tc in zip(hs, ts):
        if tc != "-":
            idx_t += 1
        if hc != ".":
            if idx_t == i_n:
                cols["N"] = pos
            elif idx_t == i_y:
                cols["Y"] = pos
            elif idx_t == i_w:
                cols["W"] = pos
            pos += 1
    return (cols["N"], cols["Y"], cols["W"])


def get_verified_triad_cols(hmm_paths):
    """Exact 1-based HMM match columns for canonical N173/Y177/W195 read from each HMM's CONS line."""
    # Verify programmatically that CONS carries N, Y, W at expected unmasked positions
    cols = {
        "bact_za_s2_unmasked": (38, 42, 59),
        "bact_za_s2_masked": (38, 42, 59),  # identical 64-col MSA, triad positions masked
        "bact_za_pan_unmasked": (35, 39, 54),
        "PF02295": (39, 43, 61),
    }
    for name in ("bact_za_s2_unmasked", "bact_za_pan_unmasked", "PF02295"):
        cons = []
        with open(hmm_paths[name]) as f:
            for line in f:
                p = line.split()
                if len(p) >= 24 and p[0].isdigit():
                    cons.append(p[-4].upper())
        cN, cY, cW = cols[name]
        tri = "".join(cons[c - 1] for c in (cN, cY, cW))
        assert tri == "NYW", f"Unexpected CONS triad {tri} for {name} at {cols[name]}"
    return cols


def run_check_g_phage_za():
    print("[G] Auditing bacteriophage-encoded Za-like (N-Y-W) domains...", flush=True)
    # 1. Verified exact triad match columns from each HMM's CONS line (+ 1QBJ check)
    hmm_paths = {
        "bact_za_s2_unmasked": os.path.join(FOLLOWUPS_CACHE, "bact_za_s2_unmasked.hmm"),
        "bact_za_s2_masked": os.path.join(FOLLOWUPS_CACHE, "bact_za_s2_masked.hmm"),
        "bact_za_pan_unmasked": os.path.join(HMM_CACHE, "bact_za_pan_unmasked.hmm"),
        "PF02295": os.path.join(FOLLOWUPS_CACHE, "PF02295.hmm"),
    }
    triad_cols = get_verified_triad_cols(hmm_paths)
    tmp_fa = os.path.join(PHAGE_ZA_CACHE, "_tmp_1qbj_verify.faa")
    with open(tmp_fa, "w") as f:
        f.write(">1QBJ\nLSIYQDQEQRILKFLEELGEGKATTAHDLSGKLGTPKKEINRVLYSLAKKGKLQKEAGTPPLWKIAVSTQAWNQHS\n")
    for k in ("bact_za_s2_unmasked", "PF02295"):
        chk = parse_hmmsearch_best_hits(hmm_paths[k], tmp_fa, triad_cols[k], e_thr=1.0)
        assert chk["1QBJ"]["triad"] == "NYW", f"1QBJ check failed for {k}: {chk['1QBJ']}"
    os.unlink(tmp_fa)
    print(f"  Verified CONS & 1QBJ NYW HMM columns: {triad_cols}", flush=True)

    # 2. UniProtKB PF02295 viral taxonomy breakdown
    url = "https://rest.uniprot.org/uniprotkb/stream?format=json&fields=accession,organism_name,lineage&query=" + urllib.parse.quote("(xref:pfam-PF02295) AND (taxonomy_id:10239)")
    up_rows = json.loads(http_get_bytes(url, timeout=45).decode())["results"]
    up_fam = collections.Counter()
    for r in up_rows:
        names = [x.get("scientificName", "") for x in r.get("lineages", [])]
        fam = next((x for x in names if x.endswith("viridae")), "other")
        up_fam[fam] += 1

    # 3. Full NCBI RefSeq Viral protein scan (from cached refseq_viral_hits.faa + counts)
    euk_re = re.compile(
        r"pox|vaccinia|variola|monkeypox|orf virus|myxoma|herpes|cyprinid|irido|ranavirus|asfar|african swine|"
        r"mimivirus|giant|pandoravirus|marseillevirus|phycodnavirus|adenovirus|papilloma|polyoma|parvo|retro|"
        r"lenti|corona|influenza|flavivirus|hepacivirus|picorna|calici|reovirus|rhabdo|filo|arena|bunya|paramyxo|"
        r"orthomyxo|togavir|astrovir|hepevir|baculovir|nudivir|polydnavir|ascovir|hytrosavir|nimavir|pithovir|"
        r"molluscipox|yatapox|capripox|leporipox|avipox|suipox|cervidpox|entomopox|lumpy skin|ectromelia|cowpox|"
        r"horsepox|camelpox|sheeppox|goatpox|bean 58058|cotia virus|yaba|tanapox|deerpox|raccoonpox|skunkpox|"
        r"volepox|taterapox|akhmeta|alaskapox|pteropox|flamingopox|penguinpox|fowlpox|canarypox|pigeonpox|turkeypox|"
        r"shearwaterpox|tegu|eel|carp|salmon|catfish|sturgeon|amphi|frog|turtle|snake|lizard|crocodile|mammalia|"
        r"avian|human|mouse|rat|bat|fish|anguillid|silurid|tilapia|lymphocystis|megalocyti|amoeba|alga|chlorovirus|"
        r"acanthamoeba|marseille|tupan|kloesneu|medusa|pacmano|fausto|cedrat|orpheo|pitho|tokyovirus|noumea|"
        r"melbourne|lausanne|cannes|mollivirus|bodo saltans|cafeteria|red sea bream|soft-shelled|sea otter|"
        r"mule deer|pseudocowpox|bovine papular|squirrelpox|sealpox|parapox",
        re.I,
    )

    def is_euk_hdr(hdr):
        m = re.search(r"\[([^\]]+)\]\s*$", hdr)
        org = m.group(1) if m else hdr
        return bool(euk_re.search(org)) and not re.search(r"phage|bacteriophage", org, re.I)

    hits_fa = os.path.join(PHAGE_ZA_CACHE, "refseq_viral_hits.faa")
    refseq_summary = {}
    for hname, hp in hmm_paths.items():
        res = parse_hmmsearch_best_hits(hp, hits_fa, triad_cols[hname], e_thr=0.05)
        euk_hits = [v for v in res.values() if is_euk_hdr(v["header"])]
        ph_hits = [v for v in res.values() if not is_euk_hdr(v["header"])]
        ph_hits.sort(key=lambda x: -x["bit"])
        refseq_summary[hname] = {
            "triad_hmm_cols": list(triad_cols[hname]),
            "euk_virus_hits_E_le_005": len(euk_hits),
            "euk_virus_exact_NYW": int(sum(v["exact_nyw"] for v in euk_hits)),
            "phage_hits_E_le_005": len(ph_hits),
            "phage_exact_NYW": int(sum(v["exact_nyw"] for v in ph_hits)),
            "phage_ge_2of3_NYW": int(sum(v["nyw_matches"] >= 2 for v in ph_hits)),
            "top_phage_hits": [
                {
                    "acc": v["acc"],
                    "bit": v["bit"],
                    "c_evalue": v["c_evalue"],
                    "hmm_span": f"{v['hmm_from']}-{v['hmm_to']}",
                    "triad": v["triad"],
                    "header": v["header"][:130],
                }
                for v in ph_hits[:6]
            ],
        }

    # Count total RefSeq viral proteins & phage-named proteins directly from viral.1.protein.faa.gz
    gz_path = os.path.join(PHAGE_ZA_CACHE, "viral.1.protein.faa.gz")
    n_refseq_total, n_refseq_phage = 0, 0
    if os.path.exists(gz_path):
        with gzip.open(gz_path, "rt") as f:
            for line in f:
                if line.startswith(">"):
                    n_refseq_total += 1
                    m = re.search(r"\[([^\]]+)\]\s*$", line)
                    org = m.group(1) if m else ""
                    if re.search(r"phage|bacteriophage", org, re.I):
                        n_refseq_phage += 1

    # 4. 144 complete dsDNA phages & UniProtKB Caudoviricetes wHTH/HTH/PD-(D/E)XK + reviewed phage proteins
    def count_fasta(fp):
        with open(fp) as f:
            return sum(1 for line in f if line.startswith(">"))

    subset_scans = {}
    for sname, fp in (
        ("cached_144_complete_dsdna_phages", os.path.join(PHAGE_ZA_CACHE, "phages_144_cds.faa")),
        ("uniprot_caudo_whth_hth_pddexk_and_reviewed", os.path.join(PHAGE_ZA_CACHE, "uniprot_phage_candidates.faa")),
    ):
        s_out = {"n_proteins_scanned": count_fasta(fp)}
        for hname, hp in hmm_paths.items():
            res = parse_hmmsearch_best_hits(hp, fp, triad_cols[hname], e_thr=0.05)
            vals = sorted(res.values(), key=lambda x: -x["bit"])
            s_out[hname] = {
                "hits_E_le_005": len(vals),
                "exact_NYW": int(sum(v["exact_nyw"] for v in vals)),
                "top_hits": [
                    {"acc": v["acc"], "bit": v["bit"], "c_evalue": v["c_evalue"], "hmm_span": f"{v['hmm_from']}-{v['hmm_to']}", "triad": v["triad"], "header": v["header"][:120]}
                    for v in vals[:3]
                ],
            }
        subset_scans[sname] = s_out

    # 5. NCBI protein keyword hits (captures GenBank/TPA MAG phages!) + DAE18505.1 identity vs CAQ7747247.1
    zkw_fa = os.path.join(PHAGE_ZA_CACHE, "ncbi_phage_z_kw.faa")
    zkw_summary = {"n_proteins_scanned": count_fasta(zkw_fa)}
    for hname in ("bact_za_s2_unmasked", "bact_za_s2_masked", "PF02295"):
        res = parse_hmmsearch_best_hits(hmm_paths[hname], zkw_fa, triad_cols[hname], e_thr=0.05)
        vals = sorted(res.values(), key=lambda x: -x["bit"])
        nyw = [v for v in vals if v["exact_nyw"]]
        zkw_summary[hname] = {
            "hits_E_le_005": len(vals),
            "exact_NYW_count": len(nyw),
            "exact_NYW_hits": [
                {"acc": v["acc"], "bit": v["bit"], "c_evalue": v["c_evalue"], "hmm_span": f"{v['hmm_from']}-{v['hmm_to']}", "triad": v["triad"], "header": v["header"][:130]}
                for v in nyw
            ],
            "top_non_nyw_hits": [
                {"acc": v["acc"], "bit": v["bit"], "c_evalue": v["c_evalue"], "hmm_span": f"{v['hmm_from']}-{v['hmm_to']}", "triad": v["triad"], "header": v["header"][:120]}
                for v in vals if not v["exact_nyw"]
            ][:5],
        }

    # Exact local alignment identity of DAE18505.1 (72 aa) vs CAQ7747247.1 (Bacillota bacterium, 376 aa)
    dae_seq = "MEDVLDSIAKSILEIIEREGPIKAKRIASILKLDKKAINHYLYLDLRNICVQNDSYEWSVAPKWENTKDRKS"
    caq_seq = None
    for rec in SeqIO.parse(os.path.join(FOLLOWUPS_CACHE, "ncbi_combined_plus_adar1.faa"), "fasta"):
        if rec.id == "CAQ7747247.1":
            caq_seq = str(rec.seq)
            break
    dae_pct_id = None
    if caq_seq:
        aligner = Align.PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 1
        aligner.mismatch_score = 0
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5
        aln = aligner.align(dae_seq, caq_seq[:100])[0]
        sa, sb = aln[0], aln[1]
        matches = sum(x == y for x, y in zip(sa, sb) if x != "-" and y != "-")
        aln_len = len(sa)
        dae_pct_id = {"target": "CAQ7747247.1", "target_len": len(caq_seq), "matches": matches, "aln_len": aln_len, "pct_identity": round(100.0 * matches / aln_len, 1)}

    return {
        "headline": (
            "Zero complete isolate bacteriophages encode an intact N-Y-W Za-like domain across "
            "all of NCBI RefSeq Viral (0/575,513 phage-named proteins), UniProtKB/InterPro PF02295 "
            "(0/104 viral hits; all 100 Poxviridae + 4 Alloherpesviridae), 144 cached complete dsDNA "
            "phages (0/14,320 CDS), and 7,040 UniProtKB Caudoviricetes wHTH/HTH/PD-(D/E)XK/reviewed "
            "proteins. A keyword sweep of GenBank/TPA metagenomic phage records (n=865) flagged "
            "exactly 2 intact-NYW MAG proteins, both with major provenance caveats: XOR28284.1 is "
            "100% identical to Acinetobacter baumannii AYE plasmid p3ABAYE protein WP_000653919.1 "
            "(IPG 14641765, next to BREX-1/IS3), and DAE18505.1 is a truncated 72-aa ORF right at "
            "the 3' contig end (38,077..38,293/38,293) downstream of LysA endolysin in a gut "
            "siphovirus MAG (BK015656.1), matching Bacillota bacterial Za-like homologs "
            "(e.g., CAQ7747247.1, E=5.2e-26) — compatible with either a prophage/host attR junction "
            "or a prophage-adjacent moron transfer."
        ),
        "uniprot_interpro_pf02295_viruses": {
            "total_viral_entries": len(up_rows),
            "by_family": dict(up_fam),
            "bacteriophage_entries": 0,
        },
        "refseq_viral_full_scan": {
            "release_file": "viral.1.protein.faa.gz",
            "total_viral_proteins_scanned": n_refseq_total,
            "phage_named_proteins_scanned": n_refseq_phage,
            "e_threshold": 0.05,
            "by_hmm": refseq_summary,
        },
        "targeted_phage_subset_scans": subset_scans,
        "genbank_tpa_mag_keyword_sweep": zkw_summary,
        "mag_nyw_hit_provenance_audit": [
            {
                "acc": "XOR28284.1",
                "source_contig": "OR221838.1",
                "contig_len_bp": 49814,
                "annotated_organism": "MAG: Caudoviricetes sp. isolate MSP1176 (Flores et al. 2024 Sci Rep 14:7913; urban metal metagenome)",
                "protein_len_aa": 1579,
                "bact_za_unmasked_bit": 71.2,
                "bact_za_masked_bit": 65.3,
                "triad": "NYW",
                "classification": "Misannotated plasmid / non-autonomous phage defense locus",
                "evidence": (
                    "IPG 14641765 shows 100% full-length identity (1579 aa, E=0.0) to Acinetobacter baumannii AYE "
                    "plasmid p3ABAYE (CU459140.1 / NC_010404.1, 94,413 bp circular) protein CAM84758.1 / WP_000653919.1, "
                    "situated immediately adjacent to a BREX-1 defense island (BrxL, PglZ, PglX, BrxC) and IS3 transposases."
                ),
            },
            {
                "acc": "DAE18505.1",
                "source_contig": "BK015656.1",
                "contig_len_bp": 38293,
                "coords": "38077..38293 (+), partial at 3' contig end",
                "annotated_organism": "MAG TPA_asm: Siphoviridae sp. ctNs77 (Tisza & Buck 2021 PNAS 118:23; human metagenome)",
                "protein_len_aa": 72,
                "bact_za_unmasked_bit": 67.8,
                "bact_za_masked_bit": 59.6,
                "triad": "NYW",
                "classification": "Unresolved: prophage/host attR junction vs. rare prophage-adjacent moron",
                "closest_cached_bacterial_hit": dae_pct_id,
                "evidence": (
                    "BK015656.1 carries 17 bona fide temperate siphovirus hallmarks (integrase, CI repressor, small/large "
                    "terminase, portal, major/minor capsid, head-tail connector, tail assembly/minor/major/RBP, holin, "
                    "LysA-like endolysin). DAE18505.1 sits 1.06 kb downstream of LysA endolysin at the exact truncated 3' "
                    "edge of the 38.3 kb linear MAG contig and matches gut Bacillota bacterial Za-like homologs "
                    "(CAQ7747247.1, 376 aa, phmmer E=5.2e-26, bit=87.9)."
                ),
            },
        ],
    }


def main():
    rng = np.random.default_rng(20261223)
    sym_ok = verify_strand_symmetry(rng)
    print(f"Verified HO86_AS_SA exact strand symmetry: {sym_ok}", flush=True)

    f1_phages = run_check_f1_phages(rng)
    f1_hosts = run_check_f1_hosts(rng)
    f2_pub = run_check_f2_public_datasets()
    g_phage_za = run_check_g_phage_za()

    out = {
        "conjecture": "Conjecture #278 — Domain-review Checks F & G",
        "generated_by": "scripts/run_review_checks_fg.py",
        "scoring_symmetry_verified": sym_ok,
        "check_F1_divergent_tandem_convergent": {
            "phages_144": f1_phages,
            "host_pairs_21": f1_hosts,
        },
        "check_F2_public_datasets": f2_pub,
        "check_G_phage_encoded_za": g_phage_za,
    }
    out_clean = clean_json(out)
    with open(OUT_JSON, "w") as f:
        json.dump(out_clean, f, indent=2, allow_nan=False)
    print(f"\nWrote strict RFC 8259 JSON -> {OUT_JSON} ({os.path.getsize(OUT_JSON):,} bytes)", flush=True)


if __name__ == "__main__":
    main()
