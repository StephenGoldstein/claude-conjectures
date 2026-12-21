#!/usr/bin/env python3
"""
audit_dna_depletion.py — Definitive DNA depletion & dinoflagellate genome-size / copy-number
stress-test for Conjecture #312 (Pillar 2: Metagenomic DNA depletion).

Imports all paths via scripts/_paths.py (zero hardcoded personal paths).
Aggregates multi-tier DNA scan results produced by scripts/dna_read_scan.c across:
  1. Tara Oceans Station 67 (5-20 um pair 1: RNA ERR1719296/416 vs DNA ERR599295 [c/, 100% u/, raw R1];
     >0.8 um pair 2: RNA ERR1719253 vs DNA ERR599238 [c/])
  2. Tara Oceans Station 81 (5-20 um: RNA ERR1740120/121 vs DNA ERR1726530 [100% u/, raw R1])
  3. Arctic (SRR39733258 RNA vs Tara Station 201 DNA ERR4691674 + ERR4691676 [c/])
  4. Baltic (ERR15133526/27 RNA vs PRJEB110188 DNA ERR16844424 + ERR16864512 [c/])

Stratifies eukaryotic control mRNAs by:
  - Clade (Dinoflagellata vs Diatoms vs Haptophytes vs Ciliates vs Chlorophytes)
  - Copy-number biology (Single-copy nuclear BUSCO orthologs vs High-copy tandem arrays
    vs Organellar mitochondrial/plastid minicircles vs DinoSL-tagged nuclear mRNAs)
  - Core dinokaryote GC% (>=58%, >=60%, >=62%) & Station 67 5-20 um host size-fraction shift
  - Three DNA alignment modes: exact 31-mer, intron-aware 30-bp exon seed, and transition-tolerant
    RY 45-bp RNA-editing-aware matching.

Outputs:
  results/dna_depletion_audit.json
"""

from __future__ import annotations

import json
import math
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _paths  # noqa: E402

AUDIT_DIR = _paths.CACHE_DIR / "dna_audit"
RESULTS_OUT = _paths.RESULTS_DIR / "dna_depletion_audit.json"
SEG_CATALOG = _paths.RESULTS_DIR / "segments_catalog.json"


def load_scan_tsv(path: Path) -> dict[str, dict[str, Any]]:
    rows: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return rows
    with path.open() as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            name = p[0]
            m_ka = re.search(r"ka=([0-9.]+)", name)
            m_gc = re.search(r"gc=([0-9.]+)", name)
            m_tr = re.search(r"tier=(\S+)", name)
            m_fm = re.search(r"fam=(\S+)", name)
            rows[name] = {
                "target": name,
                "cat": name.split("|")[0],
                "len": int(p[1]),
                "n_exact31": int(p[2]),
                "n_strict50": int(p[3]),
                "n_exon30": int(p[4]),
                "n_ry45": int(p[5]),
                "sum_ka31": float(p[6]),
                "max_ka31": float(p[7]),
                "sum_ka_exon30": float(p[8]),
                "sum_ka_ry45": float(p[9]),
                "wmean_ka31": float(p[10]),
                "bp_cov31": int(p[11]),
                "frac_cov31": float(p[12]),
                "bp_cov_ry": int(p[13]),
                "frac_cov_ry": float(p[14]),
                "rna_ka": float(m_ka.group(1)) if m_ka else 1.0,
                "gc": float(m_gc.group(1)) if m_gc else 0.5,
                "tier": m_tr.group(1) if m_tr else None,
                "fam": m_fm.group(1) if m_fm else None,
            }
    return rows


def summarize_group(arr: list[dict[str, Any]], raw_scale_factor: float | None = None) -> dict[str, Any]:
    n = len(arr)
    if n == 0:
        return {"n": 0}
    n_hit31 = sum(1 for x in arr if x["n_exact31"] > 0)
    n_hit50 = sum(1 for x in arr if x["n_strict50"] > 0)
    n_hit_ex = sum(1 for x in arr if x["n_exon30"] > 0)
    n_hit_ry = sum(1 for x in arr if x["n_ry45"] > 0)
    n_cov10 = sum(1 for x in arr if x["frac_cov31"] >= 0.10)
    n_cov25 = sum(1 for x in arr if x["frac_cov31"] >= 0.25)

    tot_kb = sum(x["len"] for x in arr) / 1000.0
    tot_rna_ka = sum(x["rna_ka"] for x in arr)
    tot_dna_ka31 = sum(x["sum_ka31"] for x in arr)
    tot_dna_n31 = sum(x["n_exact31"] for x in arr)
    tot_dna_ex = sum(x["n_exon30"] for x in arr)
    tot_dna_ry = sum(x["n_ry45"] for x in arr)

    # Length-normalized weighted DNA depth (sum_ka31 / len_kb) and RNA depth
    dna_per_kb = [x["sum_ka31"] / max(0.1, x["len"] / 1000.0) for x in arr]
    dna_n31_per_kb = [x["n_exact31"] / max(0.1, x["len"] / 1000.0) for x in arr]

    # 98%-trimmed mean (robust to 1-2 extreme outlier contigs)
    sorted_ka = sorted(x["sum_ka31"] for x in arr)
    sorted_n31 = sorted(x["n_exact31"] for x in arr)
    trim_k = max(1, n // 50) if n >= 50 else 0
    trim_ka = sorted_ka[: n - trim_k] if trim_k else sorted_ka
    trim_n31 = sorted_n31[: n - trim_k] if trim_k else sorted_n31

    out: dict[str, Any] = {
        "n": n,
        "median_len_bp": round(float(np.median([x["len"] for x in arr])), 1),
        "median_rna_ka": round(float(np.median([x["rna_ka"] for x in arr])), 2),
        "median_gc_pct": round(float(np.median([x["gc"] for x in arr]) * 100.0), 2),
        "n_hit_exact31": n_hit31,
        "pct_hit_exact31": round(n_hit31 / n * 100.0, 2),
        "n_hit_strict50": n_hit50,
        "pct_hit_strict50": round(n_hit50 / n * 100.0, 2),
        "n_hit_exon30": n_hit_ex,
        "pct_hit_exon30": round(n_hit_ex / n * 100.0, 2),
        "n_hit_ry45": n_hit_ry,
        "pct_hit_ry45": round(n_hit_ry / n * 100.0, 2),
        "n_cov10pct": n_cov10,
        "pct_cov10pct": round(n_cov10 / n * 100.0, 2),
        "n_cov25pct": n_cov25,
        "pct_cov25pct": round(n_cov25 / n * 100.0, 2),
        "total_dna_hits_exact31": tot_dna_n31,
        "total_dna_hits_exon30": tot_dna_ex,
        "total_dna_hits_ry45": tot_dna_ry,
        "mean_dna_hits_exact31": round(tot_dna_n31 / n, 4),
        "trim98_mean_dna_hits_exact31": round(float(np.mean(trim_n31)), 4),
        "hits_per_kb_exact31": round(tot_dna_n31 / max(1e-6, tot_kb), 4),
        "mean_dna_ka31": round(tot_dna_ka31 / n, 4),
        "trim98_mean_dna_ka31": round(float(np.mean(trim_ka)), 4),
        "median_dna_ka31": round(float(np.median([x["sum_ka31"] for x in arr])), 3),
        "mean_dna_ka31_per_kb": round(float(np.mean(dna_per_kb)), 4),
        "mean_dna_n31_per_kb": round(float(np.mean(dna_n31_per_kb)), 4),
        "median_frac_cov31": round(float(np.median([x["frac_cov31"] for x in arr])), 4),
        "pooled_dna_ka_to_rna_ka_ratio": round(tot_dna_ka31 / max(1e-9, tot_rna_ka), 6),
        "pooled_dna_hits_to_rna_ka_ratio": round(tot_dna_n31 / max(1e-9, tot_rna_ka), 6),
    }
    if raw_scale_factor is not None:
        out["est_full_lib_reads_per_gene"] = round((tot_dna_n31 / n) * raw_scale_factor, 2)
        out["est_full_lib_trim98_reads_per_gene"] = round(float(np.mean(trim_n31)) * raw_scale_factor, 2)
        out["est_full_lib_reads_per_kb"] = round((tot_dna_n31 / max(1e-6, tot_kb)) * raw_scale_factor, 2)
    return out


def compare_pair(seg_arr: list[dict[str, Any]], ctrl_arr: list[dict[str, Any]]) -> dict[str, Any]:
    sn, cn = len(seg_arr), len(ctrl_arr)
    if sn == 0 or cn == 0:
        return {}
    sh = sum(1 for x in seg_arr if x["n_exact31"] > 0)
    ch = sum(1 for x in ctrl_arr if x["n_exact31"] > 0)
    sc10 = sum(1 for x in seg_arr if x["frac_cov31"] >= 0.10)
    cc10 = sum(1 for x in ctrl_arr if x["frac_cov31"] >= 0.10)

    or_hit, p_hit = stats.fisher_exact([[sh, sn - sh], [ch, cn - ch]])
    or_c10, p_c10 = stats.fisher_exact([[sc10, sn - sc10], [cc10, cn - cc10]])

    s_vals = [x["sum_ka31"] / max(0.1, x["len"] / 1000.0) / max(0.1, x["rna_ka"]) for x in seg_arr]
    c_vals = [x["sum_ka31"] / max(0.1, x["len"] / 1000.0) / max(0.1, x["rna_ka"]) for x in ctrl_arr]
    mw_u, mw_p = stats.mannwhitneyu(s_vals, c_vals, alternative="two-sided")

    s_ratio = sum(x["sum_ka31"] for x in seg_arr) / max(1e-9, sum(x["rna_ka"] for x in seg_arr))
    c_ratio = sum(x["sum_ka31"] for x in ctrl_arr) / max(1e-9, sum(x["rna_ka"] for x in ctrl_arr))

    s_hit_rate = sh / sn
    c_hit_rate = ch / cn

    return {
        "seg_hit31": f"{sh}/{sn} ({s_hit_rate*100:.1f}%)",
        "ctrl_hit31": f"{ch}/{cn} ({c_hit_rate*100:.1f}%)",
        "hit31_rate_fold_depletion": round(c_hit_rate / s_hit_rate, 2) if s_hit_rate > 0 else None,
        "fisher_hit31_odds_ratio": round(float(or_hit), 4) if math.isfinite(or_hit) else None,
        "fisher_hit31_p": float(f"{p_hit:.3e}"),
        "seg_cov10pct": f"{sc10}/{sn} ({sc10/sn*100:.1f}%)",
        "ctrl_cov10pct": f"{cc10}/{cn} ({cc10/cn*100:.1f}%)",
        "fisher_cov10pct_p": float(f"{p_c10:.3e}"),
        "pooled_dna_rna_fold_depletion": round(c_ratio / s_ratio, 2) if s_ratio > 0 else None,
        "mannwhitney_dna_per_kb_per_rna_p": float(f"{mw_p:.3e}"),
    }


def load_forensic_hits(path: Path, max_rows: int = 200) -> list[dict[str, Any]]:
    hits = []
    if not path.exists():
        return hits
    with path.open() as f:
        hdr = next(f, "").rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            hits.append({
                "target": p[0],
                "dna_id": p[1],
                "dna_len": int(p[2]),
                "dna_ka": float(p[3]),
                "mode": p[4],
                "aln_len": int(p[5]),
                "exact_id": float(p[6]),
                "transitions": int(p[7]),
                "transversions": int(p[8]),
                "t_start": int(p[9]),
                "t_end": int(p[10]),
                "dna_seq_prefix": p[11][:120],
            })
    return hits[:max_rows]


def build_station_section(
    scan_path: Path,
    seg_prefix: str,
    sm_prefix: str,
    gc_cut_mid: float,
    gc_cut_hi: float,
    rna2_map: dict[str, dict[str, Any]] | None = None,
    raw_scale_factor: float | None = None,
) -> dict[str, Any]:
    rows = load_scan_tsv(scan_path)
    if not rows:
        return {"status": "missing", "path": str(scan_path.name)}

    buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for k, r in rows.items():
        cat = r["cat"]
        buckets[cat].append(r)
        if cat == seg_prefix and r["tier"]:
            buckets[f"{cat}::{r['tier']}"].append(r)
            if seg_prefix == "SEG_ST67" and r["tier"] in ("end_motif", "st81_homolog"):
                buckets["SEG_ST67::STRICT_MOTIF+HOM"].append(r)
            if seg_prefix == "SEG_ARCTIC" and r["tier"] in ("both_ends", "5_motif"):
                buckets["SEG_ARCTIC::5P_OR_BOTH"].append(r)
        if cat in ("CTRL_DINO_SINGLE_COPY", "CTRL_DINO_HIGH_COPY", "CTRL_DINO_DINOSL_UNANN", sm_prefix):
            if r["gc"] >= gc_cut_mid:
                buckets[f"{cat}::GC>={int(gc_cut_mid*100)}%"].append(r)
            if r["gc"] >= gc_cut_hi:
                buckets[f"{cat}::GC>={int(gc_cut_hi*100)}%"].append(r)
            if rna2_map is not None and k in rna2_map:
                r2 = rna2_map[k]
                r2_ka = r2["wmean_ka31"] if r2["frac_cov31"] >= 0.2 else 0.0
                if r2_ka == 0.0 or (r["rna_ka"] / max(0.1, r2_ka) >= 10.0):
                    if r["gc"] >= gc_cut_mid:
                        buckets[f"{cat}::HOST_SHIFT_GC>={int(gc_cut_mid*100)}%"].append(r)
                    if r["gc"] >= gc_cut_hi:
                        buckets[f"{cat}::HOST_SHIFT_GC>={int(gc_cut_hi*100)}%"].append(r)

    summary = {k: summarize_group(v, raw_scale_factor=raw_scale_factor) for k, v in sorted(buckets.items())}

    # Gene-family breakdown for dinoflagellate controls
    fam_buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows.values():
        if r["cat"].startswith("CTRL_DINO_") and r["fam"]:
            fam_buckets[f"{r['cat']}::{r['fam']}"].append(r)
    fam_summary = {
        k: summarize_group(v, raw_scale_factor=raw_scale_factor)
        for k, v in sorted(fam_buckets.items())
        if len(v) >= 5
    }

    # Pairwise statistical tests against key controls
    primary_seg_keys = [seg_prefix]
    if "SEG_ST67::STRICT_MOTIF+HOM" in buckets:
        primary_seg_keys.insert(0, "SEG_ST67::STRICT_MOTIF+HOM")
    if "SEG_ARCTIC::both_ends" in buckets:
        primary_seg_keys.insert(0, "SEG_ARCTIC::both_ends")
    if "SEG_ST81::end_motif_polyG" in buckets:
        primary_seg_keys.append("SEG_ST81::end_motif_polyG")

    ctrl_keys = [
        "CTRL_DIATOM_SINGLE_COPY",
        "CTRL_DINO_ORGANELLAR",
        "CTRL_DINO_HIGH_COPY",
        f"CTRL_DINO_HIGH_COPY::GC>={int(gc_cut_mid*100)}%",
        "CTRL_DINO_SINGLE_COPY",
        f"CTRL_DINO_SINGLE_COPY::GC>={int(gc_cut_mid*100)}%",
        f"CTRL_DINO_SINGLE_COPY::GC>={int(gc_cut_hi*100)}%",
        f"CTRL_DINO_SINGLE_COPY::HOST_SHIFT_GC>={int(gc_cut_hi*100)}%",
        "CTRL_DINO_DINOSL_UNANN",
        f"CTRL_DINO_DINOSL_UNANN::GC>={int(gc_cut_hi*100)}%",
        f"CTRL_DINO_DINOSL_UNANN::HOST_SHIFT_GC>={int(gc_cut_hi*100)}%",
        sm_prefix,
        f"{sm_prefix}::GC>={int(gc_cut_hi*100)}%",
        f"{sm_prefix}::HOST_SHIFT_GC>={int(gc_cut_hi*100)}%",
    ]
    comparisons: dict[str, dict[str, Any]] = {}
    for sk in primary_seg_keys:
        if sk not in buckets:
            continue
        comparisons[sk] = {}
        for ck in ctrl_keys:
            if ck in buckets:
                comparisons[sk][ck] = compare_pair(buckets[sk], buckets[ck])

    # Per-segment DNA hits (non-zero exact31)
    seg_hits = []
    for r in sorted(buckets.get(seg_prefix, []), key=lambda x: (-x["n_exact31"], -x["sum_ka31"])):
        if r["n_exact31"] > 0:
            seg_hits.append({
                "target": r["target"],
                "tier": r["tier"],
                "len": r["len"],
                "rna_ka": r["rna_ka"],
                "gc": r["gc"],
                "n_exact31": r["n_exact31"],
                "n_exon30": r["n_exon30"],
                "n_ry45": r["n_ry45"],
                "sum_ka31": r["sum_ka31"],
                "frac_cov31": r["frac_cov31"],
            })

    return {
        "scan_file": scan_path.name,
        "summary_by_category": summary,
        "dino_gene_family_breakdown": fam_summary,
        "statistical_comparisons": comparisons,
        "dna_matching_segments_exact31": seg_hits,
    }


def load_18s_census(path: Path, top_n: int = 15, sort_col: int = 12) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    recs = []
    with path.open() as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            sp = p[0].split("|")[1] if "|" in p[0] else p[0]
            recs.append({
                "species": sp,
                "ref_id": p[0],
                "n_exact31": int(p[2]),
                "sum_ka31": float(p[6]),
                "max_ka31": float(p[7]),
                "wmean_ka31": float(p[10]),
                "frac_cov31": float(p[12]),
            })
    recs.sort(key=lambda r: (r["frac_cov31"] if sort_col == 12 else r["n_exact31"], r["sum_ka31"]), reverse=True)
    return recs[:top_n]


def main() -> None:
    rna2_st67 = load_scan_tsv(AUDIT_DIR / "final_st67_vs_ERR1719253_rna.tsv")

    # Exact raw read scaling factors:
    # ERR599295 total bases = 29.695661 Gb; scanned ERR599295_1_260MB = 0.322 Gb -> scale = 92.22x
    # ERR1726530 total bases = 43.315770 Gb; scanned ERR1726530_1_200MB = 0.231 Gb -> scale = 187.51x
    st67_u = build_station_section(
        AUDIT_DIR / "final_st67_vs_ERR599295_u.tsv",
        "SEG_ST67", "SM_CTRL_ST67", 0.58, 0.62, rna2_map=rna2_st67
    )
    st67_c = build_station_section(
        AUDIT_DIR / "final_st67_vs_ERR599295_c.tsv",
        "SEG_ST67", "SM_CTRL_ST67", 0.58, 0.62, rna2_map=rna2_st67
    )
    st67_raw = build_station_section(
        AUDIT_DIR / "final_st67_vs_ERR599295_raw1.tsv",
        "SEG_ST67", "SM_CTRL_ST67", 0.58, 0.62, rna2_map=rna2_st67, raw_scale_factor=29.695661 / 0.322
    )
    st67_p2_c = build_station_section(
        AUDIT_DIR / "final_st67_vs_ERR599238_c.tsv",
        "SEG_ST67", "SM_CTRL_ST67", 0.58, 0.62, rna2_map=rna2_st67
    )

    st81_u = build_station_section(
        AUDIT_DIR / "final_st81_vs_ERR1726530_u.tsv",
        "SEG_ST81", "SM_CTRL_ST81", 0.55, 0.58
    )
    st81_raw = build_station_section(
        AUDIT_DIR / "final_st81_vs_ERR1726530_raw1.tsv",
        "SEG_ST81", "SM_CTRL_ST81", 0.55, 0.58, raw_scale_factor=43.315770 / 0.231
    )

    arctic_c = build_station_section(
        AUDIT_DIR / "final_arctic_vs_stn201_c.tsv",
        "SEG_ARCTIC", "SM_CTRL_ARCTIC", 0.55, 0.58
    )

    # Baltic summary
    baltic_rows = load_scan_tsv(AUDIT_DIR / "final_baltic_vs_PRJEB110188_c.tsv")
    baltic_summary = {
        "n_segments": len(baltic_rows),
        "dna_runs": ["ERR16844424", "ERR16864512"],
        "n_hit_exact31": sum(1 for r in baltic_rows.values() if r["n_exact31"] > 0),
        "n_hit_exon30": sum(1 for r in baltic_rows.values() if r["n_exon30"] > 0),
        "n_hit_ry45": sum(1 for r in baltic_rows.values() if r["n_ry45"] > 0),
        "note": "ERR12258616, ERR12258617, SRR34496505 are RNA-Seq in ENA (not WGS); PRJEB110188 holds Baltic WGS metagenomes.",
    }

    # Load Swiss-Prot annotations from segment-miner catalog if available to enrich forensic hits
    sprot_map: dict[str, dict[str, Any]] = {}
    if SEG_CATALOG.exists():
        cat_data = json.loads(SEG_CATALOG.read_text())
        for sec in cat_data.values():
            if isinstance(sec, dict):
                for k, v in sec.items():
                    if isinstance(v, list):
                        for item in v:
                            if isinstance(item, dict) and "id" in item and "target" in item:
                                sprot_map[item["id"]] = item

    report = {
        "audit": "Conjecture #312 Pillar 2 — DNA Depletion & Dinoflagellate Genome-Size / Copy-Number Trap",
        "methodology": {
            "scanner": "scripts/dna_read_scan.c (clang -O3)",
            "target_trimming": "35 bp 5' and 25 bp 3' trimmed from all targets to eliminate dinoflagellate spliced-leader gene arrays and terminal motif cross-hits",
            "modes": {
                "exact31": "Canonical exact 31-mer matching (low-complexity filtered)",
                "exon30": "Intron-aware 25-mer seed extended to >=30 bp with <=1 mismatch",
                "ry45": "Transition-invariant RY-alphabet 41-mer seed extended to >=45 bp, <=1 transversion, >=80% exact nt identity (RNA-editing aware)",
            },
            "dna_tiers": {
                "logan_c": "Logan assembled contigs (c/; requires ~2-3x depth)",
                "logan_u": "Complete 100% Logan unitigs (u/; captures every k=31-mer with depth >=2 in entire 29.7 Gb ERR599295 [168.2M unitigs, 8.46 Gb] and 43.3 Gb ERR1726530)",
                "raw_fastq": "Direct raw metagenomic DNA reads from ENA (depth >=1 singleton sensitivity)",
            },
        },
        "station_67": {
            "sample_pair1_5_20um": {
                "biosample": "SAMEA2657014 (TARA_N000000742, 5-20 um, 5 m)",
                "rna_runs": ["ERR1719296 (32.7 Gb)", "ERR1719416 (8.5 Gb)"],
                "dna_run": "ERR599295 (29.7 Gb, 149.9M PE)",
                "logan_u_100pct": st67_u,
                "logan_c": st67_c,
                "raw_reads_3.25M_1.08pct": st67_raw,
            },
            "sample_pair2_gt0.8um": {
                "biosample": "SAMEA2620985 (TARA_N000000759, >0.8 um, 5 m)",
                "rna_runs": ["ERR1719253 (37.7 Gb)", "ERR1719287 (7.5 Gb)"],
                "dna_run": "ERR599238 (34.7 Gb, 175.8M PE)",
                "logan_c": st67_p2_c,
            },
            "forensic_strict_motif_hom_unitig_hits": [
                h for h in load_forensic_hits(AUDIT_DIR / "forensic_st67_ERR599295_u.tsv", 2000)
                if "tier=end_motif" in h["target"] or "tier=st81_homolog" in h["target"]
            ],
            "host_18s_census_ERR599295": load_18s_census(AUDIT_DIR / "st67_dna_18s_scan.tsv", top_n=15, sort_col=12),
        },
        "station_81": {
            "sample_5_20um": {
                "biosample": "SAMEA2732530 (TARA_N000001430, 5-20 um, DCM 35 m)",
                "rna_runs": ["ERR1740120 (9.1 Gb)", "ERR1740121 (41.2 Gb)"],
                "dna_run": "ERR1726530 (43.3 Gb, 221.5M PE; Logan c/ MISSING, u/ 100% scanned)",
                "logan_u_100pct": st81_u,
                "raw_reads_2.36M_0.53pct": st81_raw,
            },
            "forensic_unitig_hits": load_forensic_hits(AUDIT_DIR / "forensic_st81_ERR1726530_u.tsv", 200),
            "host_18s_census_ERR1726530": load_18s_census(AUDIT_DIR / "st81_dna_18s_scan.tsv", top_n=15, sort_col=2),
        },
        "arctic_vs_stn201": {
            "rna_run": "SRR39733258 (20.0 Gb, Arctic)",
            "dna_runs": ["ERR4691674 (SAMEA4398012, >0.8 um, 23.9 Gb)", "ERR4691676 (SAMEA4398016, 3-20 um, 33.2 Gb)"],
            "note": "Unpaired sites (different filters/campaigns); ERR3586694 is SAMEA4398022 (0.22-3 um prokaryote fraction).",
            "logan_c": arctic_c,
            "forensic_contig_hits": load_forensic_hits(AUDIT_DIR / "forensic_arctic_stn201_c.tsv", 200),
        },
        "baltic": baltic_summary,
    }

    RESULTS_OUT.write_text(json.dumps(report, indent=2))
    print(f"Wrote {RESULTS_OUT} ({RESULTS_OUT.stat().st_size:,} bytes)")

    # Print concise executive tables to stdout
    for label, sec, seg_k in [
        ("Stn 67 100% UNITIGS (ERR599295)", st67_u, "SEG_ST67::STRICT_MOTIF+HOM"),
        ("Stn 81 100% UNITIGS (ERR1726530)", st81_u, "SEG_ST81"),
        ("Arctic vs Stn 201 CONTIGS (ERR4691674+76)", arctic_c, "SEG_ARCTIC"),
    ]:
        if sec.get("status") == "missing":
            print(f"\n[{label}] MISSING")
            continue
        print(f"\n================ {label} ================")
        sc = sec["summary_by_category"]
        print(f"{'CATEGORY':46s} {'N':>5s} {'%hit31':>7s} {'%cov10':>7s} {'%ex30':>7s} {'%ry45':>7s} {'DNA/RNA':>9s} {'medGC':>6s}")
        for k, v in sc.items():
            if any(k.startswith(p) for p in ("SEG_", "SM_CTRL_", "CTRL_DINO_", "CTRL_DIATOM_SINGLE")):
                print(
                    f"{k:46s} {v['n']:5d} {v['pct_hit_exact31']:6.1f}% {v['pct_cov10pct']:6.1f}% "
                    f"{v['pct_hit_exon30']:6.1f}% {v['pct_hit_ry45']:6.1f}% "
                    f"{v['pooled_dna_ka_to_rna_ka_ratio']:9.5f} {v['median_gc_pct']:5.1f}%"
                )
        if seg_k in sec["statistical_comparisons"]:
            print(f"-- Comparisons for {seg_k} --")
            for ck, cv in sec["statistical_comparisons"][seg_k].items():
                print(
                    f"  vs {ck:44s}: seg={cv['seg_hit31']} vs ctrl={cv['ctrl_hit31']} "
                    f"(p={cv['fisher_hit31_p']:.2e}, DNA/RNA fold={cv['pooled_dna_rna_fold_depletion']})"
                )


if __name__ == "__main__":
    main()
