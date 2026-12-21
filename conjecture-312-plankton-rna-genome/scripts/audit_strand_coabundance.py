#!/usr/bin/env python3
"""
Conjecture #312 Audit — Pillar 3 (Stranded Antisense Replication),
Follow-up #2 (Dinoflagellate SL Priming vs RT Template-Switching & Poly(A) Capture Forensics),
Co-Abundance Stoichiometry (1 Giant Genome vs N Independent Viruses),
and Marine dsRNA-seq (FLDS) Verification.
"""
from __future__ import annotations

import collections
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import CACHE_DIR, DATA_DIR, RESULTS_DIR, ROOT, SCRIPTS_DIR


RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq: str) -> str:
    return seq.translate(RC_TAB)[::-1]


def find_bin(name: str) -> str:
    env_override = os.environ.get(f"{name.upper()}_BIN", "")
    if env_override and os.path.isfile(env_override):
        return env_override
    p = shutil.which(name)
    if p:
        return p
    raise FileNotFoundError(f"Required binary '{name}' not found in PATH (or {name.upper()}_BIN)")


def ensure_strand_map() -> Path:
    bin_path = CACHE_DIR / "strand_map"
    src_path = SCRIPTS_DIR / "strand_map.c"
    if not bin_path.exists() or src_path.stat().st_mtime > bin_path.stat().st_mtime:
        subprocess.run(
            ["clang", "-O3", "-Wall", "-Wextra", "-o", str(bin_path), str(src_path), "-lz"],
            check=True,
        )
    return bin_path


def read_fasta(path: Path) -> list[tuple[str, str]]:
    return [(nm, seq) for nm, _, seq in read_fasta_meta(path)]


def read_fasta_meta(path: Path) -> list[tuple[str, dict[str, str], str]]:
    recs: list[tuple[str, dict[str, str], str]] = []
    if not path.exists():
        return recs
    name = None
    meta: dict[str, str] = {}
    buf: list[str] = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, meta, "".join(buf).upper()))
                parts = line[1:].strip().split()
                name = parts[0]
                meta = {}
                for tok in parts[1:]:
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        meta[k] = v
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, meta, "".join(buf).upper()))
    return recs


def longest_orf_aa(seq: str) -> tuple[str, int, int]:
    """Return (aa_seq, nt_start, nt_end) for longest ATG->stop (or open) ORF on + strand."""
    codons = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }
    best_aa = ""
    best_s, best_e = 0, 0
    n = len(seq)
    for frame in range(3):
        in_orf = False
        cur: list[str] = []
        s0 = frame
        for i in range(frame, n - 2, 3):
            aa = codons.get(seq[i : i + 3], "X")
            if not in_orf:
                if aa == "M":
                    in_orf = True
                    cur = ["M"]
                    s0 = i
            else:
                if aa == "*":
                    if len(cur) > len(best_aa):
                        best_aa = "".join(cur)
                        best_s, best_e = s0, i + 3
                    in_orf = False
                    cur = []
                else:
                    cur.append(aa)
        if in_orf and len(cur) > len(best_aa):
            best_aa = "".join(cur)
            best_s, best_e = s0, n
    return best_aa, best_s, best_e


def seq_internal_a_stats(recs: list[tuple[str, str]]) -> dict:
    """Measure internal A-richness (oligo-dT internal priming potential) for Poly(A) capture forensics."""
    max_aruns = []
    max_a15 = []
    frac_a6 = 0
    frac_a8 = 0
    frac_10of12 = 0
    gc_vals = []
    for _, s in recs:
        if not s:
            continue
        gc_vals.append((s.count("G") + s.count("C")) / len(s))
        # Longest A homopolymer
        runs = [len(m.group(0)) for m in re.finditer(r"A+", s)]
        mr = max(runs) if runs else 0
        max_aruns.append(mr)
        if mr >= 6:
            frac_a6 += 1
        if mr >= 8:
            frac_a8 += 1
        # Sliding 15-bp window max A count
        best15 = 0
        best12 = 0
        if len(s) >= 15:
            cur15 = s[:15].count("A")
            best15 = cur15
            for i in range(15, len(s)):
                cur15 += (s[i] == "A") - (s[i - 15] == "A")
                if cur15 > best15:
                    best15 = cur15
        if len(s) >= 12:
            cur12 = s[:12].count("A")
            best12 = cur12
            for i in range(12, len(s)):
                cur12 += (s[i] == "A") - (s[i - 12] == "A")
                if cur12 > best12:
                    best12 = cur12
        max_a15.append(best15)
        if best12 >= 10:
            frac_10of12 += 1
    n = max(1, len(recs))
    return {
        "n_seqs": len(recs),
        "median_gc": round(float(np.median(gc_vals)), 4) if gc_vals else None,
        "median_max_A_run": float(np.median(max_aruns)) if max_aruns else None,
        "p90_max_A_run": float(np.percentile(max_aruns, 90)) if max_aruns else None,
        "frac_with_A6plus": round(frac_a6 / n, 4),
        "frac_with_A8plus": round(frac_a8 / n, 4),
        "median_max_A_in_15bp": float(np.median(max_a15)) if max_a15 else None,
        "frac_with_10A_in_12bp": round(frac_10of12 / n, 4),
    }


def summarize_strand_tables(tsv_paths: list[Path], seg_meta: dict[str, dict], min_frags: int = 10) -> dict:
    """Aggregate one or more strand_map TSV outputs (e.g., 4 DeepDOM runs) into unbiased strand & end metrics."""
    agg: dict[str, dict] = {}
    for p in tsv_paths:
        with open(p) as f:
            hdr = f.readline().strip().split("\t")
            idx = {k: i for i, k in enumerate(hdr)}
            for line in f:
                c = line.strip().split("\t")
                if len(c) < len(hdr):
                    continue
                t = c[0]
                if t not in agg:
                    agg[t] = {
                        "len": int(c[idx["len"]]),
                        "pos5": int(c[idx["pos5"]]),
                        "pos3": int(c[idx["pos3"]]),
                        "bins_rf": [0] * 10,
                        "bins_fr": [0] * 10,
                    }
                    for col in hdr[4:-2]:
                        agg[t][col] = 0
                d = agg[t]
                for col in hdr[4:-2]:
                    d[col] += int(c[idx[col]])
                brf = [int(x) for x in c[idx["bins_rf"]].split(",")]
                bfr = [int(x) for x in c[idx["bins_fr"]].split(",")]
                for b in range(10):
                    d["bins_rf"][b] += brf[b]
                    d["bins_fr"][b] += bfr[b]

    # Calibrate library orientation (RF vs FR) from CTRL__ targets!
    ctrl_rf = sum(d["frag_rf"] for t, d in agg.items() if t.startswith("CTRL__"))
    ctrl_fr = sum(d["frag_fr"] for t, d in agg.items() if t.startswith("CTRL__"))
    if ctrl_rf >= ctrl_fr:
        sense_key, anti_key = "frag_rf", "frag_fr"
        u_sense_key, u_anti_key = "uniq_rf", "uniq_fr"
        bins_s_key, bins_a_key = "bins_rf", "bins_fr"
        orient = "RF"
    else:
        sense_key, anti_key = "frag_fr", "frag_rf"
        u_sense_key, u_anti_key = "uniq_fr", "uniq_rf"
        bins_s_key, bins_a_key = "bins_fr", "bins_rf"
        orient = "FR"

    def group_summary(prefix: str, filter_fn=None) -> dict:
        tot_s = tot_a = tot_amb = tot_us = tot_ua = 0
        per_all = []
        per_ge = []
        per_ge5 = []
        bins_s = [0] * 10
        bins_a = [0] * 10
        end_sums = collections.Counter()
        per_records = []

        for t, d in agg.items():
            if not t.startswith(prefix):
                continue
            raw_id = t.split("__", 1)[1]
            if filter_fn is not None and not filter_fn(raw_id, d):
                continue
            s = d[sense_key]
            a = d[anti_key]
            tot_s += s
            tot_a += a
            tot_amb += d["frag_ambig"]
            tot_us += d[u_sense_key]
            tot_ua += d[u_anti_key]
            for b in range(10):
                bins_s[b] += d[bins_s_key][b]
                bins_a[b] += d[bins_a_key][b]
            for col in (
                "end5_rf_sl", "end5_rf_ctcaag", "end5_rf_other",
                "end5_fr_sl", "end5_fr_ctcaag", "end5_fr_other",
                "end5_rf_r2_sl", "end5_rf_r2_ctcaag", "end5_fr_r1_sl", "end5_fr_r1_ctcaag",
                "end3_rf_polyg", "end3_rf_polya", "end3_rf_polyg_polya", "end3_rf_clean",
                "end3_fr_polyg", "end3_fr_polya", "end3_fr_polyg_polya", "end3_fr_clean",
                "end3_fr_r2start", "end3_fr_r2start_polyu", "end3_rf_slrc", "end3_fr_slrc",
                "any_polya_rf", "any_polya_fr",
            ):
                end_sums[col] += d[col]
            if s + a > 0:
                ap = 100.0 * a / (s + a)
                per_all.append(ap)
                if s + a >= 5:
                    per_ge5.append(ap)
                if s + a >= min_frags:
                    per_ge.append(ap)
                    per_records.append((raw_id, s, a, round(ap, 2), d["len"]))

        # Histogram of per-target antisense% (for targets >= min_frags)
        hist_bins = [
            ("0%", lambda x: x == 0.0),
            ("(0,2%]", lambda x: 0.0 < x <= 2.0),
            ("(2,5%]", lambda x: 2.0 < x <= 5.0),
            ("(5,10%]", lambda x: 5.0 < x <= 10.0),
            ("(10,20%]", lambda x: 10.0 < x <= 20.0),
            ("(20,35%]", lambda x: 20.0 < x <= 35.0),
            ("(35,50%]", lambda x: 35.0 < x <= 50.0),
            (">50%", lambda x: x > 50.0),
        ]
        hist = {lbl: sum(1 for x in per_ge if fn(x)) for lbl, fn in hist_bins}

        # Anthropic selection-bias reproduction: select only targets with >=5% on BOTH strands
        bidir_s = sum(r[1] for r in per_records if 5.0 <= r[3] <= 95.0)
        bidir_a = sum(r[2] for r in per_records if 5.0 <= r[3] <= 95.0)
        bidir_n = sum(1 for r in per_records if 5.0 <= r[3] <= 95.0)

        arr = np.array(per_ge, dtype=float)
        arr5 = np.array(per_ge5, dtype=float)
        bin_apct = [round(100.0 * bins_a[b] / max(1, bins_s[b] + bins_a[b]), 2) for b in range(10)]

        # Bimodality coefficient BC = (skew^2 + 1) / kurtosis_pearson (BC > 0.555 suggests bimodality)
        bc = None
        if len(arr) >= 8 and np.std(arr) > 0:
            sk = float(stats.skew(arr))
            ku = float(stats.kurtosis(arr, fisher=False))
            if ku > 0:
                bc = round((sk * sk + 1.0) / ku, 4)

        return {
            "n_targets_total": sum(1 for t in agg if t.startswith(prefix) and (filter_fn is None or filter_fn(t.split("__", 1)[1], agg[t]))),
            "n_targets_mapped": len(per_all),
            "n_targets_ge5_frags": len(per_ge5),
            "n_targets_ge_min_frags": len(per_ge),
            "pooled_sense_frags": tot_s,
            "pooled_anti_frags": tot_a,
            "pooled_ambig_frags": tot_amb,
            "pooled_antisense_pct": round(100.0 * tot_a / max(1, tot_s + tot_a), 3),
            "unique_antisense_pct": round(100.0 * tot_ua / max(1, tot_us + tot_ua), 3),
            "per_target_ge_min": {
                "mean_pct": round(float(np.mean(arr)), 2) if len(arr) else None,
                "std_pct": round(float(np.std(arr)), 2) if len(arr) else None,
                "min_pct": round(float(np.min(arr)), 2) if len(arr) else None,
                "p10_pct": round(float(np.percentile(arr, 10)), 2) if len(arr) else None,
                "p25_pct": round(float(np.percentile(arr, 25)), 2) if len(arr) else None,
                "median_pct": round(float(np.median(arr)), 2) if len(arr) else None,
                "p75_pct": round(float(np.percentile(arr, 75)), 2) if len(arr) else None,
                "p90_pct": round(float(np.percentile(arr, 90)), 2) if len(arr) else None,
                "max_pct": round(float(np.max(arr)), 2) if len(arr) else None,
                "frac_gt_0pct": round(float(np.mean(arr > 0)), 4) if len(arr) else None,
                "frac_ge_2pct": round(float(np.mean(arr >= 2.0)), 4) if len(arr) else None,
                "frac_ge_5pct": round(float(np.mean(arr >= 5.0)), 4) if len(arr) else None,
                "frac_ge_10pct": round(float(np.mean(arr >= 10.0)), 4) if len(arr) else None,
                "bimodality_coeff": bc,
                "histogram": hist,
            },
            "per_target_ge5_median_pct": round(float(np.median(arr5)), 2) if len(arr5) else None,
            "bidirectional_filtered_ge5pct": {
                "n_targets": bidir_n,
                "sense_frags": bidir_s,
                "anti_frags": bidir_a,
                "antisense_pct": round(100.0 * bidir_a / max(1, bidir_s + bidir_a), 3),
            },
            "decile_profile": {
                "sense_reads": bins_s,
                "anti_reads": bins_a,
                "antisense_pct": bin_apct,
            },
            "end_forensics": dict(end_sums),
            "top_10_by_depth": sorted(per_records, key=lambda x: x[1] + x[2], reverse=True)[:10],
            "_per_ge_values": per_ge,
        }

    seg_all = group_summary("SEG__")
    seg_3end = group_summary("SEG__", lambda rid, d: d["pos3"] >= 0 or seg_meta.get(rid, {}).get("has_3end", False))
    ctrl_all = group_summary("CTRL__")

    # Per-tier breakdown (e.g. both_ends / 5_motif / 3_utr for Arctic; end_motif / st81_homolog / comp_shift for Stn 67)
    tiers = sorted({m.get("tier", "unknown") for m in seg_meta.values()})
    by_tier = {}
    for tier in tiers:
        g = group_summary("SEG__", lambda rid, d, tr=tier: seg_meta.get(rid, {}).get("tier") == tr)
        g.pop("_per_ge_values", None)
        by_tier[tier] = {
            "n_targets_total": g["n_targets_total"],
            "n_targets_ge_min_frags": g["n_targets_ge_min_frags"],
            "pooled_sense_frags": g["pooled_sense_frags"],
            "pooled_anti_frags": g["pooled_anti_frags"],
            "pooled_antisense_pct": g["pooled_antisense_pct"],
            "per_target_median_pct": g["per_target_ge_min"]["median_pct"],
            "per_target_iqr": [g["per_target_ge_min"]["p25_pct"], g["per_target_ge_min"]["p75_pct"]],
            "frac_ge_5pct": g["per_target_ge_min"]["frac_ge_5pct"],
            "histogram": g["per_target_ge_min"]["histogram"],
        }

    # Mann-Whitney U test: per-segment antisense% vs control mRNA antisense%
    mwu = None
    if len(seg_all["_per_ge_values"]) >= 5 and len(ctrl_all["_per_ge_values"]) >= 5:
        u_stat, p_val = stats.mannwhitneyu(seg_all["_per_ge_values"], ctrl_all["_per_ge_values"], alternative="greater")
        mwu = {"U": float(u_stat), "p_value": float(p_val)}

    # Clean internal arrays before JSON serialization
    for g in (seg_all, seg_3end, ctrl_all):
        g.pop("_per_ge_values", None)

    return {
        "calibrated_orientation": orient,
        "min_frags_for_per_target": min_frags,
        "segments_all_unbiased": seg_all,
        "segments_3end_unbiased": seg_3end,
        "segments_by_tier": by_tier,
        "controls_host_mrna": ctrl_all,
        "mann_whitney_seg_vs_ctrl": mwu,
    }


def parse_logan_ka(header: str) -> float:
    m = re.search(r"ka:f:([0-9.]+)", header)
    return float(m.group(1)) if m else 1.0


def map_logan_to_targets(minimap2_bin: str, ref_fa: Path, logan_zst: Path, min_aln_len: int = 150, min_ident: float = 0.85) -> dict[str, dict]:
    """Map a Logan .contigs.fa.zst against targets using minimap2 -x asm20, returning length-weighted ka coverage."""
    # First read ka values for all contigs? No — stream zstdcat directly into minimap2?
    # Wait: minimap2 PAF strips description after first whitespace, so pre-index ka only for contigs that hit,
    # OR rewrite FASTA headers on the fly to embed ka in contig name: >contigID|ka=12.34!
    cmd = (
        f"zstdcat '{logan_zst}' | "
        f"awk '/^>/{{ka=1; for(i=2;i<=NF;i++) if($i ~ /^ka:f:/){{sub(\"ka:f:\",\"\",$i); ka=$i}}; "
        f"sub(/^>/,\"\",$1); print \">\"$1\"|ka=\"ka; next}} {{print}}' | "
        f"'{minimap2_bin}' -x asm20 -t 4 --secondary=no -c '{ref_fa}' -"
    )
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    # Accumulate covered bases and ka-weighted covered bases per target
    # Handle multiple contigs hitting the same target cleanly by summing weighted ka * aln_len / target_len
    per_t: dict[str, list[tuple[int, int, float, float]]] = collections.defaultdict(list)
    for line in p.stdout:
        c = line.rstrip("\n").split("\t")
        if len(c) < 12:
            continue
        qname = c[0]
        tname = c[5]
        tlen = int(c[6])
        ts, te = int(c[7]), int(c[8])
        nmatch = int(c[9])
        blen = int(c[10])
        if blen < min_aln_len:
            continue
        ident = nmatch / blen
        if ident < min_ident:
            continue
        ka = 1.0
        if "|ka=" in qname:
            try:
                ka = float(qname.split("|ka=", 1)[1])
            except ValueError:
                ka = 1.0
        per_t[tname].append((ts, te, ka, ident))
    p.wait()

    out = {}
    for tname, spans in per_t.items():
        # Merge overlapping spans taking max ka, or compute weighted average ka across covered bases
        tot_bp = 0
        w_ka = 0.0
        w_id = 0.0
        spans.sort()
        # Simple non-overlapping interval union weighting
        cur_s, cur_e, cur_ka, cur_id = spans[0]
        for s, e, ka, ident in spans[1:]:
            if s <= cur_e:
                if e > cur_e:
                    # weight overlap by max ka
                    cur_ka = max(cur_ka, ka)
                    cur_id = max(cur_id, ident)
                    cur_e = e
            else:
                ln = cur_e - cur_s
                tot_bp += ln
                w_ka += ka * ln if False else cur_ka * ln
                w_id += cur_id * ln
                cur_s, cur_e, cur_ka, cur_id = s, e, ka, ident
        ln = cur_e - cur_s
        tot_bp += ln
        w_ka += cur_ka * ln
        w_id += cur_id * ln
        out[tname] = {
            "covered_bp": tot_bp,
            "mean_ka": round(w_ka / max(1, tot_bp), 3),
            "mean_ident": round(w_id / max(1, tot_bp), 4),
            "n_contigs": len(spans),
        }
    return out


def compute_coabundance_metrics(mat: np.ndarray, target_names: list[str], sample_names: list[str], min_samples: int = 4) -> dict:
    """
    Given an (N_targets x N_samples) normalized abundance matrix:
      - Stoichiometry (fold-range across targets in peak samples)
      - Pairwise Spearman & Pearson correlation distributions
      - PCA variance explained (1 giant genome vs N independent viruses)
      - Hierarchical clustering & silhouette scores for k=2..5
    """
    n_t, n_s = mat.shape
    detected_per_target = (mat > 0).sum(axis=1)
    detected_per_sample = (mat > 0).sum(axis=0)

    # Keep targets detected in >= min_samples for correlation / PCA
    keep_idx = np.where(detected_per_target >= min_samples)[0]
    res: dict = {
        "n_targets_total": int(n_t),
        "n_samples": int(n_s),
        "n_targets_detected_ge1": int((detected_per_target >= 1).sum()),
        "n_targets_detected_ge2": int((detected_per_target >= 2).sum()),
        "n_targets_detected_ge_min": int(len(keep_idx)),
        "min_samples_for_corr": min_samples,
        "detected_per_sample": {sample_names[j]: int(detected_per_sample[j]) for j in range(n_s)},
        "total_abundance_per_sample": {sample_names[j]: round(float(mat[:, j].sum()), 2) for j in range(n_s)},
    }

    # Stoichiometry within the top-3 highest-detection samples
    top_s = np.argsort(detected_per_sample)[::-1][:4]
    stoich = {}
    for j in top_s:
        vals = mat[mat[:, j] > 0, j]
        if len(vals) >= 5:
            p10, p25, p50, p75, p90 = np.percentile(vals, [10, 25, 50, 75, 90])
            stoich[sample_names[j]] = {
                "n_detected": int(len(vals)),
                "median": round(float(p50), 3),
                "p10": round(float(p10), 3),
                "p90": round(float(p90), 3),
                "p90_p10_fold": round(float(p90 / max(1e-9, p10)), 2),
                "iqr_fold": round(float(p75 / max(1e-9, p25)), 2),
                "cv": round(float(np.std(vals) / max(1e-9, np.mean(vals))), 3),
            }
    res["within_bloom_stoichiometry"] = stoich

    if len(keep_idx) < 5:
        res["note"] = "Too few targets detected in >=min_samples for correlation/PCA"
        return res

    sub = np.log1p(mat[keep_idx, :])
    # Remove any zero-variance rows
    row_std = sub.std(axis=1)
    ok = row_std > 1e-9
    sub = sub[ok, :]
    kept_names = [target_names[i] for i in keep_idx[ok]]
    m = sub.shape[0]
    if m < 5:
        res["note"] = "Too few non-constant targets for correlation/PCA"
        return res

    # Pairwise Spearman and Pearson correlations
    rho_mat, _ = stats.spearmanr(sub, axis=1)
    if np.ndim(rho_mat) == 0:
        rho_mat = np.array([[1.0]])
    rho_mat = np.nan_to_num(rho_mat, nan=0.0)
    iu = np.triu_indices(m, k=1)
    rhos = rho_mat[iu]

    pear_mat = np.corrcoef(sub)
    pear_mat = np.nan_to_num(pear_mat, nan=0.0)
    pears = pear_mat[iu]

    res["pairwise_spearman"] = {
        "n_targets": int(m),
        "n_pairs": int(len(rhos)),
        "mean": round(float(np.mean(rhos)), 4),
        "median": round(float(np.median(rhos)), 4),
        "p10": round(float(np.percentile(rhos, 10)), 4),
        "p25": round(float(np.percentile(rhos, 25)), 4),
        "p75": round(float(np.percentile(rhos, 75)), 4),
        "p90": round(float(np.percentile(rhos, 90)), 4),
        "frac_gt_0.5": round(float(np.mean(rhos > 0.5)), 4),
        "frac_gt_0.7": round(float(np.mean(rhos > 0.7)), 4),
        "frac_gt_0.8": round(float(np.mean(rhos > 0.8)), 4),
        "frac_gt_0.9": round(float(np.mean(rhos > 0.9)), 4),
    }
    res["pairwise_pearson_log1p"] = {
        "mean": round(float(np.mean(pears)), 4),
        "median": round(float(np.median(pears)), 4),
        "p25": round(float(np.percentile(pears, 25)), 4),
        "p75": round(float(np.percentile(pears, 75)), 4),
        "frac_gt_0.7": round(float(np.mean(pears > 0.7)), 4),
        "frac_gt_0.8": round(float(np.mean(pears > 0.8)), 4),
    }

    # PCA on z-scored rows (each segment normalized across samples to test temporal synchrony!)
    z = (sub - sub.mean(axis=1, keepdims=True)) / sub.std(axis=1, keepdims=True)
    _, sv, vt = np.linalg.svd(z, full_matrices=False)
    var_exp = (sv ** 2) / np.sum(sv ** 2)
    res["pca_zscored_variance_explained"] = [round(float(v), 4) for v in var_exp[:6]]

    # Also PCA on centered log1p (preserving amplitude differences)
    c_sub = sub - sub.mean(axis=1, keepdims=True)
    _, sv2, _ = np.linalg.svd(c_sub, full_matrices=False)
    var_exp2 = (sv2 ** 2) / np.sum(sv2 ** 2)
    res["pca_log1p_variance_explained"] = [round(float(v), 4) for v in var_exp2[:6]]

    # Hierarchical clustering on correlation distance (1 - Spearman rho) + silhouette score
    dist_mat = np.clip(1.0 - rho_mat, 0.0, 2.0)
    np.fill_diagonal(dist_mat, 0.0)
    Z_link = linkage(squareform(dist_mat, checks=False), method="average")
    clust_info = {}
    for k in (2, 3, 4, 5):
        if m <= k:
            continue
        labels = fcluster(Z_link, k, criterion="maxclust")
        # Compute mean silhouette score directly from dist_mat
        sils = []
        for i in range(m):
            same = labels == labels[i]
            a_i = dist_mat[i, same].sum() / max(1, same.sum() - 1) if same.sum() > 1 else 0.0
            b_i = min(dist_mat[i, labels == c].mean() for c in range(1, k + 1) if c != labels[i] and (labels == c).any())
            sils.append((b_i - a_i) / max(a_i, b_i, 1e-9))
        sizes = collections.Counter(int(x) for x in labels)
        # Intra-cluster vs inter-cluster median Spearman r
        intra, inter = [], []
        for i in range(m):
            for j in range(i + 1, m):
                if labels[i] == labels[j]:
                    intra.append(rho_mat[i, j])
                else:
                    inter.append(rho_mat[i, j])
        clust_info[f"k={k}"] = {
            "silhouette": round(float(np.mean(sils)), 4),
            "cluster_sizes": sorted(sizes.values(), reverse=True),
            "median_intra_rho": round(float(np.median(intra)), 4) if intra else None,
            "median_inter_rho": round(float(np.median(inter)), 4) if inter else None,
        }
    res["clustering_spearman"] = clust_info

    # Per-target mean Spearman correlation to all other targets (spots outlier / unlinked segments!)
    mean_r_per_t = [(kept_names[i], round(float((rho_mat[i].sum() - 1.0) / (m - 1)), 4)) for i in range(m)]
    mean_r_per_t.sort(key=lambda x: x[1])
    res["lowest_10_correlated_targets"] = mean_r_per_t[:10]
    res["highest_10_correlated_targets"] = mean_r_per_t[-10:]
    return res


def run_dsrna_audit(minimap2_bin: str, mmseqs_bin: str, seg_fastas: dict[str, Path]) -> dict:
    """Search all 53 marine dsRNA-seq (FLDS) Logan contig sets by terminal motifs, minimap2, and 6-frame mmseqs."""
    dsrna_files = sorted(glob.glob(str(CACHE_DIR / "dsrna" / "*.contigs.fa.zst")))
    by_proj = collections.Counter(Path(f).name.split("_")[0] for f in dsrna_files)

    # Pool all canonical segments (nucleotide + predicted ORFs >= 80 aa)
    pool_nt = CACHE_DIR / "dsrna_pool_segs.fna"
    pool_aa = CACHE_DIR / "dsrna_pool_orfs.faa"
    n_segs = 0
    n_orfs = 0
    with open(pool_nt, "w") as fnt, open(pool_aa, "w") as faa:
        for tag, fp in seg_fastas.items():
            for nm, seq in read_fasta(fp):
                n_segs += 1
                fnt.write(f">{tag}|{nm}\n{seq}\n")
                aa, _, _ = longest_orf_aa(seq)
                if len(aa) >= 80:
                    n_orfs += 1
                    faa.write(f">{tag}|{nm}\n{aa}\n")

    # 1. Terminal motif scan + pool all dsRNA contigs >= 300 bp into one FASTA for fast minimap2 & mmseqs
    dsrna_pool_fa = CACHE_DIR / "dsrna_all_contigs_ge300.fna"
    tot_contigs = 0
    motif_polyg = 0
    motif_both_polyg = 0
    motif_arctic = 0
    motif_both_arctic = 0
    sl_hits = 0

    with open(dsrna_pool_fa, "w") as out:
        for fp in dsrna_files:
            bn = Path(fp).name.replace(".contigs.fa.zst", "")
            p = subprocess.Popen(["zstdcat", fp], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            name = None
            parts: list[str] = []
            for line in p.stdout:
                if line.startswith(">"):
                    if name is not None:
                        sq = "".join(parts).upper()
                        if len(sq) >= 300:
                            tot_contigs += 1
                            out.write(f">{bn}|{name}\n{sq}\n")
                            for s in (sq, rc(sq)):
                                h, t = s[:45], s[-45:]
                                if "TAGCCATTTTGGCTCAAG" in h:
                                    sl_hits += 1
                                if re.search(r"CTTGAG(G{3,})", t):
                                    motif_polyg += 1
                                    if "CTCAAG" in h:
                                        motif_both_polyg += 1
                                    break
                                if re.search(r"A[CT]AAGCTTGAG", t):
                                    motif_arctic += 1
                                    if "CTCAAG" in h:
                                        motif_both_arctic += 1
                                    break
                    name = line[1:].strip().split()[0]
                    parts = []
                else:
                    parts.append(line.strip())
            if name is not None:
                sq = "".join(parts).upper()
                if len(sq) >= 300:
                    tot_contigs += 1
                    out.write(f">{bn}|{name}\n{sq}\n")
            p.wait()

    # 2. Nucleotide search: minimap2 -x asm20
    paf_out = CACHE_DIR / "dsrna_vs_segs.paf"
    subprocess.run(
        [minimap2_bin, "-x", "asm20", "-t", "4", "-c", str(pool_nt), str(dsrna_pool_fa)],
        stdout=open(paf_out, "w"),
        stderr=subprocess.DEVNULL,
        check=True,
    )
    nt_hits = []
    with open(paf_out) as f:
        for line in f:
            c = line.strip().split("\t")
            if len(c) < 12:
                continue
            nmatch, blen = int(c[9]), int(c[10])
            ident = nmatch / max(1, blen)
            if blen >= 100 and ident >= 0.75:
                nt_hits.append({
                    "dsrna_contig": c[0],
                    "dsrna_len": int(c[1]),
                    "segment": c[5],
                    "aln_len": blen,
                    "ident": round(ident, 4),
                })

    # 3. Translated protein search (mmseqs easy-search: segment ORFs vs 6-frame dsRNA contigs!)
    mm_tsv = CACHE_DIR / "dsrna_vs_orfs.m8"
    mm_tmp = CACHE_DIR / "mm_dsrna_tmp"
    shutil.rmtree(mm_tmp, ignore_errors=True)
    subprocess.run(
        [
            mmseqs_bin, "easy-search", str(pool_aa), str(dsrna_pool_fa), str(mm_tsv), str(mm_tmp),
            "--search-type", "2", "-s", "7.0", "-e", "1e-3", "--threads", "4",
            "--format-output", "query,target,pident,alnlen,qcov,evalue,bits",
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )
    prot_hits = []
    if mm_tsv.exists():
        with open(mm_tsv) as f:
            for line in f:
                c = line.strip().split("\t")
                if len(c) < 7:
                    continue
                ev = float(c[5])
                alnlen = int(c[3])
                if ev <= 1e-4 and alnlen >= 40:
                    prot_hits.append({
                        "segment_orf": c[0],
                        "dsrna_contig": c[1],
                        "pident": float(c[2]),
                        "alnlen_aa": alnlen,
                        "qcov": float(c[4]),
                        "evalue": ev,
                        "bits": float(c[6]),
                    })
    prot_hits.sort(key=lambda x: x["evalue"])
    uniq_seg_hit = sorted({h["segment_orf"] for h in prot_hits})
    uniq_dsrna_runs = sorted({h["dsrna_contig"].split("|")[0] for h in prot_hits})

    return {
        "n_dsrna_runs": len(dsrna_files),
        "runs_by_project": dict(by_proj),
        "n_dsrna_contigs_ge300bp": tot_contigs,
        "n_query_segments": n_segs,
        "n_query_orfs_ge80aa": n_orfs,
        "terminal_motif_hits": {
            "dino_SL_hits": sl_hits,
            "end3_CTTGAG_G3plus": motif_polyg,
            "both_CTCAAG_and_CTTGAG_G3plus": motif_both_polyg,
            "end3_arctic_ACAAGCTTGAG": motif_arctic,
            "both_CTCAAG_and_arctic_3end": motif_both_arctic,
        },
        "nucleotide_hits_ge100bp_75id": {
            "count": len(nt_hits),
            "hits": nt_hits[:30],
        },
        "translated_protein_hits_e1e4_ge40aa": {
            "total_hits": len(prot_hits),
            "unique_segment_orfs_hit": len(uniq_seg_hit),
            "unique_dsrna_runs_hit": len(uniq_dsrna_runs),
            "top_30_hits": prot_hits[:30],
        },
    }


def main() -> None:
    strand_map_bin = ensure_strand_map()
    minimap2_bin = find_bin("minimap2")
    mmseqs_bin = find_bin("mmseqs")

    # Locate canonical FASTAs written by @segment-miner
    seg_files = {
        "st67": DATA_DIR / "segments_st67.fna",
        "st81": DATA_DIR / "segments_st81.fna",
        "arctic": DATA_DIR / "segments_arctic.fna",
        "baltic": DATA_DIR / "segments_baltic.fna",
    }
    missing = [k for k, p in seg_files.items() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"Missing canonical segment FASTAs: {missing}")

    ctrl_st67 = CACHE_DIR / "controls_st67.fna"
    ctrl_arctic = CACHE_DIR / "controls_arctic.fna"

    results: dict = {
        "inputs": {k: str(p.relative_to(ROOT)) for k, p in seg_files.items()},
        "sequence_counts": {k: len(read_fasta(p)) for k, p in seg_files.items()},
    }

    # --- POLY(A) INTERNAL A-RICHNESS CHECK ---
    print("[1/5] Checking internal A-richness of segments vs host controls...", flush=True)
    st67_meta_recs = read_fasta_meta(seg_files["st67"])
    st81_meta_recs = read_fasta_meta(seg_files["st81"])
    arc_meta_recs = read_fasta_meta(seg_files["arctic"])
    st67_recs = [(nm, s) for nm, _, s in st67_meta_recs]
    st81_recs = [(nm, s) for nm, _, s in st81_meta_recs]
    arc_recs = [(nm, s) for nm, _, s in arc_meta_recs]
    ctrl67_recs = read_fasta(ctrl_st67) if ctrl_st67.exists() else []
    ctrlarc_recs = read_fasta(ctrl_arctic) if ctrl_arctic.exists() else []
    results["internal_a_richness_polyA_capture"] = {
        "st67_segments": seq_internal_a_stats(st67_recs),
        "st81_segments": seq_internal_a_stats(st81_recs),
        "st67_host_controls": seq_internal_a_stats(ctrl67_recs),
        "arctic_segments": seq_internal_a_stats(arc_recs),
        "arctic_host_controls": seq_internal_a_stats(ctrlarc_recs),
    }

    # Helper to build combined SEG__ + CTRL__ ref FASTA and run strand_map across a list of runs
    def run_strand_panel(panel_name: str, seg_mrecs: list[tuple[str, dict[str, str], str]],
                         ctrl_recs: list[tuple[str, str]],
                         runs: list[tuple[str, Path, Path]], max_mm: float = 0.12, min_frags: int = 10) -> dict:
        ref_fa = CACHE_DIR / f"strand_ref_{panel_name}.fa"
        seg_meta = {}
        seg_ids = set()
        with open(ref_fa, "w") as out:
            for nm, meta, seq in seg_mrecs:
                seg_ids.add(nm)
                has_3 = bool(
                    re.search(r"CTTGAG(G{2,})", seq[-50:])
                    or re.search(r"A[CT]AAGCTTGAG", seq[-50:])
                    or meta.get("tier") in ("both_ends", "3_utr", "end_motif", "end_motif_polyG")
                )
                seg_meta[nm] = {"has_3end": has_3, "len": len(seq), "tier": meta.get("tier", "unknown")}
                out.write(f">SEG__{nm}\n{seq}\n")
            n_ctrl_kept = 0
            n_ctrl_excl = 0
            for nm, seq in ctrl_recs:
                rseq = rc(seq)
                # Exclude controls overlapping canonical segments or carrying viral 3' ends on either strand
                if (
                    nm in seg_ids
                    or re.search(r"CTTGAG(G{3,})", seq[-50:])
                    or re.search(r"CTTGAG(G{3,})", rseq[-50:])
                    or re.search(r"A[CT]AAGCTTGAG", seq[-50:])
                    or re.search(r"A[CT]AAGCTTGAG", rseq[-50:])
                ):
                    n_ctrl_excl += 1
                    continue
                n_ctrl_kept += 1
                out.write(f">CTRL__{nm}\n{seq}\n")

        tsvs = []
        per_run_brief = {}
        for rname, r1, r2 in runs:
            if not r1.exists() or not r2.exists():
                continue
            out_tsv = CACHE_DIR / f"strand_{panel_name}_{rname}.tsv"
            ends_tsv = CACHE_DIR / f"strand_{panel_name}_{rname}_ends.tsv"
            subprocess.run(
                [
                    str(strand_map_bin), "--ref", str(ref_fa),
                    "--r1", str(r1), "--r2", str(r2),
                    "--out", str(out_tsv), "--ends", str(ends_tsv),
                    "--max-mm", str(max_mm), "--min-ov", "45",
                ],
                check=True,
            )
            tsvs.append(out_tsv)
            one = summarize_strand_tables([out_tsv], seg_meta, min_frags=5)
            per_run_brief[rname] = {
                "orient": one["calibrated_orientation"],
                "seg_sense": one["segments_all_unbiased"]["pooled_sense_frags"],
                "seg_anti": one["segments_all_unbiased"]["pooled_anti_frags"],
                "seg_anti_pct": one["segments_all_unbiased"]["pooled_antisense_pct"],
                "ctrl_sense": one["controls_host_mrna"]["pooled_sense_frags"],
                "ctrl_anti": one["controls_host_mrna"]["pooled_anti_frags"],
                "ctrl_anti_pct": one["controls_host_mrna"]["pooled_antisense_pct"],
            }
        if not tsvs:
            return {"error": "No FASTQ inputs available"}
        pooled = summarize_strand_tables(tsvs, seg_meta, min_frags=min_frags)
        pooled["controls_kept"] = n_ctrl_kept
        pooled["controls_excluded_overlap_or_motif"] = n_ctrl_excl
        pooled["per_run"] = per_run_brief
        return pooled

    # --- KILLER TESTS A & B: STRANDED ANTISENSE + SL/POLY(A) FORENSICS ---
    print("[2/5] Running stranded mapping on Arctic, DeepDOM, EXPORTS, and Cape Cod Bay...", flush=True)
    fq_dir = CACHE_DIR / "fastq"
    # Prefer 300M extended Arctic if present, else 150M prefix
    arc_r1 = fq_dir / "SRR39733258_1.300m.fastq.gz"
    arc_r2 = fq_dir / "SRR39733258_2.300m.fastq.gz"
    if not (arc_r1.exists() and arc_r2.exists()):
        arc_r1 = fq_dir / "SRR39733258_1.prefix.fastq.gz"
        arc_r2 = fq_dir / "SRR39733258_2.prefix.fastq.gz"

    results["strand_audit"] = {}
    results["strand_audit"]["arctic_SRR39733258"] = run_strand_panel(
        "arctic", arc_meta_recs, ctrlarc_recs, [("SRR39733258", arc_r1, arc_r2)], max_mm=0.08, min_frags=10
    )

    deepdom_runs = [
        (r, fq_dir / f"{r}_1.prefix.fastq.gz", fq_dir / f"{r}_2.prefix.fastq.gz")
        for r in ["SRR6233161", "SRR6233163", "SRR6233174", "SRR6233274"]
    ]
    results["strand_audit"]["deepdom_4runs_vs_st67"] = run_strand_panel(
        "deepdom", st67_meta_recs, ctrl67_recs, deepdom_runs, max_mm=0.14, min_frags=5
    )

    exports_runs = [
        (r, fq_dir / f"{r}_1.prefix.fastq.gz", fq_dir / f"{r}_2.prefix.fastq.gz")
        for r in ["SRR30847563", "SRR30847564", "SRR30847567", "SRR30847569"]
    ]
    results["strand_audit"]["exports_polyA_4runs_vs_st67"] = run_strand_panel(
        "exports", st67_meta_recs, ctrl67_recs, exports_runs, max_mm=0.14, min_frags=5
    )

    # Optional peak Cape Cod Bay PolyA stranded run if downloaded
    ccb_fq_r1s = sorted(fq_dir.glob("SRR40458*_1.prefix.fastq.gz"))
    if ccb_fq_r1s:
        ccb_runs = [
            (p.name.split("_")[0], p, fq_dir / p.name.replace("_1.", "_2."))
            for p in ccb_fq_r1s
        ]
        results["strand_audit"]["capecodbay_polyA_vs_st67"] = run_strand_panel(
            "ccb_polya", st67_meta_recs, ctrl67_recs, ccb_runs, max_mm=0.14, min_frags=5
        )

    # --- KILLER TEST C1: TARA STN 67 SIZE-FRACTION CO-ABUNDANCE ---
    print("[3/5] Running Tara Station 67 size-fraction co-abundance...", flush=True)
    # Build combined st67 ref (segments + controls)
    st67_comb = CACHE_DIR / "coabund_st67_ref.fa"
    seg67_names = []
    ctrl67_names = []
    with open(st67_comb, "w") as out:
        for nm, s in st67_recs:
            seg67_names.append(f"SEG__{nm}")
            out.write(f">SEG__{nm}\n{s}\n")
        for nm, s in ctrl67_recs:
            ctrl67_names.append(f"CTRL__{nm}")
            out.write(f">CTRL__{nm}\n{s}\n")

    # Read counts from ENA metadata for normalization
    ena_rc = {}
    for meta_fn in ("target_runs.tsv", "PRJNA1520463.tsv"):
        mp = CACHE_DIR / "meta" / meta_fn
        if mp.exists():
            with open(mp) as f:
                hdr = f.readline().strip().split("\t")
                i_r = hdr.index("run_accession")
                i_c = hdr.index("read_count")
                for line in f:
                    c = line.strip().split("\t")
                    if len(c) > max(i_r, i_c) and c[i_c].isdigit():
                        ena_rc[c[i_r]] = int(c[i_c])

    tara_runs = [
        ("ERR1719296_N5_20", CACHE_DIR / "logan" / "ERR1719296.contigs.fa.zst", ena_rc.get("ERR1719296", 168523749)),
        ("ERR1719416_N5_20", CACHE_DIR / "logan" / "ERR1719416.contigs.fa.zst", ena_rc.get("ERR1719416", 43904499)),
        ("ERR1719253_W08", CACHE_DIR / "logan" / "ERR1719253.contigs.fa.zst", ena_rc.get("ERR1719253", 193359557)),
        ("ERR1719287_W08", CACHE_DIR / "logan" / "ERR1719287.contigs.fa.zst", ena_rc.get("ERR1719287", 40062800)),
    ]
    tara_maps = {}
    for lbl, zst, rc_n in tara_runs:
        if zst.exists():
            tara_maps[lbl] = (map_logan_to_targets(minimap2_bin, st67_comb, zst, min_aln_len=150, min_ident=0.90), rc_n)

    def tara_shift_summary(names: list[str]) -> dict:
        shifts_main = []  # ERR1719296 (N5-20) vs ERR1719253 (W0.8)
        n5_vals, w08_vals = [], []
        n_both = n_n5_only = n_w08_only = 0
        m_n5, rc_n5 = tara_maps["ERR1719296_N5_20"]
        m_w08, rc_w08 = tara_maps["ERR1719253_W08"]
        for nm in names:
            v1 = m_n5.get(nm, {}).get("mean_ka", 0.0) / (rc_n5 / 1e8)
            v2 = m_w08.get(nm, {}).get("mean_ka", 0.0) / (rc_w08 / 1e8)
            if v1 > 0 and v2 > 0:
                n_both += 1
                shifts_main.append(math.log2(v1 / v2))
                n5_vals.append(v1)
                w08_vals.append(v2)
            elif v1 > 0:
                n_n5_only += 1
                n5_vals.append(v1)
            elif v2 > 0:
                n_w08_only += 1
        arr = np.array(shifts_main, dtype=float)
        # Also replicate consistency within N5-20 (ERR1719296 vs ERR1719416)
        m_n5b, rc_n5b = tara_maps["ERR1719416_N5_20"]
        rep_x, rep_y = [], []
        for nm in names:
            a = m_n5.get(nm, {}).get("mean_ka", 0.0) / (rc_n5 / 1e8)
            b = m_n5b.get(nm, {}).get("mean_ka", 0.0) / (rc_n5b / 1e8)
            if a > 0 and b > 0:
                rep_x.append(a)
                rep_y.append(b)
        rep_rho = float(stats.spearmanr(rep_x, rep_y)[0]) if len(rep_x) >= 5 else None
        p10, p90 = (np.percentile(n5_vals, [10, 90]) if len(n5_vals) >= 5 else (0.0, 0.0))
        return {
            "n_total": len(names),
            "detected_both_N5_20_and_W08": n_both,
            "detected_N5_20_only": n_n5_only,
            "detected_W08_only": n_w08_only,
            "log2_shift_N5_20_over_W08": {
                "median": round(float(np.median(arr)), 3) if len(arr) else None,
                "fold_median": round(float(2 ** np.median(arr)), 2) if len(arr) else None,
                "iqr": round(float(np.percentile(arr, 75) - np.percentile(arr, 25)), 3) if len(arr) else None,
                "std": round(float(np.std(arr)), 3) if len(arr) else None,
                "p10": round(float(np.percentile(arr, 10)), 3) if len(arr) else None,
                "p90": round(float(np.percentile(arr, 90)), 3) if len(arr) else None,
            },
            "N5_20_stoichiometry_p90_over_p10_fold": round(float(p90 / max(1e-9, p10)), 2) if len(n5_vals) >= 5 else None,
            "N5_20_replicate_spearman_rho": round(rep_rho, 4) if rep_rho is not None else None,
        }

    results["coabundance_tara_st67_size_fractions"] = {
        "segments_st67": tara_shift_summary(seg67_names),
        "controls_st67": tara_shift_summary(ctrl67_names),
    }

    # --- KILLER TEST C2: CAPE COD BAY 23-MONTH TIME-SERIES CO-ABUNDANCE ---
    print("[4/5] Running Cape Cod Bay 23-month co-abundance & clustering...", flush=True)
    ccb_files = sorted((CACHE_DIR / "ccb_logan").glob("*.contigs.fa.zst"))
    ccb_samples = []
    seg_mat = np.zeros((len(seg67_names), len(ccb_files)), dtype=float)
    ctrl_mat = np.zeros((len(ctrl67_names), len(ccb_files)), dtype=float)
    seg_idx = {n: i for i, n in enumerate(seg67_names)}
    ctrl_idx = {n: i for i, n in enumerate(ctrl67_names)}

    for j, zst in enumerate(ccb_files):
        bn = zst.name.replace(".contigs.fa.zst", "")
        run_acc = bn.split("_")[-1]
        ccb_samples.append(bn)
        rc_scale = ena_rc.get(run_acc, 65_000_000) / 1e8
        hits = map_logan_to_targets(minimap2_bin, st67_comb, zst, min_aln_len=150, min_ident=0.85)
        for tname, info in hits.items():
            val = info["mean_ka"] / rc_scale
            if tname in seg_idx:
                seg_mat[seg_idx[tname], j] = val
            elif tname in ctrl_idx:
                ctrl_mat[ctrl_idx[tname], j] = val

    results["coabundance_capecodbay_23mo"] = {
        "segments_st67": compute_coabundance_metrics(seg_mat, [n.split("__", 1)[1] for n in seg67_names], ccb_samples, min_samples=3),
        "controls_st67": compute_coabundance_metrics(ctrl_mat, [n.split("__", 1)[1] for n in ctrl67_names], ccb_samples, min_samples=3),
    }

    # --- KILLER TEST C3: MARINE dsRNA-seq (FLDS) ---
    print("[5/5] Running marine dsRNA-seq (53 runs across 4 FLDS projects) search...", flush=True)
    results["marine_dsrna_seq_audit"] = run_dsrna_audit(minimap2_bin, mmseqs_bin, seg_files)

    out_json = RESULTS_DIR / "strand_coabundance_audit.json"
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[DONE] Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
