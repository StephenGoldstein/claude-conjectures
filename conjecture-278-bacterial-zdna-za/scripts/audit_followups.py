#!/usr/bin/env python3
"""
Pillar 4 Audit for Anthropic Claude Conjecture #278:
  "Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA"
  https://conjectures.claude.com/genome-gazing/278

Executes three primary-data computational tests from cached local datasets:
  1. Follow-up #1: Thermodynamic B->Z propensity (Ho et al. 1986 EMBO J. 5:2737 /
     Z-Hunt AS/SA dinucleotide free-energy model + (RY)n, (CG)n, (CA/TG)n motifs)
     normalized against dinucleotide-preserving shuffled controls across:
       (a) 144 complete dsDNA phage genomes (recomputed directly from GenBank)
       (b) Canonical bacterial host chromosomes & matched phage-vs-host comparisons
       (c) Paired Triad+ vs. HMM-verified Triad- same-genus complete chromosomes
       (d) Local +/-10 kb windows around Triad+ Za loci vs. 100 random windows
  2. Follow-up #2: Secretion, localization, stability, and genomic-context audit of
     the dominant 240-270 aa Bacillota "small nuclease-like" family (n=172; 160 in
     240-270 aa) and all other Triad+ carrier classes (n=213) vs. 14 UniProt-verified
     extracellular/surface/periplasmic nucleases and 15 cytoplasmic nucleases.
  3. Taxonomic breadth, MAG bias, and singleton-phylum assembly quality audit across
     the NCBI union Triad+ census (n=458), UniProt Stage-2 Triad+ census (n=213),
     and smallnuc Triad+ family (n=172).

Outputs:
  - results/followups_audit.json
  - data/followups/phage_zdna_ho86.csv
  - data/followups/host_triad_pairs.csv
  - data/followups/smallnuc_localization_audit.csv
  - data/followups/taxonomic_assembly_audit.csv
"""
import collections
import csv
import json
import math
import os
import re
import sys
import numpy as np
from Bio import AlignIO, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from _paths import CONJ_DIR, DATA_DIR, RESULTS_DIR, get_cache_dir

CACHE_DIR = os.environ.get("C278_FOLLOWUPS_CACHE", "/tmp/c278_cache/followups")
OUT_DATA_DIR = os.path.join(DATA_DIR, "followups")
OUT_JSON = os.path.join(RESULTS_DIR, "followups_audit.json")
os.makedirs(OUT_DATA_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Exact Ho et al. (1986) EMBO J. 5:2737 / Z-Hunt AS/SA B->Z model
# ---------------------------------------------------------------------------
# Values in kcal/mol per dinucleotide step (E_AS, E_SA):
#   Phase 0 (pos % 2 == 0): X=anti, Y=syn  -> favorable for Y-R (CG, CA, TG, TA)
#   Phase 1 (pos % 2 == 1): X=syn,  Y=anti -> favorable for R-Y (GC, AC, GT, AT)
HO86_AS_SA = {
    "CG": (0.66, 4.00), "GC": (4.00, 0.66),
    "CA": (1.30, 4.60), "TG": (1.30, 4.60),
    "AC": (4.60, 1.30), "GT": (4.60, 1.30),
    "TA": (2.50, 5.90), "AT": (5.90, 2.50),
    "CC": (2.40, 4.00), "GG": (2.40, 4.00),
    "CT": (3.40, 3.40), "AG": (3.40, 3.40),
    "TC": (3.40, 3.40), "GA": (3.40, 3.40),
    "AA": (3.90, 5.90), "TT": (3.90, 5.90),
}
B2I = {"A": 0, "C": 1, "G": 2, "T": 3}
I2B = np.array([ord("A"), ord("C"), ord("G"), ord("T")], dtype=np.uint8)
E_LUT = np.full((4, 4, 2), 4.0, dtype=np.float32)
for (a, b), (e0, e1) in HO86_AS_SA.items():
    E_LUT[B2I[a], B2I[b], 0] = e0
    E_LUT[B2I[a], B2I[b], 1] = e1

RE_RY10 = re.compile(r"(?:[AG][CT]){5,}|(?:[CT][AG]){5,}")
RE_RY12 = re.compile(r"(?:[AG][CT]){6,}|(?:[CT][AG]){6,}")
RE_CG8 = re.compile(r"(?:CG){4,}|(?:GC){4,}")
RE_CATG8 = re.compile(r"(?:CA){4,}|(?:AC){4,}|(?:TG){4,}|(?:GT){4,}")


def seq_to_arr(seq_str):
    b = np.frombuffer(seq_str.encode("ascii", errors="replace"), dtype=np.uint8)
    arr = np.full(b.size, -1, dtype=np.int8)
    arr[(b == ord("A")) | (b == ord("a"))] = 0
    arr[(b == ord("C")) | (b == ord("c"))] = 1
    arr[(b == ord("G")) | (b == ord("g"))] = 2
    arr[(b == ord("T")) | (b == ord("t"))] = 3
    return arr


def compute_dg12(arr, win_bp=12):
    L = arr.size
    steps = win_bp - 1
    if L < win_bp:
        return np.empty(0, dtype=np.float64)
    a0, a1 = arr[:-1], arr[1:]
    valid = (a0 >= 0) & (a1 >= 0)
    idx = np.arange(L - 1, dtype=np.int32) & 1
    e0 = np.where(valid, E_LUT[np.maximum(a0, 0), np.maximum(a1, 0), idx], 6.0).astype(np.float32)
    e1 = np.where(valid, E_LUT[np.maximum(a0, 0), np.maximum(a1, 0), 1 - idx], 6.0).astype(np.float32)
    cs0 = np.empty(L, dtype=np.float64)
    cs0[0] = 0.0
    np.cumsum(e0, out=cs0[1:])
    cs1 = np.empty(L, dtype=np.float64)
    cs1[0] = 0.0
    np.cumsum(e1, out=cs1[1:])
    return np.minimum(cs0[steps:] - cs0[:-steps], cs1[steps:] - cs1[:-steps])


def tract_starts(dg, thr, win_bp=12):
    pos = np.flatnonzero(dg <= thr)
    if pos.size == 0:
        return []
    starts = [int(pos[0])]
    last = int(pos[0])
    for p in pos[1:]:
        pi = int(p)
        if pi >= last + win_bp:
            starts.append(pi)
            last = pi
    return starts


def count_all_features(arr, seq_str=None):
    dg = compute_dg12(arr, 12)
    s12 = tract_starts(dg, 12.0, 12)
    s15 = tract_starts(dg, 15.0, 12)
    s18 = tract_starts(dg, 18.0, 12)
    if seq_str is None:
        seq_str = I2B[arr[arr >= 0]].tobytes().decode("ascii")
    return {
        "z12": len(s12),
        "z15": len(s15),
        "z18": len(s18),
        "mean_dg12": float(dg.mean()) if dg.size else float("nan"),
        "ry10": len(RE_RY10.findall(seq_str)),
        "ry12": len(RE_RY12.findall(seq_str)),
        "cg8": len(RE_CG8.findall(seq_str)),
        "catg8": len(RE_CATG8.findall(seq_str)),
        "_s15": s15,
        "_s18": s18,
    }


def dinuc_shuffle_eulerian(arr, rng):
    """Exact Altschul-Erickson (1985) dinucleotide-preserving shuffle."""
    v = arr[arr >= 0]
    L = v.size
    if L < 3:
        return v.copy()
    edges = [[], [], [], []]
    for i in range(L - 1):
        edges[int(v[i])].append(int(v[i + 1]))
    end_v = int(v[-1])
    last = [None] * 4
    while True:
        ok = True
        for u in range(4):
            if u == end_v or not edges[u]:
                last[u] = None
                continue
            last[u] = edges[u][int(rng.integers(len(edges[u])))]
        for u in range(4):
            if u == end_v or not edges[u]:
                continue
            cur = u
            seen = set()
            while cur != end_v:
                if cur in seen:
                    ok = False
                    break
                seen.add(cur)
                nxt = last[cur]
                if nxt is None:
                    ok = False
                    break
                cur = nxt
            if not ok:
                break
        if ok:
            break
    for u in range(4):
        if not edges[u]:
            continue
        if last[u] is not None:
            edges[u].remove(last[u])
            rng.shuffle(edges[u])
            edges[u].append(last[u])
        else:
            rng.shuffle(edges[u])
    ptrs = [0, 0, 0, 0]
    out = np.empty(L, dtype=np.int8)
    cur = int(v[0])
    out[0] = cur
    for i in range(1, L):
        nxt = edges[cur][ptrs[cur]]
        ptrs[cur] += 1
        out[i] = nxt
        cur = nxt
    return out


def audit_phages(rng, n_shuf=15):
    print("[1a] Recomputing Ho et al. (1986) Z-DNA propensity across 144 complete phages...", flush=True)
    sel = json.load(open(os.path.join(CACHE_DIR, "selected_phages.json")))
    gb_path = os.path.join(CACHE_DIR, "phages", "all_phages.gb")
    rows = []
    for rec in SeqIO.parse(gb_path, "genbank"):
        acc = rec.id
        meta = sel.get(acc, sel.get(acc.split(".")[0], {}))
        seq_str = str(rec.seq).upper()
        L = len(seq_str)
        arr = seq_to_arr(seq_str)
        valid = arr[arr >= 0]
        gc = float(((valid == 1) | (valid == 2)).mean())
        obs = count_all_features(arr, seq_str)

        # Dinucleotide-preserving Eulerian shuffles (exact!)
        sh = collections.defaultdict(list)
        for _ in range(n_shuf):
            sa = dinuc_shuffle_eulerian(arr, rng)
            sr = count_all_features(sa)
            for k in ("z12", "z15", "z18", "ry10", "ry12", "cg8", "catg8"):
                sh[k].append(sr[k])
        exp = {k: float(np.mean(sh[k])) for k in sh}
        sd = {k: float(np.std(sh[k], ddof=1)) if len(sh[k]) > 1 else 0.0 for k in sh}

        # Annotate CDS, intergenic, upstream promoter (200 bp upstream of CDS start),
        # and divergent / codirectional / convergent intergenic tracts
        cds_mask = np.zeros(L, dtype=bool)
        prom_mask = np.zeros(L, dtype=bool)
        cds_list = []
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            s0 = max(0, int(feat.location.start))
            s1 = min(L, int(feat.location.end))
            st = int(feat.location.strand or 1)
            cds_mask[s0:s1] = True
            cds_list.append((s0, s1, st))
            if st == 1:
                p0, p1 = max(0, s0 - 200), s0
            else:
                p0, p1 = s1, min(L, s1 + 200)
            prom_mask[p0:p1] = True
        prom_mask &= ~cds_mask
        ig_mask = ~cds_mask

        div_mask = np.zeros(L, dtype=bool)
        codir_mask = np.zeros(L, dtype=bool)
        conv_mask = np.zeros(L, dtype=bool)
        cds_list.sort()
        for i in range(len(cds_list) - 1):
            a0, a1, as_ = cds_list[i]
            b0, b1, bs_ = cds_list[i + 1]
            if b0 > a1:
                if as_ == -1 and bs_ == 1:
                    div_mask[a1:b0] = True
                elif as_ == 1 and bs_ == -1:
                    conv_mask[a1:b0] = True
                else:
                    codir_mask[a1:b0] = True

        # Assign each Z15 (and Z18) tract midpoint to region, plus wholly-interior counts
        def assign_counts(starts, mask):
            return sum(1 for st in starts if st + 6 < L and mask[st + 6])

        def assign_wholly_interior(starts, mask):
            return sum(1 for st in starts if st + 12 <= L and bool(mask[st:st + 12].all()))

        # Exact per-interval dinucleotide-preserving shuffle over contiguous intervals >=12 bp
        # (avoids concatenating disjoint short IG intervals or counting CDS-IG boundary straddlers)
        def region_dinuc_exp_per_interval(mask_arr, n_rep=5):
            padded = np.concatenate(([False], mask_arr, [False]))
            diff = np.diff(padded.astype(np.int8))
            starts_i = np.flatnonzero(diff == 1)
            ends_i = np.flatnonzero(diff == -1)
            tot15 = 0.0
            tot18 = 0.0
            for a_i, b_i in zip(starts_i, ends_i):
                if b_i - a_i < 12:
                    continue
                sub = arr[a_i:b_i]
                sub = sub[sub >= 0]
                if sub.size < 12:
                    continue
                e15s, e18s = 0, 0
                for _ in range(n_rep):
                    sa = dinuc_shuffle_eulerian(sub, rng)
                    dg = compute_dg12(sa)
                    e15s += len(tract_starts(dg, 15.0, 12))
                    e18s += len(tract_starts(dg, 18.0, 12))
                tot15 += e15s / n_rep
                tot18 += e18s / n_rep
            return float(tot15), float(tot18)

        z15_ig_exp, z18_ig_exp = region_dinuc_exp_per_interval(ig_mask, n_rep=5)
        z15_cds_exp, z18_cds_exp = region_dinuc_exp_per_interval(cds_mask, n_rep=5)
        ig_v = arr[ig_mask]
        ig_v = ig_v[ig_v >= 0]
        cds_v = arr[cds_mask]
        cds_v = cds_v[cds_v >= 0]
        ig_gc = float(((ig_v == 1) | (ig_v == 2)).mean()) if ig_v.size else 0.0
        cds_gc = float(((cds_v == 1) | (cds_v == 2)).mean()) if cds_v.size else 0.0

        s15, s18 = obs["_s15"], obs["_s18"]
        row = {
            "acc": acc,
            "name": rec.description,
            "group": meta.get("group", "Unknown"),
            "iconic": meta.get("iconic"),
            "len_bp": L,
            "gc": round(gc, 4),
            "mean_dg12": round(obs["mean_dg12"], 3),
            "z15_obs": obs["z15"], "z15_exp": round(exp["z15"], 2), "z15_sd": round(sd["z15"], 3),
            "z15_z": round((obs["z15"] - exp["z15"]) / sd["z15"], 3) if sd["z15"] > 0 else None,
            "z15_per_mb": round(obs["z15"] / (L / 1e6), 2),
            "z12_obs": obs["z12"], "z12_exp": round(exp["z12"], 2), "z12_sd": round(sd["z12"], 3),
            "z18_obs": obs["z18"], "z18_exp": round(exp["z18"], 2), "z18_sd": round(sd["z18"], 3),
            "z18_z": round((obs["z18"] - exp["z18"]) / sd["z18"], 3) if sd["z18"] > 0 else None,
            "z18_per_mb": round(obs["z18"] / (L / 1e6), 2),
            "ry10_obs": obs["ry10"], "ry10_exp": round(exp["ry10"], 2),
            "ry12_obs": obs["ry12"], "ry12_exp": round(exp["ry12"], 2),
            "cg8_obs": obs["cg8"], "cg8_exp": round(exp["cg8"], 2),
            "catg8_obs": obs["catg8"], "catg8_exp": round(exp["catg8"], 2),
            "cds_bp": int(cds_mask.sum()), "ig_bp": int(ig_mask.sum()), "prom_bp": int(prom_mask.sum()),
            "div_bp": int(div_mask.sum()), "codir_bp": int(codir_mask.sum()), "conv_bp": int(conv_mask.sum()),
            "z15_in_cds": assign_counts(s15, cds_mask),
            "z15_in_ig": assign_counts(s15, ig_mask),
            "z15_wholly_cds": assign_wholly_interior(s15, cds_mask),
            "z15_wholly_ig": assign_wholly_interior(s15, ig_mask),
            "z15_in_prom": assign_counts(s15, prom_mask),
            "z15_in_div": assign_counts(s15, div_mask),
            "z15_in_codir": assign_counts(s15, codir_mask),
            "z15_in_conv": assign_counts(s15, conv_mask),
            "z18_in_cds": assign_counts(s18, cds_mask),
            "z18_in_ig": assign_counts(s18, ig_mask),
            "z18_wholly_cds": assign_wholly_interior(s18, cds_mask),
            "z18_wholly_ig": assign_wholly_interior(s18, ig_mask),
            "z18_in_prom": assign_counts(s18, prom_mask),
            "z18_in_div": assign_counts(s18, div_mask),
            "z18_in_codir": assign_counts(s18, codir_mask),
            "z18_in_conv": assign_counts(s18, conv_mask),
            "ig_gc": round(ig_gc, 4),
            "cds_gc": round(cds_gc, 4),
            "z15_ig_dinuc_exp": round(z15_ig_exp, 2),
            "z15_cds_dinuc_exp": round(z15_cds_exp, 2),
            "z18_ig_dinuc_exp": round(z18_ig_exp, 2),
            "z18_cds_dinuc_exp": round(z18_cds_exp, 2),
        }
        rows.append(row)

    # Save CSV
    csv_path = os.path.join(OUT_DATA_DIR, "phage_zdna_ho86.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Aggregate statistics
    total_bp = sum(r["len_bp"] for r in rows)
    metrics = {}
    for name, ok, ek in [
        ("z15_dG_le_15", "z15_obs", "z15_exp"),
        ("z12_dG_le_12", "z12_obs", "z12_exp"),
        ("z18_dG_le_18", "z18_obs", "z18_exp"),
        ("RY_ge_10bp", "ry10_obs", "ry10_exp"),
        ("RY_ge_12bp", "ry12_obs", "ry12_exp"),
        ("CG_ge_8bp", "cg8_obs", "cg8_exp"),
        ("CATG_ge_8bp", "catg8_obs", "catg8_exp"),
    ]:
        obs_tot = sum(r[ok] for r in rows)
        exp_tot = sum(r[ek] for r in rows)
        oe_vals = [r[ok] / r[ek] for r in rows if r[ek] > 0]
        diffs = np.array([r[ok] - r[ek] for r in rows])
        w_stat, p_val = stats.wilcoxon(diffs)
        metrics[name] = {
            "obs_total": int(obs_tot),
            "exp_total": round(float(exp_tot), 1),
            "obs_per_mb": round(obs_tot / (total_bp / 1e6), 2),
            "exp_per_mb": round(exp_tot / (total_bp / 1e6), 2),
            "pooled_OE": round(obs_tot / exp_tot, 4) if exp_tot else None,
            "median_phage_OE": round(float(np.median(oe_vals)), 4),
            "iqr_phage_OE": [round(float(np.percentile(oe_vals, 25)), 3), round(float(np.percentile(oe_vals, 75)), 3)],
            "wilcoxon_p": float(p_val),
            "n_depleted": int(sum(r[ok] < r[ek] for r in rows)),
            "n_total": len(rows),
        }

    z15_zs = [r["z15_z"] for r in rows if r["z15_z"] is not None]
    z18_zs = [r["z18_z"] for r in rows if r["z18_z"] is not None]

    # Per-group summary
    by_grp = collections.defaultdict(list)
    for r in rows:
        by_grp[r["group"]].append(r)
    group_summary = {}
    for g, lst in sorted(by_grp.items()):
        lb = sum(r["len_bp"] for r in lst)
        o15 = sum(r["z15_obs"] for r in lst)
        e15 = sum(r["z15_exp"] for r in lst)
        o18 = sum(r["z18_obs"] for r in lst)
        e18 = sum(r["z18_exp"] for r in lst)
        zs = [r["z15_z"] for r in lst if r["z15_z"] is not None]
        group_summary[g] = {
            "n": len(lst),
            "mean_gc": round(float(np.mean([r["gc"] for r in lst])), 4),
            "total_mb": round(lb / 1e6, 3),
            "z15_obs": int(o15), "z15_exp": round(e15, 1),
            "z15_per_mb": round(o15 / (lb / 1e6), 2),
            "z15_OE": round(o15 / e15, 4) if e15 else None,
            "z15_med_Z": round(float(np.median(zs)), 3) if zs else None,
            "z18_obs": int(o18), "z18_exp": round(e18, 1),
            "z18_per_mb": round(o18 / (lb / 1e6), 2),
            "z18_OE": round(o18 / e18, 4) if e18 else None,
        }

    # Intra-phage localization (CDS vs IG vs upstream promoter vs divergent/codirectional/convergent)
    def region_stats(prefix):
        cds_b = sum(r["cds_bp"] for r in rows)
        ig_b = sum(r["ig_bp"] for r in rows)
        pr_b = sum(r["prom_bp"] for r in rows)
        dv_b = sum(r["div_bp"] for r in rows)
        cd_b = sum(r["codir_bp"] for r in rows)
        cv_b = sum(r["conv_bp"] for r in rows)
        c_cds = sum(r[f"{prefix}_in_cds"] for r in rows)
        c_ig = sum(r[f"{prefix}_in_ig"] for r in rows)
        c_pr = sum(r[f"{prefix}_in_prom"] for r in rows)
        c_dv = sum(r[f"{prefix}_in_div"] for r in rows)
        c_cd = sum(r[f"{prefix}_in_codir"] for r in rows)
        c_cv = sum(r[f"{prefix}_in_conv"] for r in rows)
        p_ig = stats.binomtest(c_ig, c_ig + c_cds, ig_b / (ig_b + cds_b)).pvalue if (c_ig + c_cds) else 1.0
        p_pr = stats.binomtest(c_pr, c_pr + c_cds, pr_b / (pr_b + cds_b)).pvalue if (c_pr + c_cds) else 1.0
        p_dv_cv = stats.binomtest(c_dv, c_dv + c_cv, dv_b / (dv_b + cv_b)).pvalue if (c_dv + c_cv) else 1.0
        w_cds = sum(r[f"{prefix}_wholly_cds"] for r in rows)
        w_ig = sum(r[f"{prefix}_wholly_ig"] for r in rows)
        e_ig = sum(r[f"{prefix}_ig_dinuc_exp"] for r in rows)
        e_cds = sum(r[f"{prefix}_cds_dinuc_exp"] for r in rows)
        ig_oe = (w_ig / e_ig) if e_ig else None
        cds_oe = (w_cds / e_cds) if e_cds else None
        return {
            "cds": {"count": c_cds, "wholly_interior_count": w_cds, "mb": round(cds_b / 1e6, 3), "per_mb": round(c_cds / (cds_b / 1e6), 2), "mean_gc": round(float(np.mean([r["cds_gc"] for r in rows])), 4), "dinuc_exp_per_interval": round(e_cds, 1), "dinuc_OE": round(cds_oe, 4) if cds_oe is not None else None},
            "intergenic": {"count": c_ig, "wholly_interior_count": w_ig, "mb": round(ig_b / 1e6, 3), "per_mb": round(c_ig / (ig_b / 1e6), 2), "mean_gc": round(float(np.mean([r["ig_gc"] for r in rows])), 4), "dinuc_exp_per_interval": round(e_ig, 1), "dinuc_OE": round(ig_oe, 4) if ig_oe is not None else None},
            "ig_upstream_promoter_200bp": {"count": c_pr, "mb": round(pr_b / 1e6, 3), "per_mb": round(c_pr / (pr_b / 1e6), 2)},
            "divergent_ig": {"count": c_dv, "mb": round(dv_b / 1e6, 3), "per_mb": round(c_dv / (dv_b / 1e6), 2)},
            "codirectional_ig": {"count": c_cd, "mb": round(cd_b / 1e6, 3), "per_mb": round(c_cd / (cd_b / 1e6), 2)},
            "convergent_ig": {"count": c_cv, "mb": round(cv_b / 1e6, 3), "per_mb": round(c_cv / (cv_b / 1e6), 2)},
            "ig_vs_cds_ratio": round((c_ig / ig_b) / (c_cds / cds_b), 3) if c_cds and ig_b else None,
            "ig_vs_cds_binom_p": float(p_ig),
            "ig_vs_cds_dinuc_OE_ratio": round(ig_oe / cds_oe, 3) if (ig_oe is not None and cds_oe) else None,
            "prom_vs_cds_ratio": round((c_pr / pr_b) / (c_cds / cds_b), 3) if c_cds and pr_b else None,
            "prom_vs_cds_binom_p": float(p_pr),
            "div_vs_conv_ratio": round((c_dv / dv_b) / (c_cv / cv_b), 3) if c_cv and dv_b else None,
            "div_vs_conv_binom_p": float(p_dv_cv),
        }

    # Iconic phages subset
    iconic = [r for r in rows if r["iconic"]]
    return {
        "n_phages": len(rows),
        "total_bp": total_bp,
        "total_mb": round(total_bp / 1e6, 3),
        "model": "Ho et al. (1986) EMBO J. 5:2737 / Z-Hunt AS-SA 12-mer sliding window (11 steps), exact Altschul-Erickson dinucleotide shuffle (n=15/phage)",
        "metrics_vs_dinuc_shuffle": metrics,
        "z15_zscore_summary": {
            "n_nonzero_sd": len(z15_zs),
            "median": round(float(np.median(z15_zs)), 3),
            "mean": round(float(np.mean(z15_zs)), 3),
            "frac_lt_0": f"{sum(z < 0 for z in z15_zs)}/{len(z15_zs)}",
            "frac_le_neg2": f"{sum(z <= -2 for z in z15_zs)}/{len(z15_zs)}",
            "frac_ge_pos2": f"{sum(z >= 2 for z in z15_zs)}/{len(z15_zs)}",
        },
        "z18_zscore_summary": {
            "n_nonzero_sd": len(z18_zs),
            "median": round(float(np.median(z18_zs)), 3),
            "mean": round(float(np.mean(z18_zs)), 3),
            "frac_lt_0": f"{sum(z < 0 for z in z18_zs)}/{len(z18_zs)}",
            "frac_le_neg2": f"{sum(z <= -2 for z in z18_zs)}/{len(z18_zs)}",
            "frac_ge_pos2": f"{sum(z >= 2 for z in z18_zs)}/{len(z18_zs)}",
        },
        "by_host_group": group_summary,
        "intra_phage_localization_z15": region_stats("z15"),
        "intra_phage_localization_z18": region_stats("z18"),
        "iconic_phages": [
            {k: r[k] for k in ("iconic", "acc", "group", "len_bp", "gc", "z15_obs", "z15_exp", "z15_z", "z18_obs", "z18_exp", "z18_z", "ry10_obs", "ry10_exp", "cg8_obs", "cg8_exp", "catg8_obs", "catg8_exp")}
            for r in iconic
        ],
    }, rows


def audit_hosts_and_pairs(phage_rows):
    hp_path = os.path.join(CACHE_DIR, "host_zdna_results.json")
    if not os.path.exists(hp_path):
        print("[1b] WARNING: host_zdna_results.json not found!", flush=True)
        return {}
    hd = json.load(open(hp_path))
    pairs = hd["pairs"]
    canon = hd["canonical_hosts"]

    # Format canonical hosts + paired matched phage-vs-host comparison!
    canon_out = []
    for h in canon:
        lb = h["len_bp"] / 1e6
        canon_out.append({
            "label": h["label"], "acc": h["acc"], "desc": h["desc"],
            "len_bp": h["len_bp"], "gc": h["gc"],
            "z15_obs": h["obs"]["z15"], "z15_exp": round(h["exp"]["z15"], 1),
            "z15_per_mb": round(h["obs"]["z15"] / lb, 2),
            "z15_OE": round(h["obs"]["z15"] / h["exp"]["z15"], 4) if h["exp"]["z15"] else None,
            "z18_obs": h["obs"]["z18"], "z18_exp": round(h["exp"]["z18"], 1),
            "z18_per_mb": round(h["obs"]["z18"] / lb, 2),
            "z18_OE": round(h["obs"]["z18"] / h["exp"]["z18"], 4) if h["exp"]["z18"] else None,
            "ry10_OE": round(h["obs"]["ry10"] / h["exp"]["ry10"], 4) if h["exp"]["ry10"] else None,
            "cg8_OE": round(h["obs"]["cg8"] / h["exp"]["cg8"], 4) if h["exp"]["cg8"] else None,
            "catg8_OE": round(h["obs"]["catg8"] / h["exp"]["catg8"], 4) if h["exp"]["catg8"] else None,
        })

    # Add PA7 (Pseudomonas_host_PA7) and Acinetobacter AYE to phage-vs-host map
    host_lookup = {h["label"]: h for h in canon_out}
    for p in pairs:
        if p["genus"] == "Pseudomonas":
            rp = p["triad_pos"]
            lb = rp["len_bp"] / 1e6
            host_lookup["Pseudomonas_host_PA7"] = {
                "label": "Pseudomonas_host_PA7", "acc": rp["acc"], "len_bp": rp["len_bp"], "gc": rp["gc"],
                "z15_per_mb": round(rp["obs"]["z15"] / lb, 2),
                "z15_OE": round(rp["obs"]["z15"] / rp["exp"]["z15"], 4) if rp["exp"]["z15"] else None,
                "z18_per_mb": round(rp["obs"]["z18"] / lb, 2),
                "z18_OE": round(rp["obs"]["z18"] / rp["exp"]["z18"], 4) if rp["exp"]["z18"] else None,
                "cg8_OE": round(rp["obs"]["cg8"] / rp["exp"]["cg8"], 4) if rp["exp"]["cg8"] else None,
                "catg8_OE": round(rp["obs"]["catg8"] / rp["exp"]["catg8"], 4) if rp["exp"]["catg8"] else None,
            }
        if p["genus"] == "Acinetobacter":
            rp = p["triad_pos"]
            lb = rp["len_bp"] / 1e6
            host_lookup["Acinetobacter_host_AYE"] = {
                "label": "Acinetobacter_host_AYE", "acc": rp["acc"], "len_bp": rp["len_bp"], "gc": rp["gc"],
                "z15_per_mb": round(rp["obs"]["z15"] / lb, 2),
                "z15_OE": round(rp["obs"]["z15"] / rp["exp"]["z15"], 4) if rp["exp"]["z15"] else None,
                "z18_per_mb": round(rp["obs"]["z18"] / lb, 2),
                "z18_OE": round(rp["obs"]["z18"] / rp["exp"]["z18"], 4) if rp["exp"]["z18"] else None,
                "cg8_OE": round(rp["obs"]["cg8"] / rp["exp"]["cg8"], 4) if rp["exp"]["cg8"] else None,
                "catg8_OE": round(rp["obs"]["catg8"] / rp["exp"]["catg8"], 4) if rp["exp"]["catg8"] else None,
            }
        if p["genus"] == "Clostridium":
            rp = p["triad_pos"]
            lb = rp["len_bp"] / 1e6
            host_lookup["Clostridium_host_hylemonae"] = {
                "label": "Clostridium_host_hylemonae", "acc": rp["acc"], "len_bp": rp["len_bp"], "gc": rp["gc"],
                "z15_per_mb": round(rp["obs"]["z15"] / lb, 2),
                "z15_OE": round(rp["obs"]["z15"] / rp["exp"]["z15"], 4) if rp["exp"]["z15"] else None,
                "z18_per_mb": round(rp["obs"]["z18"] / lb, 2),
                "z18_OE": round(rp["obs"]["z18"] / rp["exp"]["z18"], 4) if rp["exp"]["z18"] else None,
                "cg8_OE": round(rp["obs"]["cg8"] / rp["exp"]["cg8"], 4) if rp["exp"]["cg8"] else None,
                "catg8_OE": round(rp["obs"]["catg8"] / rp["exp"]["catg8"], 4) if rp["exp"]["catg8"] else None,
            }

    # Cognate phage vs host comparison!
    grp_to_host = {
        "Pseudomonas_phage": "Pseudomonas_host_PA7",
        "Escherichia_phage": "Escherichia_host",
        "Bacillus_phage": "Bacillus_host",
        "Marinomonas_marine_phage": "Marinomonas_host",
        "Paenibacillus_phage": "Paenibacillus_host",
        "Acinetobacter_phage": "Acinetobacter_host_AYE",
        "Clostridium_phage": "Clostridium_host_hylemonae",
    }
    by_grp = collections.defaultdict(list)
    for r in phage_rows:
        by_grp[r["group"]].append(r)

    pvh = {}
    for g, hkey in grp_to_host.items():
        if hkey not in host_lookup or g not in by_grp:
            continue
        h = host_lookup[hkey]
        ps = by_grp[g]
        lb = sum(x["len_bp"] for x in ps) / 1e6
        po15 = sum(x["z15_obs"] for x in ps)
        pe15 = sum(x["z15_exp"] for x in ps)
        po18 = sum(x["z18_obs"] for x in ps)
        pe18 = sum(x["z18_exp"] for x in ps)
        pocg = sum(x["cg8_obs"] for x in ps)
        pecg = sum(x["cg8_exp"] for x in ps)
        pocatg = sum(x["catg8_obs"] for x in ps)
        pecatg = sum(x["catg8_exp"] for x in ps)
        pvh[g] = {
            "host_acc": h["acc"],
            "host_gc": h["gc"],
            "phage_mean_gc": round(float(np.mean([x["gc"] for x in ps])), 4),
            "n_phages": len(ps),
            "phage_z15_per_mb": round(po15 / lb, 2),
            "host_z15_per_mb": h["z15_per_mb"],
            "phage_vs_host_raw_z15_ratio": round((po15 / lb) / h["z15_per_mb"], 3) if h["z15_per_mb"] else None,
            "phage_z15_OE": round(po15 / pe15, 4) if pe15 else None,
            "host_z15_OE": h["z15_OE"],
            "phage_vs_host_OE_z15_ratio": round((po15 / pe15) / h["z15_OE"], 3) if (pe15 and h["z15_OE"]) else None,
            "phage_z18_OE": round(po18 / pe18, 4) if pe18 else None,
            "host_z18_OE": h["z18_OE"],
            "phage_cg8_OE": round(pocg / pecg, 4) if pecg else None,
            "host_cg8_OE": h.get("cg8_OE"),
            "phage_catg8_OE": round(pocatg / pecatg, 4) if pecatg else None,
            "host_catg8_OE": h.get("catg8_OE"),
        }

    # Triad+ vs. HMM-verified Triad- paired comparison
    pair_rows = []
    for p in pairs:
        rp, rn = p["triad_pos"], p["triad_neg"]
        lp, ln = rp["len_bp"] / 1e6, rn["len_bp"] / 1e6
        lw = rp["local_window"]
        row = {
            "genus": p["genus"],
            "pos_acc": rp["acc"], "pos_org": rp["org"], "pos_prot": rp["prot"], "pos_len_bp": rp["len_bp"], "pos_gc": rp["gc"],
            "neg_acc": rn["acc"], "neg_title": rn["title"][:60], "neg_len_bp": rn["len_bp"], "neg_gc": rn["gc"],
            "neg_hmm_triad_hits": rn["hmm_check"]["n_triad_pos"], "neg_prots_checked": rn["hmm_check"]["n_prots"],
            "gc_diff": p["gc_diff"],
            "pos_z15_per_mb": round(rp["obs"]["z15"] / lp, 2), "neg_z15_per_mb": round(rn["obs"]["z15"] / ln, 2),
            "pos_z15_OE": round(rp["obs"]["z15"] / max(rp["exp"]["z15"], 1e-6), 4),
            "neg_z15_OE": round(rn["obs"]["z15"] / max(rn["exp"]["z15"], 1e-6), 4),
            "pos_z18_OE": round(rp["obs"]["z18"] / max(rp["exp"]["z18"], 1e-6), 4),
            "neg_z18_OE": round(rn["obs"]["z18"] / max(rn["exp"]["z18"], 1e-6), 4),
            "pos_ry10_OE": round(rp["obs"]["ry10"] / max(rp["exp"]["ry10"], 1e-6), 4),
            "neg_ry10_OE": round(rn["obs"]["ry10"] / max(rn["exp"]["ry10"], 1e-6), 4),
            "pos_cg8_OE": round(rp["obs"]["cg8"] / max(rp["exp"]["cg8"], 1e-6), 4),
            "neg_cg8_OE": round(rn["obs"]["cg8"] / max(rn["exp"]["cg8"], 1e-6), 4),
            "pos_catg8_OE": round(rp["obs"]["catg8"] / max(rp["exp"]["catg8"], 1e-6), 4),
            "neg_catg8_OE": round(rn["obs"]["catg8"] / max(rn["exp"]["catg8"], 1e-6), 4),
            "local_win_bp": lw["win_bp"],
            "local_z15_obs": lw["win_obs"]["z15"],
            "local_rand_z15_mean": round(lw["rand_win_z15_mean"], 2) if lw["rand_win_z15_mean"] is not None else None,
            "local_flank_z15_obs": lw["flank_obs"]["z15"],
            "local_flank_z15_exp": round(lw["flank_exp"]["z15"], 2),
            "local_z18_obs": lw["win_obs"]["z18"],
            "local_rand_z18_mean": round(lw["rand_win_z18_mean"], 2) if lw["rand_win_z18_mean"] is not None else None,
        }
        pair_rows.append(row)

    csv_path = os.path.join(OUT_DATA_DIR, "host_triad_pairs.csv")
    if pair_rows:
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()))
            w.writeheader()
            w.writerows(pair_rows)

    def paired_stats(sub, label):
        out = {"label": label, "n_pairs": len(sub)}
        if len(sub) < 3:
            return out
        for m in ("z15_OE", "z18_OE", "z15_per_mb", "ry10_OE", "cg8_OE", "catg8_OE"):
            vp = np.array([r[f"pos_{m}"] for r in sub])
            vn = np.array([r[f"neg_{m}"] for r in sub])
            wp = float(stats.wilcoxon(vp - vn).pvalue) if np.any(vp != vn) else 1.0
            out[m] = {
                "pos_median": round(float(np.median(vp)), 4),
                "neg_median": round(float(np.median(vn)), 4),
                "median_diff_pos_minus_neg": round(float(np.median(vp - vn)), 4),
                "n_pos_lt_neg": int(np.sum(vp < vn)),
                "wilcoxon_p": wp,
            }
        return out

    gc_matched = [r for r in pair_rows if abs(r["gc_diff"]) <= 0.03]

    # Local +/-10 kb windows aggregate stats
    lw_z15_obs = np.array([r["local_z15_obs"] for r in pair_rows if r["local_rand_z15_mean"] is not None])
    lw_z15_rnd = np.array([r["local_rand_z15_mean"] for r in pair_rows if r["local_rand_z15_mean"] is not None])
    lw_z18_obs = np.array([r["local_z18_obs"] for r in pair_rows if r["local_rand_z18_mean"] is not None])
    lw_z18_rnd = np.array([r["local_rand_z18_mean"] for r in pair_rows if r["local_rand_z18_mean"] is not None])
    fl_z15_obs = np.array([r["local_flank_z15_obs"] for r in pair_rows])
    fl_z15_exp = np.array([r["local_flank_z15_exp"] for r in pair_rows])

    return {
        "canonical_hosts": canon_out,
        "phage_vs_cognate_host": pvh,
        "triad_pos_vs_neg_all_pairs": paired_stats(pair_rows, "All complete-chromosome pairs"),
        "triad_pos_vs_neg_gc_matched_3pct": paired_stats(gc_matched, "GC-matched pairs (|dGC| <= 0.03)"),
        "local_10kb_windows": {
            "n_loci": len(pair_rows),
            "z15_win_obs_total": int(lw_z15_obs.sum()),
            "z15_rand_win_mean_total": round(float(lw_z15_rnd.sum()), 1),
            "z15_win_vs_rand_ratio": round(float(lw_z15_obs.sum() / lw_z15_rnd.sum()), 3) if lw_z15_rnd.sum() else None,
            "z15_win_vs_rand_wilcoxon_p": float(stats.wilcoxon(lw_z15_obs - lw_z15_rnd).pvalue) if len(lw_z15_obs) >= 3 else None,
            "z18_win_obs_total": int(lw_z18_obs.sum()),
            "z18_rand_win_mean_total": round(float(lw_z18_rnd.sum()), 1),
            "z18_win_vs_rand_ratio": round(float(lw_z18_obs.sum() / lw_z18_rnd.sum()), 3) if lw_z18_rnd.sum() else None,
            "z18_win_vs_rand_wilcoxon_p": float(stats.wilcoxon(lw_z18_obs - lw_z18_rnd).pvalue) if len(lw_z18_obs) >= 3 else None,
            "flank_only_z15_obs_total": int(fl_z15_obs.sum()),
            "flank_only_z15_exp_dinuc_total": round(float(fl_z15_exp.sum()), 1),
            "flank_only_z15_OE": round(float(fl_z15_obs.sum() / fl_z15_exp.sum()), 3) if fl_z15_exp.sum() else None,
        },
        "pair_table": pair_rows,
    }


# ---------------------------------------------------------------------------
# 2. Follow-up #2: Secretion, Localization, Stability, and Neighborhood Audit
# ---------------------------------------------------------------------------
KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}


def analyze_localization(seq):
    s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", seq.upper())
    L = len(s)
    if L < 30:
        return None
    pa = ProteinAnalysis(s)
    sec_std, sec_ext, sp_end = False, False, 0
    for cpos in range(15, min(38, L - 10)):
        if s[cpos - 3] in "AGSTV" and s[cpos - 1] in "AGS":
            for hlen in (8, 10, 12, 14):
                hs = max(1, cpos - 3 - hlen)
                he = cpos - 3
                if he - hs >= 7 and 1 <= hs <= 10:
                    nr = s[:hs]
                    nc = nr.count("K") + nr.count("R") - nr.count("D") - nr.count("E")
                    hk = sum(KD[a] for a in s[hs:he]) / (he - hs)
                    if nc >= 1 and hk >= 1.5:
                        sec_std = True
                        sp_end = cpos
                        break
        if sec_std:
            break
    if not sec_std:
        for cpos in range(22, min(55, L - 10)):
            if s[cpos - 3] in "AGSTV" and s[cpos - 1] in "AGS":
                for hlen in (10, 12, 15, 18):
                    hs = max(2, cpos - 3 - hlen)
                    he = cpos - 3
                    if he - hs >= 10 and 2 <= hs <= 28:
                        nr = s[:hs]
                        pc = nr.count("K") + nr.count("R")
                        nc = pc - nr.count("D") - nr.count("E")
                        hk = sum(KD[a] for a in s[hs:he]) / (he - hs)
                        if (nc >= 1 or pc >= 2) and hk >= 1.55:
                            sec_ext = True
                            sp_end = cpos
                            break
                if sec_ext:
                    break
    tat = False
    m_tat = re.search(r"[ST]?RR.[FLIMVW]", s[:35])
    if m_tat:
        af = s[m_tat.end():min(m_tat.end() + 22, L)]
        if len(af) >= 8 and max(sum(KD[a] for a in af[i:i + 8]) / 8.0 for i in range(len(af) - 7)) >= 1.2:
            tat = True
    lipo = False
    m_lipo = re.search(r"[LVI][ASTVI][GAS]C", s[10:42])
    if m_lipo:
        p = 10 + m_lipo.start()
        hb = s[max(1, p - 14):p]
        if len(hb) >= 7 and sum(KD[a] for a in hb) / len(hb) >= 1.4:
            lipo = True

    def find_tmh(sub):
        if len(sub) < 19:
            return []
        vals = [sum(KD[a] for a in sub[i:i + 19]) / 19.0 for i in range(len(sub) - 18)]
        pos, last = [], -99
        for i, v in enumerate(vals):
            if v >= 1.6 and i >= last + 19:
                pos.append(i + 1)
                last = i
        return pos

    tmh_all = find_tmh(s)
    tmh_mat = find_tmh(s[sp_end:] if (sec_std or sec_ext) else s)
    return {
        "len": L,
        "sec_std": sec_std,
        "sec_ext": sec_ext,
        "tat": tat,
        "lipo": lipo,
        "any_signal": sec_std or sec_ext or tat or lipo,
        "tmh_total": len(tmh_all),
        "tmh_mature": len(tmh_mat),
        "tmh_starts": tmh_all,
        "lpxtg": bool(re.search(r"LP.TG", s[max(0, L - 60):])),
        "pI": round(pa.isoelectric_point(), 2),
        "gravy": round(pa.gravy(), 3),
        "cys_count": s.count("C"),
        "cys_pct": round(100.0 * s.count("C") / L, 2),
        "cys_even": s.count("C") % 2 == 0,
        "cxxc": len(re.findall(r"C..C", s)),
        "cx24c": len(re.findall(r"C.{2,4}C", s)),
        "charge_pH7": round(pa.charge_at_pH(7.0), 2),
        "charge_pH55": round(pa.charge_at_pH(5.5), 2),
    }


def classify_carrier(v):
    d = (v.get("desc") or "").lower()
    a = v.get("arch") or ""
    l = v.get("len", 0)
    if "zorc" in d or "eh domain" in d or "eh signature" in d or "PF15611" in a:
        return "ZorC/EH-domain"
    if "capk" in d or "kinase" in d or "PF00069" in a:
        return "CapK/kinase"
    if "PF00580" in a or "uvrd" in d:
        return "UvrD-type helicase"
    if "PF04851" in a and ("PF13087" in a or "PF13086" in a or "PF18741" in a):
        return "XPB/helicase-nuclease"
    if "helicase" in d or "dead/deah" in d or "PF00271" in a or "PF04851" in a or "PF01443" in a:
        return "Helicase (other/SF2)"
    if "PF02518" in a or "ghkl" in d or "atp-binding" in d or "aaa " in d or "atpase" in d:
        return "GHKL/AAA ATPase"
    if "restriction" in d or "nuclease" in d or "duf559" in d:
        return "Nuclease/REase"
    if 235 <= l <= 275 and ("PF13412" in a or "uncharacterized" in d or "winged helix" in d or "helix-turn-helix" in d):
        return "Small 235-275aa (nuc-like)"
    return "Other/uncharacterized"


def summarize_loc_group(items):
    n = len(items)
    if not n:
        return {}
    return {
        "n": n,
        "sec_std": sum(x["sec_std"] for x in items),
        "sec_ext": sum(x["sec_ext"] for x in items),
        "tat": sum(x["tat"] for x in items),
        "lipo": sum(x["lipo"] for x in items),
        "any_signal": sum(x["any_signal"] for x in items),
        "any_signal_pct": round(100.0 * sum(x["any_signal"] for x in items) / n, 1),
        "tmh_total_ge1": sum(x["tmh_total"] >= 1 for x in items),
        "tmh_mature_ge1": sum(x["tmh_mature"] >= 1 for x in items),
        "lpxtg": sum(x["lpxtg"] for x in items),
        "pI_median": round(float(np.median([x["pI"] for x in items])), 2),
        "pI_iqr": [round(float(np.percentile([x["pI"] for x in items], 25)), 2), round(float(np.percentile([x["pI"] for x in items], 75)), 2)],
        "cys_pct_median": round(float(np.median([x["cys_pct"] for x in items])), 2),
        "cys_count_median": round(float(np.median([x["cys_count"] for x in items])), 1),
        "cys_zero": sum(x["cys_count"] == 0 for x in items),
        "cys_even": sum(x["cys_even"] for x in items),
        "cys_odd": sum(not x["cys_even"] for x in items),
        "cxxc_ge1": sum(x["cxxc"] >= 1 for x in items),
        "cx24c_ge1": sum(x["cx24c"] >= 1 for x in items),
        "gravy_median": round(float(np.median([x["gravy"] for x in items])), 3),
        "charge_pH7_median": round(float(np.median([x["charge_pH7"] for x in items])), 2),
        "charge_pH55_median": round(float(np.median([x["charge_pH55"] for x in items])), 2),
    }


def audit_followup2():
    print("[2] Running Follow-up #2 secretion, localization, biophysics, & neighborhood audit...", flush=True)
    # Benchmarks (14 verified ext, 15 cyto)
    db = json.load(open(os.path.join(CACHE_DIR, "dnase_benchmarks_verified.json")))
    ext_items = []
    for b in db["extracellular_dnases"]:
        r = analyze_localization(b["seq"])
        r["name"] = b["name"]
        r["acc"] = b["acc"]
        r["uniprot_feats"] = b.get("uniprot_feats", [])
        ext_items.append(r)
    cyto_items = []
    for b in db["cytoplasmic_nucleases"]:
        r = analyze_localization(b["seq"])
        r["name"] = b["name"]
        r["acc"] = b["acc"]
        cyto_items.append(r)

    # Smallnuc 172 (and strict 240-270 aa)
    sn_meta = {x["acc"].split(".")[0]: x for x in json.load(open(os.path.join(CACHE_DIR, "smallnuc_258_verified_loc.json")))["smallnuc_triad"]}
    sn_items = []
    for rec in SeqIO.parse(os.path.join(CACHE_DIR, "sn172_triad.faa"), "fasta"):
        r = analyze_localization(str(rec.seq))
        if not r:
            continue
        acc_b = rec.id.split(".")[0]
        r["acc"] = rec.id
        r["sciname"] = sn_meta.get(acc_b, {}).get("sciname", "Unknown")
        r["tmh_nterm_le55"] = any(p <= 55 for p in r["tmh_starts"])
        sn_items.append(r)
    sn_240_270 = [x for x in sn_items if 240 <= x["len"] <= 270]

    # Save CSV
    csv_path = os.path.join(OUT_DATA_DIR, "smallnuc_localization_audit.csv")
    fields = ["acc", "sciname", "len", "sec_std", "sec_ext", "tat", "lipo", "any_signal",
              "tmh_total", "tmh_nterm_le55", "lpxtg", "pI", "gravy", "cys_count", "cys_pct",
              "cys_even", "cxxc", "cx24c", "charge_pH7", "charge_pH55"]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for x in sn_items:
            w.writerow({k: x[k] for k in fields})

    # Conserved Cys columns in sn172_triad.afa
    aln = AlignIO.read(os.path.join(CACHE_DIR, "sn172_triad.afa"), "fasta")
    cons_cys = []
    for col in range(aln.get_alignment_length()):
        nogap = [str(r.seq[col]) for r in aln if r.seq[col] != "-"]
        if len(nogap) >= 80:
            fc = nogap.count("C") / len(nogap)
            if fc >= 0.40:
                cons_cys.append({"aln_col": col, "n_aligned": len(nogap), "cys_frac": round(fc, 3)})

    # All carrier classes in master_triad_verified_s2.json (n=213)
    mt = json.load(open(os.path.join(CACHE_DIR, "master_triad_verified_s2.json")))
    ms_seqs = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(os.path.join(CACHE_DIR, "master_candidates_stage2.faa"), "fasta")}
    by_cls = collections.defaultdict(list)
    for k, v in mt.items():
        if v.get("triad") and k in ms_seqs:
            r = analyze_localization(ms_seqs[k])
            if r:
                by_cls[classify_carrier(v)].append(r)

    # Exact statistical comparisons
    def mwu(a, b, key):
        va = [x[key] for x in a]
        vb = [x[key] for x in b]
        u, p = stats.mannwhitneyu(va, vb, alternative="two-sided")
        return {"p": float(p), "med_a": round(float(np.median(va)), 3), "med_b": round(float(np.median(vb)), 3)}

    # Clean, strict neighborhood audit of smallnuc_50_neighborhoods.json (n=45)
    nb = json.load(open(os.path.join(CACHE_DIR, "smallnuc_50_neighborhoods.json")))
    re_true_phage = re.compile(r"\b(phage|prophage|capsid|portal|terminase|baseplate|tail fiber|tail protein|head protein|major capsid)\b", re.I)
    re_holin_lysin = re.compile(r"\b(holin|endolysin|muramidase|phage lysin|autolysin|n-acetylmuramoyl-l-alanine amidase)\b", re.I)
    re_cellwall_misc = re.compile(r"\b(lysm|transglycosylase|polysaccharide deacetylase)\b", re.I)
    re_extracell_dnase = re.compile(r"\b(extracellular nuclease|extracellular deoxyribonuclease|thermonuclease|nucb|nuca|staphylococcal nuclease)\b", re.I)
    re_ber_repair = re.compile(r"\b(endonuclease iii|very short patch repair|uvra|giy-yig|3'-5' exonuclease|ribonuclease hii|dna polymerase iv)\b", re.I)
    re_mge_strict = re.compile(r"\b(integrase|transposase|excisionase|recombinase)\b", re.I)
    re_crispr_rm = re.compile(r"\b(cas1|cas2|restriction endonuclease)\b", re.I)

    nb_counts = {
        "n_loci": len(nb),
        "n_GCF_refseq": sum(1 for x in nb if (x.get("assem") or "").startswith("GCF_")),
        "n_GCA_genbank": sum(1 for x in nb if (x.get("assem") or "").startswith("GCA_")),
        "median_flank_orfs": int(np.median([x["n_flank_orfs"] for x in nb])),
        "strict_prophage_cassette_ge2_genes": sum(1 for x in nb if sum(1 for p in x["flank_products"] if re_true_phage.search(p)) >= 2),
        "strict_any_phage_structural_gene": sum(1 for x in nb if any(re_true_phage.search(p) for p in x["flank_products"])),
        "strict_holin_or_endolysin": sum(1 for x in nb if any(re_holin_lysin.search(p) for p in x["flank_products"])),
        "cellwall_lysm_transglyc_polysacch": sum(1 for x in nb if any(re_cellwall_misc.search(p) for p in x["flank_products"])),
        "strict_extracellular_dnase_neighbor": sum(1 for x in nb if any(re_extracell_dnase.search(p) for p in x["flank_products"])),
        "dna_repair_ber_neighbor": sum(1 for x in nb if any(re_ber_repair.search(p) for p in x["flank_products"])),
        "strict_mge_integrase_transposase_excisionase": sum(1 for x in nb if any(re_mge_strict.search(p) for p in x["flank_products"])),
        "crispr_or_rm_neighbor": sum(1 for x in nb if any(re_crispr_rm.search(p) for p in x["flank_products"])),
        "prior_cache_false_positives_documented": [
            "n_phage_genes=1 on MBR6861106.1 triggered by 'lysine--tRNA ligase' substring match ('lys')",
            "has_biofilm_matrix=True on 5 Faecalimonas loci triggered by cytoplasmic 'endonuclease III' / 'GIY-YIG nuclease family protein'",
            "has_biofilm_matrix=True on MCI8307670.1 triggered by 'spore germination protein'",
        ],
    }

    # Note: True secreted (non-membrane) subset of ext benchmarks = 12/14 (excl. Bsubtilis_NucA & Spneumoniae_EndA which are TM-anchored)
    ext_secreted_12 = [x for x in ext_items if x["name"] not in ("Bsubtilis_NucA", "Spneumoniae_EndA")]

    # Fisher test: signal peptide rate smallnuc vs secreted benchmarks
    p_sp_fisher = float(stats.fisher_exact([
        [sum(x["any_signal"] for x in sn_240_270), len(sn_240_270) - sum(x["any_signal"] for x in sn_240_270)],
        [sum(x["any_signal"] for x in ext_secreted_12), len(ext_secreted_12) - sum(x["any_signal"] for x in ext_secreted_12)],
    ])[1])

    # Binomial test on Cys parity (even vs odd) in smallnuc
    p_cys_parity = float(stats.binomtest(sum(x["cys_even"] for x in sn_items), len(sn_items), 0.5).pvalue)

    return {
        "smallnuc_all_172": summarize_loc_group(sn_items),
        "smallnuc_strict_240_270": summarize_loc_group(sn_240_270),
        "smallnuc_tmh_all_internal_check": {
            "n_tmh_ge1": sum(x["tmh_total"] >= 1 for x in sn_items),
            "n_nterm_le55": sum(x["tmh_nterm_le55"] for x in sn_items),
            "start_range": [
                min(p for x in sn_items for p in x["tmh_starts"]),
                max(p for x in sn_items for p in x["tmh_starts"]),
            ],
        },
        "smallnuc_conserved_cys_columns": cons_cys,
        "smallnuc_cys_parity_binom_p": p_cys_parity,
        "extracellular_dnase_benchmarks_verified_14": summarize_loc_group(ext_items),
        "extracellular_secreted_subset_12": summarize_loc_group(ext_secreted_12),
        "cytoplasmic_nuclease_benchmarks_15": summarize_loc_group(cyto_items),
        "dropped_misannotated_prior_benchmarks": db.get("dropped_misannotated_from_prior_cache", []),
        "benchmark_signal_details": [
            {"name": x["name"], "acc": x["acc"], "len": x["len"], "sec_std": x["sec_std"], "sec_ext": x["sec_ext"],
             "tat": x["tat"], "lipo": x["lipo"], "any_signal": x["any_signal"], "tmh_tot": x["tmh_total"],
             "tmh_mat": x["tmh_mature"], "pI": x["pI"], "cys_pct": x["cys_pct"], "uniprot_feats": x["uniprot_feats"]}
            for x in ext_items
        ],
        "stats_smallnuc_240_270_vs_benchmarks": {
            "signal_peptide_vs_ext_secreted_12_fisher_p": p_sp_fisher,
            "pI_vs_ext_14": mwu(sn_240_270, ext_items, "pI"),
            "pI_vs_cyto_15": mwu(sn_240_270, cyto_items, "pI"),
            "cys_pct_vs_ext_14": mwu(sn_240_270, ext_items, "cys_pct"),
            "cys_pct_vs_cyto_15": mwu(sn_240_270, cyto_items, "cys_pct"),
            "charge_pH55_vs_ext_14": mwu(sn_240_270, ext_items, "charge_pH55"),
            "charge_pH55_vs_cyto_15": mwu(sn_240_270, cyto_items, "charge_pH55"),
        },
        "all_carrier_classes_triad_pos_213": {
            cls: summarize_loc_group(lst) for cls, lst in sorted(by_cls.items(), key=lambda kv: -len(kv[1]))
        },
        "smallnuc_neighborhood_audit_45": nb_counts,
    }


# ---------------------------------------------------------------------------
# 3. Taxonomic Breadth, MAG Bias, and Singleton-Phylum Assembly Quality Audit
# ---------------------------------------------------------------------------
def parse_ipg(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 10:
                rows.append(dict(zip(hdr, p)))
    return rows


def classify_contig(nacc, meta):
    if not meta:
        return "missing_meta"
    slen = int(meta.get("slen") or 0)
    title = (meta.get("title") or "").lower()
    if "plasmid" in title:
        return "plasmid"
    if "phage" in title or "virus" in title:
        return "phage_or_virus"
    if ("complete genome" in title or "complete chromosome" in title or re.match(r"^NC_|^NZ_(CP|AP|LT|LN|LR|OU|OX|OY|OZ)", nacc)) and slen >= 500000:
        return "complete_chrom"
    if slen >= 100000:
        return "long_contig_ge100k"
    if slen >= 10000:
        return "mid_contig_10k_100k"
    return "short_contig_lt10k"


def audit_taxonomy_and_quality():
    print("[3] Running taxonomic breadth, MAG bias, and singleton-phylum assembly quality audit...", flush=True)
    nuc_meta = json.load(open(os.path.join(CACHE_DIR, "nuccore_meta.json")))
    tax_map = json.load(open(os.path.join(CACHE_DIR, "tax_lineage_map.json")))
    mt = json.load(open(os.path.join(CACHE_DIR, "master_triad_verified_s2.json")))
    up_map = json.load(open(os.path.join(CACHE_DIR, "uniprot_triad_xrefs.json")))
    nu = json.load(open(os.path.join(CACHE_DIR, "ncbi_union_triad_hits.json")))
    sn = json.load(open(os.path.join(CACHE_DIR, "smallnuc_258_verified_loc.json")))["smallnuc_triad"]
    sn_assem = json.load(open(os.path.join(CACHE_DIR, "smallnuc_assem_meta.json")))

    ipg_all = (
        parse_ipg(os.path.join(CACHE_DIR, "ipg_ncbi_triad.tsv"))
        + parse_ipg(os.path.join(CACHE_DIR, "ipg_smallnuc_triad.tsv"))
        + parse_ipg(os.path.join(CACHE_DIR, "ipg_uniprot_triad.tsv"))
    )
    by_prot = collections.defaultdict(list)
    for r in ipg_all:
        p = r.get("Protein", "")
        if p and r.get("Nucleotide Accession"):
            by_prot[p].append(r)
            by_prot[p.split(".")[0]].append(r)

    def rank_ipg(r):
        n = r.get("Nucleotide Accession", "")
        a = r.get("Assembly", "")
        m = nuc_meta.get(n) or nuc_meta.get(n.split(".")[0]) or {}
        sl = -int(m.get("slen") or 0)
        if n.startswith("NC_"):
            return (0, sl)
        if re.match(r"NZ_(CP|AP|LT|LN|LR|OU|OX|OY|OZ)", n):
            return (1, sl)
        if re.match(r"(CP|AP|LT|LN|LR|OU|OX|OY|OZ)", n):
            return (2, sl)
        if a.startswith("GCF_"):
            return (3, sl)
        return (4, sl)

    # A) NCBI union triad+ (458)
    ncbi_ph = collections.defaultdict(collections.Counter)
    ncbi_rows = []
    for p, info in nu["triad_hits"].items():
        rs = by_prot.get(p) or by_prot.get(p.split(".")[0]) or []
        best = sorted(rs, key=rank_ipg)[0] if rs else None
        nacc = best["Nucleotide Accession"] if best else ""
        assem = best.get("Assembly", "") if best else ""
        m = (nuc_meta.get(nacc) or nuc_meta.get(nacc.split(".")[0])) if nacc else None
        cat = classify_contig(nacc, m)
        tid = str(m.get("taxid", "")) if m else ""
        ph = tax_map.get(tid, {}).get("lineage", {}).get("phylum", "Unknown") if m else "Unknown"
        if m:
            ncbi_ph[ph][cat] += 1
        ncbi_rows.append({
            "dataset": "NCBI_union_triad_458", "acc": p, "phylum": ph,
            "nuc_acc": nacc, "assembly": assem, "contig_slen": m.get("slen") if m else "",
            "quality_class": cat, "hmm_score": round(info.get("score", 0.0), 1),
        })

    # B) UniProt Stage-2 triad+ (213, 14 phyla, 3 singletons)
    up_ph = collections.defaultdict(collections.Counter)
    rare_details = []
    for a, v in mt.items():
        if not v.get("triad"):
            continue
        ph = v.get("phylum") or "Unknown"
        info = up_map.get(a, {})
        cands = info.get("refseq_p", []) + info.get("embl_p", [])
        best = None
        for cp in cands:
            rs = by_prot.get(cp) or by_prot.get(cp.split(".")[0])
            if rs:
                rs_s = sorted(rs, key=rank_ipg)
                if best is None or rank_ipg(rs_s[0]) < rank_ipg(best):
                    best = rs_s[0]
        if best:
            nacc = best["Nucleotide Accession"]
            assem = best.get("Assembly", "")
        else:
            el = info.get("embl_n") or []
            nacc = el[0] if el else ""
            assem = ""
        m = (nuc_meta.get(nacc) or nuc_meta.get(nacc.split(".")[0])) if nacc else None
        cat = classify_contig(nacc, m)
        up_ph[ph][cat] += 1
        if ph in ("Synergistota", "Chlorobiota", "Verrucomicrobiota", "Armatimonadota", "Thermodesulfobacteriota", "Unknown", "Planctomycetota", "Acidobacteriota", "Myxococcota"):
            rare_details.append({
                "phylum": ph, "uniprot_acc": a, "species": v.get("species"),
                "nuc_acc": nacc, "quality_class": cat, "slen": m.get("slen") if m else None,
            })

    # C) Smallnuc 172 MAG / assembly status audit
    sn_status = collections.Counter()
    sn_gcf = 0
    sn_gca = 0
    sn_mag = 0
    sn_matched = 0
    for x in sn:
        rs = by_prot.get(x["acc"].split(".")[0], [])
        if not rs:
            continue
        best = sorted(rs, key=rank_ipg)[0]
        aa = best.get("Assembly", "")
        if aa.startswith("GCF_"):
            sn_gcf += 1
        elif aa.startswith("GCA_"):
            sn_gca += 1
        am = sn_assem.get(aa) or sn_assem.get(aa.split(".")[0])
        if am:
            sn_matched += 1
            sn_status[am["status"]] += 1
            if am.get("is_mag") or any("metagenome" in str(e).lower() for e in am.get("excl", [])):
                sn_mag += 1

    # Save CSV
    csv_path = os.path.join(OUT_DATA_DIR, "taxonomic_assembly_audit.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ncbi_rows[0].keys()))
        w.writeheader()
        w.writerows(ncbi_rows)

    ncbi_summary = {ph: dict(cnts) for ph, cnts in sorted(ncbi_ph.items(), key=lambda kv: -sum(kv[1].values()))}
    up_summary = {ph: dict(cnts) for ph, cnts in sorted(up_ph.items(), key=lambda kv: -sum(kv[1].values()))}
    named_ncbi_ph = {ph: c for ph, c in ncbi_ph.items() if ph != "Unknown"}
    return {
        "ncbi_union_triad_census": {
            "total_triad_pos": len(nu["triad_hits"]),
            "total_with_contig_metadata": sum(sum(c.values()) for c in ncbi_ph.values()),
            "zaref_all_hmm_hits": nu.get("zaref_all"),
            "bact_unmasked_all_hmm_hits": nu.get("unmasked_all"),
            "phyla_total": len(named_ncbi_ph),
            "phyla_ge_100kb_or_complete": sum(1 for c in named_ncbi_ph.values() if c["complete_chrom"] + c["long_contig_ge100k"] > 0),
            "phyla_complete_chrom_ge500kb": sum(1 for c in named_ncbi_ph.values() if c["complete_chrom"] > 0),
            "unclassified_phylum_entries": dict(ncbi_ph.get("Unknown", {})),
            "pseudomonadota_plasmids": ncbi_ph["Pseudomonadota"]["plasmid"],
            "thermoplasmatota_archaeal_singleton_status": dict(ncbi_ph.get("Thermoplasmatota", {})),
            "by_phylum": ncbi_summary,
        },
        "uniprot_stage2_triad_census": {
            "total_stage2_screened": len(mt),
            "total_triad_pos": sum(1 for v in mt.values() if v.get("triad")),
            "phyla_total": len(up_ph),
            "singletons": [ph for ph, c in up_ph.items() if sum(c.values()) == 1],
            "by_phylum": up_summary,
            "rare_and_singleton_details": rare_details,
        },
        "smallnuc_172_assembly_quality": {
            "total": len(sn),
            "refseq_GCF": sn_gcf,
            "genbank_GCA": sn_gca,
            "assemblies_matched": sn_matched,
            "assembly_status": dict(sn_status),
            "mag_derived_from_metagenome": sn_mag,
            "mag_pct": round(100.0 * sn_mag / sn_matched, 1) if sn_matched else None,
        },
    }


def main():
    rng = np.random.default_rng(20261222)
    f1_phages, phage_rows = audit_phages(rng, n_shuf=15)
    f1_hosts = audit_hosts_and_pairs(phage_rows)
    f2 = audit_followup2()
    tax = audit_taxonomy_and_quality()

    report = {
        "conjecture": "Anthropic Claude Conjecture #278 — Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA",
        "pillar": "Pillar 4: Follow-up #1 (Phage Z-DNA & Host Avoidance), Follow-up #2 (Biofilm Extracellular Nuclease), and Taxonomic/Singleton-Phylum Rigor",
        "followup_1_zdna_substrates_and_avoidance": {
            "phages": f1_phages,
            "hosts_and_triad_pairs": f1_hosts,
        },
        "followup_2_biofilm_extracellular_nuclease": f2,
        "taxonomic_breadth_and_assembly_quality": tax,
    }
    with open(OUT_JSON, "w") as out:
        json.dump(report, out, indent=2)
    print(f"\n=== WROTE {OUT_JSON} ===", flush=True)
    print(f"Data CSVs written to {OUT_DATA_DIR}", flush=True)


if __name__ == "__main__":
    main()
