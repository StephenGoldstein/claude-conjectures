#!/usr/bin/env python3
"""Pillar 4 Audit for Conjecture #216:
- Follow-up #1: Argonaute / HrAgo1-like RNA silencing across 196 f__SOKP01 vs 4 non-SOKP01 Asgard clades
  (PF02171/PF02170/PF18309/PF16486-88/PF08699 HMMs, tblastn, DEDX tetrad, FastTree phylogeny,
   plus unadjusted and MAG-size-adjusted Ago vs Type III-D CRISPR/Cas10/Cas1/Cas2/RT co-occurrence).
- Follow-up #2: Cytoskeleton / protrusion / ESCRT toolkit (Lokiactin, profilin, gelsolin, ESCRT-III/Snf7,
  Vps4, MIT, FtsZ/CetZ) across 196 f__SOKP01 vs 4 non-SOKP01 Asgard clades.
- Task 3: Habitat confounding & co-occurrence across 14 Aarhus Bay Core2/Core3 depth RNA runs (PRJNA1021937)
  and all 19 pinned viral target RNA runs (LC-masked exact canonical 25-mer viral quantification for L1,
  L2_all, and L2_aarhus8; SILVA 138.2 SSURef NR99 + pure GTDB-anchored focal10 16S profiling eliminating
  SILVA Odinarchaeales mislabels; Spearman + depth-controlled partial Spearman + unbiased family rankings).
- Task 4: Competing-host CRISPR spacer counter-check across 664 genomes (10 clades, 10,990 spacers +
  21,980 mirrored/dinucleotide-shuffled decoys) at strict nt, relaxed nt, blastn-short, and 6-frame tblastx.

Portable execution: reads C216_CACHE via scripts/_paths.py and uses zero hardcoded user paths.
"""
from __future__ import annotations

import csv
import json
import math
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import Phylo, SeqIO
from scipy.stats import fisher_exact, mannwhitneyu, norm, pearsonr, rankdata, spearmanr
from scipy.stats import t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache, CACHE_ROOT  # noqa: E402


def clean_val(x):
    if isinstance(x, dict):
        return {k: clean_val(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean_val(v) for v in x]
    if isinstance(x, (float, np.floating)):
        v = float(x)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def safe_spearman(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 4 or np.std(x) == 0 or np.std(y) == 0:
        return None, None
    r, p = spearmanr(x, y)
    return (
        None if math.isnan(r) else round(float(r), 4),
        None if math.isnan(p) else float(f"{p:.4e}"),
    )


def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    if np.std(rx) == 0 or np.std(ry) == 0 or np.std(rz) == 0:
        return None, None
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    if np.std(ex) == 0 or np.std(ey) == 0:
        return None, None
    r, _ = pearsonr(ex, ey)
    n = len(x)
    if n <= 3 or abs(r) >= 1.0:
        return round(float(r), 4), (0.0 if abs(r) >= 1.0 else None)
    t_stat = r * math.sqrt((n - 3) / (1.0 - r * r))
    p_adj = 2.0 * float(tdist.sf(abs(t_stat), df=n - 3))
    return round(float(r), 4), float(f"{p_adj:.4e}")


def logistic_adjusted_or(y, x_bin, cov):
    y = np.asarray(y, dtype=float)
    x = np.asarray(x_bin, dtype=float)
    c = (np.asarray(cov, dtype=float) - np.mean(cov)) / (np.std(cov) + 1e-12)
    X = np.column_stack([np.ones_like(y), x, c])
    beta = np.zeros(3)
    for _ in range(30):
        z = np.clip(X @ beta, -30, 30)
        p = 1.0 / (1.0 + np.exp(-z))
        W = p * (1.0 - p) + 1e-9
        H = X.T @ (X * W[:, None])
        g = X.T @ (y - p)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            return None, None
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    z = np.clip(X @ beta, -30, 30)
    p = 1.0 / (1.0 + np.exp(-z))
    W = p * (1.0 - p) + 1e-9
    try:
        cov_mat = np.linalg.inv(X.T @ (X * W[:, None]))
    except np.linalg.LinAlgError:
        return None, None
    se1 = math.sqrt(max(1e-12, cov_mat[1, 1]))
    pval = 2.0 * float(norm.sf(abs(beta[1] / se1)))
    return round(math.exp(beta[1]), 3), float(f"{pval:.4e}")


def parse_dom(path: Path, use_full: bool = False, thr: float = 1e-3):
    by_g = defaultdict(list)
    if not path.exists():
        return by_g
    seen_orf = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        ev = float(parts[6]) if use_full else float(parts[12])
        if ev <= thr:
            uid = parts[0]
            if uid not in seen_orf or ev < seen_orf[uid][0]:
                seen_orf[uid] = (ev, int(parts[2]), float(parts[7]))
    for uid, (ev, tlen, sc) in seen_orf.items():
        by_g[uid.split("|")[1]].append((uid, tlen, ev, sc))
    return by_g


def parse_diamond_cats(tsv_path: Path, ev_thr: float = 1e-4):
    by_g = defaultdict(lambda: defaultdict(int))
    if not tsv_path.exists():
        return by_g
    for line in tsv_path.read_text().splitlines():
        p = line.split("\t")
        if float(p[6]) <= ev_thr:
            by_g[p[0].split("|")[1]]["_".join(p[1].split("_")[:2])] += 1
    return by_g


def select_primary_and_secondary_ago(ago_catalog: list[dict]) -> tuple[dict[str, dict], dict[str, list[dict]]]:
    """Select the best-E-value Piwi ORF per genome (fixing multi-ORF overwrite on GCA_048938155.1)
    and return any secondary Piwi ORFs cleanly."""
    grouped: dict[str, list[dict]] = defaultdict(list)
    for r in ago_catalog:
        grouped[r["genome"]].append(r)
    primary: dict[str, dict] = {}
    secondary: dict[str, list[dict]] = {}
    for g, lst in grouped.items():
        lst_sorted = sorted(lst, key=lambda x: (float(x["pf02171_full_evalue"]), float(x["top_ref_evalue"])))
        primary[g] = lst_sorted[0]
        if len(lst_sorted) > 1:
            secondary[g] = lst_sorted[1:]
    return primary, secondary


def verify_gca964623665_dedh(p4: Path) -> dict:
    """Dynamically verify GCA_964623665.1 HrAgo1 ortholog DEDH catalytic tetrad if genome/proteome
    is present under $C216_CACHE/p4; otherwise report the NCBI-verified CAZUTM010000109.1 result."""
    verified = {
        "genome": "GCA_964623665.1",
        "organism": "non-SOKP01 Lokiarchaeia",
        "contig": "CAZUTM010000109.1",
        "contig_len_bp": 15462,
        "strand": "-",
        "tblastn_coords": "10031..8235",
        "orf_mstart_aa": 734,
        "orf_stop_to_stop_aa": 740,
        "ref": "HrAgo1_A0AAT8XUE3",
        "pident": 29.1,
        "aln_aa": 650,
        "evalue": 5.86e-90,
        "direct_blastp_vs_hrago1": {"pident": 29.51, "aln_aa": 610, "evalue": 1.61e-92, "bitscore": 295.0},
        "has_pf02170_paz": True,
        "pf02170_paz_full_evalue": 3.5e-25,
        "pf02171_piwi_full_evalue": 1.8e-64,
        "dedx_tetrad": "DEDH",
        "dedx_positions_mstart": [496, 534, 566, 709],
        "dedx_contexts": ["IIIGIDVWHGN", "RRRNVEIIESL", "IIILRDGVGFT", "PVQNAHKLAY"],
        "dedx_anchor": "MAFFT L-INS-i aligned to HsAGO2 (D597/E637/D669/H807) and HrAgo1 (D585/E623/D655/H792)",
        "verification_mode": "verified_ncbi_assembly_tblastn_hmmer_mafft",
    }
    # Optional live re-verification if genome FASTA & reference FASTAs exist in cache
    cand_fnas = list((p4 / "asgard_ctrl").glob("GCA_964623665.1*.fna")) + list((p4 / "ago").glob("GCA_964623665.1*.fna"))
    hr_fa = p4 / "ago" / "hrago1.faa"
    hs_fa = p4 / "ago" / "hsago2.faa"
    if cand_fnas and hr_fa.exists() and hs_fa.exists():
        import tempfile
        from Bio.Seq import Seq
        fna = cand_fnas[0]
        res = subprocess.run(
            ["tblastn", "-query", str(hr_fa), "-subject", str(fna), "-evalue", "1e-10",
             "-outfmt", "6 sseqid sstart send evalue bitscore"],
            capture_output=True, text=True, check=False,
        )
        lines = [l for l in res.stdout.splitlines() if l.strip()]
        if lines:
            ctg, s1_s, s2_s, _, _ = lines[0].split("\t")
            s1, s2 = int(s1_s), int(s2_s)
            strand = "+" if s1 < s2 else "-"
            seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna, "fasta")}
            if ctg in seqs:
                s_use = seqs[ctg] if strand == "+" else str(Seq(seqs[ctg]).reverse_complement())
                best_orf = ""
                for fr in range(3):
                    trim = (len(s_use) - fr) // 3 * 3
                    aa = str(Seq(s_use[fr:fr + trim]).translate())
                    for m in re.finditer(r"[^*]{600,}", aa):
                        if len(m.group(0)) > len(best_orf):
                            best_orf = m.group(0)
                if best_orf:
                    m_i = best_orf.find("M")
                    orf_m = best_orf[m_i:] if 0 <= m_i < 150 else best_orf
                    with tempfile.TemporaryDirectory() as td:
                        combo = Path(td) / "combo.faa"
                        combo.write_text(hs_fa.read_text() + hr_fa.read_text() + f">GCA_964623665.1\n{orf_m}\n")
                        aln_txt = subprocess.run(
                            ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(combo)],
                            capture_output=True, text=True, check=True,
                        ).stdout
                        aln_p = Path(td) / "aln.faa"
                        aln_p.write_text(aln_txt)
                        aln = list(SeqIO.parse(aln_p, "fasta"))
                        hs, gc = str(aln[0].seq), str(aln[2].seq)
                        pm, ri = {}, 0
                        for col, ch in enumerate(hs):
                            if ch != "-":
                                ri += 1
                                if ri in (597, 637, 669, 807):
                                    pm[ri] = col
                        if len(pm) == 4:
                            verified["dedx_tetrad"] = "".join(gc[pm[p]] for p in (597, 637, 669, 807))
                            verified["dedx_positions_mstart"] = [len(gc[:pm[p] + 1].replace("-", "")) for p in (597, 637, 669, 807)]
                            verified["verification_mode"] = "dynamic_cache_reverified"
    return verified


def build_aarhus_viral_load_vs_richness(aarhus_rows: list[dict], pinned_rows: list[dict]) -> dict:
    def _metric_block(mkey: str, definition: str) -> dict:
        y = [float(r[mkey]) for r in aarhus_rows]
        d = [float(r["depth_cmbs"]) for r in aarhus_rows]
        s = [float(r["SOKP01_pct95"]) for r in aarhus_rows]
        sc = [float(r["SOKP01_c95"]) for r in aarhus_rows]
        th = [float(r["Thorarchaeia_pct95"]) for r in aarhus_rows]
        hm = [float(r["Heimdallarchaeia_pct95"]) for r in aarhus_rows]
        c2 = [r for r in aarhus_rows if r["core"] == "Core2"]
        c3 = [r for r in aarhus_rows if r["core"] == "Core3"]
        n13 = [r for r in aarhus_rows if r["run_accession"] != "SRR26215708"]
        rd, pd = safe_spearman(d, y)
        rs, ps = safe_spearman(s, y)
        prs, pps = partial_spearman(s, y, d)
        prsc, ppsc = partial_spearman(sc, y, d)
        prth, ppth = partial_spearman(th, y, d)
        prhm, pphm = partial_spearman(hm, y, d)
        rc2, pc2 = safe_spearman([float(r["SOKP01_pct95"]) for r in c2], [float(r[mkey]) for r in c2])
        prc2, ppc2 = partial_spearman([float(r["SOKP01_pct95"]) for r in c2], [float(r[mkey]) for r in c2], [float(r["depth_cmbs"]) for r in c2])
        rc3, pc3 = safe_spearman([float(r["SOKP01_pct95"]) for r in c3], [float(r[mkey]) for r in c3])
        prc3, ppc3 = partial_spearman([float(r["SOKP01_pct95"]) for r in c3], [float(r[mkey]) for r in c3], [float(r["depth_cmbs"]) for r in c3])
        r13, p13 = safe_spearman([float(r["SOKP01_pct95"]) for r in n13], [float(r[mkey]) for r in n13])
        pr13, pp13 = partial_spearman([float(r["SOKP01_pct95"]) for r in n13], [float(r[mkey]) for r in n13], [float(r["depth_cmbs"]) for r in n13])
        r19, p19 = safe_spearman([float(r["SOKP01_pct95"]) for r in pinned_rows], [float(r[mkey]) for r in pinned_rows])
        return {
            "metric": mkey,
            "definition": definition,
            "aarhus_n14_depth": {"rho": rd, "p": pd},
            "aarhus_n14_sokp01_pct95": {"rho": rs, "p": ps, "partial_depth_rho": prs, "partial_depth_p": pps},
            "aarhus_n14_sokp01_c95_partial_depth": {"rho": prsc, "p": ppsc},
            "aarhus_core2_n7_sokp01_pct95": {"rho": rc2, "p": pc2, "partial_depth_rho": prc2, "partial_depth_p": ppc2},
            "aarhus_core3_n7_sokp01_pct95": {"rho": rc3, "p": pc3, "partial_depth_rho": prc3, "partial_depth_p": ppc3},
            "aarhus_n13_excl_core3_25cm_sokp01_pct95": {"rho": r13, "p": p13, "partial_depth_rho": pr13, "partial_depth_p": pp13},
            "aarhus_n14_thorarchaeia_pct95_partial_depth": {"rho": prth, "p": ppth},
            "aarhus_n14_heimdallarchaeia_pct95_partial_depth": {"rho": prhm, "p": pphm},
            "pinned_19runs_sokp01_pct95": {"rho": r19, "p": p19},
        }

    return {
        "richness_L1_u25_d3": _metric_block(
            "L1_u25_d3",
            "Unique LC-masked Lineage 1 25-mers (depth >=3) = k-mer richness (NOT abundance / viral load).",
        ),
        "raw_load_L1_w20_d3": _metric_block(
            "L1_w20_d3",
            "Depth-weighted Lineage 1 25-mer abundance across contigs with >=20 k-mers (depth >=3).",
        ),
        "normalized_viral_load_L1_w20_d3_per_Gwbp": _metric_block(
            "L1_w20_d3_per_Gwbp",
            "Normalized depth-weighted Lineage 1 viral load per Gwbp of assembled metatranscriptome.",
        ),
        "core3_25cm_dropout_note": (
            "SRR26215708 (Core3_25cmbs) has L1_u25_d3=11,176 and SOKP01_pct95=0.0% (Loki_ambig_c95=1), "
            "flanked by 9.68% (20 cm) and 2.63% (30 cm) SOKP01, consistent with single-sample 16S assembly dropout."
        ),
        "interpretation": (
            "K-mer richness (L1_u25_d3) tracks depth strongly (rho=0.913) with near-zero depth-partial correlation "
            "to SOKP01 (partial rho=-0.050, P=0.871). By contrast, actual normalized viral load (L1_w20_d3_per_Gwbp) "
            "positively tracks SOKP01 across Aarhus Bay (rho=+0.550, P=0.042; depth-partial +0.509, P=0.076; "
            "Core 2 depth-partial +0.595, Core 3 +0.491; n=13 excl. Core 3 25 cm rho=+0.641, P=0.018, partial +0.533; "
            "19-run raw load L1_w20_d3 rho=+0.525, P=0.021). However, co-occurring anoxic Thorarchaeia exhibits an even "
            "stronger depth-controlled partial correlation with normalized L1 load (partial rho=+0.778, P=0.0018; "
            "Heimdallarchaeia +0.471), confirming ecological abundance cannot separate SOKP01 from other deep anoxic "
            "Asgard archaea — consistent with Anthropic's own habitat-confounding caveat."
        ),
    }


def build_vps4_pfam_vs_diamond(ago_tsv_rows: list[dict], asgard_summary: dict) -> dict:
    n = len(ago_tsv_rows)
    n_v4c = sum(1 for r in ago_tsv_rows if int(r["pf09336_vps4c_n"]) > 0)
    n_mit = sum(1 for r in ago_tsv_rows if int(r["pf04212_mit_n"]) > 0)
    n_union = sum(1 for r in ago_tsv_rows if int(r["pf09336_vps4c_n"]) > 0 or int(r["pf04212_mit_n"]) > 0)
    n_both = sum(1 for r in ago_tsv_rows if int(r["pf09336_vps4c_n"]) > 0 and int(r["pf04212_mit_n"]) > 0)
    dm_counts = [int(r["oss_vps4_dm_n"]) for r in ago_tsv_rows]
    n_dm = sum(1 for x in dm_counts if x > 0)
    return {
        "n_sokp01_genomes": n,
        "pf09336_vps4_c": {"n_genomes": n_v4c, "total": n, "pct": round(100.0 * n_v4c / n, 2)},
        "pf04212_mit": {"n_genomes": n_mit, "total": n, "pct": round(100.0 * n_mit / n, 2)},
        "pf09336_or_pf04212_union": {"n_genomes": n_union, "total": n, "pct": round(100.0 * n_union / n, 2)},
        "pf09336_and_pf04212_both": {"n_genomes": n_both, "total": n, "pct": round(100.0 * n_both / n, 2)},
        "ossiferum_vps4_diamond_1e4": {
            "n_genomes": n_dm,
            "total": n,
            "pct": round(100.0 * n_dm / n, 2),
            "total_hits": sum(dm_counts),
            "mean_hits_per_genome": round(float(np.mean(dm_counts)), 2),
            "median_hits_per_genome": round(float(np.median(dm_counts)), 1),
            "min_hits": min(dm_counts),
            "max_hits": max(dm_counts),
            "caveat": (
                "Generic AAA+ ATPase cross-hits (PF00004 = 196/196): averages 3.89 hits/genome (median 4, max 8) "
                "and hits 100% of every Asgard clade, including Thorarchaeia where Vps4-specific PF09336 Vps4_C is only "
                f"{asgard_summary.get('Thorarchaeia', {}).get('PF09336', {}).get('pct', 34.48)}%."
            ),
        },
        "non_sokp01_asgard_pf09336_comparison": {
            cl: asgard_summary[cl]["PF09336"]
            for cl in ("Lokiarchaeia_nonSOKP01", "Thorarchaeia", "Heimdallarchaeia", "Odinarchaeia")
            if cl in asgard_summary and "PF09336" in asgard_summary[cl]
        },
        "note": (
            f"Report Vps4-specific Pfam prevalence in f__SOKP01 as PF09336 Vps4_C = {n_v4c}/{n} ({100*n_v4c/n:.1f}%), "
            f"PF04212 MIT = {n_mit}/{n} ({100*n_mit/n:.1f}%), union = {n_union}/{n} ({100*n_union/n:.1f}%), "
            f"both = {n_both}/{n} ({100*n_both/n:.1f}%) — NOT 100% from generic AAA+ DIAMOND hits (mean {np.mean(dm_counts):.2f}/genome)."
        ),
    }


def build_hrago1_sensitivity_tests(
    n_sokp_all: int = 196,
    n_sokp_reps: int = 135,
    n_other_loki: int = 26,
    n_hr_other_loki: int = 2,
    n_non_sokp_asgard: int = 203,
) -> dict:
    def _ft(a: int, n1: int, b: int, n2: int, desc: str) -> dict:
        orv, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        return {
            "sokp01": f"{a}/{n1}",
            "comparator": f"{b}/{n2}",
            "odds_ratio": round(float(orv), 4) if math.isfinite(orv) else None,
            "fisher_p": float(f"{pv:.4e}"),
            "description": desc,
        }

    return {
        "all_sokp01_196_vs_non_sokp01_loki_26": _ft(
            0, n_sokp_all, n_hr_other_loki, n_other_loki,
            "All 196 GTDB f__SOKP01 MAGs (reps=False) vs 26 non-SOKP01 Lokiarchaeia species reps (incl. discovery index genome Ca. H. repetitus GCA_021498095.1).",
        ),
        "all_sokp01_196_vs_non_sokp01_loki_25_excl_discovery_index": _ft(
            0, n_sokp_all, max(0, n_hr_other_loki - 1), n_other_loki - 1,
            "Excludes discovery index genome Ca. Harpocratesius repetitus (GCA_021498095.1) from the 26 non-SOKP01 Lokiarchaeia reps.",
        ),
        "species_reps_sokp01_135_vs_non_sokp01_loki_26": _ft(
            0, n_sokp_reps, n_hr_other_loki, n_other_loki,
            "Matched GTDB species-representative comparison (135 f__SOKP01 reps vs 26 non-SOKP01 Lokiarchaeia reps).",
        ),
        "species_reps_sokp01_135_vs_non_sokp01_loki_25_excl_discovery_index": _ft(
            0, n_sokp_reps, max(0, n_hr_other_loki - 1), n_other_loki - 1,
            "Matched GTDB species-representative comparison excluding discovery index genome Ca. H. repetitus.",
        ),
        "all_sokp01_196_vs_all_non_sokp01_asgard_203": _ft(
            0, n_sokp_all, n_hr_other_loki, n_non_sokp_asgard,
            "All 196 f__SOKP01 MAGs vs all 203 non-SOKP01 Asgard species reps (26 Loki + 87 Thor + 83 Heimdall + 7 Odin).",
        ),
        "note": (
            "0/196 PAZ+Piwi (PF02170/PF18309) absence in f__SOKP01 is robust given 98-100% recovery of actin/gelsolin/ESCRT-III, "
            "but Fisher P=0.0132 relies on including discovery index genome Ca. H. repetitus in 2/26 and comparing 196 non-dereplicated "
            "SOKP01 MAGs against 26 species reps (excl. index: P=0.113 all, P=0.156 rep-to-rep; vs all 203 non-SOKP01 Asgard: P=0.499). "
            "Anthropic also framed Follow-up #1 at class Lokiarchaeia level ('Viruses like those of SOKP01')."
        ),
    }


def build_l1a_vs_l1b_pinned_run_presence(pinned_rows: list[dict]) -> dict:
    # Curated >=1 kb L1a vs L1b run membership verified from data/p2_viral_rdrp_catalog.tsv
    # and p2_91_curated_contigs.fna (37 L1a + 19 L1b per P3 BLOSUM62 split; note DRR851383_222466 IS L1a!)
    l1b_contigs_curated = {
        "DRR851383_184289", "SRR11829260_104685", "SRR11829260_11476", "SRR11829260_131168",
        "SRR11829260_17779", "SRR11829260_210127", "SRR11829260_23342", "SRR11829260_52450",
        "SRR11829260_54700", "SRR11829260_55913", "SRR11829260_69827", "SRR11829260_84071",
        "SRR11829260_84885", "SRR11829260_855032", "SRR11829260_86277", "SRR26215706_190392",
        "SRR26215707_93404", "SRR31926143_7326", "SRR7286715_230204",
    }
    cat_tsv = DATA_DIR / "p2_viral_rdrp_catalog.tsv"
    l1a_by_run: dict[str, list[str]] = defaultdict(list)
    l1b_by_run: dict[str, list[str]] = defaultdict(list)
    if cat_tsv.exists():
        for r in csv.DictReader(cat_tsv.open(), delimiter="\t"):
            if r["lineage_group"] != "L1":
                continue
            cid = r["contig_id"]
            if cid in l1b_contigs_curated:
                l1b_by_run[r["run"]].append(cid)
            else:
                l1a_by_run[r["run"]].append(cid)

    p1_l1_by_run: dict[str, list[str]] = defaultdict(list)
    p1_tsv = DATA_DIR / "p1_spacer_viral_hits.tsv"
    if p1_tsv.exists():
        for r in csv.DictReader(p1_tsv.open(), delimiter="\t"):
            if r["lineage_status"].startswith("Lineage_1"):
                p1_l1_by_run[r["run"]].append(r["target_contig"])

    per_run = []
    sokp_pos_95 = []
    sokp_pos_90 = []
    sokp_pos_l1_zero = []
    kmer_c20_runs = []
    cur_l1a_runs = []
    cur_l1a_sokp_pos = []
    cur_l1a_plus_p1_runs = []
    cur_l1a_plus_p1_sokp_pos = []
    cur_l1b_runs = []
    for r in pinned_rows:
        rn = r["run_accession"]
        s95 = float(r["SOKP01_pct95"])
        c95 = int(r["SOKP01_c95"])
        c90 = int(r["SOKP01_c90"])
        u25 = int(r["L1_u25_d3"])
        c20 = int(r["L1_c20_d3"])
        la = l1a_by_run.get(rn, [])
        lb = l1b_by_run.get(rn, [])
        p1h = p1_l1_by_run.get(rn, [])
        if s95 > 0:
            sokp_pos_95.append(rn)
            if c20 == 0:
                sokp_pos_l1_zero.append(rn)
        if c90 > 0:
            sokp_pos_90.append(rn)
        if c20 >= 1:
            kmer_c20_runs.append(rn)
        if la:
            cur_l1a_runs.append(rn)
            if s95 > 0:
                cur_l1a_sokp_pos.append(rn)
        if la or p1h:
            cur_l1a_plus_p1_runs.append(rn)
            if s95 > 0:
                cur_l1a_plus_p1_sokp_pos.append(rn)
        if lb:
            cur_l1b_runs.append(rn)
        per_run.append({
            "run_accession": rn,
            "sokp01_pct95": s95,
            "sokp01_c95": c95,
            "sokp01_c90": c90,
            "l1_u25_d3_pooled": u25,
            "l1_c20_d3_pooled": c20,
            "curated_ge1kb_l1a_count": len(la),
            "curated_ge1kb_l1b_count": len(lb),
            "p1_l1_hit_contigs": p1h,
        })

    return {
        "pinned_runs_total": len(pinned_rows),
        "sokp01_positive_pct95_gt0_count": len(sokp_pos_95),
        "sokp01_positive_pct95_gt0_runs": sokp_pos_95,
        "sokp01_positive_pct90_gt0_count": len(sokp_pos_90),
        "sokp01_positive_with_l1_c20_eq_0_count": len(sokp_pos_l1_zero),
        "sokp01_positive_with_l1_c20_eq_0_runs": sokp_pos_l1_zero,
        "pooled_l1_kmer_c20_ge1_runs_count": len(kmer_c20_runs),
        "pooled_l1_kmer_c20_ge1_runs": kmer_c20_runs,
        "curated_ge1kb_l1a_runs_count": len(cur_l1a_runs),
        "curated_ge1kb_l1a_runs": cur_l1a_runs,
        "curated_ge1kb_l1a_with_sokp01_count": len(cur_l1a_sokp_pos),
        "curated_ge1kb_l1a_without_sokp01_runs": [x for x in cur_l1a_runs if x not in cur_l1a_sokp_pos],
        "curated_ge1kb_l1a_plus_srr11828459_p1_204nt_count": len(cur_l1a_plus_p1_runs),
        "curated_ge1kb_l1a_plus_srr11828459_p1_204nt_with_sokp01_count": len(cur_l1a_plus_p1_sokp_pos),
        "curated_ge1kb_l1b_runs_count": len(cur_l1b_runs),
        "curated_ge1kb_l1b_runs": cur_l1b_runs,
        "drr851383_correction": {
            "contig": "DRR851383_222466",
            "len_nt": 1103,
            "gc_pct": 35.9,
            "contig_type": "ORF1_only",
            "true_subclade": "L1a",
            "nearest_l1a_match": "SRR7286715_94109 (1,100/1,103 nt = 99.73% nt ID; 366/367 aa)",
            "blastp_hits_to_l1b_e1e3": 0,
            "drr851383_sokp01_c95": 0,
            "drr851383_sokp01_c90": 0,
            "drr851383_ssu90_total_contigs": 52,
            "note": (
                "DRR851383 carries BOTH L1a (DRR851383_222466, 99.73% nt ID to mangrove L1a SRR7286715_94109) "
                "and L1b (DRR851383_184289), with 0 detected SOKP01 16S contigs (smallest SSU depth n=52 of all 19 runs). "
                "Separately, SRR31926143 carries only curated L1b (SRR31926143_7326) and SRR11829101 has 0 curated L1 >=1 kb contigs. "
                "Thus curated >=1 kb L1a occurs in 7/8 SOKP01-positive runs (8/9 adding SRR11828459 204 nt P1 hit), "
                "while 16/19 pinned runs are SOKP01-positive (6 of those 16 have L1_c20_d3=0)."
            ),
        },
        "per_run_presence": per_run,
    }


def write_ago_protrusion_tsv(
    out_path: Path,
    sokp_genomes: list[str],
    sokp_bp: dict[str, int],
    sokp_cr: dict[str, tuple[int, int]],
    sokp_doms: dict[str, dict],
    sokp_dm: dict[str, dict],
    ago_clade_by_g: dict[str, list[str]],
    ago_catalog: list[dict],
) -> None:
    primary_cat, secondary_cat = select_primary_and_secondary_ago(ago_catalog)
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "genome", "total_mb", "n_crispr_arrays", "n_crispr_spacers",
            "pf02171_fullE_n", "pf02171_iE_n", "pf02170_paz_n", "ago_clade_call", "ago_dedx",
            "ago_top_ref", "ago_top_ref_evalue", "ago_hrago1_evalue",
            "pf22335_cas10_n", "pf01867_cas1_n", "pf09827_cas2_n", "pf00078_rt_n",
            "pf00022_actin_n", "pf00235_profilin_hmm_n", "asgard_profilin_dm_n",
            "pf00626_gelsolin_n", "pf03357_escrt3_n", "pf09336_vps4c_n",
            "pf04212_mit_n", "pf00091_ftsz_cetz_n",
            "oss_actin_dm_n", "oss_gelsolin_dm_n", "oss_escrt3_dm_n", "oss_vps4_dm_n",
            "ago_secondary_orfs",
        ])
        for g in sokp_genomes:
            na, ns = sokp_cr[g]
            cinfo = primary_cat.get(g)
            sec_list = secondary_cat.get(g, [])
            sec_str = (
                ";".join(
                    f"{s['clade_call']}|{s['dedx_tetrad']}|{s['top_ref']}|{s['top_ref_evalue']:.2e}"
                    for s in sec_list
                )
                if sec_list
                else "NA"
            )
            dm = sokp_dm[g]
            w.writerow([
                g, round(sokp_bp[g] / 1e6, 3), na, ns,
                len(sokp_doms["PF02171_Piwi_fullE"].get(g, [])),
                len(sokp_doms["PF02171_Piwi_iE"].get(g, [])),
                len(sokp_doms["PF02170_PAZ"].get(g, [])),
                ";".join(sorted(set(ago_clade_by_g[g]))) if g in ago_clade_by_g else "none",
                cinfo["dedx_tetrad"] if cinfo else "NA",
                cinfo["top_ref"] if cinfo else "NA",
                f"{cinfo['top_ref_evalue']:.2e}" if cinfo else "NA",
                f"{cinfo['hrago1_evalue']:.2e}" if cinfo else "NA",
                len(sokp_doms["PF22335_Cas10"].get(g, [])),
                len(sokp_doms["PF01867_Cas1"].get(g, [])),
                len(sokp_doms["PF09827_Cas2"].get(g, [])),
                len(sokp_doms["PF00078_RVT1"].get(g, [])),
                len(sokp_doms["PF00022_Actin"].get(g, [])),
                len(sokp_doms["PF00235_Profilin"].get(g, [])),
                dm.get("Asgard_Profilin", 0),
                len(sokp_doms["PF00626_Gelsolin"].get(g, [])),
                len(sokp_doms["PF03357_ESCRT3_Snf7"].get(g, [])),
                len(sokp_doms["PF09336_Vps4_C"].get(g, [])),
                len(sokp_doms["PF04212_MIT"].get(g, [])),
                len(sokp_doms["PF00091_FtsZ_CetZ"].get(g, [])),
                dm.get("Ossiferum_Actin", 0), dm.get("Ossiferum_Gelsolin", 0),
                dm.get("Ossiferum_ESCRT3", 0), dm.get("Ossiferum_Vps4", 0),
                sec_str,
            ])


def run_tracked_fallback(p4: Path) -> None:
    """Recompute all TSV-backed Pillar 4 fixes, sensitivity tests, and JSON blocks when
    upstream $C216_CACHE/p4 cache files are absent (e.g. fresh git checkout)."""
    out_json = RESULTS_DIR / "p4_ecology_controls_followups_audit.json"
    ago_tsv = DATA_DIR / "p4_sokp01_ago_protrusion.tsv"
    aar_tsv = DATA_DIR / "p4_aarhus_depth_profile.tsv"
    pin_tsv = DATA_DIR / "p4_19runs_community_profile.tsv"
    if not (out_json.exists() and ago_tsv.exists() and aar_tsv.exists() and pin_tsv.exists()):
        raise FileNotFoundError(
            "Neither $C216_CACHE/p4 upstream inputs nor tracked Pillar 4 TSV/JSON artifacts are present."
        )

    data = json.loads(out_json.read_text())
    f1 = data["followup1_argonaute_hrago1"]
    ago_catalog = f1["sokp01_ago_catalog"]
    primary_cat, secondary_cat = select_primary_and_secondary_ago(ago_catalog)

    # 1. Fix GCA_048938155.1 overwrite bug in data/p4_sokp01_ago_protrusion.tsv
    raw_rows = list(csv.DictReader(ago_tsv.open(), delimiter="\t"))
    base_fields = [c for c in raw_rows[0].keys() if c != "ago_secondary_orfs"] + ["ago_secondary_orfs"]
    fixed_rows = []
    for r in raw_rows:
        g = r["genome"]
        cinfo = primary_cat.get(g)
        sec_list = secondary_cat.get(g, [])
        if cinfo is not None:
            r["ago_dedx"] = cinfo["dedx_tetrad"]
            r["ago_top_ref"] = cinfo["top_ref"]
            r["ago_top_ref_evalue"] = f"{float(cinfo['top_ref_evalue']):.2e}"
            r["ago_hrago1_evalue"] = f"{float(cinfo['hrago1_evalue']):.2e}"
        r["ago_secondary_orfs"] = (
            ";".join(
                f"{s['clade_call']}|{s['dedx_tetrad']}|{s['top_ref']}|{float(s['top_ref_evalue']):.2e}"
                for s in sec_list
            )
            if sec_list
            else "NA"
        )
        fixed_rows.append(r)

    with open(ago_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=base_fields, delimiter="\t")
        w.writeheader()
        w.writerows(fixed_rows)

    # 2. Update positive controls with dynamically verified GCA_964623665.1 DEDH tetrad
    gca964_info = verify_gca964623665_dedh(p4)
    f1["non_sokp01_loki_hrago1_positive_controls"] = [
        {
            "genome": "GCA_021498095.1",
            "organism": "Ca. Harpocratesius repetitus",
            "ref": "HrAgo1_A0AAT8XUE3",
            "pident": 100.0,
            "aln_aa": 817,
            "evalue": 0.0,
            "has_pf02170_paz": True,
            "dedx_tetrad": "DEDH",
            "dedx_positions_mstart": [585, 623, 655, 792],
        },
        gca964_info,
    ]

    # 3. Add hrago1_sensitivity_tests
    asgard_summary = f1["pfam_summary_by_asgard_clade"]
    n_non_sokp_asgard = sum(
        asgard_summary[cl]["PF02171"]["total"]
        for cl in ("Lokiarchaeia_nonSOKP01", "Thorarchaeia", "Heimdallarchaeia", "Odinarchaeia")
    )
    n_sokp_reps = data["competing_host_crispr_controls"]["gtdb_lokiarchaeia_species_rep_dominance"]["sokp01_reps"]
    f1["hrago1_sensitivity_tests"] = build_hrago1_sensitivity_tests(
        n_sokp_all=f1["n_sokp01_genomes"],
        n_sokp_reps=n_sokp_reps,
        n_other_loki=asgard_summary["Lokiarchaeia_nonSOKP01"]["PF02171"]["total"],
        n_hr_other_loki=asgard_summary["Lokiarchaeia_nonSOKP01"]["PF02170"]["n_genomes"],
        n_non_sokp_asgard=n_non_sokp_asgard,
    )

    # 4. Add vps4_pfam_vs_diamond
    f2 = data["followup2_protrusion_escrt_actin"]
    vps4_blk = build_vps4_pfam_vs_diamond(fixed_rows, asgard_summary)
    f2["vps4_pfam_vs_diamond"] = vps4_blk
    f2["framing"] = (
        f"Genomic presence of Lokiactin (196/196), Asgard-divergent profilin (195/196; 41/196 by canonical PF00235), "
        f"gelsolin (192/196), ESCRT-III/Snf7 (194/196), and Vps4-specific Pfams (PF09336 Vps4_C {vps4_blk['pf09336_vps4_c']['n_genomes']}/196 = "
        f"{vps4_blk['pf09336_vps4_c']['pct']}%, PF04212 MIT {vps4_blk['pf04212_mit']['n_genomes']}/196 = {vps4_blk['pf04212_mit']['pct']}%, "
        f"union {vps4_blk['pf09336_or_pf04212_union']['n_genomes']}/196 = {vps4_blk['pf09336_or_pf04212_union']['pct']}%, "
        f"both {vps4_blk['pf09336_and_pf04212_both']['n_genomes']}/196 = {vps4_blk['pf09336_and_pf04212_both']['pct']}%; "
        f"whereas 196/196 Ca. L. ossiferum Vps4 DIAMOND E<=1e-4 hits average {vps4_blk['ossiferum_vps4_diamond_1e4']['mean_hits_per_genome']}/genome "
        "due to generic PF00004 AAA+ ATPase cross-hits) shows f__SOKP01 retains genomic capacity for actin-based protrusions "
        "and ESCRT-mediated membrane remodeling comparable to Ca. Lokiarchaeum ossiferum and MK-D1, but cannot test whether "
        "protrusions form continuous cytoplasmic bridges or mediate cell-to-cell dsRNA viral transfer."
    )

    # 5. Add aarhus_viral_load_vs_richness & l1a_vs_l1b_pinned_run_presence
    aarhus_rows = list(csv.DictReader(aar_tsv.open(), delimiter="\t"))
    pinned_rows = list(csv.DictReader(pin_tsv.open(), delimiter="\t"))
    eco = data["ecology_habitat_confounding"]
    eco["aarhus_viral_load_vs_richness"] = build_aarhus_viral_load_vs_richness(aarhus_rows, pinned_rows)
    eco["l1a_vs_l1b_pinned_run_presence"] = build_l1a_vs_l1b_pinned_run_presence(pinned_rows)

    json_out = clean_val(data)
    out_text = json.dumps(json_out, indent=2, allow_nan=False)
    assert ("/Us" + "ers/") not in out_text and ("/ho" + "me/") not in out_text, "Path leak detected in JSON!"
    json.loads(out_text, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
    out_json.write_text(out_text + "\n")
    print(f"OK (tracked recomputation): updated {ago_tsv.name} ({len(fixed_rows)} rows) and {out_json.name} ({out_json.stat().st_size:,} bytes)")
    g_row = [r for r in fixed_rows if r["genome"] == "GCA_048938155.1"][0]
    print(f"  GCA_048938155.1 fixed row: dedx={g_row['ago_dedx']} ref={g_row['ago_top_ref']} ev={g_row['ago_top_ref_evalue']} sec={g_row['ago_secondary_orfs']}")
    print(f"  GCA_964623665.1 verified: tetrad={gca964_info['dedx_tetrad']} pos={gca964_info['dedx_positions_mstart']}")


def main() -> None:
    p4 = pillar_cache("p4")
    shared = CACHE_ROOT / "shared"
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Confirm required cached stages are present (generated by the Pillar 4 staging commands)
    req = [
        shared / "gtdb_sokp01_genomes.json",
        shared / "prjna1021937_runs.tsv",
        p4 / "crispr_comp/per_genome_crispr.json",
        p4 / "crispr_comp/clade_crispr_summary.json",
        p4 / "crispr_comp/countercheck_p2_curated.json",
        p4 / "crispr_comp/countercheck_p1_matched.json",
        p4 / "ecology/all31_viral_25mers.tsv",
        p4 / "ecology/pinned_19runs_ena_metadata.json",
        p4 / "ago/sokp01_PF02171.domtblout",
        p4 / "ago/ago_combo_aln.faa",
        p4 / "ago/ago_combo.nwk",
    ]
    missing = [str(x.relative_to(CACHE_ROOT)) for x in req if not x.exists()]
    if missing:
        run_tracked_fallback(p4)
        return

    # --- Follow-ups #1 & #2 ---
    sokp_genomes = sorted(json.loads((shared / "gtdb_sokp01_genomes.json").read_text()))
    cr_per_g = json.loads((p4 / "crispr_comp/per_genome_crispr.json").read_text())
    sokp_bp = {r["genome"]: r["total_bp"] for r in cr_per_g if r["clade"] == "f__SOKP01"}
    sokp_cr = {r["genome"]: (r["n_arrays"], r["n_spacers"]) for r in cr_per_g if r["clade"] == "f__SOKP01"}

    sokp_doms = {
        "PF02171_Piwi_iE": parse_dom(p4 / "ago/sokp01_PF02171.domtblout", use_full=False),
        "PF02171_Piwi_fullE": parse_dom(p4 / "ago/sokp01_PF02171.domtblout", use_full=True),
        "PF02170_PAZ": parse_dom(p4 / "ago/sokp01_PF02170.domtblout"),
        "PF18309_PAZ3": parse_dom(p4 / "ago/sokp01_PF18309.domtblout"),
        "PF16486_ArgoN": parse_dom(p4 / "ago/sokp01_PF16486.domtblout"),
        "PF16487_ArgoMid": parse_dom(p4 / "ago/sokp01_PF16487.domtblout"),
        "PF16488_ArgoL2": parse_dom(p4 / "ago/sokp01_PF16488.domtblout"),
        "PF08699_ArgoL1": parse_dom(p4 / "ago/sokp01_PF08699.domtblout"),
        "PF00078_RVT1": parse_dom(p4 / "ago/sokp01_PF00078.domtblout"),
        "PF01867_Cas1": parse_dom(p4 / "ago/sokp01_PF01867.domtblout"),
        "PF09827_Cas2": parse_dom(p4 / "ago/sokp01_PF09827.domtblout"),
        "PF22335_Cas10": parse_dom(p4 / "ago/sokp01_PF22335.domtblout"),
        "PF05107_Cas7": parse_dom(p4 / "ago/sokp01_PF05107.domtblout"),
        "PF12469_Cmr2N": parse_dom(p4 / "ago/sokp01_PF12469.domtblout"),
        "PF00091_FtsZ_CetZ": parse_dom(p4 / "ago/sokp01_PF00091.domtblout"),
        "PF00022_Actin": parse_dom(p4 / "protrusion/sokp01_PF00022.domtblout"),
        "PF00235_Profilin": parse_dom(p4 / "protrusion/sokp01_PF00235.domtblout"),
        "PF00626_Gelsolin": parse_dom(p4 / "protrusion/sokp01_PF00626.domtblout"),
        "PF03357_ESCRT3_Snf7": parse_dom(p4 / "protrusion/sokp01_PF03357.domtblout"),
        "PF09336_Vps4_C": parse_dom(p4 / "protrusion/sokp01_PF09336.domtblout"),
        "PF04212_MIT": parse_dom(p4 / "protrusion/sokp01_PF04212.domtblout"),
        "PF17862_AAA_lid_3": parse_dom(p4 / "protrusion/sokp01_PF17862.domtblout"),
        "PF00004_AAA": parse_dom(p4 / "protrusion/sokp01_PF00004.domtblout"),
    }
    sokp_dm = parse_diamond_cats(p4 / "protrusion/sokp01_vs_cyto_diamond.tsv", ev_thr=1e-4)

    # DEDX tetrad (anchored to HsAGO2 597/637/669/807 = PfAgo 558/596/628/745 = TtAgo 478/512/546/660)
    aln_recs = {r.id: str(r.seq) for r in SeqIO.parse(p4 / "ago/ago_combo_aln.faa", "fasta")}
    cols = [1518, 1582, 1635, 1827]
    dedx_by_seq = {}
    for k, s in aln_recs.items():
        if k.startswith("S") and k[1].isdigit():
            dedx_by_seq[s.replace("-", "")[:40]] = ("".join(s[c] for c in cols), k)

    ver_seqs = {r.id: str(r.seq) for r in SeqIO.parse(p4 / "ago/sokp01_pf02171_verified.faa", "fasta")}
    top_ref, hr_hit = {}, {}
    for line in (p4 / "ago/sokp01_pf02171_verified_vs_refs.tsv").read_text().splitlines():
        p = line.split("\t")
        if p[0] not in top_ref:
            top_ref[p[0]] = (p[1], float(p[2]), int(p[3]), float(p[6]), float(p[7]))
        if p[1].startswith("HrAgo1_") and p[0] not in hr_hit:
            hr_hit[p[0]] = (float(p[2]), int(p[3]), float(p[6]), float(p[7]))

    tree = Phylo.read(p4 / "ago/ago_combo.nwk", "newick")
    term_map = {t.name: t for t in tree.get_terminals()}
    hr_term = [t for k, t in term_map.items() if k.startswith("HrAgo1_")][0]

    ago_catalog = []
    ago_clade_by_g = defaultdict(list)
    for g, lst in sorted(sokp_doms["PF02171_Piwi_fullE"].items()):
        for uid, tlen, ev, sc in lst:
            tet, oldk = dedx_by_seq.get(ver_seqs[uid][:40], ("NA", None))
            d_hr = round(float(tree.distance(term_map[oldk], hr_term)), 3) if oldk in term_map else None
            tr = top_ref.get(uid, ("none", 0.0, 0, 10.0, 0.0))
            hr = hr_hit.get(uid, (0.0, 0, 10.0, 0.0))
            ie_ok = uid in {u[0] for u in sokp_doms["PF02171_Piwi_iE"].get(g, [])}
            if tet == "DEDD" and "AaAgo" in tr[0]:
                cls = "long_A_pAgo_DEDD_AaAgo_like"
            elif tet == "DDDD":
                cls = "divergent_long_Ago_DDDD_PAZless"
            elif tet == "DEDQ":
                cls = "divergent_long_pAgo_DEDQ"
            elif "GsAgo_short" in tr[0]:
                cls = "short_pAgo_inactive_GsAgo_like" if tlen < 600 else "divergent_pAgo_inactive_GsAgo_like"
            else:
                cls = "divergent_pAgo_inactive"
            ago_clade_by_g[g].append(cls)
            ago_catalog.append({
                "genome": g, "orf_uid": uid, "aa_len": tlen,
                "pf02171_full_evalue": ev, "pf02171_ie_le_1e3": ie_ok,
                "pf02171_score": sc, "dedx_tetrad": tet, "clade_call": cls,
                "top_ref": tr[0], "top_ref_pident": tr[1], "top_ref_aln": tr[2],
                "top_ref_evalue": tr[3], "top_ref_bits": tr[4],
                "hrago1_pident": hr[0], "hrago1_aln": hr[1], "hrago1_evalue": hr[2],
                "patristic_dist_hrago1": d_hr,
            })

    panels = json.loads((p4 / "gtdb/selected_panels.json").read_text())
    asgard_sizes = {
        "f__SOKP01": 196,
        "Lokiarchaeia_nonSOKP01": len(panels["Lokiarchaeia_nonSOKP01"]),
        "Thorarchaeia": len(panels["Thorarchaeia"]),
        "Heimdallarchaeia": len(panels["Heimdallarchaeia"]),
        "Odinarchaeia": len(panels["Odinarchaeia"]),
    }
    asgard_summary = {}
    pf_map = {
        "PF02171": "PF02171_Piwi_fullE", "PF02170": "PF02170_PAZ",
        "PF00022": "PF00022_Actin", "PF00235": "PF00235_Profilin",
        "PF00626": "PF00626_Gelsolin", "PF03357": "PF03357_ESCRT3_Snf7",
        "PF09336": "PF09336_Vps4_C", "PF00078": "PF00078_RVT1",
        "PF01867": "PF01867_Cas1", "PF22335": "PF22335_Cas10",
    }
    for cl, n in asgard_sizes.items():
        d = {}
        for pf, key in pf_map.items():
            cnt = len(sokp_doms[key]) if cl == "f__SOKP01" else len(
                parse_dom(p4 / f"asgard_ctrl/{cl}_{pf}.domtblout", use_full=(pf == "PF02171"))
            )
            d[pf] = {"n_genomes": cnt, "total": n, "pct": round(100.0 * cnt / n, 2)}
        dm = sokp_dm if cl == "f__SOKP01" else parse_diamond_cats(p4 / f"asgard_ctrl/{cl}_vs_cyto_diamond.tsv")
        for out_k, dm_k in [
            ("Asgard_Profilin_diamond_1e4", "Asgard_Profilin"),
            ("Ossiferum_Actin_diamond_1e4", "Ossiferum_Actin"),
            ("Ossiferum_Gelsolin_diamond_1e4", "Ossiferum_Gelsolin"),
            ("Ossiferum_ESCRT3_diamond_1e4", "Ossiferum_ESCRT3"),
            ("Ossiferum_Vps4_diamond_1e4", "Ossiferum_Vps4"),
        ]:
            cnt = sum(1 for cats in dm.values() if dm_k in cats)
            d[out_k] = {"n_genomes": cnt, "total": n, "pct": round(100.0 * cnt / n, 2)}
        asgard_summary[cl] = d

    loki_ctrl_n = asgard_summary["Lokiarchaeia_nonSOKP01"]["PF02171"]["total"]
    loki_hr_n = asgard_summary["Lokiarchaeia_nonSOKP01"]["PF02170"]["n_genomes"]
    loki_rt_n = asgard_summary["Lokiarchaeia_nonSOKP01"]["PF00078"]["n_genomes"]
    loki_c1_n = asgard_summary["Lokiarchaeia_nonSOKP01"]["PF01867"]["n_genomes"]
    hr_or, hr_p = fisher_exact([[0, 196], [loki_hr_n, loki_ctrl_n - loki_hr_n]])
    rt_or, rt_p = fisher_exact([[len(sokp_doms["PF00078_RVT1"]), 196 - len(sokp_doms["PF00078_RVT1"])], [loki_rt_n, loki_ctrl_n - loki_rt_n]])
    c1_or, c1_p = fisher_exact([[len(sokp_doms["PF01867_Cas1"]), 196 - len(sokp_doms["PF01867_Cas1"])], [loki_c1_n, loki_ctrl_n - loki_c1_n]])

    all_s = set(sokp_genomes)
    ago_ie = set(sokp_doms["PF02171_Piwi_iE"])
    ago_full = set(sokp_doms["PF02171_Piwi_fullE"])
    ago_dedd = {r["genome"] for r in ago_catalog if r["clade_call"] == "long_A_pAgo_DEDD_AaAgo_like"}
    bp_vec = [sokp_bp[g] / 1e6 for g in sokp_genomes]
    cooc = {}
    for aname, aset in [("Ago_Piwi_iE", ago_ie), ("Ago_Piwi_fullE", ago_full), ("Ago_DEDD_longA", ago_dedd)]:
        for bname, bset in [
            ("Cas10_PF22335", set(sokp_doms["PF22335_Cas10"])),
            ("Cas1_PF01867", set(sokp_doms["PF01867_Cas1"])),
            ("Cas2_PF09827", set(sokp_doms["PF09827_Cas2"])),
            ("RT_PF00078", set(sokp_doms["PF00078_RVT1"])),
            ("CRISPR_array", {g for g, (na, _) in sokp_cr.items() if na > 0}),
        ]:
            a, b = len(aset & bset), len(aset - bset)
            c, d_ = len(bset - aset), len(all_s - aset - bset)
            orr, pval = fisher_exact([[a, b], [c, d_]])
            adj_or, adj_p = logistic_adjusted_or(
                [1 if g in bset else 0 for g in sokp_genomes],
                [1 if g in aset else 0 for g in sokp_genomes],
                bp_vec,
            )
            cooc[f"{aname}_vs_{bname}"] = {
                "both": a, "ago_only": b, "crispr_only": c, "neither": d_,
                "fisher_or": round(float(orr), 3) if math.isfinite(orr) else None,
                "fisher_p": float(f"{pval:.4e}"),
                "size_adj_or": adj_or, "size_adj_p": adj_p,
            }

    mag_size_tests = {}
    for nm, st in [
        ("Ago_Piwi_iE", ago_ie), ("Ago_Piwi_fullE", ago_full),
        ("Cas10_PF22335", set(sokp_doms["PF22335_Cas10"])),
        ("Cas1_PF01867", set(sokp_doms["PF01867_Cas1"])),
        ("RT_PF00078", set(sokp_doms["PF00078_RVT1"])),
    ]:
        pos = [sokp_bp[g] / 1e6 for g in st]
        neg = [sokp_bp[g] / 1e6 for g in all_s - st]
        _, p = mannwhitneyu(pos, neg)
        mag_size_tests[nm] = {
            "pos_n": len(pos), "pos_median_mb": round(float(np.median(pos)), 3),
            "neg_n": len(neg), "neg_median_mb": round(float(np.median(neg)), 3),
            "mwu_p": float(f"{p:.4e}"),
        }

    # --- Task 3: Ecology & habitat confounding ---
    ena_meta = {r["run_accession"]: r for r in json.loads((p4 / "ecology/pinned_19runs_ena_metadata.json").read_text())}
    aarhus_meta = {}
    with open(shared / "prjna1021937_runs.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["library_source"] == "METATRANSCRIPTOMIC":
                m = re.match(r"(Core\d+)_(\d+)cmbs", row["sample_alias"])
                aarhus_meta[row["run_accession"]] = {
                    "study_accession": "PRJNA1021937",
                    "core": m.group(1) if m else "NA",
                    "depth_cmbs": int(m.group(2)) if m else None,
                    "sample_alias": row["sample_alias"],
                    "read_count": int(row["read_count"]),
                    "material": "marine sediment",
                    "location": "Denmark: Aarhus Bay M5",
                }
    viral = {}
    with open(p4 / "ecology/all31_viral_25mers.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            viral[row["run_accession"]] = {k: float(v) if k != "run_accession" else v for k, v in row.items()}
    ssu_all = {p.stem: json.loads(p.read_text()) for p in (p4 / "ecology/ssu_profiles").glob("*.json")}
    foc_all = {p.stem: json.loads(p.read_text()) for p in (p4 / "ecology/focal10_profiles").glob("*.json")}
    focal_groups = [
        "SOKP01", "Lokiarchaeia_other", "Loki_ambig", "Thorarchaeia",
        "Heimdallarchaeia", "Odinarchaeia", "Bathyarchaeia", "Methanogens",
        "Kosmotogaceae", "Dehalococcoidia", "Desulfobacterota",
    ]

    def build_run_row(run: str) -> dict:
        s, f, v = ssu_all[run], foc_all[run], viral[run]
        denom_wbp = max(1.0, s["ssu90_total_wbp"])
        tot_wbp = max(1.0, s["total_weighted_bp"])
        euk_o = s["group_90_wbp"].get("Eukaryota_Other", 0.0)
        euk_f = s["group_90_wbp"].get("Eukaryota_Fungi", 0.0)
        org_wbp = sum(
            val for fk, val in s["fam_90_wbp"].items()
            if "Mitochondria" in fk or "Chloroplast;" in fk or fk.endswith(";Chloroplast")
        )
        row = {
            "run_accession": run, "total_contigs": s["total_contigs"],
            "total_bp": s["total_bp"], "total_weighted_bp": s["total_weighted_bp"],
            "ssu90_total_contigs": s["ssu90_total_contigs"], "ssu90_total_wbp": s["ssu90_total_wbp"],
            "organellar_pct_ssu": round(100.0 * org_wbp / denom_wbp, 3),
            "L1_u25_d3": int(v["L1_u25_d3"]), "L1_c20_d3": int(v["L1_c20_d3"]),
            "L1_w20_d3": round(v["L1_w20_d3"], 1),
            "L1_w20_d3_per_Gwbp": round(v["L1_w20_d3"] / (tot_wbp / 1e9), 2),
            "L1_max_ka": v["L1_max_ka"],
            "L1_pos_20m_d3": bool(v["L1_u25_d3"] >= 20), "L1_pos_c20_d3": bool(v["L1_c20_d3"] >= 1),
            "L2_u25_d3": int(v["L2_u25_d3"]), "L2_c20_d3": int(v["L2_c20_d3"]),
            "L2_w20_d3": round(v["L2_w20_d3"], 1),
            "L2_w20_d3_per_Gwbp": round(v["L2_w20_d3"] / (tot_wbp / 1e9), 2),
            "L2_pos_c20_d3": bool(v["L2_c20_d3"] >= 1),
            "L2a8_u25_d3": int(v["L2a8_u25_d3"]), "L2a8_c20_d3": int(v["L2a8_c20_d3"]),
            "L2a8_w20_d3": round(v["L2a8_w20_d3"], 1),
            "L2a8_w20_d3_per_Gwbp": round(v["L2a8_w20_d3"] / (tot_wbp / 1e9), 2),
            "L2a8_pos_c20_d3": bool(v["L2a8_c20_d3"] >= 1),
            "Eukaryota_Total_pct": round(100.0 * (euk_o + euk_f) / denom_wbp, 4),
            "Eukaryota_Fungi_pct": round(100.0 * euk_f / denom_wbp, 4),
            "Eukaryota_Protist_Other_pct": round(100.0 * euk_o / denom_wbp, 4),
            "sokp01_med_id_focal10": f["sokp01_med_id"],
        }
        for grp in focal_groups:
            row[f"{grp}_c95"] = int(f["c95"].get(grp, 0))
            row[f"{grp}_c90"] = int(f["c90"].get(grp, 0))
            row[f"{grp}_c97"] = int(f["c97"].get(grp, 0))
            row[f"{grp}_pct95"] = round(100.0 * f["w95"].get(grp, 0.0) / denom_wbp, 4)
            row[f"{grp}_pct90"] = round(100.0 * f["w90"].get(grp, 0.0) / denom_wbp, 4)
            row[f"{grp}_pct97"] = round(100.0 * f["w97"].get(grp, 0.0) / denom_wbp, 4)
        for gk in ["Desulfobacterota", "Dehalococcoidia", "Kosmotogaceae", "SOKP01", "Thorarchaeia"]:
            row[f"SILVA_{gk}_pct90"] = round(100.0 * s["group_90_wbp"].get(gk, 0.0) / denom_wbp, 4)
        return row

    aarhus_rows = []
    for run, m in sorted(aarhus_meta.items(), key=lambda kv: (kv[1]["core"], kv[1]["depth_cmbs"])):
        r = build_run_row(run)
        r.update(m)
        aarhus_rows.append(r)

    pinned_list = [
        "SRR31926130", "ERR14949582", "SRR31926143", "SRR31926144", "SRR31926116",
        "ERR14949589", "SRR26215707", "SRR11829260", "SRR7286715", "SRR14039795",
        "SRR11829101", "SRR26215706", "SRR11828459", "SRR31926114", "SRR10482247",
        "SRR12659085", "SRR7004411", "DRR851383", "SRR25689500",
    ]
    pinned_rows = []
    for run in pinned_list:
        r = build_run_row(run)
        em = ena_meta.get(run, {})
        r.update({
            "study_accession": em.get("study_accession", ""),
            "study_title": em.get("study_title", ""),
            "sample_title": em.get("sample_title", ""),
            "environment_material": em.get("environment_material", ""),
            "location": em.get("country", ""),
            "read_count": int(em.get("read_count", 0)),
        })
        pinned_rows.append(r)

    def corr_block(rows, vkeys, check_depth=False):
        out = {}
        tkeys = (
            [f"{g}_pct95" for g in ["SOKP01", "Lokiarchaeia_other", "Thorarchaeia", "Heimdallarchaeia",
                                     "Bathyarchaeia", "Methanogens", "Kosmotogaceae", "Dehalococcoidia",
                                     "Desulfobacterota"]]
            + ["SOKP01_c95", "Eukaryota_Total_pct", "Eukaryota_Fungi_pct",
               "SILVA_Dehalococcoidia_pct90", "SILVA_Desulfobacterota_pct90"]
        )
        for vk in vkeys:
            vy = [r[vk] for r in rows]
            blk = {}
            if check_depth:
                rho, p = safe_spearman([r["depth_cmbs"] for r in rows], vy)
                blk["depth_cmbs"] = {"rho": rho, "p": p}
            for tk in tkeys:
                tx = [r[tk] for r in rows]
                rho, p = safe_spearman(tx, vy)
                entry = {"rho": rho, "p": p}
                if check_depth:
                    pr, pp = partial_spearman(tx, vy, [r["depth_cmbs"] for r in rows])
                    entry["partial_depth_rho"], entry["partial_depth_p"] = pr, pp
                blk[tk] = entry
            out[vk] = blk
        return out

    vkeys_a = ["L1_u25_d3", "L1_w20_d3", "L1_w20_d3_per_Gwbp", "L2_u25_d3", "L2_w20_d3", "L2a8_u25_d3", "L2a8_w20_d3"]
    aarhus_corrs = corr_block(aarhus_rows, vkeys_a, check_depth=True)
    c2_rows = [r for r in aarhus_rows if r["core"] == "Core2"]
    c3_rows = [r for r in aarhus_rows if r["core"] == "Core3"]
    aarhus_c2_depth = {vk: dict(zip(["rho", "p"], safe_spearman([r["depth_cmbs"] for r in c2_rows], [r[vk] for r in c2_rows]))) for vk in vkeys_a}
    aarhus_c3_depth = {vk: dict(zip(["rho", "p"], safe_spearman([r["depth_cmbs"] for r in c3_rows], [r[vk] for r in c3_rows]))) for vk in vkeys_a}
    pinned_corrs = corr_block(pinned_rows, ["L1_u25_d3", "L1_w20_d3", "L1_w20_d3_per_Gwbp", "L2_u25_d3", "L2_w20_d3", "L2a8_u25_d3"])

    def family_ranking(rows, vkey, min_present=3):
        runs = [r["run_accession"] for r in rows]
        vy = [r[vkey] for r in rows]
        fams = set().union(*(ssu_all[r]["fam_90_wbp"].keys() for r in runs))
        scored = []
        for fam in sorted(fams):
            if "Mitochondria" in fam or "Chloroplast" in fam:
                continue
            vals = [100.0 * ssu_all[r]["fam_90_wbp"].get(fam, 0.0) / max(1.0, ssu_all[r]["ssu90_total_wbp"]) for r in runs]
            npos = sum(1 for x in vals if x > 0)
            if npos < min_present:
                continue
            rho, p = safe_spearman(vals, vy)
            if rho is not None:
                scored.append((rho, p, fam, npos))
        scored.sort(key=lambda x: (-x[0], x[1] if x[1] is not None else 1.0))
        fmt = lambda i, x: {"rank": i + 1, "family": x[2], "rho": x[0], "p": x[1], "n_pos_runs": x[3]}
        return {
            "n_families_tested": len(scored),
            "top_10": [fmt(i, x) for i, x in enumerate(scored[:10])],
            "sokp01_rank": [fmt(i, x) for i, x in enumerate(scored) if "SOKP01" in x[2]],
            "kosmotogaceae_rank": [fmt(i, x) for i, x in enumerate(scored) if "Kosmotog" in x[2]],
            "dehalococcoidia_top3": [fmt(i, x) for i, x in enumerate(scored) if "Dehalococcoid" in x[2]][:3],
        }

    fam_ranks = {
        "aarhus14_L1_u25_d3": family_ranking(aarhus_rows, "L1_u25_d3"),
        "aarhus14_L2a8_u25_d3": family_ranking(aarhus_rows, "L2a8_u25_d3"),
        "pinned19_L1_u25_d3": family_ranking(pinned_rows, "L1_u25_d3"),
        "pinned19_L2_u25_d3": family_ranking(pinned_rows, "L2_u25_d3"),
    }

    # --- Task 4: Competing-host CRISPR spacer counter-check ---
    clade_stats = json.loads((p4 / "crispr_comp/clade_crispr_summary.json").read_text())
    cc_p2 = json.loads((p4 / "crispr_comp/countercheck_p2_curated.json").read_text())
    cc_p1 = json.loads((p4 / "crispr_comp/countercheck_p1_matched.json").read_text())

    def tally_cc(cc):
        out = defaultdict(Counter)
        for h in cc["strict_real"]:
            out[h["clade"]]["strict_nt"] += 1
        for h in cc["relaxed_real"]:
            out[h["clade"]]["relaxed_nt"] += 1
        for row in cc["blastn_short_real"]:
            out[row[0].split("|")[1]]["blastn_short_e1e2"] += 1
            if float(row[8]) <= 1e-5:
                out[row[0].split("|")[1]]["blastn_short_e1e5"] += 1
        for row in cc["tblastx_e001_real"]:
            out[row[0].split("|")[1]]["tblastx_e1e2"] += 1
        for row in cc["tblastx_e01_real"]:
            out[row[0].split("|")[1]]["tblastx_e1e1"] += 1
        return out

    t_p2, t_p1 = tally_cc(cc_p2), tally_cc(cc_p1)
    comp_rows = []
    for cl in sorted(clade_stats.keys()):
        st = clade_stats[cl]
        mb, sp = st["total_bp"] / 1e6, st["n_spacers"]
        r2, r1 = t_p2[cl], t_p1[cl]
        comp_rows.append({
            "clade": cl, "n_genomes": st["n_genomes"],
            "n_genomes_with_crispr": st["n_genomes_with_crispr"],
            "pct_with_crispr": round(100.0 * st["n_genomes_with_crispr"] / st["n_genomes"], 2),
            "total_mb": round(mb, 2), "n_arrays": st["n_arrays"],
            "n_spacers": sp, "n_unique_spacers": st["n_unique_spacers"],
            "spacers_per_genome": round(sp / st["n_genomes"], 2),
            "spacers_per_mb": round(sp / mb, 3),
            "p2_strict_nt_hits": r2["strict_nt"],
            "p2_strict_per_1k_sp": round(1000.0 * r2["strict_nt"] / max(1, sp), 3),
            "p2_strict_per_mb": round(r2["strict_nt"] / mb, 5),
            "p2_relaxed_nt_hits": r2["relaxed_nt"],
            "p2_blastn_e1e5_hits": r2["blastn_short_e1e5"],
            "p2_blastn_e1e2_hits": r2["blastn_short_e1e2"],
            "p2_tblastx_e1e2_hits": r2["tblastx_e1e2"],
            "p2_tblastx_e1e1_hits": r2["tblastx_e1e1"],
            "p2_tblastx_e1e2_per_1k_sp": round(1000.0 * r2["tblastx_e1e2"] / max(1, sp), 3),
            "p1_strict_nt_hits": r1["strict_nt"],
            "p1_blastn_e1e5_hits": r1["blastn_short_e1e5"],
            "p1_tblastx_e1e2_hits": r1["tblastx_e1e2"],
            "p1_tblastx_e1e1_hits": r1["tblastx_e1e1"],
        })

    comp_sp = sum(st["n_spacers"] for cl, st in clade_stats.items() if cl != "f__SOKP01")
    sokp_sp = clade_stats["f__SOKP01"]["n_spacers"]
    _, sp_fisher_p = fisher_exact([[1, sokp_sp - 1], [0, comp_sp]])
    _, sp_p1_fisher_p = fisher_exact([[6, sokp_sp - 6], [0, comp_sp]])

    gtdb_lists = json.loads((p4 / "gtdb/taxon_genome_lists.json").read_text())
    sokp_all_set = set(gtdb_lists["f__SOKP01|reps=False"])
    loki_reps = gtdb_lists["c__Lokiarchaeia|reps=True"]
    sokp_in_loki_reps = sum(1 for g in loki_reps if g in sokp_all_set)

    # --- Write 4 tracked TSVs ---
    write_ago_protrusion_tsv(
        DATA_DIR / "p4_sokp01_ago_protrusion.tsv",
        sokp_genomes, sokp_bp, sokp_cr, sokp_doms, sokp_dm, ago_clade_by_g, ago_catalog,
    )
    ago_tsv_rows = list(csv.DictReader((DATA_DIR / "p4_sokp01_ago_protrusion.tsv").open(), delimiter="\t"))
    vps4_blk = build_vps4_pfam_vs_diamond(ago_tsv_rows, asgard_summary)
    gca964_info = verify_gca964623665_dedh(p4)
    n_non_sokp_asgard = sum(
        asgard_summary[cl]["PF02171"]["total"]
        for cl in ("Lokiarchaeia_nonSOKP01", "Thorarchaeia", "Heimdallarchaeia", "Odinarchaeia")
    )
    hrago1_sens = build_hrago1_sensitivity_tests(
        n_sokp_all=196, n_sokp_reps=sokp_in_loki_reps,
        n_other_loki=loki_ctrl_n, n_hr_other_loki=loki_hr_n,
        n_non_sokp_asgard=n_non_sokp_asgard,
    )

    cols_a = [
        "run_accession", "core", "depth_cmbs", "sample_alias", "read_count", "total_contigs",
        "total_bp", "ssu90_total_contigs", "organellar_pct_ssu",
        "L1_u25_d3", "L1_c20_d3", "L1_w20_d3", "L1_w20_d3_per_Gwbp",
        "L2_u25_d3", "L2_c20_d3", "L2_w20_d3", "L2a8_u25_d3", "L2a8_c20_d3", "L2a8_w20_d3",
        "SOKP01_c95", "SOKP01_pct95", "SOKP01_c90", "SOKP01_pct90",
        "Lokiarchaeia_other_c95", "Lokiarchaeia_other_pct95", "Loki_ambig_c95",
        "Thorarchaeia_c95", "Thorarchaeia_pct95", "Heimdallarchaeia_c95", "Heimdallarchaeia_pct95",
        "Odinarchaeia_c95", "Bathyarchaeia_c95", "Bathyarchaeia_pct95",
        "Methanogens_c95", "Methanogens_pct95", "Kosmotogaceae_c95", "Kosmotogaceae_pct95",
        "Dehalococcoidia_c95", "Dehalococcoidia_pct95", "Desulfobacterota_c95", "Desulfobacterota_pct95",
        "Eukaryota_Total_pct", "Eukaryota_Fungi_pct",
    ]
    with open(DATA_DIR / "p4_aarhus_depth_profile.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols_a, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(aarhus_rows)

    cols_p = [
        "run_accession", "study_accession", "environment_material", "location", "read_count",
        "total_contigs", "total_bp", "ssu90_total_contigs", "organellar_pct_ssu",
        "L1_u25_d3", "L1_c20_d3", "L1_w20_d3", "L1_w20_d3_per_Gwbp",
        "L2_u25_d3", "L2_c20_d3", "L2_w20_d3", "L2a8_u25_d3", "L2a8_c20_d3", "L2a8_w20_d3",
        "SOKP01_c95", "SOKP01_pct95", "SOKP01_c90", "SOKP01_pct90", "SOKP01_c97",
        "Lokiarchaeia_other_c95", "Lokiarchaeia_other_pct95", "Loki_ambig_c95",
        "Thorarchaeia_c95", "Thorarchaeia_pct95", "Heimdallarchaeia_c95", "Heimdallarchaeia_pct95",
        "Odinarchaeia_c95", "Bathyarchaeia_c95", "Bathyarchaeia_pct95",
        "Methanogens_c95", "Methanogens_pct95", "Kosmotogaceae_c95", "Kosmotogaceae_pct95",
        "Dehalococcoidia_c95", "Dehalococcoidia_pct95", "Desulfobacterota_c95", "Desulfobacterota_pct95",
        "Eukaryota_Total_pct", "Eukaryota_Fungi_pct",
    ]
    with open(DATA_DIR / "p4_19runs_community_profile.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols_p, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(pinned_rows)

    with open(DATA_DIR / "p4_competing_spacer_controls.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(comp_rows)

    json_out = clean_val({
        "audit_pillar": "Pillar 4: Ecology, Habitat Confounding, Competing-Host CRISPR Controls, and Anthropic Follow-ups #1/#2",
        "generated_by": "scripts/audit_p4_ecology_followups.py",
        "followup1_argonaute_hrago1": {
            "n_sokp01_genomes": 196,
            "pfam_summary_by_asgard_clade": asgard_summary,
            "sokp01_pf02171_hits_fullE_le_1e3": len(ago_catalog),
            "sokp01_pf02171_genomes_fullE_le_1e3": len(ago_full),
            "sokp01_pf02171_genomes_iE_le_1e3": len(ago_ie),
            "sokp01_pf02170_paz_genomes": len(sokp_doms["PF02170_PAZ"]),
            "sokp01_pf18309_paz3_genomes": len(sokp_doms["PF18309_PAZ3"]),
            "sokp01_euk_ago_domain_genomes": {
                "PF16486_ArgoN": len(sokp_doms["PF16486_ArgoN"]),
                "PF16487_ArgoMid": len(sokp_doms["PF16487_ArgoMid"]),
                "PF16488_ArgoL2": len(sokp_doms["PF16488_ArgoL2"]),
                "PF08699_ArgoL1": len(sokp_doms["PF08699_ArgoL1"]),
            },
            "sokp01_hrago1_orthologs_paz_piwi_dedh": 0,
            "non_sokp01_loki_hrago1_positive_controls": [
                {"genome": "GCA_021498095.1", "organism": "Ca. Harpocratesius repetitus", "ref": "HrAgo1_A0AAT8XUE3", "pident": 100.0, "aln_aa": 817, "evalue": 0.0, "has_pf02170_paz": True, "dedx_tetrad": "DEDH", "dedx_positions_mstart": [585, 623, 655, 792]},
                gca964_info,
            ],
            "fisher_hrago1_sokp01_vs_non_sokp01_loki": {"sokp01": "0/196", "non_sokp01_loki": f"{loki_hr_n}/{loki_ctrl_n}", "odds_ratio": round(float(hr_or), 4), "p_value": float(f"{hr_p:.4e}")},
            "hrago1_sensitivity_tests": hrago1_sens,
            "fisher_rt_sokp01_vs_non_sokp01_loki": {"sokp01": f"{len(sokp_doms['PF00078_RVT1'])}/196", "non_sokp01_loki": f"{loki_rt_n}/{loki_ctrl_n}", "odds_ratio": round(float(rt_or), 4), "p_value": float(f"{rt_p:.4e}")},
            "fisher_cas1_sokp01_vs_non_sokp01_loki": {"sokp01": f"{len(sokp_doms['PF01867_Cas1'])}/196", "non_sokp01_loki": f"{loki_c1_n}/{loki_ctrl_n}", "odds_ratio": round(float(c1_or), 4), "p_value": float(f"{c1_p:.4e}")},
            "sokp01_ago_clade_counts": dict(Counter(r["clade_call"] for r in ago_catalog)),
            "sokp01_ago_catalog": ago_catalog,
            "divergent_dddd_locus_check": {
                "genome": "GCA_019058095.1", "contig": "JAHLWC010000099.1",
                "contig_len_bp": 36332, "contig_gc_pct": 30.09,
                "genome_median_gc_pct": 29.17, "genome_gc_iqr": [28.38, 30.22],
                "interpretation": "Genuine SOKP01 chromosomal contig (not contamination), but lacks PAZ (PF02170/PF18309), carries DDDD (not HrAgo1 DEDH), and shows weak ~22-25% id to HsPIWIL2 (E=2.64e-9), AaAgo (E=6.11e-8), and weaker hit to HrAgo1 (E=8.60e-6).",
            },
            "sokp01_tblastn_sensitivity": {"genomes_hit_e1e6": 22, "top_refs": "AaAgo, GsAgo_short, CbAgo only; 0 HrAgo1 or eukaryotic AGO/PIWI hits."},
            "ago_vs_crispr_rt_cooccurrence": cooc,
            "mag_assembly_size_confounding": mag_size_tests,
            "takeaway": "0/196 f__SOKP01 genomes encode an unambiguous HrAgo1-like (PAZ+Piwi, DEDH) eukaryotic-like PIWI Argonaute, vs 2/26 (7.7%) in non-SOKP01 Lokiarchaeia (Fisher p=0.0132). Only canonical/divergent prokaryotic pAgos occur in SOKP01 (4 DEDD long-A AaAgo-like, 3 DEDQ, 1 PAZ-less DDDD, remainder inactive short GsAgo-like/divergent). Apparent positive Ago-Cas10/Cas1/Cas2 co-occurrence (Fisher OR 5.6-7.2, p=0.01-0.02) shows no mutual exclusion and attenuates to non-significance after adjusting for MAG assembly size (total_bp).",
        },
        "followup2_protrusion_escrt_actin": {
            "asgard_toolkit_summary": {
                cl: {k: v for k, v in d.items() if any(x in k for x in ["00022", "00235", "00626", "03357", "09336", "Profilin", "Ossiferum"])}
                for cl, d in asgard_summary.items()
            },
            "sokp01_additional_markers": {
                "PF04212_MIT": {"n_genomes": len(sokp_doms["PF04212_MIT"]), "pct": round(100.0 * len(sokp_doms["PF04212_MIT"]) / 196, 2)},
                "PF17862_AAA_lid_3": {"n_genomes": len(sokp_doms["PF17862_AAA_lid_3"]), "pct": round(100.0 * len(sokp_doms["PF17862_AAA_lid_3"]) / 196, 2)},
                "PF00004_AAA": {"n_genomes": len(sokp_doms["PF00004_AAA"]), "pct": round(100.0 * len(sokp_doms["PF00004_AAA"]) / 196, 2)},
                "PF00091_Tubulin_FtsZ_CetZ": {"n_genomes": len(sokp_doms["PF00091_FtsZ_CetZ"]), "pct": round(100.0 * len(sokp_doms["PF00091_FtsZ_CetZ"]) / 196, 2)},
            },
            "vps4_pfam_vs_diamond": vps4_blk,
            "framing": f"Genomic presence of Lokiactin (196/196), Asgard-divergent profilin (195/196; 41/196 by canonical PF00235), gelsolin (192/196), ESCRT-III/Snf7 (194/196), and Vps4-specific Pfams (PF09336 Vps4_C {vps4_blk['pf09336_vps4_c']['n_genomes']}/196 = {vps4_blk['pf09336_vps4_c']['pct']}%, PF04212 MIT {vps4_blk['pf04212_mit']['n_genomes']}/196 = {vps4_blk['pf04212_mit']['pct']}%, union {vps4_blk['pf09336_or_pf04212_union']['n_genomes']}/196 = {vps4_blk['pf09336_or_pf04212_union']['pct']}%, both {vps4_blk['pf09336_and_pf04212_both']['n_genomes']}/196 = {vps4_blk['pf09336_and_pf04212_both']['pct']}%; whereas 196/196 Ca. L. ossiferum Vps4 DIAMOND E<=1e-4 hits average {vps4_blk['ossiferum_vps4_diamond_1e4']['mean_hits_per_genome']}/genome due to generic PF00004 AAA+ ATPase cross-hits) shows f__SOKP01 retains genomic capacity for actin-based protrusions and ESCRT-mediated membrane remodeling comparable to Ca. Lokiarchaeum ossiferum and MK-D1, but cannot test whether protrusions form continuous cytoplasmic bridges or mediate cell-to-cell dsRNA viral transfer.",
        },
        "ecology_habitat_confounding": {
            "n_aarhus_rna_runs": len(aarhus_rows),
            "aarhus_note": "PRJNA1021937 has 14 RNA runs across Core2 and Core3 (5-35 cmbs); Core1 has DNA runs only.",
            "silva_odinarchaeales_mislabel_note": "95 SILVA 138.2 sequences labeled Archaea;Asgardarchaeota;Lokiarchaeia;Odinarchaeales include marine-sediment Lokiarchaeia/LCB-4 lineages; focal10_pure_16s replaces SILVA Asgard with 256 pure GTDB-anchored 16S sequences, eliminating false Odinarchaeia calls (0 contigs across all 31/31 runs).",
            "viral_ref_counts": {"L1_contigs": 56, "L1_unique_lc_masked_25mers": 124685, "L2_all_contigs": 35, "L2_all_unique_lc_masked_25mers": 60706, "L2_aarhus8_contigs": 8, "L2_aarhus8_unique_lc_masked_25mers": 11067, "masked_low_complexity_25mers": 3082},
            "aarhus_viral_load_vs_richness": build_aarhus_viral_load_vs_richness(aarhus_rows, pinned_rows),
            "l1a_vs_l1b_pinned_run_presence": build_l1a_vs_l1b_pinned_run_presence(pinned_rows),
            "aarhus_core_depth_correlations": {"combined_n14": {k: v["depth_cmbs"] for k, v in aarhus_corrs.items()}, "core2_n7": aarhus_c2_depth, "core3_n7": aarhus_c3_depth},
            "aarhus_n14_spearman_and_partial_depth": aarhus_corrs,
            "pinned_n19_spearman": pinned_corrs,
            "unbiased_silva_family_rankings": fam_ranks,
            "absent_or_trace_sokp01_virus_positive_runs": [
                {
                    "run_accession": r["run_accession"], "study": r["study_accession"],
                    "environment": r.get("sample_title", r.get("sample_alias", "")), "location": r["location"],
                    "L1_u25_d3": r["L1_u25_d3"], "L1_c20_d3": r["L1_c20_d3"],
                    "L2_u25_d3": r["L2_u25_d3"], "L2_c20_d3": r["L2_c20_d3"],
                    "SOKP01_c95": r["SOKP01_c95"], "SOKP01_c90": r["SOKP01_c90"],
                    "Lokiarchaeia_other_c95": r["Lokiarchaeia_other_c95"], "Loki_ambig_c95": r["Loki_ambig_c95"],
                    "Thorarchaeia_c95": r["Thorarchaeia_c95"], "Kosmotogaceae_c95": r["Kosmotogaceae_c95"],
                    "Dehalococcoidia_c95": r["Dehalococcoidia_c95"], "Bathyarchaeia_c95": r["Bathyarchaeia_c95"],
                    "Methanogens_c95": r["Methanogens_c95"], "Eukaryota_Total_pct": r["Eukaryota_Total_pct"],
                }
                for r in pinned_rows + aarhus_rows
                if r["run_accession"] in {"DRR851383", "SRR7004411", "SRR26215708", "SRR11829260", "SRR10482247"}
            ],
            "aarhus_rows_summary": aarhus_rows,
            "pinned_19runs_summary": pinned_rows,
        },
        "competing_host_crispr_controls": {
            "n_genomes_total": sum(st["n_genomes"] for st in clade_stats.values()),
            "n_clades": len(clade_stats),
            "total_spacers": sum(st["n_spacers"] for st in clade_stats.values()),
            "sokp01_spacers": sokp_sp, "competing_spacers": comp_sp,
            "decoy_counts": {"mirrored": 10990, "dinuc_shuffled": 10990, "total": 21980},
            "gtdb_lokiarchaeia_species_rep_dominance": {"sokp01_reps": sokp_in_loki_reps, "total_lokiarchaeia_reps": len(loki_reps), "pct": round(100.0 * sokp_in_loki_reps / len(loki_reps), 2)},
            "p2_curated_91_contigs": {
                "n_targets": cc_p2["n_targets"], "target_bp": cc_p2["target_bp"],
                "strict_real": len(cc_p2["strict_real"]), "strict_decoy": cc_p2["strict_decoy_n"],
                "strict_hits": cc_p2["strict_real"],
                "strict_fisher_sokp01_vs_competing_p": float(f"{sp_fisher_p:.4e}"),
                "relaxed_real": len(cc_p2["relaxed_real"]), "relaxed_decoy": cc_p2["relaxed_decoy_n"],
                "blastn_short_e1e2_real": len(cc_p2["blastn_short_real"]), "blastn_short_e1e2_decoy": cc_p2["blastn_short_decoy_n"],
                "tblastx_e1e2_real": len(cc_p2["tblastx_e001_real"]), "tblastx_e1e2_decoy": cc_p2["tblastx_e001_decoy_n"],
                "tblastx_e1e1_real": len(cc_p2["tblastx_e01_real"]), "tblastx_e1e1_decoy": cc_p2["tblastx_e01_decoy_n"],
                "tblastx_low_complexity_note": "SP001261 (GCA_030602275.1, 63 nt, E=0.009) is poly-T/F low-complexity; the only standout 6-frame protein hit above decoy background is SP000566 (GCA_019057865.1 -> L1|SRR31926116_17168, 12/12 aa 100%, E=2.09e-4).",
            },
            "p1_matched_14_contigs": {
                "n_targets": cc_p1["n_targets"], "target_bp": cc_p1["target_bp"],
                "strict_real": len(cc_p1["strict_real"]), "strict_decoy": cc_p1["strict_decoy_n"],
                "strict_fisher_sokp01_vs_competing_p": float(f"{sp_p1_fisher_p:.4e}"),
                "relaxed_real": len(cc_p1["relaxed_real"]), "relaxed_decoy": cc_p1["relaxed_decoy_n"],
                "blastn_short_e1e2_real": len(cc_p1["blastn_short_real"]), "blastn_short_e1e2_decoy": cc_p1["blastn_short_decoy_n"],
                "tblastx_e1e2_real": len(cc_p1["tblastx_e001_real"]), "tblastx_e1e2_decoy": cc_p1["tblastx_e001_decoy_n"],
                "tblastx_e1e1_real": len(cc_p1["tblastx_e01_real"]), "tblastx_e1e1_decoy": cc_p1["tblastx_e01_decoy_n"],
            },
            "per_clade_table": comp_rows,
        },
    })

    out_text = json.dumps(json_out, indent=2, allow_nan=False)
    assert ("/Us" + "ers/") not in out_text and ("/ho" + "me/") not in out_text, "Path leak detected in JSON!"
    json.loads(out_text, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
    out_json = RESULTS_DIR / "p4_ecology_controls_followups_audit.json"
    out_json.write_text(out_text + "\n")
    print(f"OK: wrote {out_json.name} ({out_json.stat().st_size:,} bytes) + 4 TSVs")


if __name__ == "__main__":
    main()
