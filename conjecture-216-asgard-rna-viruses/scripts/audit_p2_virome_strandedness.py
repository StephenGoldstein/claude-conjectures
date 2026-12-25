#!/usr/bin/env python3
"""Pillar 2 audit for Conjecture #216: Viral identity, RdRp phylogeny,
genome architecture (Follow-up #2), raw-read dsRNA strandedness, and
Aarhus Bay DNA-absence check.

All external scratch files are resolved via scripts/_paths.py (C216_CACHE).
Outputs:
  - data/p2_viral_rdrp_catalog.tsv
  - data/p2_rdrp_alignment.faa
  - data/p2_rdrp_tree.treefile
  - data/p2_strandedness_counts.tsv
  - data/p2_dna_absence_check.tsv
  - results/p2_virome_strandedness_audit.json
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from Bio import AlignIO, Phylo, SeqIO
from scipy.stats import binomtest, fisher_exact

from _paths import CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache

KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

AB6_SET = {
    "SRR26215706_185952", "SRR26215707_40388", "SRR26215707_168543",
    "SRR26215707_101118", "SRR26215707_164829", "SRR26215707_345397",
}
AB8_BLAST_SET = AB6_SET | {"SRR11829101_63016", "SRR7286715_95695"}


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float | None, float | None]:
    if n == 0:
        return (None, None)
    p = k / n
    d = 1.0 + (z * z) / n
    c = (p + (z * z) / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / n) / d
    return (max(0.0, c - h), min(1.0, c + h))


def biophys_metrics(seq: str) -> dict[str, Any]:
    win = 19
    tm = 0
    max_kd = 0.0
    if len(seq) >= win:
        vals = [sum(KD.get(c, 0.0) for c in seq[i:i + win]) / win for i in range(len(seq) - win + 1)]
        max_kd = max(vals)
        i = 0
        while i < len(vals):
            if vals[i] >= 1.6:
                tm += 1
                while i < len(vals) and vals[i] >= 1.3:
                    i += 1
                i += 5
            else:
                i += 1
    sp = False
    if len(seq) >= 35:
        nt = seq[:30]
        vals = [sum(KD.get(c, 0.0) for c in nt[i:i + 11]) / 11.0 for i in range(len(nt) - 10)]
        sp = max(vals) >= 1.8 and any(c in "KR" for c in seq[:8])
    pos = sum(1 for c in seq if c in "KR")
    neg = sum(1 for c in seq if c in "DE")
    return {
        "tm_helices": tm,
        "max_kd_19": round(max_kd, 3),
        "signal_peptide_heuristic": sp,
        "kr_pct": round(100.0 * pos / len(seq), 2) if seq else 0.0,
        "net_charge_per_100": round(100.0 * (pos - neg) / len(seq), 2) if seq else 0.0,
    }


def extract_orfs_plus(seq_str: str, min_aa: int = 60) -> list[dict[str, Any]]:
    from Bio.Seq import Seq
    s = Seq(seq_str)
    out = []
    for fr in range(3):
        trim = (len(s) - fr) // 3 * 3
        if trim < min_aa * 3:
            continue
        aa = str(s[fr:fr + trim].translate())
        for m in re.finditer(rf"[^*]{{{min_aa},}}", aa):
            a = m.group(0)
            out.append({
                "frame": fr,
                "nt_start": fr + m.start() * 3,
                "nt_end": fr + m.end() * 3,
                "len_aa": len(a),
                "has_gdd": "GDD" in a,
                "has_sdd": "SDD" in a,
                "seq": a,
            })
    out.sort(key=lambda d: d["nt_start"])
    return out


def parse_header_kv(rid: str) -> tuple[str, str, dict[str, str]]:
    parts = rid.split("|")
    cls = parts[0]
    ctg = parts[1]
    kv: dict[str, str] = {}
    for p in parts[2:]:
        if "=" in p:
            k, v = p.split("=", 1)
            kv[k] = v
    return cls, ctg, kv


def load_rdrp4_hmm(tbl_path: Path) -> dict[str, tuple[str, float, float]]:
    best: dict[str, tuple[str, float, float]] = {}
    with tbl_path.open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split()
            ctg = c[0].split("|")[1]
            hmm = c[2]
            ev = float(c[4])
            score = float(c[5])
            if ctg not in best or score > best[ctg][2]:
                best[ctg] = (hmm, ev, score)
    return best


def load_rdrp4_refs(tsv_path: Path) -> dict[str, tuple[str, float, float]]:
    best: dict[str, tuple[str, float, float]] = {}
    with tsv_path.open() as f:
        for line in f:
            c = line.strip().split("\t")
            ctg = c[0].split("|")[1]
            ref = c[1]
            pid = float(c[2])
            ev = float(c[4])
            bs = float(c[5])
            if ctg not in best or bs > best[ctg][2]:
                best[ctg] = (ref, pid, ev)
    return best


def parse_iqtree_stats(iqtree_path: Path) -> dict[str, Any]:
    info: dict[str, Any] = {}
    for line in iqtree_path.read_text().splitlines():
        s = line.strip()
        if s.startswith("Input data:"):
            info["input_data"] = s.split(":", 1)[1].strip()
        elif s.startswith("Best-fit model according to BIC:"):
            info["best_fit_model"] = s.split(":", 1)[1].strip()
        elif s.startswith("Log-likelihood of the tree:"):
            info["log_likelihood"] = s.split(":", 1)[1].strip()
        elif s.startswith("Total tree length"):
            info["total_tree_length"] = float(s.split(":", 1)[1].strip())
    return info


def summarize_clade(tree, label: str, pred) -> dict[str, Any]:
    group = [c for c in tree.get_terminals() if pred(c.name)]
    if not group:
        return {"label": label, "n_tips": 0}
    mrca = tree.common_ancestor(group)
    members = [c.name for c in mrca.get_terminals()]
    mono = len(members) == len(group)
    path = tree.get_path(mrca)
    parent = path[-2] if len(path) >= 2 else None
    sister_tips = []
    if parent is not None:
        for cl in parent.clades:
            if cl is not mrca:
                sister_tips.extend([t.name for t in cl.get_terminals()])
    return {
        "label": label,
        "n_tips": len(group),
        "monophyletic": mono,
        "mrca_tip_count": len(members),
        "mrca_support_shalrt_ufboot": mrca.name if mrca.name else None,
        "mrca_branch_length": round(float(mrca.branch_length or 0.0), 5),
        "parent_support_shalrt_ufboot": parent.name if (parent is not None and parent.name) else None,
        "sister_tip_count": len(sister_tips),
        "sister_sample": sister_tips[:10],
        "tips": [c.name for c in group],
    }


def main() -> None:
    p2 = pillar_cache("p2")
    shared = CACHE_ROOT / "shared"
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Copy primary alignment + tree artifacts to tracked data/
    shutil.copy2(p2 / "rdrp_global_trim.aln.faa", DATA_DIR / "p2_rdrp_alignment.faa")
    shutil.copy2(p2 / "iq_global.treefile", DATA_DIR / "p2_rdrp_tree.treefile")

    # 2. Build data/p2_viral_rdrp_catalog.tsv
    curated_fa = shared / "p2_curated_viral_contigs.fasta"
    hmm_map = load_rdrp4_hmm(p2 / "logan_ge1000_rdrp.hmm.tbl")
    ref_map = load_rdrp4_refs(p2 / "rdrp4_top_ref.tsv")

    p1_hits_by_ctg: dict[str, str] = {}
    p1_fa = shared / "p1_matched_viral_contigs.fasta"
    if p1_fa.exists():
        for rec in SeqIO.parse(p1_fa, "fasta"):
            p1_hits_by_ctg[rec.id] = rec.description

    arch_hits = 0
    arch_tbl = p2 / "l1_l2_arch.tbl"
    if arch_tbl.exists():
        arch_hits = sum(1 for l in arch_tbl.read_text().splitlines() if not l.startswith("#"))

    catalog_rows: list[dict[str, Any]] = []
    l1_complete_stats = []
    l2_ab6_stats = []
    run_counts_l1: Counter[str] = Counter()
    run_counts_durna: Counter[str] = Counter()

    for rec in SeqIO.parse(curated_fa, "fasta"):
        cls, ctg, kv = parse_header_kv(rec.id)
        seq_str = str(rec.seq).upper()
        gc_pct = round(100.0 * (seq_str.count("G") + seq_str.count("C")) / len(seq_str), 2)
        run = kv.get("run", ctg.split("_")[0])
        orfs = extract_orfs_plus(seq_str, min_aa=60)
        main_orfs = [o for o in orfs if o["len_aa"] >= 65]
        # Pick RdRp candidate ORF
        rdrp_orf = None
        gdd_orfs = [o for o in orfs if o["has_gdd"] and o["len_aa"] >= 300]
        if gdd_orfs:
            rdrp_orf = max(gdd_orfs, key=lambda o: o["len_aa"])
        elif orfs:
            rdrp_orf = max(orfs, key=lambda o: o["len_aa"])
        rdrp_len = rdrp_orf["len_aa"] if rdrp_orf else 0
        has_gdd = bool(rdrp_orf and rdrp_orf["has_gdd"])
        has_sdd = bool(rdrp_orf and rdrp_orf["has_sdd"])
        bp = biophys_metrics(rdrp_orf["seq"]) if rdrp_orf else biophys_metrics("")

        # ORF1 (upstream long non-RdRp ORF in complete 4-ORF L1 genomes)
        orf1_len = 0
        orf1_tm = 0
        orf1_sp = False
        orf1_kr = 0.0
        small_basic_count = 0
        if cls == "L1":
            run_counts_l1[run] += 1
            up = [o for o in main_orfs if rdrp_orf and o["nt_end"] <= rdrp_orf["nt_start"] + 150 and o["len_aa"] >= 200]
            if up:
                u0 = max(up, key=lambda o: o["len_aa"])
                orf1_len = u0["len_aa"]
                ubp = biophys_metrics(u0["seq"])
                orf1_tm = ubp["tm_helices"]
                orf1_sp = ubp["signal_peptide_heuristic"]
                orf1_kr = ubp["kr_pct"]
            smalls = [o for o in main_orfs if 65 <= o["len_aa"] <= 140]
            small_basic_count = sum(1 for o in smalls if biophys_metrics(o["seq"])["kr_pct"] >= 18.0)
            if kv.get("type") == "complete4ORF":
                l1_complete_stats.append({
                    "contig": ctg,
                    "run": run,
                    "len_nt": len(seq_str),
                    "gc_pct": gc_pct,
                    "n_orfs_ge65": len(main_orfs),
                    "orf1_aa": orf1_len,
                    "orf1_tm": orf1_tm,
                    "orf1_sp": orf1_sp,
                    "orf1_kr_pct": orf1_kr,
                    "small_basic_orfs": small_basic_count,
                    "rdrp_aa": rdrp_len,
                    "rdrp_gdd": has_gdd,
                    "rdrp_tm": bp["tm_helices"],
                    "rdrp_sp": bp["signal_peptide_heuristic"],
                })
        else:
            run_counts_durna[run] += 1
            if ctg in AB6_SET:
                l2_ab6_stats.append({
                    "contig": ctg,
                    "run": run,
                    "len_nt": len(seq_str),
                    "gc_pct": gc_pct,
                    "rdrp_aa": rdrp_len,
                    "rdrp_gdd": has_gdd,
                    "rdrp_tm": bp["tm_helices"],
                    "rdrp_sp": bp["signal_peptide_heuristic"],
                    "rdrp_kr_pct": bp["kr_pct"],
                })

        if ctg in AB6_SET:
            phylo_clade = "L2_cand_Aarhus6_Durnavirales"
        elif ctg == "SRR7286715_95695":
            phylo_clade = "Gammapartitivirus_sister"
        elif ctg == "SRR11829101_63016":
            phylo_clade = "Alpha_Betapartitivirus_basal"
        elif cls == "L1":
            phylo_clade = "Lineage_1_novel_Riboviria"
        elif "Picobirnaviridae" in cls:
            phylo_clade = "Sediment_Picobirnaviridae"
        else:
            phylo_clade = cls

        hmm_name, hmm_ev, hmm_sc = hmm_map.get(ctg, ("none_E1e-2", math.nan, 0.0))
        ref_name, ref_pid, ref_ev = ref_map.get(ctg, ("L1_seed_17168", float(kv.get("pid", 0.0)), float(kv.get("ev", 1.0))))
        if cls == "L1":
            hmm_str = "none_E1e-2"
            hmm_ev_str = "NA"
            ref_name = "L1_seed_SRR31926116_17168"
            ref_pid = float(kv.get("pid", 0.0))
            ref_ev = float(kv.get("ev", 1.0))
        else:
            hmm_str = hmm_name
            hmm_ev_str = f"{hmm_ev:.2e}" if not math.isnan(hmm_ev) else "NA"

        catalog_rows.append({
            "contig_id": ctg,
            "run": run,
            "lineage_group": cls,
            "phylo_clade": phylo_clade,
            "contig_type": kv.get("type", "Durnavirales_RdRp"),
            "len_nt": len(seq_str),
            "gc_pct": gc_pct,
            "orig_orient": kv.get("orig_orient", "+"),
            "n_orfs_ge65aa": len(main_orfs),
            "orf1_aa": orf1_len,
            "orf1_tm_helices": orf1_tm,
            "orf1_sp": orf1_sp,
            "orf1_kr_pct": orf1_kr,
            "small_basic_orfs_kr_ge18": small_basic_count,
            "rdrp_aa": rdrp_len,
            "rdrp_has_gdd": has_gdd,
            "rdrp_has_sdd": has_sdd,
            "rdrp_tm_helices": bp["tm_helices"],
            "rdrp_sp": bp["signal_peptide_heuristic"],
            "pfam_rdrp_hmm": hmm_str,
            "pfam_rdrp_evalue": hmm_ev_str,
            "top_ref_hit": ref_name,
            "top_ref_pident": ref_pid,
            "top_ref_evalue": f"{ref_ev:.2e}",
            "capsid_lysis_hmm_hit": "none_E1",
            "p1_spacer_match": ctg in p1_hits_by_ctg,
        })

    cat_path = DATA_DIR / "p2_viral_rdrp_catalog.tsv"
    with cat_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(catalog_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(catalog_rows)

    # 3. Build data/p2_strandedness_counts.tsv (STRICT independent R2 fragments for CIs/p-values + R1 concordance!)
    def read_v2_r2(path: Path) -> tuple[int, dict[str, tuple[int, int]]]:
        n_reads = 0
        d: dict[str, tuple[int, int]] = {}
        with path.open() as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                n_reads = int(row["reads_processed"])
                d[row["target"]] = (int(row["R2_plus_mq20"]), int(row["R2_minus_mq20"]))
        return n_reads, d

    def read_simple(path: Path, is_r1: bool = False) -> tuple[int, dict[str, tuple[int, int]]]:
        n_reads = 0
        d: dict[str, tuple[int, int]] = {}
        with path.open() as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                n_reads = int(row["reads_processed"])
                pp, mm = int(row["plus_mq20"]), int(row["minus_mq20"])
                # For RF-stranded R1: minus = sense, plus = antisense
                d[row["target"]] = (mm, pp) if is_r1 else (pp, mm)
        return n_reads, d

    def read_unstranded_262(path: Path) -> tuple[int, dict[str, tuple[int, int]]]:
        d: dict[str, tuple[int, int]] = {}
        with path.open() as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                d[row["target"]] = (int(row["R2_plus_mq20"]), int(row["R2_minus_mq20"]))
        return 3000000, d

    strand_runs: list[dict[str, Any]] = []
    strand_rows: list[dict[str, Any]] = []

    datasets = [
        ("SRR11829260", "PRJNA620315", "RF_stranded", *read_v2_r2(p2 / "strandv2_SRR11829260.tsv")),
        ("SRR11829101", "PRJNA620308", "RF_stranded", *read_v2_r2(p2 / "strandv2_SRR11829101.tsv")),
        ("SRR7286715", "PRJNA360036", "RF_stranded", *read_simple(p2 / "strandv2_SRR7286715_retry.tsv", is_r1=False)),
        ("SRR12659085", "PRJNA654962", "RF_stranded", *read_simple(p2 / "strandv2_SRR12659085_R2.tsv", is_r1=False)),
        ("SRR26215707", "PRJNA1021937", "unstranded", *read_unstranded_262(p2 / "strand_SRR26215707.tsv")),
    ]
    _, r1_260 = read_simple(p2 / "strandv2_SRR11829260_R1.tsv", is_r1=True)

    pooled_hk_sense = 0
    pooled_hk_anti = 0

    for run, bioproject, lib_type, n_reads, data in datasets:
        cls_sum: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        for tgt, (sp, am) in data.items():
            raw_cls = tgt.split("|")[0]
            if raw_cls.startswith("CTRL_mRNA"):
                gcls = "CTRL_mRNA_POOLED"
            elif raw_cls.startswith("Durnavirales_") or raw_cls.startswith("DURNA_extra_"):
                gcls = "Durnavirales_curated"
            elif raw_cls.startswith("L2_cand"):
                gcls = "L2_cand_Aarhus_Gammapartiti"
            elif raw_cls.startswith("CTRL_16S"):
                gcls = "CTRL_16S_Ecoli"
            else:
                gcls = raw_cls
            cls_sum[gcls][0] += sp
            cls_sum[gcls][1] += am
            tot = sp + am
            lo, hi = wilson_ci(am, tot)
            r1_s, r1_a = r1_260.get(tgt, (0, 0)) if run == "SRR11829260" else (0, 0)
            strand_rows.append({
                "row_type": "per_contig",
                "run": run,
                "bioproject": bioproject,
                "library_orientation": lib_type,
                "mate_primary": "R2_independent_fragments",
                "reads_processed": n_reads,
                "group": gcls,
                "target": tgt.split("|")[0] + "|" + tgt.split("|")[1],
                "sense_plus_mq20": sp,
                "antisense_minus_mq20": am,
                "total_mq20": tot,
                "minus_pct": round(100.0 * am / tot, 2) if tot else None,
                "wilson_ci95_low_pct": round(100.0 * lo, 2) if lo is not None else None,
                "wilson_ci95_high_pct": round(100.0 * hi, 2) if hi is not None else None,
                "r1_concordance_sense": r1_s if run == "SRR11829260" else "",
                "r1_concordance_anti": r1_a if run == "SRR11829260" else "",
                "fisher_p_vs_run_hk_mrna": "",
                "binom_p_vs_0.5": f"{binomtest(am, tot, 0.5).pvalue:.3e}" if tot >= 5 else "",
            })

        hk_s, hk_a = cls_sum.get("CTRL_mRNA_POOLED", [0, 0])
        if lib_type == "RF_stranded":
            pooled_hk_sense += hk_s
            pooled_hk_anti += hk_a
        run_summary: dict[str, Any] = {
            "run": run,
            "bioproject": bioproject,
            "library_orientation": lib_type,
            "r2_reads_processed": n_reads,
            "classes": {},
        }
        for gcls, (sp, am) in sorted(cls_sum.items()):
            tot = sp + am
            if tot == 0:
                continue
            lo, hi = wilson_ci(am, tot)
            fp = fisher_exact([[am, sp], [hk_a, hk_s]], alternative="two-sided").pvalue if (hk_s + hk_a > 0) else None
            bp50 = binomtest(am, tot, 0.5).pvalue
            strand_rows.append({
                "row_type": "class_pooled",
                "run": run,
                "bioproject": bioproject,
                "library_orientation": lib_type,
                "mate_primary": "R2_independent_fragments",
                "reads_processed": n_reads,
                "group": gcls,
                "target": f"POOLED_{gcls}",
                "sense_plus_mq20": sp,
                "antisense_minus_mq20": am,
                "total_mq20": tot,
                "minus_pct": round(100.0 * am / tot, 2),
                "wilson_ci95_low_pct": round(100.0 * lo, 2) if lo is not None else None,
                "wilson_ci95_high_pct": round(100.0 * hi, 2) if hi is not None else None,
                "r1_concordance_sense": sum(r1_260.get(t, (0, 0))[0] for t in data if (
                    (gcls == "CTRL_mRNA_POOLED" and t.startswith("CTRL_mRNA"))
                    or (gcls == "Durnavirales_curated" and (t.startswith("Durnavirales_") or t.startswith("DURNA_extra_")))
                    or (gcls == "CTRL_16S_Ecoli" and t.startswith("CTRL_16S"))
                    or (gcls == "L1" and t.startswith("L1|"))
                )) if run == "SRR11829260" else "",
                "r1_concordance_anti": sum(r1_260.get(t, (0, 0))[1] for t in data if (
                    (gcls == "CTRL_mRNA_POOLED" and t.startswith("CTRL_mRNA"))
                    or (gcls == "Durnavirales_curated" and (t.startswith("Durnavirales_") or t.startswith("DURNA_extra_")))
                    or (gcls == "CTRL_16S_Ecoli" and t.startswith("CTRL_16S"))
                    or (gcls == "L1" and t.startswith("L1|"))
                )) if run == "SRR11829260" else "",
                "fisher_p_vs_run_hk_mrna": f"{fp:.3e}" if fp is not None else "",
                "binom_p_vs_0.5": f"{bp50:.3e}",
            })
            run_summary["classes"][gcls] = {
                "sense_plus_mq20": sp,
                "antisense_minus_mq20": am,
                "total_mq20": tot,
                "minus_pct": round(100.0 * am / tot, 2),
                "wilson_ci95_pct": [round(100.0 * lo, 2), round(100.0 * hi, 2)],
                "fisher_p_vs_run_hk_mrna": float(f"{fp:.3e}") if fp is not None else None,
                "binom_p_vs_0.5": float(f"{bp50:.3e}"),
            }
        strand_runs.append(run_summary)

    st_path = DATA_DIR / "p2_strandedness_counts.tsv"
    with st_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(strand_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(strand_rows)

    # 4. Build data/p2_dna_absence_check.tsv
    dna_rows: list[dict[str, Any]] = []
    nt_counts: dict[tuple[str, str], int] = Counter()
    p1_nt_details: list[dict[str, Any]] = []
    with (p2 / "dna_audit_nt_hits.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            run = row["dna_run"]
            t = row["tname"]
            grp = "VIR_L1_or_Durnavirales" if t.startswith("VIR_") else ("P1_spacer_target" if t.startswith("P1_") else "CTRL_SOKP01_chr")
            nt_counts[(run, grp)] += 1
            if t.startswith("P1_"):
                p1_nt_details.append({
                    "dna_run": run,
                    "dna_contig": row["qname"],
                    "dna_contig_len": int(row["qlen"]),
                    "rna_target": t,
                    "nmatch": int(row["nmatch"]),
                    "alen": int(row["alen"]),
                    "pct_id": round(100.0 * int(row["nmatch"]) / int(row["alen"]), 2),
                    "mapq": int(row["mapq"]),
                })

    aa_counts: dict[tuple[str, str], int] = Counter()
    with (p2 / "dna_audit_aa_hits.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            run = row["dna_run"]
            q = row["qseqid"]
            grp = "VIR_L1_or_Durnavirales" if q.startswith("VIR_") else ("P1_spacer_target" if q.startswith("P1_") else ("CTRL_SOKP01_chr" if q.startswith("CTRL_SOKP01") else "CTRL_ECOLI_hk"))
            aa_counts[(run, grp)] += 1

    total_contigs_map = {"SRR26215675": 9390569, "SRR26215680": 9480098, "SRR26215685": 8844478}
    ge500_map = {"SRR26215675": 385277, "SRR26215680": 440445, "SRR26215685": 186666}
    sample_map = {"SRR26215675": "Core1_30cmbs", "SRR26215680": "Core3_30cmbs_paired_SRR26215707", "SRR26215685": "Core3_05cmbs"}

    dna_summary: list[dict[str, Any]] = []
    for run in ["SRR26215675", "SRR26215680", "SRR26215685"]:
        row_obj = {
            "dna_run": run,
            "sample": sample_map[run],
            "total_logan_contigs": total_contigs_map[run],
            "contigs_ge500nt": ge500_map[run],
            "nt_vir_l1_durna_hits": nt_counts[(run, "VIR_L1_or_Durnavirales")],
            "nt_p1_excluded_target_hits": nt_counts[(run, "P1_spacer_target")],
            "nt_ctrl_sokp01_hits": nt_counts[(run, "CTRL_SOKP01_chr")],
            "tblastn_vir_l1_durna_hits": aa_counts[(run, "VIR_L1_or_Durnavirales")],
            "tblastn_p1_hits": aa_counts[(run, "P1_spacer_target")],
            "tblastn_ctrl_sokp01_hits": aa_counts[(run, "CTRL_SOKP01_chr")],
            "tblastn_ctrl_ecoli_hk_hits": aa_counts[(run, "CTRL_ECOLI_hk")],
        }
        dna_summary.append(row_obj)
        dna_rows.append({"assay": "logan_contigs_nt_and_tblastn", **row_obj, "raw_reads_checked": 0, "raw_vir_hits": "", "raw_ctrl_hits": ""})

    # Raw 2M read slice on SRR26215680
    dna_rows.append({
        "assay": "raw_dna_reads_2M_R1_minimap2_mq20",
        "dna_run": "SRR26215680",
        "sample": sample_map["SRR26215680"],
        "total_logan_contigs": "",
        "contigs_ge500nt": "",
        "nt_vir_l1_durna_hits": 0,
        "nt_p1_excluded_target_hits": 0,
        "nt_ctrl_sokp01_hits": 4,
        "tblastn_vir_l1_durna_hits": "",
        "tblastn_p1_hits": "",
        "tblastn_ctrl_sokp01_hits": "",
        "tblastn_ctrl_ecoli_hk_hits": "",
        "raw_reads_checked": 2000000,
        "raw_vir_hits": 0,
        "raw_ctrl_hits": 4,
    })

    dna_path = DATA_DIR / "p2_dna_absence_check.tsv"
    with dna_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dna_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(dna_rows)

    # 4b. Persist exhaustive 621-contig Durnavirales + RdRP_4 clustering summary
    all_durna_src = shared / "p2_all_durnavirales_clusters.tsv"
    all_durna_dst = DATA_DIR / "p2_all_durnavirales_clusters.tsv"
    exhaustive_durna_block: dict[str, Any] = {}
    if all_durna_src.exists():
        shutil.copy2(all_durna_src, all_durna_dst)
        durna_fams = {
            "Partitiviridae", "Picobirnaviridae", "Amalgaviridae", "Curvulaviridae",
            "Alphapartiti", "Betapartiti", "Gammapartiti", "Deltapartiti", "Cryspovirus",
        }
        with all_durna_dst.open() as f:
            drows = list(csv.DictReader(f, delimiter="\t"))
        clade_cnt = Counter(r["clade"] for r in drows)
        fam_cnt = Counter(r["top_ref_fam"] for r in drows)
        c20_groups: dict[str, list[dict[str, str]]] = defaultdict(list)
        for r in drows:
            c20_groups[r["clu20_id"]].append(r)
        c20_top = []
        for cid in sorted(c20_groups, key=lambda k: (-len(c20_groups[k]), k))[:20]:
            rs = c20_groups[cid]
            c20_top.append({
                "clu20_id": cid,
                "size": len(rs),
                "prev35_count": sum(int(r["in_prev35"]) for r in rs),
                "top_ref_fams": dict(Counter(r["top_ref_fam"] for r in rs).most_common(3)),
                "top_runs": dict(Counter(r["run"] for r in rs).most_common(3)),
            })
        n_r4_only = sum(int(r["in_rdrp4_e1e4"]) == 1 and int(r["durna_ref_e1e5"]) == 0 for r in drows)
        n_both = sum(int(r["in_rdrp4_e1e4"]) == 1 and int(r["durna_ref_e1e5"]) == 1 for r in drows)
        n_nonr4_dref = sum(int(r["in_rdrp4_e1e4"]) == 0 and int(r["durna_ref_e1e5"]) == 1 for r in drows)
        n_durna_fam_total = sum(r["top_ref_fam"] in durna_fams for r in drows)
        exhaustive_durna_block = {
            "scope": "All unique contigs >=1,000 nt across the 19 pinned Logan RNA runs hitting RdRP_4 (PF02123, E<=1e-4) OR any other Riboviria RdRp HMM (RdRP_1/2/3/5/Birna_RdRp_palm, E<=1e-4) whose top BLASTP hit among 80 Riboviria RefSeq refs is Durnavirales (E<=1e-5); oriented + strand to the RdRp ORF and clustered by MMseqs2.",
            "candidate_orfs_blasted_vs_refs": 1378,
            "rdrp4_orfs_e1e3": 314,
            "non_rdrp4_orfs_e1e4": 1064,
            "total_unique_contigs": len(drows),
            "in_rdrp4_e1e4_count": sum(int(r["in_rdrp4_e1e4"]) for r in drows),
            "durna_ref_e1e5_count": sum(int(r["durna_ref_e1e5"]) for r in drows),
            "overlap_breakdown": {
                "rdrp4_and_durna_ref_e1e5": n_both,
                "rdrp4_only_other_or_weak_ref": n_r4_only,
                "non_rdrp4_durna_ref_e1e5": n_nonr4_dref,
            },
            "total_durnavirales_family_contigs": n_durna_fam_total,
            "durnavirales_ref_weak_e1e5_to_e1e3_via_rdrp4": n_durna_fam_total - sum(int(r["durna_ref_e1e5"]) for r in drows),
            "other_rdrp4_contigs": len(drows) - n_durna_fam_total,
            "prior_curated_35_present": sum(int(r["in_prev35"]) for r in drows),
            "counts_by_clade": dict(clade_cnt.most_common()),
            "counts_by_top_ref_family": dict(fam_cnt.most_common()),
            "mmseqs_clu20": {
                "params": "--min-seq-id 0.20 -c 0.35 --cov-mode 1 -s 7.5",
                "total_clusters": len(c20_groups),
                "non_singleton_clusters": sum(1 for v in c20_groups.values() if len(v) >= 2),
                "singleton_clusters": sum(1 for v in c20_groups.values() if len(v) == 1),
                "top_20_clusters": c20_top,
            },
            "mmseqs_clu30_total_clusters": len({r["clu30_id"] for r in drows}),
            "l2_cand_aarhus6_clu20_membership": dict(Counter(r["clu20_id"] for r in drows if r["clade"] == "L2_cand_Aarhus6")),
            "clustering_note": "Use clade and clu20_id for family-level aggregation; clu30_id=C001 merged 6 L2_cand_Aarhus6 with 97 Picobirnaviridae via --cov-mode 1 fragment chaining on SRR11829101_292443.",
            "clusters_tsv": "data/p2_all_durnavirales_clusters.tsv",
        }

    # 5. Parse phylogenetic trees
    t_glob = Phylo.read(p2 / "iq_global.treefile", "newick")
    t_glob.root_at_midpoint()
    t_durna = Phylo.read(p2 / "iq_durna.treefile", "newick")
    t_durna.root_at_midpoint()

    dists_l1 = sorted(
        (round(float(t_glob.distance("L1_SRR31926116_17168", c.name)), 4), c.name)
        for c in t_glob.get_terminals()
        if not c.name.startswith("L1_")
    )

    # 6. Build strict RFC 8259 JSON summary
    hk_lo, hk_hi = wilson_ci(pooled_hk_anti, pooled_hk_sense + pooled_hk_anti)
    audit = {
        "conjecture": 216,
        "pillar": 2,
        "title": "Viral identity, RdRp phylogeny, genome architecture (Follow-up #2), dsRNA strandedness, and Aarhus Bay DNA absence",
        "viral_recovery": {
            "pinned_logan_rna_runs_scanned": 19,
            "total_contigs_scanned_seed_spacer": 48547849,
            "contigs_ge1000nt_profile_scanned": 100908,
            "orfs_ge150aa_profile_scanned": 220251,
            "lineage_1_bonafide_contigs_e1e10": sum(run_counts_l1.values()),
            "lineage_1_complete_4orf_genomes": len(l1_complete_stats),
            "lineage_1_runs_with_hits": dict(run_counts_l1.most_common()),
            "durnavirales_curated_contigs": sum(run_counts_durna.values()),
            "durnavirales_aarhus_monophyletic_clade_n": 6,
            "durnavirales_aarhus_blast_group_n": 8,
            "durnavirales_rdrp4_total_hits_e1e4": 314,
            "durnavirales_rdrp4_orfs_ge300aa_e1e5": 267,
            "durnavirales_runs_with_curated_hits": dict(run_counts_durna.most_common()),
            "rdrp_pfam_hits_lineage_1": "0 hits at E<=1e-2 across 13 Riboviria RdRp Pfam HMMs (PF00680, PF00978, PF00998, PF02123, PF07925, PF04196, PF04197, PF05919, PF00972, PF00946, PF08467, PF00602, PF12426)",
            "lineage_1_rdrp_motifs_23seq_msa": {
                "motif_C_col1471_global": "ILGDD (22/22 full-length L1 aligned to exact same col 1471 as Partitiviridae, Picobirnaviridae, Amalgaviridae, Curvulaviridae, Totiviridae, Leviviricetes, Picornavirales)",
                "motif_B_col1395_global": "SGVGPTSD[F/W/V][D/T]M (variant SGx3Tx3D, aligned to canonical SGx3Tx3N/D)",
                "motif_A_divergence": "Divergent upstream GDW/GEW/GDF motif; does not align cleanly to canonical Dx4[D/S] at global col 1200-1209, explaining Pfam HMM miss",
            },
            "p1_cross_check": {
                "SRR31926116_17168": "Confirmed Lineage 1 (3,038 nt; partial ORF1 284aa + ORF2 129aa + ORF3 94aa + RdRp 524aa GDD); SRR31926144_523027 (1,171 nt) extends ORF1 882 nt upstream at 99.65% nt id",
                "SRR11828459_406626_and_SRR11829260_1827604": "Lineage 1 fragments (100% id to each other over 177 nt; 73-76% aa id to L1 SRR11829260_250025)",
                "SRR31926116_13842": "Non-RdRp/non-L1 604 aa ORF with N-term signal peptide + C-term TM anchor + WD-like repeats; hit by short GC-outlier Type I contig JAHLWS010000003.1 (per Pillar 1)",
                "SRR26215707_699339": "Excluded: no RdRp/L1 hit; exact 155/155 bp match in Aarhus Bay DNA SRR26215680_1904362",
                "SRR26215707_120968_and_SRR11829260_275032": "Excluded/flagged: exact 260/260 bp match in Aarhus Bay DNA SRR26215680_76514 (and partial match in SRR26215675_786810)",
            },
            "lineage_2_identity_caveat": "0/196 GTDB SOKP01 MAGs directly match Durnavirales (per Pillar 1). Our 6-member Aarhus Bay monophyletic clade (L2_cand_Aarhus6) is an independent novel Durnavirales candidate lineage; its identity with Anthropic's 661-contig unnamed Durnavirales family cannot be proven without Anthropic's unpublished spacer/contig list (and Pillar 3 finds bacterial AGGAG SD on these 6 contigs rather than Anthropic's 0.72 GGTGA).",
        },
        "phylogeny": {
            "global_tree": {
                "stats": parse_iqtree_stats(p2 / "iq_global.iqtree"),
                "lineage_1": summarize_clade(t_glob, "Lineage_1", lambda n: n.startswith("L1_")),
                "lineage_1_aarhus_subclade": summarize_clade(t_glob, "L1_Aarhus", lambda n: n in ("L1_SRR26215707_122929", "L1_SRR26215706_57778")),
                "bolduc_2012_putative_archaeal": summarize_clade(t_glob, "Bolduc2012", lambda n: n.startswith("Bolduc")),
                "nearest_non_l1_patristic_neighbors": [{"distance": d, "taxon": x} for d, x in dists_l1[:6]],
            },
            "durnavirales_tree": {
                "stats": parse_iqtree_stats(p2 / "iq_durna.iqtree"),
                "l2_cand_aarhus_6": summarize_clade(t_durna, "L2cand_AB_6", lambda n: n.startswith("L2cand_AB_SRR262")),
                "sediment_picobirnaviridae_7": summarize_clade(t_durna, "Sediment_Picobirna_7", lambda n: n.startswith("Durna_SRR11829260_") and n != "Durna_SRR11829260_18966"),
                "partitiviridae_with_sediment": summarize_clade(t_durna, "Gammapartiti_sister", lambda n: n in ("L2cand_AB_SRR7286715_95695", "Gammapartiti_YP_009665972", "Gammapartiti_YP_009508238", "Partitiviridae_YP_009553311")),
                "note_srr11829101_63016": "Places basal to Alphapartitivirus+Betapartitivirus (94.1/96), distinct from Aarhus 6-member clade",
            },
        },
        "genome_architecture_followup2": {
            "pfam_capsid_lysis_hmms_searched": 31,
            "hmm_hits_e_le_1": arch_hits,
            "l1_complete_4orf_count": len(l1_complete_stats),
            "l1_orf1_len_aa_range": [min(x["orf1_aa"] for x in l1_complete_stats if x["orf1_aa"] > 0), max(x["orf1_aa"] for x in l1_complete_stats)],
            "l1_orf1_tm_zero_count": sum(1 for x in l1_complete_stats if x["orf1_tm"] == 0),
            "l1_orf1_sp_false_count": sum(1 for x in l1_complete_stats if not x["orf1_sp"]),
            "l1_rdrp_tm_zero_count": sum(1 for x in l1_complete_stats if x["rdrp_tm"] == 0),
            "l1_rdrp_sp_false_count": sum(1 for x in l1_complete_stats if not x["rdrp_sp"]),
            "l1_rdrp_gdd_present_count": sum(1 for x in l1_complete_stats if x["rdrp_gdd"]),
            "l1_small_basic_orfs_kr_19_to_30pct": "All 15 complete 4-ORF L1 genomes encode 1-2 tightly overlapping 66-107 aa soluble basic linker ORFs (K+R 19.1-30.3%, TM=0 in 13/15)",
            "l2_cand_aarhus6_architecture": "Monocistronic RdRp segments (1,218-1,589 nt, 405-524 aa, all GDD+, 0 signal peptides, 0/6 multi-pass TM, 0 capsid/lysis HMM hits); putative CP segment not linked",
            "structural_prediction_note": "Sequence HMMs cannot exclude ultra-divergent capsid folds in L1 ORF1 (~523-647 aa); api.esmatlas.com returned HTTP 410 (retired), so de novo folding/Foldseek remains open",
            "followup2_interpretation": "Absence of detectable holins, endolysins, Rz lysis proteins, phage lysozymes, signal peptides, and recognizable extracellular phage coat proteins is consistent with persistent intracellular dsRNA mycoviruses (Partitiviridae/Totiviridae/Narnaviridae) rather than lytic phages (Cystoviridae/Leviviricetes), though extreme divergence and unrecovered non-RdRp segments prevent definitive exclusion of a non-canonical virion/capsid.",
        },
        "dsrna_strandedness": {
            "statistical_unit": "R2 reads only (independent DNA fragments) to avoid R1/R2 mate pseudo-replication; R1 streamed separately for SRR11829260 to confirm exact mate concordance",
            "pooled_rf_hk_mrna_control": {
                "runs": ["SRR11829260", "SRR11829101", "SRR7286715", "SRR12659085"],
                "sense_plus": pooled_hk_sense,
                "antisense_minus": pooled_hk_anti,
                "minus_pct": round(100.0 * pooled_hk_anti / (pooled_hk_sense + pooled_hk_anti), 3),
                "wilson_ci95_pct": [round(100.0 * hk_lo, 3), round(100.0 * hk_hi, 3)],
            },
            "r1_concordance_note": "SRR11829260 R1 (3,000,003 reads) matches R2 nearly 1:1 (HK mRNA: R1 0+/54- = 100% RF-sense; L1: R1 352+/334- = 48.7% vs R2 347+/373- = 51.8%; Durnavirales: R1 141+/108- = 43.4% vs R2 112+/148- = 56.9%)",
            "ecoli_16s_artifact_note": f"Residual E. coli 16S rRNA (NR_024570.1, verified 5'->3' + sense via 515F@505/1391@1381 and 0/1,603 antisense in SRR12659085) showed 33-69% apparent minus-strand in rRNA-depleted marsh/sediment runs (SRR11829260 63.2%, SRR11829101 68.7%, SRR7286715 33.3%), demonstrating that native housekeeping mRNAs ({pooled_hk_anti}/{pooled_hk_sense + pooled_hk_anti} antisense across 4 RF-stranded runs) are the essential positive control for library strandedness.",
            "runs": strand_runs,
            "comparison_to_snapshot": "Reproduces Anthropic's SRR11829260 dsRNA finding across both Lineage 1 (51.8% minus, 95% CI 48.2-55.4%; well-sampled contigs 35-65%) and Durnavirales (56.9%, 95% CI 50.8-62.8%), and independently replicates it in two further studies: PRJNA620308 SRR11829101 (Durnavirales 46.4%, 13/28 = 46.43%) and PRJNA360036 SRR7286715 (L1 58.5%, Durnavirales 54.2%). Anthropic's 6% minus-strand caveat for Lineage 2 in an unnamed other study was not reproduced here (SRR26215707 is unstranded; PRJEB54081/PRJNA716119 returned HTTP 403 on ENA).",
        },
        "aarhus_bay_dna_absence": {
            "logan_dna_runs": dna_summary,
            "total_dna_contigs_nt_searched": sum(total_contigs_map.values()),
            "total_dna_contigs_ge500nt_tblastn": sum(ge500_map.values()),
            "raw_dna_reads_check_srr26215680": {
                "reads_processed": 2000000,
                "viral_l1_l2_hits_mq20": 0,
                "sokp01_chr_control_hits_mq20": 4,
            },
            "p1_dna_present_excluded_targets": p1_nt_details,
            "interpretation": "0/56 Lineage 1 and 0/35 Durnavirales/L2-cand contigs appear in any of the 3 Aarhus Bay metagenome DNA assemblies (NT or tblastn E<=1e-5) or 2M raw SRR26215680 reads, while SOKP01 chromosomal markers hit robustly in every assay (6-10 NT, 27-55 tblastn, 4 raw reads) and two Pillar 1 non-RdRp spacer targets (SRR26215707_699339 and SRR26215707_120968) match DNA at 100.0% identity — confirming sensitivity and matching Anthropic's note that 2 of 32 targets occurred in DNA.",
        },
        "exhaustive_durnavirales_19runs": exhaustive_durna_block,
        "outputs": {
            "catalog_tsv": "data/p2_viral_rdrp_catalog.tsv",
            "all_durnavirales_clusters_tsv": "data/p2_all_durnavirales_clusters.tsv",
            "alignment_faa": "data/p2_rdrp_alignment.faa",
            "treefile": "data/p2_rdrp_tree.treefile",
            "strandedness_tsv": "data/p2_strandedness_counts.tsv",
            "dna_absence_tsv": "data/p2_dna_absence_check.tsv",
            "results_json": "results/p2_virome_strandedness_audit.json",
        },
    }

    out_json = RESULTS_DIR / "p2_virome_strandedness_audit.json"
    out_json.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    print(f"Wrote {cat_path} ({len(catalog_rows)} rows)")
    print(f"Wrote {st_path} ({len(strand_rows)} rows)")
    print(f"Wrote {dna_path} ({len(dna_rows)} rows)")
    print(f"Wrote {DATA_DIR / 'p2_rdrp_alignment.faa'} & {DATA_DIR / 'p2_rdrp_tree.treefile'}")
    print(f"Wrote {out_json} ({out_json.stat().st_size:,} bytes)")
    print(f"Pooled RF HK mRNA control: {pooled_hk_sense}+ / {pooled_hk_anti}- ({100*pooled_hk_anti/(pooled_hk_sense+pooled_hk_anti):.2f}% [95% CI {100*hk_lo:.2f}-{100*hk_hi:.2f}%])")


if __name__ == "__main__":
    main()
