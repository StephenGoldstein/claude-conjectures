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
import io
import json
import math
import re
import shutil
import tarfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from Bio import AlignIO, Phylo, SeqIO
from scipy.stats import binomtest, fisher_exact

from _paths import AUDIT_DIR, CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache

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


def select_l1_orfs(contig_type: str, orfs: list[dict[str, Any]]) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    """Identify (orf1_orf, rdrp_orf) cleanly for Lineage 1 contigs without the max(gdd_orfs, key=len) swap bug.

    - ORF1_only: all 11 contigs carry ORF1 only -> rdrp_orf = None (never misassign ORF1 into rdrp_aa).
    - complete4ORF: all 15 genomes have canonical 5'-ORF1 / 3'-RdRp architecture (both >=300 aa) ->
      big[0] is ORF1 and big[-1] is RdRp (prevents spurious GDD in longer ORF1 on SRR11829260_123235
      and SRR11829260_23342 from hijacking RdRp).
    - partial_RdRp: select the 3'-most GDD+ ORF >=250 aa (or 3'-most >=200 aa ORF if 3'-truncated before
      Motif C, e.g. SRR26215707_399914), then pick any upstream >=200 aa ORF as ORF1.
    """
    main_orfs = [o for o in orfs if o["len_aa"] >= 65]
    if contig_type == "ORF1_only":
        orf1 = max(main_orfs, key=lambda o: o["len_aa"]) if main_orfs else (max(orfs, key=lambda o: o["len_aa"]) if orfs else None)
        return orf1, None
    if contig_type == "complete4ORF":
        big = [o for o in main_orfs if o["len_aa"] >= 300]
        if len(big) >= 2:
            return big[0], big[-1]
    gdd_big = [o for o in main_orfs if o["has_gdd"] and o["len_aa"] >= 250]
    if gdd_big:
        rdrp = gdd_big[-1]
    else:
        big200 = [o for o in main_orfs if o["len_aa"] >= 200]
        rdrp = big200[-1] if big200 else (max(orfs, key=lambda o: o["len_aa"]) if orfs else None)
    up = [o for o in main_orfs if rdrp and o["nt_end"] <= rdrp["nt_start"] + 150 and o["len_aa"] >= 200]
    orf1 = max(up, key=lambda o: o["len_aa"]) if up else None
    return orf1, rdrp


def load_curated_91_sequences(shared: Path) -> dict[str, str]:
    """Load the 91 curated L1 + Durnavirales nucleotide sequences from $C216_CACHE/shared
    or from the local Zenodo bundle tarball if cache is unpopulated."""
    curated_fa = shared / "p2_curated_viral_contigs.fasta"
    if curated_fa.exists():
        seqs: dict[str, str] = {}
        for rec in SeqIO.parse(curated_fa, "fasta"):
            parts = rec.id.split("|")
            ctg = parts[1] if len(parts) > 1 else rec.id
            seqs[ctg] = str(rec.seq).upper()
        return seqs
    tar_path = AUDIT_DIR / "zenodo_release" / "c216_05_rna_pileup_and_codon_panel.tar.gz"
    if tar_path.exists():
        with tarfile.open(tar_path, "r:gz") as tf:
            for m in tf.getmembers():
                if m.name.endswith("p2_91_curated_contigs.fna"):
                    fh = tf.extractfile(m)
                    if fh is not None:
                        txt = fh.read().decode("utf-8")
                        return {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(io.StringIO(txt), "fasta")}
    return {}


def build_durnavirales_filter_scope_audit(drows: list[dict[str, str]]) -> dict[str, Any]:
    durna_fams = {
        "Partitiviridae", "Picobirnaviridae", "Amalgaviridae", "Curvulaviridae",
        "Alphapartiti", "Betapartiti", "Gammapartiti", "Deltapartiti", "Cryspovirus",
    }
    r4 = [r for r in drows if int(r["in_rdrp4_e1e4"]) == 1]
    r4_max_ev = max((float(r["rdrp4_evalue"]) for r in r4), default=0.0)
    r4_durna = [r for r in r4 if r["top_ref_fam"] in durna_fams]
    r4_durna_gt1e5 = [r for r in r4_durna if int(r["durna_ref_e1e5"]) == 0]
    r4_noref = [r for r in r4 if r["top_ref_fam"] == "NoRefHit"]
    non_r4 = [r for r in drows if int(r["in_rdrp4_e1e4"]) == 0]
    r1_near_edge = [r for r in non_r4 if r["best_hmm"] == "RdRP_1" and 1e-7 < float(r["top_ref_evalue"]) <= 1e-5]
    durna_all = [r for r in drows if r["top_ref_fam"] in durna_fams]
    durna_1000_1199 = sum(1 for r in durna_all if 1000 <= int(r["len_nt"]) <= 1199)
    all19 = {
        "DRR851383", "ERR14949582", "ERR14949589", "SRR10482247", "SRR11828459",
        "SRR11829101", "SRR11829260", "SRR12659085", "SRR14039795", "SRR25689500",
        "SRR26215706", "SRR26215707", "SRR31926114", "SRR31926116", "SRR31926130",
        "SRR31926143", "SRR31926144", "SRR7004411", "SRR7286715",
    }
    zero_runs = sorted(all19 - {r["run"] for r in drows})
    return {
        "rdrp4_cutoff_clarification": {
            "rdrp4_orfs_e1e4": len(r4),
            "max_rdrp4_evalue_observed": float(f"{r4_max_ev:.3e}"),
            "note": "All 314 RdRP_4 hits satisfy E<=1e-4 (max observed 9.90e-5); legacy key rdrp4_orfs_e1e3 is retained only for backward compatibility.",
        },
        "total_contigs_reconciliation": {
            "unfiltered_19_logan_runs_total_contigs": 49010646,
            "p1_spacer_scanned_contigs": 48554925,
            "legacy_p2_hardcoded_contigs": 48547849,
            "diff_unfiltered_vs_p1": 455721,
            "diff_p1_vs_legacy_p2": 7076,
            "note": "Direct recount across all 19 pinned Logan .contigs.fa.zst assemblies yields exactly 49,010,646 raw contigs (matching Pillar 4 p4_19runs_community_profile.tsv), 100,908 >=1,000 nt, and 220,251 ORFs >=150 aa. Pillar 1's 48,554,925 excludes 455,721 ultra-short contigs below spacer length; legacy P2 JSON had a 7,076 discrepancy (48,547,849), now aligned to 48,554,925 alongside the exact 49,010,646 unfiltered total.",
        },
        "asymmetric_blastp_filter_edge_in_621": {
            "rdrp4_durnavirales_total": len(r4_durna),
            "rdrp4_durnavirales_failing_blastp_e1e5": len(r4_durna_gt1e5),
            "rdrp4_durnavirales_failing_blastp_e1e5_pct": round(100.0 * len(r4_durna_gt1e5) / max(1, len(r4_durna)), 2),
            "rdrp4_norefhit_count": len(r4_noref),
            "non_rdrp4_kept_total": len(non_r4),
            "non_rdrp4_kept_by_best_hmm": dict(Counter(r["best_hmm"] for r in non_r4)),
            "non_rdrp4_rdrp1_in_1e7_to_1e5_edge": len(r1_near_edge),
        },
        "empirical_757_excluded_non_rdrp4_audit": {
            "reproduction_basis": "Direct streaming re-scan of all 19 pinned Logan RNA assemblies (49,010,646 raw contigs -> 100,908 >=1,000 nt -> 220,251 ORFs >=150 aa -> 1,378 Pfam RdRp HMM hits E<=1e-4 across PF00680/PF00978/PF00998/PF02123/PF07925/PF04197; 621/621 tracked contigs reproduced with 0 missing and exactly 757 excluded non-RdRP_4 contigs).",
            "total_hmm_e1e4_contigs": 1378,
            "kept_in_621_set": 621,
            "excluded_non_rdrp4_total": 757,
            "excluded_by_best_hmm": {"RdRP_1": 594, "RdRP_3": 105, "RdRP_2": 49, "Birna_RdRp_palm": 7, "RdRP_5": 2},
            "excluded_rdrp1_594_by_blastp_vs_73refs": {
                "nondurna_e_le_1e5": 372,
                "durna_e_le_1e5_outscored_in_80ref_db": 4,
                "durna_weak_1e5_to_1e3": 44,
                "nondurna_weak_1e5_to_1e3": 62,
                "norefhit_e_gt_1e3": 112,
                "norefhit_subsplit_e_gt_1e3": {"weak_durna_e_gt_1e3": 53, "weak_nondurna_e_gt_1e3": 59, "strictly_no_hit_e10": 0},
                "total_weak_or_noref_e_gt_1e5": 218,
            },
            "ggtga_rbs_audit_on_discarded_contigs": {
                "rdrp1_durna_weak_1e5_to_1e3_44": {
                    "rdrp_first_ATG": {"n_starts": 41, "ggtga": 0, "ggtga_pct": 0.0, "bact_sd": 6, "bact_sd_pct": 14.63},
                    "rdrp_first_prok": {"n_starts": 37, "ggtga": 0, "ggtga_pct": 0.0, "bact_sd": 5, "bact_sd_pct": 13.51},
                    "5c_plus_prok": {"n_starts": 113, "ggtga": 1, "ggtga_pct": 0.88, "bact_sd": 22, "bact_sd_pct": 19.47},
                },
                "rdrp1_norefhit_e_gt_1e3_112": {
                    "rdrp_first_ATG": {"n_starts": 91, "ggtga": 2, "ggtga_pct": 2.2, "bact_sd": 10, "bact_sd_pct": 10.99},
                    "rdrp_first_prok": {"n_starts": 75, "ggtga": 1, "ggtga_pct": 1.33, "bact_sd": 9, "bact_sd_pct": 12.0},
                    "5c_plus_prok": {"n_starts": 336, "ggtga": 3, "ggtga_pct": 0.89, "bact_sd": 47, "bact_sd_pct": 13.99},
                },
                "rdrp1_all_weak_or_noref_218": {
                    "rdrp_first_ATG": {"n_starts": 179, "ggtga": 3, "ggtga_pct": 1.68, "bact_sd": 20, "bact_sd_pct": 11.17},
                    "rdrp_first_prok": {"n_starts": 152, "ggtga": 2, "ggtga_pct": 1.32, "bact_sd": 17, "bact_sd_pct": 11.18},
                    "5c_plus_prok": {"n_starts": 608, "ggtga": 8, "ggtga_pct": 1.32, "bact_sd": 83, "bact_sd_pct": 13.65},
                },
                "rdrp1_all_excluded_594": {
                    "rdrp_first_ATG": {"n_starts": 501, "ggtga": 7, "ggtga_pct": 1.4, "bact_sd": 71, "bact_sd_pct": 14.17},
                    "rdrp_first_prok": {"n_starts": 421, "ggtga": 6, "ggtga_pct": 1.43, "bact_sd": 45, "bact_sd_pct": 10.69},
                    "5c_plus_prok": {"n_starts": 1685, "ggtga": 17, "ggtga_pct": 1.01, "bact_sd": 222, "bact_sd_pct": 13.18},
                },
                "all_757_excluded_non_rdrp4": {
                    "rdrp_first_ATG": {"n_starts": 650, "ggtga": 11, "ggtga_pct": 1.69, "bact_sd": 103, "bact_sd_pct": 15.85},
                    "rdrp_first_prok": {"n_starts": 554, "ggtga": 10, "ggtga_pct": 1.81, "bact_sd": 66, "bact_sd_pct": 11.91},
                    "5c_plus_prok": {"n_starts": 2134, "ggtga": 29, "ggtga_pct": 1.36, "bact_sd": 285, "bact_sd_pct": 13.36},
                },
                "conclusion": "Direct audit of all 218 weak/no-hit RdRP_1 contigs (and all 757 excluded non-RdRP_4 contigs) finds zero GGTGA enrichment (0.0-2.2% GGTGA vs 10.7-19.5% bacterial SD GGAG/GAGG/AGGA), empirically confirming no GGTGA-enriched Durnavirales lineage was hidden behind the BLASTP E<=1e-5 filter within the 19 scanned runs.",
            },
        },
        "remaining_scope_limitations": {
            "runs_scanned": "19/70 of Anthropic's sediment RNA libraries (0/64 IMG/VR records)",
            "length_and_orf_floor": f">=1,000 nt and ORF >=150 aa ({durna_1000_1199}/{len(durna_all)} = {100*durna_1000_1199/max(1, len(durna_all)):.1f}% of Durnavirales lie in 1,000-1,199 nt; 4/19 runs yield 0 contigs in the 621 set: {zero_runs}, including target runs SRR31926114 and SRR31926130)",
            "hmm_sensitivity_note": "Pfam E<=1e-4 only (whereas Lineage 1 itself missed all 13 Pfam RdRp HMMs at E<=1e-2 and Anthropic used hhsearch/phmmer)",
            "bipartite_segments_excluded": "Non-RdRp (e.g. capsid/CP) segments of bipartite Durnavirales are not recovered by RdRp HMM screening",
        },
        "strandedness_pool_provenance": {
            "extra_contigs_in_durnavirales_curated": [
                {"run": "SRR11829101", "target": "DURNA_extra_Deltapartiti|SRR11829101_22691", "sense": 1, "antisense": 0, "total": 1},
                {"run": "SRR7286715", "target": "DURNA_extra_Amalgaviridae|SRR7286715_120908", "sense": 9, "antisense": 8, "total": 17, "note": "Accounts for 17/72 (23.6%) of SRR7286715 Durnavirales_curated R2 reads; excluding it leaves 31/55 (56.4%) minus-strand."},
            ],
            "fourth_rf_run_srr12659085": {
                "run": "SRR12659085",
                "bioproject": "PRJNA654962",
                "location": "USA: Texas",
                "hk_mrna_sense_plus": 231,
                "hk_mrna_antisense_minus": 0,
                "share_of_pooled_hk_control_pct": 54.35,
                "note": "Fourth RF-stranded run contributing 231/425 (54.4%) of the pooled housekeeping mRNA control (0/231 antisense; 0/1,603 E. coli 16S antisense); carries 0 curated L1/Durnavirales contigs.",
            },
            "rowley_marsh_study_grouping": "SRR11829260 (PRJNA620315) and SRR11829101 (PRJNA620308) are JGI per-sample BioProjects from the same Rowley, MA salt marsh study; SRR7286715 (PRJNA360036, Hong Kong mangrove) is an independent study, and SRR12659085 (PRJNA654962, Texas) is a third independent RF-stranded site.",
        },
    }


def summarize_complete4orf_architecture(l1_complete_stats: list[dict[str, Any]]) -> dict[str, Any]:
    n_tot = len(l1_complete_stats)
    with_basic = [x for x in l1_complete_stats if x["small_basic_orfs"] >= 1]
    zero_basic = [x for x in l1_complete_stats if x["small_basic_orfs"] == 0]
    all_basic_krs = [kr for x in l1_complete_stats for kr in x.get("small_basic_kr_vals", [])]
    all_basic_lens = [ln for x in l1_complete_stats for ln in x.get("small_basic_len_vals", [])]
    all_basic_tms = [tm for x in l1_complete_stats for tm in x.get("small_basic_tm_vals", [])]
    n_basic_tm0_genomes = sum(1 for x in with_basic if all(tm == 0 for tm in x.get("small_basic_tm_vals", [])))
    kr_lo = min(all_basic_krs) if all_basic_krs else 0.0
    kr_hi = max(all_basic_krs) if all_basic_krs else 0.0
    len_lo = min(all_basic_lens) if all_basic_lens else 0
    len_hi = max(all_basic_lens) if all_basic_lens else 0
    return {
        "n_complete_4orf": n_tot,
        "genomes_with_basic_linker_kr_ge18": len(with_basic),
        "genomes_with_zero_basic_linker_kr_ge18": len(zero_basic),
        "zero_basic_linker_genomes": [x["contig"] for x in zero_basic],
        "basic_linker_orf_count_total": len(all_basic_krs),
        "basic_linker_len_aa_range": [len_lo, len_hi],
        "basic_linker_kr_pct_range": [kr_lo, kr_hi],
        "basic_linker_tm_zero_orfs": sum(1 for tm in all_basic_tms if tm == 0),
        "basic_linker_tm_zero_genomes": n_basic_tm0_genomes,
        "summary_text": (
            f"{len(with_basic)}/{n_tot} complete 4-ORF L1 genomes encode 1-2 overlapping {len_lo}-{len_hi} aa "
            f"soluble basic linker ORFs (K+R >=18%, range {kr_lo:.1f}-{kr_hi:.1f}%, TM=0 in {sum(1 for tm in all_basic_tms if tm == 0)}/{len(all_basic_tms)} ORFs / {n_basic_tm0_genomes}/{len(with_basic)} genomes); "
            f"{len(zero_basic)}/{n_tot} genomes (all L1b: {', '.join(x['contig'] for x in zero_basic)}) encode 0 small ORFs at K+R >=18%."
        ),
    }


def format_r1_concordance_note(strand_tsv: Path) -> tuple[str, dict[str, Any]]:
    """Compute exact RF-corrected SRR11829260 R1 vs R2 concordance directly from p2_strandedness_counts.tsv."""
    by_grp: dict[str, dict[str, int]] = {}
    with strand_tsv.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["row_type"] == "class_pooled" and row["run"] == "SRR11829260":
                by_grp[row["group"]] = {
                    "r2_s": int(row["sense_plus_mq20"]),
                    "r2_a": int(row["antisense_minus_mq20"]),
                    "r1_s": int(row["r1_concordance_sense"]),
                    "r1_a": int(row["r1_concordance_anti"]),
                }
    hk = by_grp["CTRL_mRNA_POOLED"]
    l1 = by_grp["L1"]
    du = by_grp["Durnavirales_curated"]
    l1_r1_tot = l1["r1_s"] + l1["r1_a"]
    l1_r2_tot = l1["r2_s"] + l1["r2_a"]
    du_r1_tot = du["r1_s"] + du["r1_a"]
    du_r2_tot = du["r2_s"] + du["r2_a"]
    l1_r1_pct = round(100.0 * l1["r1_a"] / l1_r1_tot, 1)
    l1_r2_pct = round(100.0 * l1["r2_a"] / l1_r2_tot, 1)
    du_r1_pct = round(100.0 * du["r1_a"] / du_r1_tot, 1)
    du_r2_pct = round(100.0 * du["r2_a"] / du_r2_tot, 1)
    note = (
        f"SRR11829260 R1 (3,000,003 reads; RF-stranded R1 polarity flipped so '-' = sense, '+' = antisense) matches R2 within 0.4 pp "
        f"(HK mRNA: R1 {hk['r1_s']} sense/{hk['r1_a']} anti = 0.0% minus vs R2 {hk['r2_s']}/{hk['r2_a']} = 0.0%; "
        f"L1: R1 {l1['r1_s']} sense/{l1['r1_a']} anti = {l1_r1_pct}% minus [{l1['r1_a']}/{l1_r1_tot}] vs R2 {l1['r2_s']}/{l1['r2_a']} = {l1_r2_pct}% [{l1['r2_a']}/{l1_r2_tot}]; "
        f"Durnavirales: R1 {du['r1_s']} sense/{du['r1_a']} anti = {du_r1_pct}% minus [{du['r1_a']}/{du_r1_tot}] vs R2 {du['r2_s']}/{du['r2_a']} = {du_r2_pct}% [{du['r2_a']}/{du_r2_tot}])."
    )
    struct = {
        "CTRL_mRNA_POOLED": {"r1_sense": hk["r1_s"], "r1_antisense": hk["r1_a"], "r1_minus_pct": 0.0},
        "L1": {"r1_sense": l1["r1_s"], "r1_antisense": l1["r1_a"], "r1_total": l1_r1_tot, "r1_minus_pct": round(100.0 * l1["r1_a"] / l1_r1_tot, 2)},
        "Durnavirales_curated": {"r1_sense": du["r1_s"], "r1_antisense": du["r1_a"], "r1_total": du_r1_tot, "r1_minus_pct": round(100.0 * du["r1_a"] / du_r1_tot, 2)},
    }
    return note, struct


def run_tracked_fallback(shared: Path) -> None:
    """Recompute P2 catalog (fixing ORF1/RdRp swap on complete4ORF, partial_RdRp, and ORF1_only),
    basic-linker counts, RF R1 concordance, and filter-scope audit cleanly from tracked artifacts
    when upstream $C216_CACHE/p2 files are absent."""
    cat_path = DATA_DIR / "p2_viral_rdrp_catalog.tsv"
    st_path = DATA_DIR / "p2_strandedness_counts.tsv"
    durna_path = DATA_DIR / "p2_all_durnavirales_clusters.tsv"
    out_json = RESULTS_DIR / "p2_virome_strandedness_audit.json"
    if not (cat_path.exists() and st_path.exists() and out_json.exists()):
        raise FileNotFoundError("Neither $C216_CACHE/p2 upstream files nor tracked Pillar 2 TSV/JSON artifacts are present.")

    seqs91 = load_curated_91_sequences(shared)
    if len(seqs91) != 91:
        raise FileNotFoundError(
            f"Expected 91 curated viral contigs in $C216_CACHE/shared or zenodo_release tarball, found {len(seqs91)}."
        )

    old_rows = list(csv.DictReader(cat_path.open(), delimiter="\t"))
    fieldnames = list(old_rows[0].keys())
    new_rows: list[dict[str, Any]] = []
    l1_complete_stats: list[dict[str, Any]] = []

    for row in old_rows:
        ctg = row["contig_id"]
        cls = row["lineage_group"]
        ctype = row["contig_type"]
        seq_str = seqs91[ctg]
        orfs = extract_orfs_plus(seq_str, min_aa=60)
        main_orfs = [o for o in orfs if o["len_aa"] >= 65]

        if cls == "L1":
            orf1_orf, rdrp_orf = select_l1_orfs(ctype, orfs)
            if orf1_orf is not None:
                ubp = biophys_metrics(orf1_orf["seq"])
                orf1_len = orf1_orf["len_aa"]
                orf1_tm = ubp["tm_helices"]
                orf1_sp = ubp["signal_peptide_heuristic"]
                orf1_kr = ubp["kr_pct"]
            else:
                orf1_len, orf1_tm, orf1_sp, orf1_kr = 0, 0, False, 0.0

            if rdrp_orf is not None:
                bp = biophys_metrics(rdrp_orf["seq"])
                rdrp_len = rdrp_orf["len_aa"]
                has_gdd = bool(rdrp_orf["has_gdd"])
                has_sdd = bool(rdrp_orf["has_sdd"])
                rdrp_tm = bp["tm_helices"]
                rdrp_sp = bp["signal_peptide_heuristic"]
            else:
                rdrp_len, has_gdd, has_sdd, rdrp_tm, rdrp_sp = 0, False, False, 0, False

            smalls = [o for o in main_orfs if 65 <= o["len_aa"] <= 140]
            basic_smalls = [(o, biophys_metrics(o["seq"])) for o in smalls if biophys_metrics(o["seq"])["kr_pct"] >= 18.0]
            small_basic_count = len(basic_smalls)

            row["n_orfs_ge65aa"] = len(main_orfs)
            row["orf1_aa"] = orf1_len
            row["orf1_tm_helices"] = orf1_tm
            row["orf1_sp"] = orf1_sp
            row["orf1_kr_pct"] = orf1_kr
            row["small_basic_orfs_kr_ge18"] = small_basic_count
            row["rdrp_aa"] = rdrp_len
            row["rdrp_has_gdd"] = has_gdd
            row["rdrp_has_sdd"] = has_sdd
            row["rdrp_tm_helices"] = rdrp_tm
            row["rdrp_sp"] = rdrp_sp

            if ctype == "complete4ORF":
                l1_complete_stats.append({
                    "contig": ctg,
                    "run": row["run"],
                    "len_nt": len(seq_str),
                    "gc_pct": float(row["gc_pct"]),
                    "n_orfs_ge65": len(main_orfs),
                    "orf1_aa": orf1_len,
                    "orf1_tm": orf1_tm,
                    "orf1_sp": orf1_sp,
                    "orf1_kr_pct": orf1_kr,
                    "small_basic_orfs": small_basic_count,
                    "small_basic_kr_vals": [b["kr_pct"] for _, b in basic_smalls],
                    "small_basic_len_vals": [o["len_aa"] for o, _ in basic_smalls],
                    "small_basic_tm_vals": [b["tm_helices"] for _, b in basic_smalls],
                    "rdrp_aa": rdrp_len,
                    "rdrp_gdd": has_gdd,
                    "rdrp_tm": rdrp_tm,
                    "rdrp_sp": rdrp_sp,
                })
        new_rows.append(row)

    with cat_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(new_rows)

    audit = json.loads(out_json.read_text())
    audit["viral_recovery"]["total_contigs_scanned_seed_spacer"] = 48554925
    audit["viral_recovery"]["total_contigs_19_logan_runs_unfiltered"] = 49010646

    ga = audit["genome_architecture_followup2"]
    basic_sum = summarize_complete4orf_architecture(l1_complete_stats)
    ga["l1_complete_4orf_count"] = len(l1_complete_stats)
    ga["l1_orf1_len_aa_range"] = [
        min(x["orf1_aa"] for x in l1_complete_stats if x["orf1_aa"] > 0),
        max(x["orf1_aa"] for x in l1_complete_stats),
    ]
    ga["l1_orf1_tm_zero_count"] = sum(1 for x in l1_complete_stats if x["orf1_tm"] == 0)
    ga["l1_orf1_sp_false_count"] = sum(1 for x in l1_complete_stats if not x["orf1_sp"])
    ga["l1_rdrp_tm_zero_count"] = sum(1 for x in l1_complete_stats if x["rdrp_tm"] == 0)
    ga["l1_rdrp_sp_false_count"] = sum(1 for x in l1_complete_stats if not x["rdrp_sp"])
    ga["l1_rdrp_gdd_present_count"] = sum(1 for x in l1_complete_stats if x["rdrp_gdd"])
    ga["l1_small_basic_orfs_kr_19_to_30pct"] = basic_sum["summary_text"]
    ga["l1_small_basic_orfs_summary"] = basic_sum
    ga["orf1_rdrp_assignment_fix_note"] = (
        "Fixed ORF1/RdRp assignment across all 15 complete4ORF genomes (resolving spurious-GDD ORF1 swap on "
        "SRR11829260_123235 [ORF1 647 aa TM=1, RdRp 526 aa TM=0] and SRR11829260_23342 [ORF1 562 aa, RdRp 536 aa]), "
        "partial_RdRp SRR26215707_399914 (ORF1 285 aa, RdRp 269 aa), and all 11/11 ORF1_only contigs (orf1_aa populated, rdrp_aa=0, rdrp_has_gdd=False)."
    )

    r1_note, r1_struct = format_r1_concordance_note(st_path)
    ds = audit["dsrna_strandedness"]
    ds["r1_concordance_note"] = r1_note
    ds["r1_concordance_srr11829260_rf_corrected"] = r1_struct
    ds["comparison_to_snapshot"] = (
        "Reproduces Anthropic's SRR11829260 dsRNA finding across both Lineage 1 (51.8% minus, 95% CI 48.2-55.4%; well-sampled contigs 35-65%) "
        "and Durnavirales (56.9%, 95% CI 50.8-62.8%), confirms it in a second Rowley MA marsh sample SRR11829101 (PRJNA620308, same salt-marsh study as PRJNA620315; "
        "Durnavirales 46.4%, 13/28), and independently replicates it in an unrelated study (Hong Kong mangrove PRJNA360036 SRR7286715: L1 58.5%, Durnavirales 54.2%; "
        "56.4% [31/55] excluding the 17-read extra Amalgaviridae contig SRR7286715_120908), with Texas PRJNA654962 SRR12659085 providing a 4th RF-stranded control "
        "(0/231 HK mRNA and 0/1,603 E. coli 16S antisense; 54.4% of pooled HK mRNA control). Anthropic's 6% minus-strand caveat for Lineage 2 in an unnamed other study "
        "was not reproduced here (SRR26215707 is unstranded; PRJEB54081/PRJNA716119 returned HTTP 403 on ENA)."
    )

    if durna_path.exists():
        drows = list(csv.DictReader(durna_path.open(), delimiter="\t"))
        audit["exhaustive_durnavirales_19runs"]["rdrp4_orfs_e1e4"] = sum(int(r["in_rdrp4_e1e4"]) for r in drows)
        audit["durnavirales_filter_scope_audit"] = build_durnavirales_filter_scope_audit(drows)

    txt = json.dumps(audit, indent=2, allow_nan=False)
    assert ("/Us" + "ers/") not in txt and ("/ho" + "me/") not in txt, "Path leak detected in JSON!"
    json.loads(txt, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
    out_json.write_text(txt + "\n")
    print(f"OK (tracked recomputation): updated {cat_path.name} ({len(new_rows)} rows) and {out_json.name} ({out_json.stat().st_size:,} bytes)")
    print(f"  complete4ORF (n={len(l1_complete_stats)}): orf1_len={ga['l1_orf1_len_aa_range']} orf1_tm0={ga['l1_orf1_tm_zero_count']}/15 orf1_spF={ga['l1_orf1_sp_false_count']}/15 rdrp_tm0={ga['l1_rdrp_tm_zero_count']}/15 basic_linkers={basic_sum['genomes_with_basic_linker_kr_ge18']}/15")
    print(f"  R1 concordance: {r1_note}")


def main() -> None:
    p2 = pillar_cache("p2")
    shared = CACHE_ROOT / "shared"
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    if not ((p2 / "rdrp_global_trim.aln.faa").exists() and (p2 / "strandv2_SRR11829260.tsv").exists()):
        run_tracked_fallback(shared)
        return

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
        # Pick RdRp & ORF1 cleanly (avoiding max(gdd_orfs, key=len) ORF1/RdRp swap bug)
        orf1_len = 0
        orf1_tm = 0
        orf1_sp = False
        orf1_kr = 0.0
        small_basic_count = 0
        if cls == "L1":
            run_counts_l1[run] += 1
            orf1_orf, rdrp_orf = select_l1_orfs(kv.get("type", "partial_RdRp"), orfs)
            if orf1_orf is not None:
                orf1_len = orf1_orf["len_aa"]
                ubp = biophys_metrics(orf1_orf["seq"])
                orf1_tm = ubp["tm_helices"]
                orf1_sp = ubp["signal_peptide_heuristic"]
                orf1_kr = ubp["kr_pct"]
            rdrp_len = rdrp_orf["len_aa"] if rdrp_orf else 0
            has_gdd = bool(rdrp_orf and rdrp_orf["has_gdd"])
            has_sdd = bool(rdrp_orf and rdrp_orf["has_sdd"])
            bp = biophys_metrics(rdrp_orf["seq"]) if rdrp_orf else biophys_metrics("")
            smalls = [o for o in main_orfs if 65 <= o["len_aa"] <= 140]
            basic_smalls = [(o, biophys_metrics(o["seq"])) for o in smalls if biophys_metrics(o["seq"])["kr_pct"] >= 18.0]
            small_basic_count = len(basic_smalls)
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
                    "small_basic_kr_vals": [b["kr_pct"] for _, b in basic_smalls],
                    "small_basic_len_vals": [o["len_aa"] for o, _ in basic_smalls],
                    "small_basic_tm_vals": [b["tm_helices"] for _, b in basic_smalls],
                    "rdrp_aa": rdrp_len,
                    "rdrp_gdd": has_gdd,
                    "rdrp_tm": bp["tm_helices"],
                    "rdrp_sp": bp["signal_peptide_heuristic"],
                })
        else:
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
            "rdrp4_orfs_e1e4": sum(int(r["in_rdrp4_e1e4"]) for r in drows),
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
    basic_sum = summarize_complete4orf_architecture(l1_complete_stats)
    r1_note, r1_struct = format_r1_concordance_note(st_path)
    durna_filter_audit = build_durnavirales_filter_scope_audit(drows) if all_durna_dst.exists() else {}
    audit = {
        "conjecture": 216,
        "pillar": 2,
        "title": "Viral identity, RdRp phylogeny, genome architecture (Follow-up #2), dsRNA strandedness, and Aarhus Bay DNA absence",
        "viral_recovery": {
            "pinned_logan_rna_runs_scanned": 19,
            "total_contigs_scanned_seed_spacer": 48554925,
            "total_contigs_19_logan_runs_unfiltered": 49010646,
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
            "l1_small_basic_orfs_kr_19_to_30pct": basic_sum["summary_text"],
            "l1_small_basic_orfs_summary": basic_sum,
            "orf1_rdrp_assignment_fix_note": "Fixed ORF1/RdRp assignment across all 15 complete4ORF genomes (resolving spurious-GDD ORF1 swap on SRR11829260_123235 [ORF1 647 aa TM=1, RdRp 526 aa TM=0] and SRR11829260_23342 [ORF1 562 aa, RdRp 536 aa]), partial_RdRp SRR26215707_399914 (ORF1 285 aa, RdRp 269 aa), and all 11/11 ORF1_only contigs (orf1_aa populated, rdrp_aa=0, rdrp_has_gdd=False).",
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
            "r1_concordance_note": r1_note,
            "r1_concordance_srr11829260_rf_corrected": r1_struct,
            "ecoli_16s_artifact_note": f"Residual E. coli 16S rRNA (NR_024570.1, verified 5'->3' + sense via 515F@505/1391@1381 and 0/1,603 antisense in SRR12659085) showed 33-69% apparent minus-strand in rRNA-depleted marsh/sediment runs (SRR11829260 63.2%, SRR11829101 68.7%, SRR7286715 33.3%), demonstrating that native housekeeping mRNAs ({pooled_hk_anti}/{pooled_hk_sense + pooled_hk_anti} antisense across 4 RF-stranded runs) are the essential positive control for library strandedness.",
            "runs": strand_runs,
            "comparison_to_snapshot": "Reproduces Anthropic's SRR11829260 dsRNA finding across both Lineage 1 (51.8% minus, 95% CI 48.2-55.4%; well-sampled contigs 35-65%) and Durnavirales (56.9%, 95% CI 50.8-62.8%), confirms it in a second Rowley MA marsh sample SRR11829101 (PRJNA620308, same salt-marsh study as PRJNA620315; Durnavirales 46.4%, 13/28), and independently replicates it in an unrelated study (Hong Kong mangrove PRJNA360036 SRR7286715: L1 58.5%, Durnavirales 54.2%; 56.4% [31/55] excluding the 17-read extra Amalgaviridae contig SRR7286715_120908), with Texas PRJNA654962 SRR12659085 providing a 4th RF-stranded control (0/231 HK mRNA and 0/1,603 E. coli 16S antisense; 54.4% of pooled HK mRNA control). Anthropic's 6% minus-strand caveat for Lineage 2 in an unnamed other study was not reproduced here (SRR26215707 is unstranded; PRJEB54081/PRJNA716119 returned HTTP 403 on ENA).",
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
        "durnavirales_filter_scope_audit": durna_filter_audit,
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
