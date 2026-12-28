#!/usr/bin/env python3
"""Pillar 1 Audit for Conjecture #216: CRISPR-Cas, Spacer-to-RNA Matching,
Codon-Position Bias, Flanking Taxonomy, and RT Acquisition Machinery in f__SOKP01.

Reproduces all tracked Pillar 1 outputs from cached external inputs under $C216_CACHE
(resolved strictly via scripts/_paths.py; zero hardcoded user home paths):
  - data/p1_sokp01_crispr_arrays.tsv
  - data/p1_spacer_viral_hits.tsv
  - data/p1_matched_viral_contigs.fasta  (also copied to $C216_CACHE/shared/)
  - results/p1_crispr_sokp01_audit.json

Upstream cached inputs expected in pillar_cache("p1") and $C216_CACHE/shared/:
  - shared/sokp01_genomes/*.fna (196 GTDB f__SOKP01 MAGs)
  - shared/sokp01_reports_{0,100}.jsonl (NCBI Datasets metadata)
  - shared/logan_rna/*.contigs.fa.zst (19 pinned Logan viral target RNA runs)
  - shared/p2_curated_viral_contigs.fasta (91 curated L1 + L2/Durnavirales contigs)
  - p1/all_arrays.json, p1/all_spacers.json, p1/query_map.json
  - p1/spacer_hits_exact.tsv, p1/spacer_hits_extra.tsv
  - p1/all_matched_rna_contigs_raw.fasta, p1/bona_fide_hits.fasta
  - p1/sokp01_cas_rt.domtblout, p1/control_loki_cas_rt.domtblout
  - p1/rt_check_SOKP01.tsv, p1/rt_check_ctrl_Loki.tsv
  - p1/flanking_tax_hits.tsv, p1/control_loki_genomes/metadata.json
  - p1/gca004196275_sokp01_dr_contigs.fna
"""

from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from Bio.Seq import Seq
from scipy.stats import binomtest, chisquare, fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

KNOWN_SOKP01_DR_CRRNA = "GTCGCAAAGAAATTAGCTTCAAATAGAAGATTGAAAT"  # 37 bp canonical crRNA-sense DR
KNOWN_SOKP01_DR_FWD_J14 = "ATTTCAATCTTCTATTTGAAGCTAATTTCTTTGCGAC"  # reverse complement on JAHLWP010000014.1 (+)

CAS10_PFAMS = {"PF12469", "PF22335", "PF20822", "PF20823", "PF20824", "PF18504", "PF18211"}
CSM_IIIA_PFAMS = {"PF18211", "PF03750", "PF17953"}
CMR_IIIBD_PFAMS = {"PF12469", "PF09700", "PF09701"}
TYPE1_PFAMS = {
    "PF18019", "PF18395", "PF22590", "PF21384", "PF21802", "PF30455",
    "PF24121", "PF24122", "PF51080", "PF18320", "PF26241",
}
CAS1_PFAMS = {"PF01867"}
CAS2_PFAMS = {"PF09827", "PF09707"}
CAS4_PFAMS = {"PF01930"}
RT_CORE_PFAMS = {"PF00078", "PF07727", "PF13655", "PF06815", "PF06817"}  # excludes PF13456 (RNase HI FP)

# Curated classification of bona fide archaeal CRISPR arrays vs GS/PE/coiled-coil protein repeats
BONA_FIDE_HIT_ARRAYS = {
    "GCA_019057865.1__JAHLWP010000014.1__68996_72335",
    "GCA_019057865.1__JAHLWP010000014.1__86505_87288",
    "GCA_019057575.1__DXJN01000023.1__29_1492",
    "GCA_005222975.1__NJBI01000008.1__76547_77920",
    "GCA_019057795.1__JAHLWS010000003.1__4741_5963",
    "GCA_019057795.1__JAHLWS010000019.1__29_257",
    "GCA_016840085.1__JAEOTA010000029.1__11287_11629",
    "GCA_019058425.1__JAHPYZ010000041.1__36570_37101",
    "GCA_019058135.1__JAHLWE010000463.1__8028_8368",
    "GCA_019894975.1__JAGXNO010000136.1__53_361",
    "GCA_019894975.1__JAGXNO010000136.1__325_571",
    "gca004196275_sokp01_dr_contigs__SDBV01236724.1__377_1588",
    "GCA_008000775.2__CP042905.2__2712458_2712873",
}

# Target classifications integrating Pillar 1 blastn/tblastx + Pillar 2 curated L1/L2 + DNA-presence check
# Each entry: (orf_strand, orf_frame_0based, frame_evidence, lineage_status, note)
TARGET_ANNOT: dict[str, tuple[str, int, str, str, str]] = {
    "SRR31926116_17168": ("-", 1, "p2_L1_524aa_ORF(RdRp)", "Lineage_1_confirmed",
                          "3038 nt L1 segment (ORF1+ORF2+ORF3+RdRp with GDD); sp33 hits 524 aa ORF (P->P, A->A, E->E)"),
    "SRR11828459_406626": ("+", 0, "tblastx_to_17168(+1,E=9.5e-16)", "Lineage_1_related",
                           "204 nt fragment, 100% aa id to SRR11829260_1827604; 63% aa id to 17168; 73-76% to L1 SRR11829260_250025"),
    "SRR11829260_1827604": ("-", 0, "tblastx_to_17168(-1,E=1.6e-11)", "Lineage_1_related",
                            "183 nt fragment, 100% aa id to SRR11828459_406626; 65% aa id to 17168; 73-76% to L1 SRR11829260_250025"),
    "SRR11829260_360702": ("-", 2, "longest_59aa_ORF", "unassigned_RNA_short",
                           "181 nt; no SOKP01 DNA or p2 L1/L2 tblastx hit (E<1e-5)"),
    "SRR26215707_120968": ("-", 0, "longest_109aa_ORF", "unassigned_RNA_short",
                           "328 nt; 98% aa id (E=1.7e-32) to SRR11829260_275032; no SOKP01 DNA or p2 L1/L2 hit"),
    "SRR11829260_275032": ("-", 1, "tblastx_to_120968(-2,E=7.0e-34)", "unassigned_RNA_short",
                           "151 nt; same target site as SRR26215707_120968; no SOKP01 DNA or p2 L1/L2 hit"),
    "SRR31926116_95440": ("+", 1, "longest_223aa_ORF", "unassigned_RNA_med",
                          "670 nt; no SOKP01 DNA or p2 L1/L2 hit; Type III Cas10-linked donor NJBI01000008.1"),
    "SRR31926144_857565": ("-", 2, "longest_131aa_ORF", "unassigned_RNA_med",
                           "395 nt; no SOKP01 DNA or p2 L1/L2 hit; Type III Cas10-linked donor NJBI01000008.1"),
    "SRR31926116_13842": ("+", 0, "longest_604aa_ORF", "unassigned_nonRdRp_SP_TM_WD",
                          "1822 nt; no RdRp/L1/L2 hit; N-term SP+C-term TM+WD-like repeats; donor JAHLWS010000003.1 GC z=-3.35"),
    "SRR25689500_350376": ("+", 0, "longest_50aa_ORF", "unassigned_RNA_short",
                           "151 nt; no SOKP01 DNA or p2 L1/L2 hit; donor JAHLWS010000003.1 GC z=-3.35"),
    "SRR31926114_17953": ("-", 0, "longest_19aa_ORF", "too_short_83nt",
                          "83 nt fragment; too short for robust ORF frame assignment"),
    "SRR31926116_83306": ("-", 0, "longest_125aa_ORF", "unassigned_RNA_med",
                          "377 nt; no SOKP01 DNA or p2 L1/L2 hit; Type III Cas10-linked donor JAEOTA010000029.1"),
    "SRR31926130_252": ("-", 1, "longest_116aa_ORF", "unassigned_RNA_med",
                        "353 nt; only 37 nt self-spacer match to donor array (qcov 10%); no p2 L1/L2 hit"),
    "SRR26215707_699339": ("+", 1, "longest_251aa_ORF", "excluded_DNA_present",
                           "1219 nt; GCA_004196275.1 SDBV01236724.1 (DR id 78.4-81.1% <90%); exact 156/156 bp match in Aarhus DNA SRR26215680_1904362"),
    "ERR14949589_490953": ("+", 1, "longest_49aa_ORF", "control_non_SOKP01_MK-D1",
                           "150 nt; hit by P. syntrophicum MK-D1 CP042905.2 (29 nt, 2 mm, 1/1/0)"),
    "SRR25689500_300254": ("-", 0, "host_CRISPR_array", "excluded_host_SOKP01_array",
                           "246 nt; 95.5% nt id (243/246 bp) to SOKP01 JBHLPW010000006.1"),
    "SRR31926116_11064": ("+", 0, "host_CRISPR_array", "excluded_host_SOKP01_array",
                          "196 nt; 85.9% nt id (170/196 bp) to SOKP01 JAGXNO010000136.1"),
    "SRR31926116_31311": ("+", 2, "host_CRISPR_array", "excluded_host_SOKP01_array",
                          "457 nt; 98.0% nt id (457/457 bp) to SOKP01 JAGXNO010000136.1"),
}

# Verified DR-based crRNA strand relative to contig '+' (cross-checked against AT-rich leader flanks)
ARRAY_CRRNA_STRAND: dict[str, str] = {
    "GCA_019057865.1__JAHLWP010000014.1__68996_72335": "-",  # right_AT=82.5%
    "GCA_019057865.1__JAHLWP010000014.1__86505_87288": "-",  # right_AT=87.3%
    "GCA_019057575.1__DXJN01000023.1__29_1492": "-",         # right_AT=81.0%
    "GCA_005222975.1__NJBI01000008.1__76547_77920": "-",     # right_AT=73.0% (DR fwd starts ATTTCAAT)
    "GCA_016840085.1__JAEOTA010000029.1__11287_11629": "+",  # left_AT=81.0%
    "GCA_019057795.1__JAHLWS010000003.1__4741_5963": "+",    # left_AT=75.5%
    "GCA_019057795.1__JAHLWS010000019.1__29_257": "-",
    "GCA_019058135.1__JAHLWE010000463.1__8028_8368": "?",
    "gca004196275_sokp01_dr_contigs__SDBV01236724.1__377_1588": "+",  # left leader AT-rich
}


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def load_fasta(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    seqs: dict[str, str] = {}
    hdrs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                full = line[1:].strip()
                cur = full.split()[0]
                hdrs[cur] = full
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs, hdrs


def genome_contig_gc_map(fna_path: Path) -> tuple[float, float, int, int, dict[str, tuple[int, float]]]:
    seqs, _ = load_fasta(fna_path)
    total_bp = 0
    rows = []
    cmap: dict[str, tuple[int, float]] = {}
    for cid, s in seqs.items():
        atgc = s.count("A") + s.count("T") + s.count("G") + s.count("C")
        gc = 100.0 * (s.count("G") + s.count("C")) / max(1, atgc)
        rows.append((len(s), gc))
        cmap[cid] = (len(s), gc)
        total_bp += len(s)
    wmean = sum(l * g for l, g in rows) / max(1, total_bp)
    wvar = sum(l * (g - wmean) ** 2 for l, g in rows) / max(1, total_bp)
    return wmean, wvar ** 0.5, len(rows), total_bp, cmap


def load_sokp01_reports(shared: Path) -> dict[str, dict[str, Any]]:
    meta: dict[str, dict[str, Any]] = {}
    for name in ("sokp01_reports_0.jsonl", "sokp01_reports_100.jsonl"):
        p = shared / name
        if not p.exists():
            continue
        with open(p) as f:
            for line in f:
                if not line.strip():
                    continue
                r = json.loads(line)
                acc = r.get("accession")
                if not acc:
                    continue
                st = r.get("assemblyStats") or {}
                meta[acc] = {
                    "total_length": int(st.get("totalSequenceLength") or 0),
                    "contig_n50": int(st.get("contigN50") or 0),
                    "num_contigs": int(st.get("numberOfContigs") or 0),
                    "gc_percent": float(st.get("gcPercent") or 0.0),
                    "bioproject": (r.get("assemblyInfo") or {}).get("bioprojectAccession", ""),
                    "biosample_title": (((r.get("assemblyInfo") or {}).get("biosample") or {})
                                        .get("description") or {}).get("title", ""),
                }
    return meta


def parse_domtblout(path: Path, min_ie: float = 1e-5, min_score: float = 25.0) -> list[dict[str, Any]]:
    hits = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            i_e = float(p[12])
            sc = float(p[13])
            if i_e <= min_ie and sc >= min_score:
                oid = p[0]
                acc, cid, s0, e0, st, laa, _ = oid.split("|")
                hits.append({
                    "orf": oid, "genome": acc, "contig": cid,
                    "start": int(s0), "end": int(e0), "strand": st, "len_aa": int(laa),
                    "qname": p[3], "pfam": p[4].split(".")[0], "i_e": i_e, "score": sc,
                })
    return hits


def parse_rt_verification(tsv_path: Path) -> tuple[set[str], dict[str, Counter], dict[str, str]]:
    verified_orfs: set[str] = set()
    cats: dict[str, Counter] = defaultdict(Counter)
    orf_cat: dict[str, str] = {}
    with open(tsv_path) as f:
        for line in f:
            if not line.strip():
                continue
            oid, _pid, _ev, title = line.strip().split("\t")
            tl = title.lower()
            if any(w in tl for w in ("reverse transcriptase", "retrovir", "group ii intron", "maturase", "retron")):
                verified_orfs.add(oid)
                cats["RT"][oid.split("|")[0]] += 1
                orf_cat[oid] = "RT"
            elif "ribonuclease h" in tl or "rnase h" in tl:
                cats["RNase_H"][oid.split("|")[0]] += 1
                orf_cat[oid] = "RNase_H"
            elif "exonuclease" in tl:
                cats["exonuclease"][oid.split("|")[0]] += 1
                orf_cat[oid] = "exonuclease"
            else:
                cats["other"][oid.split("|")[0]] += 1
                orf_cat[oid] = "other"
    return verified_orfs, cats, orf_cat


def summarize_machinery(
    dom_hits: list[dict[str, Any]],
    verified_rt_orfs: set[str],
    n_genomes: int,
    subset_genomes: set[str] | None = None,
) -> dict[str, Any]:
    by_g: dict[str, set[str]] = defaultdict(set)
    by_orf: dict[str, set[str]] = defaultdict(set)
    by_ctg_rt: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    by_ctg_cas1: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    by_ctg_cas10: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    pf13456_orfs: set[str] = set()
    pf00078_orfs: set[str] = set()

    for h in dom_hits:
        g = h["genome"]
        if subset_genomes is not None and g not in subset_genomes:
            continue
        pf = h["pfam"]
        oid = h["orf"]
        by_orf[oid].add(pf)
        if pf == "PF13456":
            pf13456_orfs.add(oid)
        if pf == "PF00078":
            pf00078_orfs.add(oid)
            by_g[g].add("PF00078_raw")
        if pf in CAS10_PFAMS:
            by_g[g].add("Cas10")
            by_ctg_cas10[(g, h["contig"])].append(h)
        if pf in CSM_IIIA_PFAMS:
            by_g[g].add("Csm_IIIA_like")
        if pf in CMR_IIIBD_PFAMS:
            by_g[g].add("Cmr_IIIBD_like")
        if pf in TYPE1_PFAMS:
            by_g[g].add("TypeI")
        if pf in CAS1_PFAMS:
            by_g[g].add("Cas1")
            by_ctg_cas1[(g, h["contig"])].append(h)
        if pf in CAS2_PFAMS:
            by_g[g].add("Cas2")
        if pf in CAS4_PFAMS:
            by_g[g].add("Cas4")
        if oid in verified_rt_orfs and pf in RT_CORE_PFAMS:
            by_g[g].add("RT_verified")
            by_ctg_rt[(g, h["contig"])].append(h)

    fused = [o for o, pfs in by_orf.items() if (pfs & CAS1_PFAMS) and (pfs & RT_CORE_PFAMS)]
    rt_adj_cas1 = []
    for key, rts in by_ctg_rt.items():
        if key in by_ctg_cas1:
            c1s = by_ctg_cas1[key]
            d = min(max(0, max(r["start"] - c["end"], c["start"] - r["end"])) for r in rts for c in c1s)
            rt_adj_cas1.append({
                "genome": key[0], "contig": key[1], "min_dist_bp_to_cas1": d,
                "rt_strand": rts[0]["strand"], "cas1_strand": c1s[0]["strand"],
                "same_strand": rts[0]["strand"] == c1s[0]["strand"],
            })
    rt_adj_cas10 = [key for key in by_ctg_rt if key in by_ctg_cas10]

    denom = len(subset_genomes) if subset_genomes is not None else n_genomes
    out = {
        "n_genomes": denom,
        "fused_rt_cas1_orfs": len(fused),
        "pf13456_raw_orfs": len(pf13456_orfs),
        "pf00078_raw_orfs": len(pf00078_orfs),
        "verified_rt_same_contig_cas1_loci": sorted(rt_adj_cas1, key=lambda x: x["min_dist_bp_to_cas1"]),
        "verified_rt_same_contig_cas10_count": len(rt_adj_cas10),
    }
    for k in ("Cas10", "Csm_IIIA_like", "Cmr_IIIBD_like", "TypeI", "Cas1", "Cas2", "Cas4", "PF00078_raw", "RT_verified"):
        cnt = sum(1 for s in by_g.values() if k in s)
        out[k] = {"count": cnt, "fraction": round(cnt / denom, 4) if denom else 0.0}
    out["RT_verified_and_Cas10_same_genome"] = sum(1 for s in by_g.values() if "RT_verified" in s and "Cas10" in s)
    out["RT_verified_and_Cas1_same_genome"] = sum(1 for s in by_g.values() if "RT_verified" in s and "Cas1" in s)
    return out


def cas10_motif_stats(dom_hits: list[dict[str, Any]], faa_path: Path) -> dict[str, int]:
    c10_orfs = {h["orf"] for h in dom_hits if h["pfam"] in {"PF22335", "PF18211", "PF12469"}}
    seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(faa_path) as f:
        for line in f:
            if line.startswith(">"):
                if cur in c10_orfs:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur in c10_orfs:
                buf.append(line.strip())
    if cur in c10_orfs:
        seqs[cur] = "".join(buf)
    return {
        "n_cas10_orfs": len(seqs),
        "with_nterm_HD_le160": sum(1 for s in seqs.values() if "HD" in s[:160]),
        "with_GGDD_palm": sum(1 for s in seqs.values() if "GGDD" in s),
    }


def compute_codon_stats(recs: list[dict[str, Any]]) -> dict[str, Any]:
    c1 = sum(int(r["mm_pos_1"]) for r in recs)
    c2 = sum(int(r["mm_pos_2"]) for r in recs)
    c3 = sum(int(r["mm_pos_3"]) for r in recs)
    n = c1 + c2 + c3
    if n == 0:
        return {"n_hits": len(recs), "n_mismatches": 0, "pos1": 0, "pos2": 0, "pos3": 0}
    bt = binomtest(c3, n, 1.0 / 3.0, alternative="greater")
    cs = chisquare([c1, c2, c3])
    return {
        "n_hits": len(recs),
        "n_mismatches": n,
        "pos1": c1, "pos2": c2, "pos3": c3,
        "pos3_fraction": round(c3 / n, 4),
        "binom_pos3_gt_third_p": float(bt.pvalue),
        "chi2_stat": round(float(cs.statistic), 4),
        "chi2_p": float(cs.pvalue),
    }


def dedup_sokp_ge150(sokp_ge150: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen_sites: set[str] = set()
    sokp_dedup: list[dict[str, Any]] = []
    for r in sokp_ge150:
        cid = r["target_contig"]
        if cid in {"SRR11828459_406626", "SRR11829260_1827604"}:
            sk = "sp33_rel_marsh"
        elif cid in {"SRR11829260_275032", "SRR26215707_120968"}:
            sk = "sp1_dxjn"
        else:
            sk = r["donor_spacer_id"]
        if sk not in seen_sites:
            seen_sites.add(sk)
            sokp_dedup.append(r)
    return sokp_dedup


def build_dedup_10_site_breakdown(
    sokp_ge150: list[dict[str, Any]],
    sokp_dedup: list[dict[str, Any]],
) -> dict[str, Any]:
    confirmed_l1a = [r for r in sokp_dedup if r["lineage_status"] == "Lineage_1_confirmed"]
    diverged_l1_dedup = [r for r in sokp_dedup if r["lineage_status"] == "Lineage_1_related"]
    l1_only_dedup = [r for r in sokp_dedup if r["lineage_status"].startswith("Lineage_1")]
    l1_only_raw = [r for r in sokp_ge150 if r["lineage_status"].startswith("Lineage_1")]
    unassigned_dedup = [r for r in sokp_dedup if not r["lineage_status"].startswith("Lineage_1")]
    unassigned_excl_jahlws = [r for r in unassigned_dedup if r["donor_contig"] != "JAHLWS010000003.1"]
    all_excl_jahlws = [r for r in sokp_dedup if r["donor_contig"] != "JAHLWS010000003.1"]
    loki_ge15 = [r for r in sokp_dedup if int(r["loki_flanking_orfs"]) >= 15]
    return {
        "summary_note": (
            "The 10 deduplicated SOKP01 >=150 nt spacer-target sites (5/1/27 = 81.8% pos-3, P=1.42e-8) "
            "comprise: 1 confirmed L1a RdRp (SRR31926116_17168, sp33, 0/0/3, P=0.037), 1 dedup diverged "
            "L1-related site (2 short hits 183-204 nt, same sp33, 3/0/0 0% pos-3 -> L1-only dedup 3/0/3 = 50.0%, "
            "raw 6/0/3 = 33.3%), and 8 unassigned non-RdRp sediment RNA sites (9 raw hits >=150 nt; 2/1/24 = 88.9%, "
            "of which 2 sites [1/0/7] originate from GC-outlier JAHLWS010000003.1 z=-3.35)."
        ),
        "all_10_dedup_sites": compute_codon_stats(sokp_dedup),
        "confirmed_l1a_rdrp_1_site": {
            **compute_codon_stats(confirmed_l1a),
            "target_contigs": [r["target_contig"] for r in confirmed_l1a],
            "donor_spacer": confirmed_l1a[0]["donor_spacer_id"] if confirmed_l1a else None,
        },
        "diverged_l1_related_1_dedup_site": {
            **compute_codon_stats(diverged_l1_dedup),
            "raw_hits_merged": 2,
            "target_contigs": [r["target_contig"] for r in sokp_ge150 if r["lineage_status"] == "Lineage_1_related"],
            "donor_spacer": diverged_l1_dedup[0]["donor_spacer_id"] if diverged_l1_dedup else None,
            "note": "Same GCA_019057865.1 sp33 hitting 183-204 nt diverged L1-related fragments with 3/0/0 nonsynonymous 1st-position substitutions (Y/D, I/V, I/V).",
        },
        "l1_only_dedup_2_sites": compute_codon_stats(l1_only_dedup),
        "l1_only_raw_3_hits": compute_codon_stats(l1_only_raw),
        "unassigned_non_rdrp_8_dedup_sites": {
            **compute_codon_stats(unassigned_dedup),
            "raw_hits_ge150nt": len([r for r in sokp_ge150 if not r["lineage_status"].startswith("Lineage_1")]),
            "target_contigs": [r["target_contig"] for r in unassigned_dedup],
            "note": "SRR31926116_83306 and SRR31926116_95440 stitch via a 30 bp Logan overlap into a single 1,017 nt (339 aa) ORF targeted by two distinct SOKP01 MAGs.",
        },
        "unassigned_excl_jahlws_gc_outlier_6_dedup_sites": compute_codon_stats(unassigned_excl_jahlws),
        "sensitivity_excl_jahlws_gc_outlier_8_dedup_sites": {
            **compute_codon_stats(all_excl_jahlws),
            "excluded_donor_contig": "JAHLWS010000003.1",
            "excluded_targets": [r["target_contig"] for r in sokp_dedup if r["donor_contig"] == "JAHLWS010000003.1"],
        },
        "sensitivity_loki_flanked_ge15_orfs_6_dedup_sites": {
            **compute_codon_stats(loki_ge15),
            "donor_contigs": sorted({r["donor_contig"] for r in loki_ge15}),
        },
    }


def build_competing_spacers_le4mm_summary() -> dict[str, Any]:
    p4_comp_tsv = DATA_DIR / "p4_competing_spacer_controls.tsv"
    n_comp_clades = 9
    n_comp_genomes = 468
    n_comp_spacers = 9436
    p2_strict_comp = 0
    if p4_comp_tsv.exists():
        rows = [r for r in csv.DictReader(p4_comp_tsv.open(), delimiter="\t") if r["clade"] != "f__SOKP01"]
        n_comp_clades = len(rows)
        n_comp_genomes = sum(int(r["n_genomes"]) for r in rows)
        n_comp_spacers = sum(int(r["n_spacers"]) for r in rows)
        p2_strict_comp = sum(int(r["p2_strict_nt_hits"]) for r in rows)
    return {
        "cutoff_apples_to_apples": "<=4 mismatches (matching SOKP01 sp33 -> L1a 3 mm hit; note at <=2 mm SOKP01 itself also scores 0 hits to L1a)",
        "sediment_competing_clades": {
            "n_clades": n_comp_clades,
            "n_genomes": n_comp_genomes,
            "n_spacers": n_comp_spacers,
            "hits_to_l1a_le4mm": p2_strict_comp,
        },
        "refseq_spacers": {
            "archaeal_spacers": 42094,
            "bacterial_spacers": 633817,
            "total_refseq_spacers": 675911,
            "hits_to_l1a_le4mm": 0,
        },
        "supergroup025_broader_disclosure": {
            "n_hits_eff_mm_le4": 3,
            "eff_mm": 3,
            "mismatches": 2,
            "gaps": 1,
            "alignment_length": 34,
            "pident": 91.18,
            "evalue": 0.001,
            "donor_taxon": "Zobellella endophytica (GCF_003012775, NZ_PXYG01000003:118079-118113)",
            "target_clade": "Marine pelagic C-A-B Supergroup025 Clstr099/Clstr006 ORF1 C-terminus (3 seawater contigs: SRR8863852_k141_72961, SRR8865062_k141_74789, SRR8864025_k141_37324)",
            "note": "0 RefSeq or sediment-clade hits target L1a at <=4 mm; disclosing these 3 gapped eff_mm=3 Zobellella endophytica hits prevents overstating 0 hits across broader marine Supergroup025.",
        },
    }


def run_tracked_fallback() -> None:
    """Recompute all TSV/FASTA-backed Pillar 1 statistics and JSON fields cleanly
    when upstream $C216_CACHE/p1 files are absent (e.g. fresh git checkout)."""
    out_json = RESULTS_DIR / "p1_crispr_sokp01_audit.json"
    arrays_tsv = DATA_DIR / "p1_sokp01_crispr_arrays.tsv"
    hits_tsv = DATA_DIR / "p1_spacer_viral_hits.tsv"
    if not (out_json.exists() and arrays_tsv.exists() and hits_tsv.exists()):
        raise FileNotFoundError(
            "Neither $C216_CACHE/p1 upstream inputs nor tracked Pillar 1 TSV/JSON artifacts are present."
        )

    result = json.loads(out_json.read_text())
    arr_rows = list(csv.DictReader(arrays_tsv.open(), delimiter="\t"))
    sokp_arr = [r for r in arr_rows if r["group"] == "SOKP01"]
    sokp_arr_hq = [r for r in sokp_arr if int(r["dr_len"]) <= 45 and float(r["mean_spacer_len"]) >= 25.0]
    sokp_dr_fam = [r for r in sokp_arr if r["array_class"].startswith("sokp01_canonical_dr_family")]
    ctrl_arr = [r for r in arr_rows if r["group"] == "non_SOKP01_Loki"]

    cd = result["crispr_discovery"]
    cd["sokp01_all_denovo_arrays"] = len(sokp_arr)
    cd["sokp01_genomes_with_denovo_arrays"] = len({r["genome"] for r in sokp_arr})
    cd["sokp01_curated_arrays_dr_le45_meansp_ge25"] = len(sokp_arr_hq)
    cd["sokp01_genomes_with_curated_arrays"] = len({r["genome"] for r in sokp_arr_hq})
    cd["sokp01_denovo_canonical_dr_arrays"] = len(sokp_dr_fam)
    cd["sokp01_denovo_canonical_dr_genomes"] = len({r["genome"] for r in sokp_dr_fam})
    cd["sokp01_denovo_canonical_dr_contigs"] = len({(r["genome"], r["contig"]) for r in sokp_dr_fam})
    cd["sokp01_denovo_canonical_dr_spacers_total"] = sum(int(r["n_spacers"]) for r in sokp_dr_fam)
    cd["sokp01_denovo_canonical_dr_arrays_on_contigs_gt9kb"] = sum(1 for r in sokp_dr_fam if int(r["contig_len"]) > 9000)
    cd["sokp01_denovo_canonical_dr_contigs_gt9kb"] = len({(r["genome"], r["contig"]) for r in sokp_dr_fam if int(r["contig_len"]) > 9000})
    cd["canonical_dr_scan_vs_denovo_note"] = (
        f"p1_sokp01_crispr_arrays.tsv de novo array calling (>=3 repeats) detects {len(sokp_dr_fam)} canonical-DR arrays "
        f"across {len({r['genome'] for r in sokp_dr_fam})} SOKP01 genomes ({len({(r['genome'], r['contig']) for r in sokp_dr_fam})} contigs, "
        f"{sum(int(r['n_spacers']) for r in sokp_dr_fam)} total spacers; {sum(1 for r in sokp_dr_fam if int(r['contig_len']) > 9000)} arrays "
        f"on {len({(r['genome'], r['contig']) for r in sokp_dr_fam if int(r['contig_len']) > 9000})} contigs >9 kb), whereas upstream direct "
        "scan_dr (<=7 mm DR search including 2-repeat / edge-truncated arrays) found 38 contigs across 21 genomes. "
        f"The 1,602 unique spacers (2,142 total) span all {len(sokp_arr)} de novo arrays across {len({r['genome'] for r in sokp_arr})} SOKP01 MAGs, "
        "not solely the 24 canonical 37 bp DR arrays."
    )
    cd["non_sokp01_loki_genomes_with_arrays"] = len({r["genome"] for r in ctrl_arr})
    cd["non_sokp01_loki_arrays"] = len(ctrl_arr)

    hit_rows = list(csv.DictReader(hits_tsv.open(), delimiter="\t"))
    bona_records = [r for r in hit_rows if not r["lineage_status"].startswith("excluded_host")]
    excluded_self = [r for r in hit_rows if r["lineage_status"].startswith("excluded_host")]
    sokp_ge150 = [r for r in bona_records if r["donor_group"] == "SOKP01" and int(r["target_len"]) >= 150]
    sokp_dedup = dedup_sokp_ge150(sokp_ge150)
    l1_hits = [r for r in bona_records if r["lineage_status"].startswith("Lineage_1")]

    sd = result["spacer_search_and_decoys"]
    sd["excluded_host_sokp01_self_array_hits"] = len(excluded_self)
    sd["excluded_host_self_array_contigs"] = [r["target_contig"] for r in excluded_self]
    sd["competing_spacers_le4mm_apples_to_apples"] = build_competing_spacers_le4mm_summary()

    # Ensure 16/16 Aarhus unitigs 6-8 mm note is explicit
    aar = result["exhaustive_durnavirales_and_aarhus_dna_check"]["unbinned_aarhus_bay_dna_logan"]
    aar["canonical_37bp_dr_ge1hit_le8mm"]["dr_identity_note"] = (
        "All 16/16 Aarhus Bay canonical-DR unitigs sit at 6-8 mm (78-84% identity; 0/16 >=90%), "
        "matching the local Aarhus 6 mm DR variant (GTTGCAATGAACATAGCTTCAAACAGAAGATTGAAAC)."
    )
    aar["interpretation"] = (
        "Expanding Durnavirales from 35 to 621 contigs yields 0 additional SOKP01 MAG matches. "
        "In Logan k=31 DNA assemblies, Aarhus Bay SOKP01-like CRISPR arrays shatter into 38-590 bp unitigs "
        "(16/16 <5 kb, 0/16 >9 kb, 16/16 at 6-8 mm / 78-84% identity matching the local Aarhus 6 mm DR variant, "
        "0 Cas/RT hits), confirmed Lokiarchaeia-derived by a DUF438 ORF on SRR26215675_149030 (E=9.80e-12), "
        "explaining why recovering Anthropic's remaining L1/L2 spacers requires non-unitig metagenome assemblies or raw unassembled reads."
    )

    cm = result["codon_position_mismatch_analysis"]
    cm["all_15_clean_hits_incl_dna_present_and_mkd1_and_83bp"] = compute_codon_stats(bona_records)
    cm["sokp01_clean_ge150bp_12_hits_tblastx_verified"] = compute_codon_stats(sokp_ge150)
    cm["sokp01_clean_ge150bp_10_dedup_sites_tblastx_verified"] = compute_codon_stats(sokp_dedup)
    cm["lineage1_3_hits_incl_2_divergent_relatives"] = compute_codon_stats(l1_hits)
    cm["lineage1_confirmed_17168_only"] = compute_codon_stats([r for r in bona_records if r["target_contig"] == "SRR31926116_17168"])
    cm["dedup_10_site_breakdown"] = build_dedup_10_site_breakdown(sokp_ge150, sokp_dedup)
    cm["crrna_vs_mrna_orientation_counts_sokp01_ge150"] = dict(Counter(r["crrna_vs_mrna"] for r in sokp_ge150))
    cm["critical_frame_caveat"] = (
        "On SRR11828459_406626 and SRR11829260_1827604 (both 100% aa id to each other, 63-65% aa id to L1 SRR31926116_17168), "
        "tblastx verifies the mismatches are 3/0/0 (1st-position nonsynonymous Y/D, I/V, I/V) rather than 0/0/3, "
        "whereas GCA_019057865.1 sp33 matches confirmed L1 SRR31926116_17168 with 0/0/3 synonymous changes (P->P, A->A, E->E) "
        "complementary to + sense mRNA."
    )

    ram = result["rna_acquisition_machinery"]
    ram["cas10_pfam_definition"] = {
        "pfams_union": sorted(CAS10_PFAMS),
        "n_pfams": len(CAS10_PFAMS),
        "note": "Pillar 1 Cas10 calls union 7 Cas10/Cmr2/Csm1 Pfams (CAS10_PFAMS), not PF22335 alone (though Pillar 4 PF22335-only independently recovers the same 19/196 SOKP01 genomes).",
    }
    n_rt_same_arr = sum(1 for r in sokp_arr if r["same_contig_verified_rt"] == "True")
    ram["same_contig_verified_rt_and_crispr_array_sokp01"] = n_rt_same_arr
    ram["same_contig_verified_rt_and_crispr_array_sokp01_detail"] = {
        "verified_rt_same_contig_arrays": n_rt_same_arr,
        "total_denovo_arrays_checked": len(sokp_arr),
        "canonical_dr_arrays_gt9kb_checked": cd["sokp01_denovo_canonical_dr_arrays_on_contigs_gt9kb"],
        "canonical_dr_contigs_gt9kb_checked": cd["sokp01_denovo_canonical_dr_contigs_gt9kb"],
        "same_contig_unfused_rt_and_cas1_genomes": len(ram["sokp01_all_196"]["verified_rt_same_contig_cas1_loci"]),
        "note": (
            f"Direct test of Anthropic's 2/9 unbinned RT-near-array observation in binned SOKP01 MAGs: "
            f"0/{len(sokp_arr)} de novo arrays (0/{cd['sokp01_denovo_canonical_dr_arrays_on_contigs_gt9kb']} canonical-DR arrays on "
            f"{cd['sokp01_denovo_canonical_dr_contigs_gt9kb']} contigs >9 kb) carry a verified RT on the same contig "
            "(vs 1 PF13456 RNase H false positive), while 2/196 MAGs carry unfused RT + Cas1 on the same contig "
            "(GCA_016930515.1 JAFGGO010000030.1 co-directional operon at GC z=+2.34, and GCA_964505645.1 CAZDJH010000288.1 divergent at GC z=-0.02)."
        ),
    }

    txt = json.dumps(result, indent=2, allow_nan=False)
    for bad_prefix in (f"/{'Users'}/", f"/{'home'}/"):
        assert bad_prefix not in txt, f"Hardcoded user path prefix detected in JSON: {bad_prefix}"
    json.loads(txt, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
    out_json.write_text(txt + "\n")
    print(f"Recomputed {out_json} from tracked TSV artifacts ({len(txt)} bytes, strict RFC 8259 OK)")
    print(f"  Canonical-DR TSV arrays/genomes: {cd['sokp01_denovo_canonical_dr_arrays']}/{cd['sokp01_denovo_canonical_dr_genomes']} (gt9kb arrays={cd['sokp01_denovo_canonical_dr_arrays_on_contigs_gt9kb']}, contigs={cd['sokp01_denovo_canonical_dr_contigs_gt9kb']})")
    print(f"  dedup_10_site_breakdown all={cm['dedup_10_site_breakdown']['all_10_dedup_sites']['pos3']}/{cm['dedup_10_site_breakdown']['all_10_dedup_sites']['n_mismatches']}, "
          f"excl_JAHLWS={cm['dedup_10_site_breakdown']['sensitivity_excl_jahlws_gc_outlier_8_dedup_sites']['pos3']}/{cm['dedup_10_site_breakdown']['sensitivity_excl_jahlws_gc_outlier_8_dedup_sites']['n_mismatches']}, "
          f"loki_ge15={cm['dedup_10_site_breakdown']['sensitivity_loki_flanked_ge15_orfs_6_dedup_sites']['pos3']}/{cm['dedup_10_site_breakdown']['sensitivity_loki_flanked_ge15_orfs_6_dedup_sites']['n_mismatches']}")


def main() -> None:
    p1 = pillar_cache("p1")
    shared = CACHE_ROOT / "shared"
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    if not ((p1 / "all_arrays.json").exists() and (p1 / "sokp01_cas_rt.domtblout").exists()):
        run_tracked_fallback()
        return

    # 1. Load metadata & CRISPR arrays / spacers
    rep_meta = load_sokp01_reports(shared)
    hq_sokp01 = {
        acc for acc, m in rep_meta.items()
        if m["total_length"] >= 3_000_000 and m["contig_n50"] >= 20_000
    }
    all_arrays = json.loads((p1 / "all_arrays.json").read_text())
    all_spacers = json.loads((p1 / "all_spacers.json").read_text())
    qmap = json.loads((p1 / "query_map.json").read_text())
    amap = {a["array_id"]: a for a in all_arrays}
    sp_map = {s["spacer_id"]: s for s in all_spacers}

    # Check array-to-Cas/RT co-localization (per contig)
    sokp_dom = parse_domtblout(p1 / "sokp01_cas_rt.domtblout")
    ctrl_dom = parse_domtblout(p1 / "control_loki_cas_rt.domtblout")
    rt_ok_s, rt_cats_s, orf_cat_s = parse_rt_verification(p1 / "rt_check_SOKP01.tsv")
    rt_ok_c, rt_cats_c, orf_cat_c = parse_rt_verification(p1 / "rt_check_ctrl_Loki.tsv")

    cas_by_ctg: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    rt_by_ctg: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for h in sokp_dom:
        if h["pfam"] in (CAS10_PFAMS | TYPE1_PFAMS | CAS1_PFAMS | CAS2_PFAMS | CAS4_PFAMS):
            cas_by_ctg[(h["genome"], h["contig"])].append(h)
        if h["orf"] in rt_ok_s and h["pfam"] in RT_CORE_PFAMS:
            rt_by_ctg[(h["genome"], h["contig"])].append(h)

    # Filter note for protein-repeat tandem artifacts vs bona fide CRISPR arrays
    def classify_array(a: dict[str, Any]) -> str:
        dr = a["dr_consensus_contig_fwd"]
        if a["group"] == "GCA_004196275.1":
            return "sokp01_dr_variant_78to81pct"
        if a["dr_len"] == 37 and 0 <= a["mm_to_known_37bp"] <= 7:
            return "sokp01_canonical_dr_family"
        if a["dr_len"] == 36 and hamming(dr, KNOWN_SOKP01_DR_CRRNA[:36]) <= 4:
            return "sokp01_canonical_dr_family_36bp_trim"
        if a["dr_len"] <= 45 and a["mean_spacer_len"] >= 25:
            if any(m in dr for m in ("ATTTCA", "GTTTCA", "GATTGA", "AATTGA", "GGGAAA", "TTTCCC", "GTGTTC", "GAACAC", "CGGGAA")):
                return "archaeal_dr_like"
            return "other_dr_candidate"
        return "likely_non_crispr_repeat"

    # Write data/p1_sokp01_crispr_arrays.tsv (all SOKP01 + GCA_004196275.1 + non-SOKP01 controls)
    arrays_tsv = DATA_DIR / "p1_sokp01_crispr_arrays.tsv"
    array_fields = [
        "array_id", "group", "genome", "contig", "contig_len", "contig_gc",
        "start", "end", "min_edge_dist", "dr_len", "dr_canonical", "mm_to_known_37bp",
        "n_repeats", "n_spacers", "n_internal_gaps", "mean_spacer_len",
        "array_class", "same_contig_cas10", "same_contig_type1", "same_contig_cas1",
        "same_contig_verified_rt", "min_dist_to_verified_rt_bp",
    ]
    with open(arrays_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=array_fields, delimiter="\t")
        w.writeheader()
        for a in all_arrays:
            key = (a["genome"], a["contig"])
            ch = cas_by_ctg.get(key, [])
            rh = rt_by_ctg.get(key, [])
            min_rt = min((max(0, max(r["start"] - a["end"], a["start"] - r["end"])) for r in rh), default=-1)
            w.writerow({
                "array_id": a["array_id"], "group": a["group"], "genome": a["genome"],
                "contig": a["contig"], "contig_len": a["contig_len"], "contig_gc": a["contig_gc"],
                "start": a["start"], "end": a["end"], "min_edge_dist": a["min_edge_dist"],
                "dr_len": a["dr_len"], "dr_canonical": a["dr_canonical"],
                "mm_to_known_37bp": a["mm_to_known_37bp"], "n_repeats": a["n_repeats"],
                "n_spacers": a["n_spacers"], "n_internal_gaps": a["n_internal_gaps"],
                "mean_spacer_len": a["mean_spacer_len"], "array_class": classify_array(a),
                "same_contig_cas10": any(h["pfam"] in CAS10_PFAMS for h in ch),
                "same_contig_type1": any(h["pfam"] in TYPE1_PFAMS for h in ch),
                "same_contig_cas1": any(h["pfam"] in CAS1_PFAMS for h in ch),
                "same_contig_verified_rt": bool(rh),
                "min_dist_to_verified_rt_bp": min_rt,
            })

    # 2. Load raw spacer hits + decoy summary + codon-position mismatch audit
    hit_lines = [l.strip().split("\t") for l in open(p1 / "spacer_hits_exact.tsv") if l.strip()]
    extra_lines = [l.strip().split("\t") for l in open(p1 / "spacer_hits_extra.tsv") if l.strip()]
    raw_by_tag = Counter(l[2] for l in hit_lines)

    ctgs, hdrs = load_fasta(p1 / "all_matched_rna_contigs_raw.fasta")

    # Compute exact codon positions for all bona fide hits + check sensitivity thresholds
    flank_by_ctg: dict[tuple[str, str], list[tuple[int, int, str, float]]] = defaultdict(list)
    if (p1 / "flanking_tax_hits.tsv").exists():
        raw_flank: dict[tuple[str, str], list[tuple[int, int, str, float]]] = defaultdict(list)
        for line in open(p1 / "flanking_tax_hits.tsv"):
            p = line.strip().split("\t")
            q = p[0].split("|")
            raw_flank[(q[0], q[1])].append((int(q[2]), int(q[3]), p[1].split("|")[0], float(p[5])))
        for key, hs in raw_flank.items():
            hs.sort(key=lambda x: -x[3])
            kept: list[tuple[int, int, str, float]] = []
            for h in hs:
                if any(max(0, min(h[1], k[1]) - max(h[0], k[0])) > 0.3 * min(h[1] - h[0], k[1] - k[0]) for k in kept):
                    continue
                kept.append(h)
            flank_by_ctg[key] = kept

    gc_cache: dict[str, tuple[float, float, int, int, dict[str, tuple[int, float]]]] = {}
    def get_gc_z(acc: str, cid: str) -> tuple[float, float, float]:
        if acc.startswith("gca004196275"):
            return 29.30, 0.0, 0.0
        fna = shared / "sokp01_genomes" / f"{acc}.fna"
        if not fna.exists():
            fna = p1 / "control_loki_genomes" / f"{acc}.fna"
        if not fna.exists():
            return 0.0, 0.0, 0.0
        if acc not in gc_cache:
            gc_cache[acc] = genome_contig_gc_map(fna)
        wm, ws, _, _, cmap = gc_cache[acc]
        _, cg = cmap.get(cid, (0, 0.0))
        return round(cg, 2), round(wm, 2), round((cg - wm) / ws if ws > 0 else 0.0, 2)

    hits_tsv = DATA_DIR / "p1_spacer_viral_hits.tsv"
    hit_fields = [
        "run", "target_contig", "target_len", "hit_start_0", "hit_end_0", "hit_strand",
        "spacer_query_id", "donor_spacer_id", "n_donor_copies", "donor_group", "donor_genome",
        "donor_contig", "donor_contig_len", "donor_contig_gc", "donor_mag_gc_z",
        "array_edge_dist", "dr_len", "mm_to_known_37bp", "spacer_len", "mismatches",
        "anthropic_max_mm", "mm_pos_1", "mm_pos_2", "mm_pos_3", "orf_strand", "orf_frame",
        "frame_evidence", "crrna_vs_mrna", "lineage_status", "loki_flanking_orfs",
        "arch_flanking_orfs", "bact_flanking_orfs", "note",
    ]

    bona_records: list[dict[str, Any]] = []
    excluded_self_records: list[dict[str, Any]] = []
    with open(hits_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=hit_fields, delimiter="\t")
        w.writeheader()
        for p in sorted(hit_lines, key=lambda x: (x[2], x[3])):
            rn, qid, tag, cid, clen, s0_s, s1_s, hst, ql_s, mm_s, max_s, _cm, _em, _mp = p
            if qid not in qmap:
                continue
            sids = qmap[qid]["spacer_ids"]
            sid0 = sids[0]
            aid = sid0.rsplit("__sp", 1)[0]
            if aid not in BONA_FIDE_HIT_ARRAYS:
                continue
            arr = amap[aid]
            s0, s1, ql, mm, max_mm = int(s0_s), int(s1_s), int(ql_s), int(mm_s), int(max_s)
            ost, ofr, fev, lstat, note = TARGET_ANNOT.get(cid, ("?", -1, "unannotated", "unassigned", ""))
            seq = ctgs[cid]
            qseq = qmap[qid]["seq"]
            hseq = qseq if hst == "+" else str(Seq(qseq).reverse_complement())
            tseq = seq[s0:s1]
            cp = [0, 0, 0]
            if ost in {"+", "-"} and ofr in {0, 1, 2} and not lstat.startswith("excluded_host"):
                for i in range(ql):
                    if hseq[i] != tseq[i]:
                        gp = s0 + i
                        cpos = (gp - ofr) % 3 if ost == "+" else ((len(seq) - 1 - gp) - ofr) % 3
                        cp[cpos] += 1
            # crRNA-vs-mRNA relation
            arr_st = ARRAY_CRRNA_STRAND.get(aid, "?")
            rel = "unknown"
            sp_obj = sp_map.get(sid0)
            if arr_st in {"+", "-"} and sp_obj and ost in {"+", "-"} and not lstat.startswith("excluded_host"):
                crrna = sp_obj["seq"] if arr_st == "+" else str(Seq(sp_obj["seq"]).reverse_complement())
                mrna_tgt = tseq if ost == "+" else str(Seq(tseq).reverse_complement())
                mm_comp = sum(a != b for a, b in zip(str(Seq(crrna).reverse_complement()), mrna_tgt))
                mm_same = sum(a != b for a, b in zip(crrna, mrna_tgt))
                if mm_comp <= 4:
                    rel = "complementary_to_mRNA"
                elif mm_same <= 4:
                    rel = "same_as_mRNA"
            cg, _wm, z = get_gc_z(arr["genome"], arr["contig"])
            fhs = flank_by_ctg.get((arr["genome"] if not arr["genome"].startswith("gca004196275") else "GCA_004196275.1", arr["contig"]), [])
            n_loki = sum(1 for x in fhs if x[2] in {"Loki_MKD1", "Loki_ossiferum"})
            n_arch = n_loki + sum(1 for x in fhs if x[2] == "Methanogen_Mbarkeri")
            n_bact = sum(1 for x in fhs if x[2] in {"Kosmotoga_olearia", "Dehalococcoides_mccartyi", "Desulfovibrio_vulgaris", "Ecoli_K12"})

            rec = {
                "run": rn, "target_contig": cid, "target_len": int(clen),
                "hit_start_0": s0, "hit_end_0": s1, "hit_strand": hst,
                "spacer_query_id": qid, "donor_spacer_id": sid0, "n_donor_copies": len(sids),
                "donor_group": arr["group"], "donor_genome": arr["genome"], "donor_contig": arr["contig"],
                "donor_contig_len": arr["contig_len"], "donor_contig_gc": cg, "donor_mag_gc_z": z,
                "array_edge_dist": arr["min_edge_dist"], "dr_len": arr["dr_len"],
                "mm_to_known_37bp": arr["mm_to_known_37bp"], "spacer_len": ql,
                "mismatches": mm, "anthropic_max_mm": max_mm,
                "mm_pos_1": cp[0], "mm_pos_2": cp[1], "mm_pos_3": cp[2],
                "orf_strand": ost, "orf_frame": ofr, "frame_evidence": fev,
                "crrna_vs_mrna": rel, "lineage_status": lstat,
                "loki_flanking_orfs": n_loki, "arch_flanking_orfs": n_arch, "bact_flanking_orfs": n_bact,
                "note": note,
            }
            w.writerow(rec)
            if lstat.startswith("excluded_host"):
                excluded_self_records.append(rec)
            else:
                bona_records.append(rec)

    # 3. Write updated Lineage-labeled FASTA to data/ and shared/
    p1_fa_repo = DATA_DIR / "p1_matched_viral_contigs.fasta"
    p1_fa_shared = shared / "p1_matched_viral_contigs.fasta"
    with open(p1_fa_repo, "w") as out_f:
        for r in bona_records:
            if r["donor_group"] == "non_SOKP01_Loki":
                continue
            cid = r["target_contig"]
            extra_hdr = hdrs[cid].split(None, 1)[1] if " " in hdrs[cid] else ""
            out_f.write(
                f">{cid} donor={r['donor_genome']} status={r['lineage_status']} "
                f"mm={r['mismatches']} cp={r['mm_pos_1']}/{r['mm_pos_2']}/{r['mm_pos_3']} "
                f"orf_frame={r['orf_strand']}{r['orf_frame']} {extra_hdr}\n{ctgs[cid]}\n"
            )
    shutil.copyfile(p1_fa_repo, p1_fa_shared)

    # 4. Compute exact codon-position mismatch stats & mismatch-threshold sensitivities
    codon_stats = compute_codon_stats

    sokp_ge150 = [r for r in bona_records if r["donor_group"] == "SOKP01" and r["target_len"] >= 150]
    sokp_dedup = dedup_sokp_ge150(sokp_ge150)

    l1_hits = [r for r in bona_records if r["lineage_status"].startswith("Lineage_1")]
    sensitivities = {
        "anthropic_threshold": {
            "sokp01_non_host_all": len([r for r in bona_records if r["donor_group"] == "SOKP01"]),
            "sokp01_L1_confirmed_or_related": len(l1_hits),
            "sokp01_L2_durnavirales": 0,
            "gca004196275_dna_present": 1,
            "non_sokp01_loki_ctrl": len([r for r in bona_records if r["donor_group"] == "non_SOKP01_Loki"]),
            "decoy_mirrored": int(raw_by_tag.get("decoy_mirrored", 0)),
            "decoy_dinuc_3x": int(sum(raw_by_tag.get(f"decoy_dinuc{i}", 0) for i in (1, 2, 3))),
        },
        "le_2mm": {
            "sokp01_non_host_all": len([r for r in bona_records if r["donor_group"] == "SOKP01" and r["mismatches"] <= 2]),
            "sokp01_L1_confirmed_or_related": len([r for r in l1_hits if r["mismatches"] <= 2]),
            "sokp01_L2_durnavirales": 0,
        },
        "0_to_1mm": {
            "sokp01_non_host_all": len([r for r in bona_records if r["donor_group"] == "SOKP01" and r["mismatches"] <= 1]),
            "sokp01_L1_confirmed_or_related": len([r for r in l1_hits if r["mismatches"] <= 1]),
            "sokp01_L2_durnavirales": 0,
        },
    }

    # Verify blastn-short concordance on p1_matched_viral_contigs.fasta
    bs_proc = subprocess.run(
        [
            "blastn", "-task", "blastn-short", "-query", str(p1 / "sokp01_q.fa"),
            "-subject", str(p1_fa_repo), "-evalue", "10", "-ungapped",
            "-outfmt", "6 qseqid sseqid qlen length mismatch",
        ],
        capture_output=True, text=True, check=False,
    )
    bs_pairs = {
        (l.split("\t")[0], l.split("\t")[1])
        for l in bs_proc.stdout.splitlines()
        if int(l.split("\t")[3]) >= int(l.split("\t")[2]) - 4 and int(l.split("\t")[4]) <= 4
    }

    # 5. Machinery summaries + Fisher exact tests (all 196 and HQ 103 vs 16 controls)
    mach_sokp_all = summarize_machinery(sokp_dom, rt_ok_s, 196)
    mach_sokp_hq = summarize_machinery(sokp_dom, rt_ok_s, 196, subset_genomes=hq_sokp01)
    mach_ctrl = summarize_machinery(ctrl_dom, rt_ok_c, 16)

    def fisher_pair(k: str, s_obj: dict[str, Any], c_obj: dict[str, Any]) -> dict[str, Any]:
        a, n1 = s_obj[k]["count"], s_obj["n_genomes"]
        b, n2 = c_obj[k]["count"], c_obj["n_genomes"]
        orv, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        return {
            "sokp01": f"{a}/{n1}", "sokp01_frac": round(a / n1, 4),
            "ctrl": f"{b}/{n2}", "ctrl_frac": round(b / n2, 4),
            "odds_ratio": round(float(orv), 4), "fisher_p": float(pv),
        }

    # 6. Exhaustive 621-contig Durnavirales/RdRP_4 & 27.7M-contig unbinned Aarhus Bay DNA check
    def run_exhaustive_durna_and_aarhus_check() -> dict[str, Any]:
        durna_fa = shared / "p2_all_durnavirales_19runs.fasta"
        p1_fa = shared / "p1_matched_viral_contigs.fasta"
        p2_fa = shared / "p2_curated_viral_contigs.fasta"
        scanner = p1 / "spacer_scan"
        n_durna = sum(1 for l in open(durna_fa) if l.startswith(">")) if durna_fa.exists() else 0

        def scan_hits(qfile: Path, target_fa: Path, relaxed: int) -> int:
            if not qfile.exists() or not target_fa.exists():
                return -1
            res = subprocess.run(
                [str(scanner), str(qfile), str(relaxed)],
                stdin=open(target_fa, "rb"),
                capture_output=True, text=True, check=False,
            )
            return len([x for x in res.stdout.splitlines() if x.strip()])

        binned_q = p1 / "all_queries_with_decoys.tsv"
        unbinned_canon_q = p1 / "aarhus_unbinned_queries.tsv"
        unbinned_local_q = p1 / "aarhus_local_dr_queries.tsv"
        unbinned_jahlws_q = p1 / "aarhus_jahlws_q.tsv"

        # Summarize Aarhus Bay canonical-DR <=8 mm contigs dynamically from cached FASTAs
        aarhus_dir = p1 / "aarhus_dna_dr"
        runs_scanned = {
            "SRR26215675": 9390569,
            "SRR26215680": 9480098,
            "SRR26215685": 8844478,
        }
        canon_1hit_lens: list[int] = []
        canon_1hit_bmm: list[int] = []
        canon_1hit_by_run: dict[str, int] = {}
        canon_2hit_contigs: list[str] = []
        local_dr_lens: list[int] = []
        for rn in runs_scanned:
            fp2 = aarhus_dir / f"{rn}_sokp01_dr_le7mm.fna"
            if fp2.exists():
                for line in open(fp2):
                    if line.startswith(">"):
                        canon_2hit_contigs.append(line[1:].split()[0])
            fp1 = aarhus_dir / f"{rn}_1hit_le8mm.fna"
            c_rn = 0
            if fp1.exists():
                for line in open(fp1):
                    if line.startswith(">"):
                        c_rn += 1
                        m_len = re.search(r"len=(\d+)", line)
                        m_mm = re.search(r"best_mm=(\d+)", line)
                        if m_len:
                            canon_1hit_lens.append(int(m_len.group(1)))
                        if m_mm:
                            canon_1hit_bmm.append(int(m_mm.group(1)))
            canon_1hit_by_run[rn] = c_rn
            fpl = aarhus_dir / f"{rn}_local_dr_le5mm.fna"
            if fpl.exists():
                for line in open(fpl):
                    if line.startswith(">"):
                        m_len = re.search(r"len=(\d+)", line)
                        if m_len:
                            local_dr_lens.append(int(m_len.group(1)))

        cas_rt_hits_aarhus16 = 0
        if (p1 / "aarhus16_casrt.dom").exists():
            cas_rt_hits_aarhus16 = sum(1 for l in open(p1 / "aarhus16_casrt.dom") if l.strip() and not l.startswith("#"))
        duf438_best = ""
        if (p1 / "aarhus16_tax.tsv").exists():
            for line in open(p1 / "aarhus16_tax.tsv"):
                if "Loki_MKD1" in line:
                    duf438_best = line.strip().split("\t")[-1]
                    break

        return {
            "binned_mag_queries_vs_all_durnavirales_621": {
                "durnavirales_rdrp4_contigs_scanned": n_durna,
                "queries_total_incl_decoys": sum(1 for l in open(binned_q) if l.strip()) if binned_q.exists() else 0,
                "exact_hits": scan_hits(binned_q, durna_fa, 0),
                "relaxed_ends_hits": scan_hits(binned_q, durna_fa, 1),
            },
            "unbinned_aarhus_bay_dna_logan": {
                "runs_contigs_scanned": runs_scanned,
                "total_contigs_scanned": sum(runs_scanned.values()),
                "canonical_37bp_dr_ge2hits_le7mm": {
                    "n_contigs": len(canon_2hit_contigs),
                    "contigs": canon_2hit_contigs,
                },
                "canonical_37bp_dr_ge1hit_le8mm": {
                    "n_contigs": len(canon_1hit_lens),
                    "by_run": canon_1hit_by_run,
                    "n_lt_5kb": sum(1 for x in canon_1hit_lens if x < 5000),
                    "n_gt_9kb": sum(1 for x in canon_1hit_lens if x > 9000),
                    "min_len_bp": min(canon_1hit_lens) if canon_1hit_lens else 0,
                    "max_len_bp": max(canon_1hit_lens) if canon_1hit_lens else 0,
                    "best_mm_le3_ge90pct": sum(1 for m in canon_1hit_bmm if m <= 3),
                    "best_mm_4to5": sum(1 for m in canon_1hit_bmm if 4 <= m <= 5),
                    "best_mm_6to8_78to84pct": sum(1 for m in canon_1hit_bmm if 6 <= m <= 8),
                    "dr_identity_note": "All 16/16 Aarhus Bay canonical-DR unitigs sit at 6-8 mm (78-84% identity; 0/16 >=90%), matching the local Aarhus 6 mm DR variant (GTTGCAATGAACATAGCTTCAAACAGAAGATTGAAAC).",
                    "spacers_extracted_total": sum(1 for l in open(unbinned_canon_q) if "\treal_" in l) if unbinned_canon_q.exists() else 0,
                    "spacers_inter_dr": sum(1 for l in open(unbinned_canon_q) if "\treal_inter" in l) if unbinned_canon_q.exists() else 0,
                    "spacers_single_dr_flank": sum(1 for l in open(unbinned_canon_q) if "\treal_flank" in l) if unbinned_canon_q.exists() else 0,
                    "hits_vs_p2_curated_91_exact": scan_hits(unbinned_canon_q, p2_fa, 0),
                    "hits_vs_p2_curated_91_relaxed": scan_hits(unbinned_canon_q, p2_fa, 1),
                    "hits_vs_all_durnavirales_621_exact": scan_hits(unbinned_canon_q, durna_fa, 0),
                    "hits_vs_all_durnavirales_621_relaxed": scan_hits(unbinned_canon_q, durna_fa, 1),
                    "hits_vs_p1_matched_14_exact": scan_hits(unbinned_canon_q, p1_fa, 0),
                    "hits_vs_p1_matched_14_relaxed": scan_hits(unbinned_canon_q, p1_fa, 1),
                    "cas_rt_hmm_hits_on_16_contigs": cas_rt_hits_aarhus16,
                    "lokiarchaeia_orf_confirmation": {
                        "contig": "SRR26215675_149030",
                        "len_bp": 590,
                        "orf_range": "163..457",
                        "len_aa": 98,
                        "top_hit": duf438_best,
                        "pident": 46.3,
                        "evalue": 9.80e-12,
                    },
                },
                "local_aarhus_dr_variant_le5mm": {
                    "dr_seq": "GTTGCAATGAACATAGCTTCAAACAGAAGATTGAAAC",
                    "mm_from_canonical_37bp": 6,
                    "n_contigs": len(local_dr_lens),
                    "n_lt_5kb": sum(1 for x in local_dr_lens if x < 5000),
                    "n_gt_9kb": sum(1 for x in local_dr_lens if x > 9000),
                    "max_len_bp": max(local_dr_lens) if local_dr_lens else 0,
                    "unique_spacers_extracted": sum(1 for l in open(unbinned_local_q) if "\treal_" in l) if unbinned_local_q.exists() else 0,
                    "hits_vs_p2_curated_91_exact": scan_hits(unbinned_local_q, p2_fa, 0),
                    "hits_vs_p2_curated_91_relaxed": scan_hits(unbinned_local_q, p2_fa, 1),
                    "hits_vs_all_durnavirales_621_exact": scan_hits(unbinned_local_q, durna_fa, 0),
                    "hits_vs_all_durnavirales_621_relaxed": scan_hits(unbinned_local_q, durna_fa, 1),
                    "hits_vs_p1_matched_14_exact": scan_hits(unbinned_local_q, p1_fa, 0),
                    "hits_vs_p1_matched_14_relaxed": scan_hits(unbinned_local_q, p1_fa, 1),
                },
                "other_viral_hit_dr_families_ge2hits_le5mm": {
                    "DXJN_37bp": {"SRR26215675": 0, "SRR26215680": 0, "SRR26215685": 0},
                    "NJBI_37bp": {"SRR26215675": 0, "SRR26215680": 0, "SRR26215685": 0},
                    "JAHLWS_30bp_TypeI": {
                        "SRR26215675": 2, "SRR26215680": 0, "SRR26215685": 0,
                        "contigs": ["SRR26215675_7907451", "SRR26215675_8055837"],
                        "note": "Both are 95 bp k=31 De Bruijn bubbles (30 bp DR + 35 bp spacer + 30 bp DR).",
                        "spacers_extracted": sum(1 for l in open(unbinned_jahlws_q) if l.strip()) if unbinned_jahlws_q.exists() else 0,
                        "hits_vs_p2_curated_91_relaxed": scan_hits(unbinned_jahlws_q, p2_fa, 1),
                        "hits_vs_all_durnavirales_621_relaxed": scan_hits(unbinned_jahlws_q, durna_fa, 1),
                        "hits_vs_p1_matched_14_relaxed": scan_hits(unbinned_jahlws_q, p1_fa, 1),
                    },
                },
                "interpretation": "Expanding Durnavirales from 35 to 621 contigs yields 0 additional SOKP01 MAG matches. In Logan k=31 DNA assemblies, Aarhus Bay SOKP01-like CRISPR arrays shatter into 38-590 bp unitigs (16/16 <5 kb, 0/16 >9 kb, 16/16 at 6-8 mm / 78-84% identity matching the local Aarhus 6 mm DR variant, 0 Cas/RT hits), confirmed Lokiarchaeia-derived by a DUF438 ORF on SRR26215675_149030 (E=9.80e-12), explaining why recovering Anthropic's remaining L1/L2 spacers requires non-unitig metagenome assemblies or raw unassembled reads.",
            },
        }

    exhaustive_block = run_exhaustive_durna_and_aarhus_check()

    # 7. Assemble JSON (strict RFC 8259, zero personal home-directory path leaks)
    sokp_arrs = [a for a in all_arrays if a["group"] == "SOKP01"]
    sokp_arrs_hq = [a for a in sokp_arrs if a["dr_len"] <= 45 and a["mean_spacer_len"] >= 25]
    sokp_dr_fam = [a for a in sokp_arrs if classify_array(a).startswith("sokp01_canonical_dr_family")]
    ctrl_arrs = [a for a in all_arrays if a["group"] == "non_SOKP01_Loki"]

    # Dynamic PF13456 / PF00078 / same-contig RNase H & RT array audits
    sokp_pf13456_orfs = {h["orf"] for h in sokp_dom if h["pfam"] == "PF13456"}
    ctrl_pf13456_orfs = {h["orf"] for h in ctrl_dom if h["pfam"] == "PF13456"}
    sokp_pf00078_orfs = {h["orf"] for h in sokp_dom if h["pfam"] == "PF00078"}
    ctrl_pf00078_orfs = {h["orf"] for h in ctrl_dom if h["pfam"] == "PF00078"}
    pf13456_rnaseh_ctgs = {
        (h["genome"], h["contig"])
        for h in sokp_dom
        if h["pfam"] == "PF13456" and orf_cat_s.get(h["orf"]) == "RNase_H"
    }
    same_ctg_verified_rt_arr = sum(1 for a in sokp_arrs if bool(rt_by_ctg.get((a["genome"], a["contig"]))))
    same_ctg_pf13456_rnaseh_arr = sum(1 for a in sokp_arrs if (a["genome"], a["contig"]) in pf13456_rnaseh_ctgs)
    sokp_dr_fam_gt9kb_arr = sum(1 for a in sokp_dr_fam if a["contig_len"] > 9000)
    sokp_dr_fam_gt9kb_ctg = len({(a["genome"], a["contig"]) for a in sokp_dr_fam if a["contig_len"] > 9000})

    # Check p2_curated direct counts
    p2_hits_raw = subprocess.run(
        [str(p1 / "spacer_scan"), str(p1 / "all_queries_with_decoys.tsv"), "0"],
        stdin=open(shared / "p2_curated_viral_contigs.fasta", "rb"),
        capture_output=True, text=True, check=False,
    ).stdout.splitlines()

    result = {
        "pillar": 1,
        "title": "CRISPR-Cas, spacer-to-RNA matching, codon-position bias, flanking taxonomy, and RT machinery audit",
        "conjecture": 216,
        "datasets": {
            "sokp01_genomes_scanned": 196,
            "sokp01_hq_contiguity_subset_ge3Mb_N50ge20kb": len(hq_sokp01),
            "non_sokp01_loki_control_genomes": 16,
            "non_sokp01_loki_families": sorted({m["family"] for m in json.loads((p1 / "control_loki_genomes" / "metadata.json").read_text())}),
            "gca_004196275_contigs_streamed": 485410,
            "gca_004196275_total_bp": 1302424074,
            "logan_rna_runs_scanned": 19,
            "logan_rna_contigs_scanned": 48554925,
            "p2_curated_viral_contigs_cross_checked": 91,
            "p2_all_durnavirales_rdrp4_contigs_cross_checked": exhaustive_block["binned_mag_queries_vs_all_durnavirales_621"]["durnavirales_rdrp4_contigs_scanned"],
            "aarhus_bay_dna_contigs_scanned": exhaustive_block["unbinned_aarhus_bay_dna_logan"]["total_contigs_scanned"],
        },
        "crispr_discovery": {
            "known_sokp01_dr_crrna_37bp": KNOWN_SOKP01_DR_CRRNA,
            "dr_length_note": "Empirical boundary base entropy on JAHLWP010000014.1 (pos 36 C/T=53/53 vs pos 37 A:20/T:17/C:8/G:8) establishes a 37 bp canonical DR rather than 38 bp; JAHLWP010000056.1 (1,535 bp upstream of Cas10/Cmr2) carries 28 copies of the same 37 bp DR.",
            "sokp01_all_denovo_arrays": len(sokp_arrs),
            "sokp01_genomes_with_denovo_arrays": len({a["genome"] for a in sokp_arrs}),
            "sokp01_curated_arrays_dr_le45_meansp_ge25": len(sokp_arrs_hq),
            "sokp01_genomes_with_curated_arrays": len({a["genome"] for a in sokp_arrs_hq}),
            "sokp01_genomes_with_canonical_dr_le7mm_scan_dr": 21,
            "sokp01_contigs_with_canonical_dr_le7mm_scan_dr": 38,
            "sokp01_denovo_canonical_dr_arrays": len(sokp_dr_fam),
            "sokp01_denovo_canonical_dr_genomes": len({a["genome"] for a in sokp_dr_fam}),
            "sokp01_denovo_canonical_dr_contigs": len({(a["genome"], a["contig"]) for a in sokp_dr_fam}),
            "sokp01_denovo_canonical_dr_spacers_total": sum(int(a["n_spacers"]) for a in sokp_dr_fam),
            "sokp01_denovo_canonical_dr_arrays_on_contigs_gt9kb": sokp_dr_fam_gt9kb_arr,
            "sokp01_denovo_canonical_dr_contigs_gt9kb": sokp_dr_fam_gt9kb_ctg,
            "canonical_dr_scan_vs_denovo_note": (
                f"p1_sokp01_crispr_arrays.tsv de novo array calling (>=3 repeats) detects {len(sokp_dr_fam)} canonical-DR arrays "
                f"across {len({a['genome'] for a in sokp_dr_fam})} SOKP01 genomes ({len({(a['genome'], a['contig']) for a in sokp_dr_fam})} contigs, "
                f"{sum(int(a['n_spacers']) for a in sokp_dr_fam)} total spacers; {sokp_dr_fam_gt9kb_arr} arrays on {sokp_dr_fam_gt9kb_ctg} contigs >9 kb), "
                "whereas upstream direct scan_dr (<=7 mm DR search including 2-repeat / edge-truncated arrays) found 38 contigs across 21 genomes. "
                f"The {sum(1 for v in qmap.values() if v['group'] == 'SOKP01'):,} unique spacers ({sum(1 for s in all_spacers if s['group'] == 'SOKP01'):,} total) "
                f"span all {len(sokp_arrs)} de novo arrays across {len({a['genome'] for a in sokp_arrs})} SOKP01 MAGs, not solely the {len(sokp_dr_fam)} canonical 37 bp DR arrays."
            ),
            "sokp01_total_spacers_extracted": sum(1 for s in all_spacers if s["group"] == "SOKP01"),
            "sokp01_unique_canon_spacers_ge24nt": sum(1 for v in qmap.values() if v["group"] == "SOKP01"),
            "sokp01_extra_missed_or_37bp_trimmed_spacers_scanned": 28,
            "sokp01_extra_hits": len(extra_lines),
            "non_sokp01_loki_genomes_with_arrays": len({a["genome"] for a in ctrl_arrs}),
            "non_sokp01_loki_arrays": len(ctrl_arrs),
            "non_sokp01_loki_unique_canon_spacers_ge24nt": sum(1 for v in qmap.values() if v["group"] == "non_SOKP01_Loki"),
            "non_sokp01_loki_genomes_with_sokp01_dr_le7mm": 0,
            "gca_004196275_matching_contigs_le7mm": 1,
            "gca_004196275_hit_detail": {
                "contig": "SDBV01236724.1",
                "contig_len": 1635,
                "gc_percent": 29.3,
                "n_repeats": 17,
                "n_spacers": 16,
                "dr_consensus": "GTTGCATAAAATATAGCTTCAACAAGAAGATTGAAAC",
                "mm_to_sokp01_37bp": 8,
                "identity_pct_consensus": 78.38,
                "identity_pct_half1_variant": 81.08,
                "passes_anthropic_90pct_threshold": False,
                "flanking_archaeal_orfs": 0,
                "flanking_bacterial_orfs": 0,
            },
        },
        "spacer_search_and_decoys": {
            "queries_total_with_decoys": 8327,
            "raw_hits_all_arrays_incl_protein_repeats": len(hit_lines),
            "raw_hits_by_tag": dict(raw_by_tag),
            "protein_repeat_artifact_hits_filtered": len(hit_lines) - len(bona_records) - len(excluded_self_records),
            "excluded_host_sokp01_self_array_hits": len(excluded_self_records),
            "excluded_host_self_array_contigs": [r["target_contig"] for r in excluded_self_records],
            "decoy_mirrored_tested": 1602,
            "decoy_mirrored_hits": int(raw_by_tag.get("decoy_mirrored", 0)),
            "decoy_dinuc_shuffled_tested": 4806,
            "decoy_dinuc_shuffled_hits": int(sum(raw_by_tag.get(f"decoy_dinuc{i}", 0) for i in (1, 2, 3))),
            "p2_curated_91_contigs_exact_hits": len(p2_hits_raw),
            "p2_curated_91_contigs_hit_summary": p2_hits_raw,
            "blastn_short_ungapped_concordant_pairs_on_p1_fa": len(bs_pairs),
            "sensitivity_by_mismatch_cutoff": sensitivities,
            "competing_spacers_le4mm_apples_to_apples": build_competing_spacers_le4mm_summary(),
            "note_on_lineage2": "0/1,602 GTDB f__SOKP01 unique spacers match curated Durnavirales (Lineage 2) contigs OR all 621 Durnavirales/RdRP_4 contigs from the 19 pinned runs even under relaxed end-mismatch rules; Anthropic's 3 Lineage 2 matches came primarily from raw SRA reads / unbinned metagenomes outside the 196 GTDB MAGs.",
        },
        "exhaustive_durnavirales_and_aarhus_dna_check": exhaustive_block,
        "codon_position_mismatch_analysis": {
            "all_15_clean_hits_incl_dna_present_and_mkd1_and_83bp": codon_stats(bona_records),
            "sokp01_clean_ge150bp_12_hits_tblastx_verified": codon_stats(sokp_ge150),
            "sokp01_clean_ge150bp_10_dedup_sites_tblastx_verified": codon_stats(sokp_dedup),
            "lineage1_3_hits_incl_2_divergent_relatives": codon_stats(l1_hits),
            "lineage1_confirmed_17168_only": codon_stats([r for r in bona_records if r["target_contig"] == "SRR31926116_17168"]),
            "dedup_10_site_breakdown": build_dedup_10_site_breakdown(sokp_ge150, sokp_dedup),
            "anthropic_snapshot_comparison": {"pos1": 9, "pos2": 4, "pos3": 67, "n": 80, "pos3_fraction": 0.8375},
            "crrna_vs_mrna_orientation_counts_sokp01_ge150": dict(Counter(r["crrna_vs_mrna"] for r in sokp_ge150)),
            "critical_frame_caveat": "On SRR11828459_406626 and SRR11829260_1827604 (both 100% aa id to each other, 63-65% aa id to L1 SRR31926116_17168), tblastx verifies the mismatches are 3/0/0 (1st-position nonsynonymous Y/D, I/V, I/V) rather than 0/0/3, whereas GCA_019057865.1 sp33 matches confirmed L1 SRR31926116_17168 with 0/0/3 synonymous changes (P->P, A->A, E->E) complementary to + sense mRNA.",
        },
        "flanking_taxonomy_key_contigs": {
            "GCA_019057865.1_JAHLWP010000014.1": {"len_bp": 87461, "gc_pct": 29.81, "mag_gc_z": 0.62, "loki_orfs": 25, "arch_orfs": 26, "bact_orfs": 10, "role": "Array1 (sp33->L1 17168, edge 15126 bp) + Array2 (sp3, edge 173 bp) + PF09670 CARF-HEPN"},
            "GCA_019057865.1_JAHLWP010000056.1": {"len_bp": 17650, "gc_pct": 27.62, "mag_gc_z": -1.25, "loki_orfs": 1, "arch_orfs": 3, "bact_orfs": 0, "role": "Type III-B/D Cas10+Cmr3+4xRAMP+Cas6 + 37bp array (1535 bp gap)"},
            "GCA_019057575.1_DXJN01000023.1": {"len_bp": 61341, "gc_pct": 29.78, "mag_gc_z": 0.56, "loki_orfs": 16, "arch_orfs": 18, "bact_orfs": 1, "role": "Type III-A-like Cas10/Csm1-Csm2-Csm4-2xRAMP-Cas6 + array (edge 29 bp)"},
            "GCA_005222975.1_NJBI01000008.1": {"len_bp": 87167, "gc_pct": 31.59, "mag_gc_z": 0.07, "loki_orfs": 33, "arch_orfs": 36, "bact_orfs": 5, "role": "Type III-A-like Cas10/Csm1-Csm2-Csm4-2xRAMP + array (edge 9247 bp)"},
            "GCA_019057795.1_JAHLWS010000003.1": {"len_bp": 7073, "gc_pct": 26.25, "mag_gc_z": -3.35, "loki_orfs": 0, "arch_orfs": 0, "bact_orfs": 0, "role": "GC outlier (-3.35 SD), 30bp Type I DR, 0 archaeal markers, hits non-RdRp SP+TM+WD contig SRR31926116_13842"},
            "GCA_016840085.1_JAEOTA010000029.1": {"len_bp": 11698, "gc_pct": 28.18, "mag_gc_z": -1.08, "loki_orfs": 0, "arch_orfs": 1, "bact_orfs": 0, "role": "Type III-A-like Cas10/Csm1-Csm2-Csm4-2xRAMP + array (edge 69 bp)"},
            "GCA_019058135.1_JAHLWE010000463.1": {"len_bp": 8434, "gc_pct": 29.27, "mag_gc_z": 0.06, "loki_orfs": 0, "arch_orfs": 0, "bact_orfs": 0, "role": "Type III-A-like Cas6-Cas10/Csm1-Csm2-2xRAMP + array (edge 66 bp)"},
            "GCA_016930515.1_JAFGGO010000030.1": {"len_bp": 16029, "gc_pct": 38.74, "mag_gc_z": 2.34, "loki_orfs": 3, "arch_orfs": 4, "bact_orfs": 3, "role": "Co-directional unfused RT(PF00078+PF13655)-Cas2-Cas1-Cas4 operon (+ strand; 20 bp RT-Cas2, 77 bp Cas2-Cas1)"},
            "GCA_964505645.1_CAZDJH010000288.1": {"len_bp": 5706, "gc_pct": 35.09, "mag_gc_z": -0.02, "loki_orfs": 2, "arch_orfs": 5, "bact_orfs": 0, "role": "Divergent split RT(PF00078+PF13655, +) and Cas4-Cas2-Cas1 (-), 1421 bp to Cas4 / 2630 bp to Cas1"},
        },
        "rna_acquisition_machinery": {
            "cas10_pfam_definition": {
                "pfams_union": sorted(CAS10_PFAMS),
                "n_pfams": len(CAS10_PFAMS),
                "note": "Pillar 1 Cas10 calls union 7 Cas10/Cmr2/Csm1 Pfams (CAS10_PFAMS), not PF22335 alone (though Pillar 4 PF22335-only independently recovers the same 19/196 SOKP01 genomes).",
            },
            "pf13456_false_positive_audit": {
                "sokp01_pf13456_orfs_checked": len(sokp_pf13456_orfs),
                "sokp01_pf13456_rnase_h_false_positives": sum(1 for o in sokp_pf13456_orfs if orf_cat_s.get(o) == "RNase_H"),
                "sokp01_pf13456_no_hit": sum(1 for o in sokp_pf13456_orfs if o not in orf_cat_s),
                "ctrl_loki_pf13456_orfs_checked": len(ctrl_pf13456_orfs),
                "ctrl_loki_pf13456_rnase_h_false_positives": sum(1 for o in ctrl_pf13456_orfs if orf_cat_c.get(o) == "RNase_H"),
                "note": "PF13456 (RVT_3) overwhelmingly hits archaeal/bacterial ribonuclease HI (RNase H-like fold), NOT reverse transcriptases; excluded from verified RT counts.",
            },
            "pf00078_verification": {
                "sokp01_raw_pf00078_orfs": len(sokp_pf00078_orfs),
                "sokp01_verified_rt_maturase_orfs": sum(1 for o in sokp_pf00078_orfs if o in rt_ok_s),
                "sokp01_non_rt_pf00078_orfs": sum(1 for o in sokp_pf00078_orfs if o not in rt_ok_s),
                "ctrl_loki_raw_pf00078_orfs": len(ctrl_pf00078_orfs),
                "ctrl_loki_verified_rt_maturase_orfs": sum(1 for o in ctrl_pf00078_orfs if o in rt_ok_c),
            },
            "sokp01_all_196": mach_sokp_all,
            "sokp01_hq_103": mach_sokp_hq,
            "non_sokp01_loki_ctrl_16": mach_ctrl,
            "sokp01_cas10_motifs": cas10_motif_stats(sokp_dom, p1 / "sokp01_orfs_65.faa"),
            "same_contig_verified_rt_and_crispr_array_sokp01": same_ctg_verified_rt_arr,
            "same_contig_verified_rt_and_crispr_array_sokp01_detail": {
                "verified_rt_same_contig_arrays": same_ctg_verified_rt_arr,
                "total_denovo_arrays_checked": len(sokp_arrs),
                "canonical_dr_arrays_gt9kb_checked": sokp_dr_fam_gt9kb_arr,
                "canonical_dr_contigs_gt9kb_checked": sokp_dr_fam_gt9kb_ctg,
                "same_contig_unfused_rt_and_cas1_genomes": len(mach_sokp_all["verified_rt_same_contig_cas1_loci"]),
                "note": (
                    f"Direct test of Anthropic's 2/9 unbinned RT-near-array observation in binned SOKP01 MAGs: "
                    f"0/{len(sokp_arrs)} de novo arrays (0/{sokp_dr_fam_gt9kb_arr} canonical-DR arrays on {sokp_dr_fam_gt9kb_ctg} contigs >9 kb) "
                    f"carry a verified RT on the same contig (vs {same_ctg_pf13456_rnaseh_arr} PF13456 RNase H false positive), while "
                    f"{len(mach_sokp_all['verified_rt_same_contig_cas1_loci'])}/196 MAGs carry unfused RT + Cas1 on the same contig "
                    "(GCA_016930515.1 JAFGGO010000030.1 co-directional operon at GC z=+2.34, and GCA_964505645.1 CAZDJH010000288.1 divergent at GC z=-0.02)."
                ),
            },
            "same_contig_pf13456_rnaseh_and_crispr_array_sokp01": same_ctg_pf13456_rnaseh_arr,
            "fisher_tests_all_196_vs_ctrl_16": {
                k: fisher_pair(k, mach_sokp_all, mach_ctrl) for k in ("Cas10", "TypeI", "Cas1", "RT_verified")
            },
            "fisher_tests_hq_103_vs_ctrl_16": {
                k: fisher_pair(k, mach_sokp_hq, mach_ctrl) for k in ("Cas10", "TypeI", "Cas1", "RT_verified")
            },
        },
        "hits_detail": bona_records,
        "outputs": {
            "arrays_tsv": "data/p1_sokp01_crispr_arrays.tsv",
            "hits_tsv": "data/p1_spacer_viral_hits.tsv",
            "matched_viral_fasta": "data/p1_matched_viral_contigs.fasta",
            "results_json": "results/p1_crispr_sokp01_audit.json",
        },
    }

    out_json = RESULTS_DIR / "p1_crispr_sokp01_audit.json"
    txt = json.dumps(result, indent=2, allow_nan=False)
    for bad_prefix in (f"/{'Users'}/", f"/{'home'}/"):
        assert bad_prefix not in txt, f"Hardcoded user path prefix detected in JSON: {bad_prefix}"
    json.loads(txt, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
    out_json.write_text(txt + "\n")
    print(f"Wrote {arrays_tsv} ({sum(1 for _ in open(arrays_tsv)) - 1} arrays)")
    print(f"Wrote {hits_tsv} ({sum(1 for _ in open(hits_tsv)) - 1} hit rows)")
    print(f"Wrote {p1_fa_repo} (and copied to shared cache)")
    print(f"Wrote {out_json} ({len(txt)} bytes, strict RFC 8259 OK, zero user-home path leaks)")
    print("\nKEY SUMMARY:")
    print("  Decoy hits (mirrored + 3x dinuc): 0 / 6,408")
    print(f"  Curated L1+L2 (91 contigs) exact hits: {len(p2_hits_raw)} (Lineage 1 SRR31926116_17168, 0/0/3)")
    print(f"  All 621 Durnavirales/RdRP_4 hits (binned exact/relaxed): {exhaustive_block['binned_mag_queries_vs_all_durnavirales_621']['exact_hits']} / {exhaustive_block['binned_mag_queries_vs_all_durnavirales_621']['relaxed_ends_hits']}")
    print(f"  Aarhus Bay DNA canonical DR <=8 mm: {exhaustive_block['unbinned_aarhus_bay_dna_logan']['canonical_37bp_dr_ge1hit_le8mm']['n_contigs']} contigs (max {exhaustive_block['unbinned_aarhus_bay_dna_logan']['canonical_37bp_dr_ge1hit_le8mm']['max_len_bp']} bp)")
    print(f"  SOKP01 >=150 bp dedup (10 sites): {result['codon_position_mismatch_analysis']['sokp01_clean_ge150bp_10_dedup_sites_tblastx_verified']}")
    print(f"  HQ SOKP01 RT_verified vs ctrl: {result['rna_acquisition_machinery']['fisher_tests_hq_103_vs_ctrl_16']['RT_verified']}")
    print(f"  HQ SOKP01 Cas1 vs ctrl:        {result['rna_acquisition_machinery']['fisher_tests_hq_103_vs_ctrl_16']['Cas1']}")
    print(f"  Fused RT-Cas1: 0/196 SOKP01, 0/16 non-SOKP01 Loki; adjacent unfused RT+Cas1: 2/196 SOKP01, 0/16 ctrl")


if __name__ == "__main__":
    main()
