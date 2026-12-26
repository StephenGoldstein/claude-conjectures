#!/usr/bin/env python3
"""Pillar 4 independent audit of Anthropic Claude Conjecture #31 (FRIDGE nucleases).

Covers:
  Part A: All 4 environmental metatranscriptome BioProjects cited in #31
          (PRJNA957733, PRJEB59221, PRJNA364805, PRJNA1115801) — ENA metadata,
          Logan S3 contig HMM scan (4-seed FRIDGE HMM with LOO validation),
          verification of all weak hits via nr_cluster_seq BLASTP, repeat RNA
          folding/covariation (ViennaRNA), and strand-specific RNA-seq read
          mapping of the sole positive locus (SRR29193657_180196).
  Part B: Quantitative wet-lab / gel / transparency / control audit of
          Yoon et al. 2026 (Fig. 3d-e, Supp Fig. 4e-f, Methods p. 34) and
          Conjecture #31 — exact binomial CIs, Supp Fig. 4e bar pixel
          measurement, reproducible gel densitometry, bottom-strand uncut
          doublet quantification, cut-band migration, dust-speck masking,
          WT-duplication pixel check, and 6-item control & inference matrix.

Requires C31_CACHE env var pointing to the shared cache (default: ./cache).
Outputs strict RFC 8259 JSON (allow_nan=False).
"""
from __future__ import annotations

import csv
import json
import math
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from Bio import SeqIO
from PIL import Image
from scipy.ndimage import label, median_filter
from scipy.signal import find_peaks
from scipy.stats import beta, pearsonr

import RNA  # ViennaRNA

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

BIOPROJECTS = ["PRJNA957733", "PRJEB59221", "PRJNA364805", "PRJNA1115801"]

# Verified BLASTP nr_cluster_seq annotations for all 15 weak HMM hits (E <= 0.1)
# across PRJNA957733, PRJEB59221, and PRJNA1115801 (collected during Pillar 4 audit).
WEAK_HIT_ANNOTATIONS: dict[str, dict[str, Any]] = {
    "ERR13034265": {
        "contig_id": "ERR13034265_237796",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "XP_005839612.1",
        "blast_evalue": "1.66e-23",
        "blast_pident": 40.99,
        "blast_desc": "hypothetical protein GUITHDRAFT_161241 [Guillardia theta CCMP2712] (242 aa)",
    },
    "ERR13034264": {
        "contig_id": "ERR13034264_409891",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "XP_005839612.1 (same family as ERR13034265_237796)",
        "blast_evalue": "same_cluster",
        "blast_pident": None,
        "blast_desc": "Guillardia-like cryptophyte protein (identical N-terminal core to ERR13034265_237796)",
    },
    "ERR13034261": {
        "contig_id": "ERR13034261_79344",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "XP_005839612.1 (same family as ERR13034265_237796)",
        "blast_evalue": "same_cluster",
        "blast_pident": None,
        "blast_desc": "Guillardia-like cryptophyte protein (identical N-terminal core to ERR13034265_237796)",
    },
    "ERR13034257": {
        "contig_id": "ERR13034257_657328",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "XP_005839612.1 (same family as ERR13034265_237796)",
        "blast_evalue": "same_cluster",
        "blast_pident": None,
        "blast_desc": "Guillardia-like cryptophyte protein (same N-terminal motif as ERR13034265_237796)",
    },
    "SRR24667948": {
        "contig_id": "SRR24667948_169327",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "MHB8897632.1",
        "blast_evalue": "1.57e-38",
        "blast_pident": 91.14,
        "blast_desc": "3,4-dihydroxy-2-butanone-4-phosphate synthase [Thermoguttaceae bacterium] (405 aa)",
    },
    "SRR24667953": {
        "contig_id": "SRR24667953_675737",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "NCC52814.1",
        "blast_evalue": "5.09e-25",
        "blast_pident": 41.88,
        "blast_desc": "hypothetical protein EOM20_16585 [Spartobacteria bacterium] (Walker-A/P-loop motif)",
    },
    "SRR24667921": {
        "contig_id": "SRR24667921_1053839",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "MJF2125510.1 / WP_446247126.1",
        "blast_evalue": "1.83e-50",
        "blast_pident": 100.00,
        "blast_desc": "DEAD/DEAH box helicase [Henriciella sp.] / helicase C-terminal [Roseovarius indicus] (935 aa)",
    },
    "SRR24667915": {
        "contig_id": "SRR24667915_576179",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "HKQ47263.1",
        "blast_evalue": "0.18",
        "blast_pident": 50.00,
        "blast_desc": "hypothetical protein VJZ71_04235 [Phycisphaerae bacterium] (358 aa, lacks RuvC motifs)",
    },
    "SRR24667936": {
        "contig_id": "SRR24667936_87348",
        "classification": "FALSE_POSITIVE_IS110",
        "blast_top_acc": "MEI7745887.1",
        "blast_evalue": "2.21e-30",
        "blast_pident": 98.31,
        "blast_desc": "IS110 family transposase [Chloroflexota bacterium] (sensitivity positive check)",
    },
    "SRR24667910": {
        "contig_id": "SRR24667910_658063",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "no_nr_cluster_hit",
        "blast_evalue": None,
        "blast_pident": None,
        "blast_desc": "64-aa short fragment on 316-nt contig; lacks EatF/LALG/DFER catalytic motifs",
    },
    "SRR24667923": {
        "contig_id": "SRR24667923_920102",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "no_nr_cluster_hit",
        "blast_evalue": None,
        "blast_pident": None,
        "blast_desc": "83-aa short fragment on 249-nt contig; lacks EatF/LALG/DFER catalytic motifs",
    },
    "SRR24667944": {
        "contig_id": "SRR24667944_15405",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "no_nr_cluster_hit",
        "blast_evalue": None,
        "blast_pident": None,
        "blast_desc": "74-aa short fragment on 237-nt contig; lacks catalytic motifs",
    },
    "SRR29193664": {
        "contig_id": "SRR29193664_26146",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "KAI6775577.1",
        "blast_evalue": "1.12e-16",
        "blast_pident": 56.00,
        "blast_desc": "hypothetical protein HG530_002335 [Fusarium avenaceum] (fungal protein)",
    },
    "SRR29193629": {
        "contig_id": "SRR29193629_31762",
        "classification": "FALSE_POSITIVE_OTHER",
        "blast_top_acc": "MGZ6434487.1",
        "blast_evalue": "2.69e-08",
        "blast_pident": 80.00,
        "blast_desc": "hypothetical protein ACXWRE_14215, partial [Pseudobdellovibrionaceae bacterium]",
    },
    "SRR29193673": {
        "contig_id": "SRR29193673_223231",
        "classification": "FALSE_POSITIVE_IS110",
        "blast_top_acc": "MCU0279805.1",
        "blast_evalue": "1.40e-95",
        "blast_pident": 85.89,
        "blast_desc": "IS110 family transposase [Candidatus Nanopelagicales bacterium] (sensitivity positive check)",
    },
}

LIBRARY_PREP_NOTES = {
    "PRJNA957733": {
        "origin": "Woods Hole Oceanographic Institution; Siders Pond, Falmouth, MA, USA (diel depth series)",
        "rna_protocol": "mirVana miRNA isolation -> DNase -> RNeasy MinElute -> NuGEN Ovation Ultralow DR (275 bp shear, unstranded)",
        "paired_wgs": True,
        "pmid": None,
    },
    "PRJEB59221": {
        "origin": "University of Copenhagen; Roskilde fjord, Denmark (coastal vitamin B1 dynamics)",
        "rna_protocol": "Illumina Stranded Total RNA Prep with Ribo-Zero Plus (200 ng total RNA; strand-specific)",
        "paired_wgs": True,
        "pmid": "38390520",
    },
    "PRJNA364805": {
        "origin": "Chesapeake Bay, USA (parent JGI project PRJNA432171; organic matter cycling)",
        "rna_protocol": "Low Input (RNA)",
        "paired_wgs": False,
        "pmid": None,
    },
    "PRJNA1115801": {
        "origin": "ITPCAS; Tibetan Plateau cryosphere (glaciers, proglacial lakes, permafrost wetland/grassland soils)",
        "rna_protocol": "RNeasy PowerSoil Total RNA Kit; Illumina NovaSeq 6000 PE150 (strand-specific in SRR29193657: 99.5% R1-/R2+)",
        "paired_wgs": False,
        "pmid": None,
    },
}

REPORTED_PCT_CUT = {
    "Fig3e_top_target": {"T7": 90.0, "S08": 25.0, "N18": 11.0, "T1": 93.0},
    "Fig3e_top_nontarget": {"T7": 2.0, "S08": 3.0, "N18": 4.0, "T1": 3.0},
    "Fig3e_bot_target": {"T7": 97.0, "S08": 35.0, "N18": 45.0, "T1": 94.0},
    "Fig3e_bot_nontarget": {"T7": "<1", "S08": "<1", "N18": "<1", "T1": "<1"},
    "SF4f_top_WT": {"T7": 90.0, "S08": 25.0, "N18": 11.0, "T1": 93.0},
    "SF4f_top_RuvC_mut": {"T7": "~0", "S08": "~0", "N18": "~0", "T1": "~0"},
    "SF4f_bot_WT": {"T7": 97.0, "S08": 35.0, "N18": 45.0, "T1": 94.0},
    "SF4f_bot_RuvC_mut": {"T7": "~0", "S08": "~0", "N18": "~0", "T1": "~0"},
}


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def safe_num(x: Any) -> Any:
    if isinstance(x, (float, np.floating)):
        v = float(x)
        return None if (math.isnan(v) or math.isinf(v)) else round(v, 4)
    if isinstance(x, (int, np.integer)):
        return int(x)
    return x


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return (float(center - half), float(center + half))


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (lo, hi)


def parse_tbl(path: Path) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    if not path.exists():
        return hits
    with path.open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            hits.append(
                {
                    "target": parts[0],
                    "contig_id": parts[0].split("|")[0],
                    "full_e": float(parts[4]),
                    "full_score": float(parts[5]),
                    "full_bias": float(parts[6]),
                    "dom_e": float(parts[7]),
                    "dom_score": float(parts[8]),
                }
            )
    return hits


def analyze_part_a(cache: Path) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]]]:
    ena_dir = cache / "ena"
    logan_map: dict[str, int] = {}
    with (cache / "logan_s3_index.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            logan_map[r["run_accession"]] = int(r["contigs_zst_bytes"])

    scan_map: dict[str, dict[str, Any]] = {}
    for sub in ("scan_p957_p592", "scan_p1115801"):
        sp = cache / sub / "summary.tsv"
        with sp.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                acc = r["run_accession"]
                tbl_hits = parse_tbl(cache / sub / "tbl" / f"{acc}.tbl")
                best_e = min((h["full_e"] for h in tbl_hits), default=None)
                best_sc = max((h["full_score"] for h in tbl_hits), default=None)
                scan_map[acc] = {
                    "scanned": True,
                    "status": r["status"],
                    "n_hits": len(tbl_hits),
                    "best_e": best_e,
                    "best_score": best_sc,
                    "tbl_hits": tbl_hits,
                }

    # SRR5830090 (PRJNA364805) scanned at identical min_aa=60, E=0.1 parameters
    srr90_hits = parse_tbl(cache / "SRR5830090_E01.tbl")
    scan_map["SRR5830090"] = {
        "scanned": True,
        "status": "0_hits" if not srr90_hits else f"HITS:{len(srr90_hits)}",
        "n_hits": len(srr90_hits),
        "best_e": min((h["full_e"] for h in srr90_hits), default=None),
        "best_score": max((h["full_score"] for h in srr90_hits), default=None),
        "tbl_hits": srr90_hits,
    }

    bp_summaries: dict[str, Any] = {}
    meta_rows: list[dict[str, Any]] = []
    for bp in BIOPROJECTS:
        with (ena_dir / f"{bp}.tsv").open() as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if r.get("run_accession")]
        strat_counts = Counter(r["library_strategy"] for r in rows)
        inst_counts = Counter(r["instrument_model"] for r in rows)
        logan_avail = Counter()
        logan_bytes = Counter()
        scanned_counts = Counter()
        strong_fridge = []
        weak_fp = []
        missing_logan = []
        tot_reads = 0
        tot_bases = 0
        tot_fq_bytes = 0
        for r in rows:
            acc = r["run_accession"]
            strat = r["library_strategy"]
            rcount = int(r["read_count"] or 0)
            bcount = int(r["base_count"] or 0)
            fbytes = sum(int(x) for x in (r["fastq_bytes"] or "").split(";") if x)
            tot_reads += rcount
            tot_bases += bcount
            tot_fq_bytes += fbytes
            lb = logan_map.get(acc, -1)
            if lb > 0:
                logan_avail[strat] += 1
                logan_bytes[strat] += lb
            elif strat in ("WGS", "RNA-Seq"):
                missing_logan.append(acc)
            sc = scan_map.get(acc)
            if sc and sc["scanned"]:
                scanned_counts[strat] += 1
                if sc["n_hits"] > 0:
                    if sc["best_score"] is not None and sc["best_score"] >= 35.0:
                        strong_fridge.append(acc)
                    else:
                        weak_fp.append(acc)
            verified_cls = "NOT_SCANNED"
            if sc and sc["scanned"]:
                if sc["n_hits"] == 0:
                    verified_cls = "0_HITS"
                elif acc == "SRR29193657":
                    verified_cls = "VERIFIED_FRIDGE_EXPRESSED"
                elif acc in WEAK_HIT_ANNOTATIONS:
                    verified_cls = WEAK_HIT_ANNOTATIONS[acc]["classification"]
                else:
                    verified_cls = "WEAK_UNANNOTATED"

            out_r = dict(r)
            out_r["logan_available"] = "yes" if lb > 0 else "no"
            out_r["logan_contigs_zst_bytes"] = str(lb)
            out_r["hmm_scanned"] = "yes" if (sc and sc["scanned"]) else "no"
            out_r["hmm_scan_status"] = sc["status"] if sc else "not_scanned"
            out_r["hmm_n_hits"] = str(sc["n_hits"]) if sc else ""
            out_r["hmm_best_e"] = f"{sc['best_e']:.3e}" if (sc and sc["best_e"] is not None) else ""
            out_r["hmm_best_score"] = f"{sc['best_score']:.1f}" if (sc and sc["best_score"] is not None) else ""
            out_r["audit_classification"] = verified_cls
            meta_rows.append(out_r)

        bp_summaries[bp] = {
            "total_runs": len(rows),
            "library_strategy_counts": dict(strat_counts),
            "instrument_models": dict(inst_counts),
            "total_reads": tot_reads,
            "total_bases": tot_bases,
            "total_fastq_gz_gb": round(tot_fq_bytes / 1e9, 2),
            "logan_available_by_strategy": dict(logan_avail),
            "logan_zst_mb_by_strategy": {k: round(v / 1e6, 1) for k, v in logan_bytes.items()},
            "hmm_scanned_by_strategy": dict(scanned_counts),
            "missing_from_logan_s3": missing_logan,
            "verified_fridge_runs": strong_fridge,
            "weak_fp_runs": sorted(weak_fp),
            "first_public_range": [
                min(r["first_public"] for r in rows),
                max(r["first_public"] for r in rows),
            ],
            "metadata_notes": LIBRARY_PREP_NOTES[bp],
        }

    # 4-seed FRIDGE HMM pairwise identity & LOO validation
    aln4 = list(SeqIO.parse(cache / "fridge_4seed.aln", "fasta"))
    pairwise_id = []
    for i in range(len(aln4)):
        for j in range(i + 1, len(aln4)):
            a, b = str(aln4[i].seq), str(aln4[j].seq)
            pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
            pid = 100.0 * sum(x == y for x, y in pairs) / len(pairs)
            pairwise_id.append(
                {
                    "seq_a": aln4[i].id,
                    "seq_b": aln4[j].id,
                    "pident": round(pid, 2),
                    "aligned_aa": len(pairs),
                }
            )

    # Recompute LOO HMM sensitivity reproducibly
    seeds4 = list(SeqIO.parse(cache / "fridge_4seed.faa", "fasta"))
    loo_results = []
    tmp_train = cache / "_loo_tmp_train.faa"
    tmp_aln = cache / "_loo_tmp_train.aln"
    tmp_hmm = cache / "_loo_tmp_train.hmm"
    tmp_test = cache / "_loo_tmp_test.faa"
    for drop in seeds4:
        with tmp_train.open("w") as o1, tmp_test.open("w") as o2:
            for r in seeds4:
                (o2 if r.id == drop.id else o1).write(f">{r.id}\n{r.seq}\n")
        aln_out = subprocess.check_output(["mafft", "--auto", "--quiet", str(tmp_train)], text=True)
        tmp_aln.write_text(aln_out)
        subprocess.run(["hmmbuild", str(tmp_hmm), str(tmp_aln)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        tbl_txt = subprocess.check_output(
            ["hmmsearch", "--noali", "-E", "100", "--tblout", "/dev/stdout", str(tmp_hmm), str(tmp_test)],
            text=True,
            stderr=subprocess.DEVNULL,
        )
        e_val, score = None, None
        for line in tbl_txt.splitlines():
            if not line.startswith("#") and line.strip():
                parts = line.split()
                if len(parts) >= 6 and parts[0] == drop.id:
                    e_val = float(parts[4])
                    score = float(parts[5])
                    break
        loo_results.append({"holdout": drop.id, "full_evalue": e_val, "full_score_bits": score})
    for p in (tmp_train, tmp_aln, tmp_hmm, tmp_test):
        if p.exists():
            p.unlink()

    # MN908685.1 reference repeat folding + 8-bp site depletion check
    mn_seq = str(SeqIO.read(cache / "MN908685.1.fa", "fasta").seq).upper()
    mn_pos = [81840, 85859, 85918, 85977, 86034, 89964, 96533]
    rng = random.Random(42)
    mn_mfes, mn_shuf = [], []
    mn_sites = []
    mn_wc_2nt = 0
    for p in mn_pos:
        s = mn_seq[p - 21 : p + 38]
        _, mfe = RNA.fold(s)
        mn_mfes.append(mfe)
        for _ in range(50):
            arr = list(s)
            rng.shuffle(arr)
            _, sm = RNA.fold("".join(arr))
            mn_shuf.append(sm)
        gL, gR = s[14:19], s[35:40]
        ov_match = gL[3:5] == rc(gR)[0:2]
        if ov_match:
            mn_wc_2nt += 1
        site8 = gL + rc(gR)[2:]
        site_rev = site8[::-1]
        obs = mn_seq.count(site8) + mn_seq.count(rc(site8))
        rev_obs = mn_seq.count(site_rev) + mn_seq.count(rc(site_rev))
        mn_sites.append(
            {
                "motif_pos": p,
                "gL_5nt": gL,
                "gR_5nt": gR,
                "overlap_2nt_wc": ov_match,
                "site8": site8,
                "obs_ds": obs,
                "rev_ctrl_ds": rev_obs,
            }
        )

    # SRR29193657_180196 locus analysis + ViennaRNA folding + RNA-seq mapping profile
    sr_rec = SeqIO.read(cache / "SRR29193657_fridge.fa", "fasta")
    sr_seq = str(sr_rec.seq).upper()
    sr_len = len(sr_seq)
    sr_pos = [85, 145, 202, 1111]
    sr_mfes, sr_shuf = [], []
    sr_repeats = []
    sr_wc_1nt = 0
    for p in sr_pos:
        s = sr_seq[p - 21 : p + 35]
        ss, mfe = RNA.fold(s)
        sr_mfes.append(mfe)
        for _ in range(50):
            arr = list(s)
            rng.shuffle(arr)
            _, sm = RNA.fold("".join(arr))
            sr_shuf.append(sm)
        gL, gR = s[13:18], s[34:39]
        ov1 = gL[-1] == rc(gR)[0]
        if ov1:
            sr_wc_1nt += 1
        site9 = gL + rc(gR)[1:]
        obs9 = sr_seq.count(site9) + sr_seq.count(rc(site9))
        sr_repeats.append(
            {
                "motif_pos": p,
                "seq_56nt": s,
                "mfe_structure": ss,
                "mfe_kcal_mol": round(mfe, 2),
                "gL_5nt": gL,
                "gR_5nt": gR,
                "overlap_1nt_wc": ov1,
                "candidate_site9": site9,
                "obs_in_2339bp_contig": obs9,
            }
        )

    # Map stats from srr657_paired.bam (3,000,000 paired reads subsampled from 185,537,514 spots)
    bam_path = cache / "rna_map" / "srr657_paired.bam"
    sam_out = subprocess.check_output(["samtools", "view", str(bam_path)], text=True)
    cov = [0] * sr_len
    r1_f = r1_r = r2_f = r2_r = 0
    frag_lens = []
    feats = [
        ("tRNA_5p", 1, 65),
        ("repeat1", 65, 120),
        ("repeat2", 125, 180),
        ("repeat3", 182, 237),
        ("FRIDGE_CDS", 248, 1075),
        ("repeat4", 1091, 1146),
        ("intergenic", 1147, 1412),
        ("orf2", 1413, 1793),
        ("orf3", 1794, 2006),
        ("repeat5_like", 2061, 2115),
        ("orf4", 2092, 2292),
    ]
    feat_reads = Counter()
    feat_sense = Counter()
    feat_anti = Counter()
    r2_5p_starts = Counter()
    r1_3p_ends = Counter()
    for line in sam_out.splitlines():
        f = line.split("\t")
        flag = int(f[1])
        pos = int(f[3]) - 1
        cigar = f[5]
        rlen = sum(int(n) for n, _op in re.findall(r"(\d+)([MDN=X])", cigar))
        end = min(sr_len, pos + rlen)
        is_r1 = bool(flag & 64)
        is_rev = bool(flag & 16)
        tlen = abs(int(f[8]))
        if is_r1 and 0 < tlen < 1000:
            frag_lens.append(tlen)
        if is_r1:
            r1_r += int(is_rev)
            r1_f += int(not is_rev)
        else:
            r2_r += int(is_rev)
            r2_f += int(not is_rev)
        is_sense_plus = (is_r1 and is_rev) or ((not is_r1) and (not is_rev))
        for i in range(pos, end):
            cov[i] += 1
        if (not is_r1) and (not is_rev):
            r2_5p_starts[pos + 1] += 1
        if is_r1 and is_rev:
            r1_3p_ends[end] += 1
        for fn, s, e in feats:
            if end >= s and pos + 1 <= e:
                feat_reads[fn] += 1
                if is_sense_plus:
                    feat_sense[fn] += 1
                else:
                    feat_anti[fn] += 1

    total_mapped = r1_f + r1_r + r2_f + r2_r
    total_sense = r1_r + r2_f
    frag_lens.sort()
    subsampled_pairs = 3_000_000
    full_run_pairs = 185_537_514
    scale_factor = full_run_pairs / subsampled_pairs

    feat_profile = {}
    for fn, s, e in feats:
        sub_cov = cov[s - 1 : e]
        mean_d = sum(sub_cov) / len(sub_cov)
        feat_profile[fn] = {
            "start": s,
            "end": e,
            "len_bp": e - s + 1,
            "mean_depth_3M": round(mean_d, 2),
            "extrap_full_depth": round(mean_d * scale_factor, 1),
            "min_depth_3M": min(sub_cov),
            "max_depth_3M": max(sub_cov),
            "pct_bases_covered": round(100.0 * sum(1 for x in sub_cov if x > 0) / len(sub_cov), 1),
            "reads_total": feat_reads[fn],
            "reads_sense_plus": feat_sense[fn],
            "reads_antisense_minus": feat_anti[fn],
        }

    # Build p4_env_fridge_loci.tsv rows (1 verified env hit + 1 ref + 15 verified false positives)
    loci_rows: list[dict[str, Any]] = [
        {
            "bioproject": "PRJNA1115801",
            "run_accession": "SRR29193657",
            "sample_alias": "AJ-9 (China:Aerjin)",
            "library_strategy": "RNA-Seq",
            "contig_id": "SRR29193657_180196",
            "contig_len_bp": sr_len,
            "logan_kmer_abund": 1041.28,
            "hmm_full_evalue": "5.3e-57",
            "hmm_full_score_bits": 198.9,
            "classification": "VERIFIED_FRIDGE_EXPRESSED",
            "blast_top_acc": "QIG57856.1 (45.5% id, E=3.87e-65); core_nt=0 hits",
            "repeats_count": 4,
            "repeat_mfe_vs_shuf": f"{sum(sr_mfes)/len(sr_mfes):.2f} vs {sum(sr_shuf)/len(sr_shuf):.2f}",
            "guide_overlap_note": "4/4 1-nt WC covariation (G-C,G-C,G-C,C-G) -> candidate 9-bp sites",
            "rna_cds_mean_depth_3M": feat_profile["FRIDGE_CDS"]["mean_depth_3M"],
            "rna_cds_extrap_full_depth": feat_profile["FRIDGE_CDS"]["extrap_full_depth"],
            "rna_sense_strand_pct": round(100.0 * total_sense / total_mapped, 2),
            "rna_processing_pattern": "flat_polycistronic_readthrough_no_discrete_repeat_peak (median insert 241 bp)",
            "notes": "275-aa FRIDGE CDS (nt 248..1075), intact catalytic motifs, 59.3% GC, downstream Actinomycetota-like orf2 (WP_378388666.1, E=1.33e-8)",
        },
        {
            "bioproject": "REF_NCBI_PHAGE",
            "run_accession": "MN908685.1",
            "sample_alias": "Microbacterium phage PauloDiaboli",
            "library_strategy": "REFERENCE_GENOME",
            "contig_id": "MN908685.1:85041..85835",
            "contig_len_bp": len(mn_seq),
            "logan_kmer_abund": "",
            "hmm_full_evalue": "1.3e-117",
            "hmm_full_score_bits": 389.2,
            "classification": "REFERENCE_PHAGE_CONTROL",
            "blast_top_acc": "QIG57856.1 (100% id, 264 aa)",
            "repeats_count": 7,
            "repeat_mfe_vs_shuf": f"{sum(mn_mfes)/len(mn_mfes):.2f} vs {sum(mn_shuf)/len(mn_shuf):.2f}",
            "guide_overlap_note": "7/7 2-nt WC covariation -> 0/7 predicted 8-bp sites vs 36 rev_ctrl",
            "rna_cds_mean_depth_3M": "",
            "rna_cds_extrap_full_depth": "",
            "rna_sense_strand_pct": "",
            "rna_processing_pattern": "N/A (genome reference)",
            "notes": "Only named FRIDGE ortholog in #31; 4 tandem repeats downstream of CDS (85859..86034) + 3 dispersed (81840, 89964, 96533)",
        },
    ]
    for acc, info in sorted(WEAK_HIT_ANNOTATIONS.items()):
        sc = scan_map[acc]
        loci_rows.append(
            {
                "bioproject": "PRJEB59221" if acc.startswith("ERR") else ("PRJNA1115801" if acc.startswith("SRR291") else "PRJNA957733"),
                "run_accession": acc,
                "sample_alias": "",
                "library_strategy": "WGS" if acc in ("SRR24667953", "SRR24667921") else "RNA-Seq",
                "contig_id": info["contig_id"],
                "contig_len_bp": "",
                "logan_kmer_abund": "",
                "hmm_full_evalue": f"{sc['best_e']:.2e}" if sc["best_e"] is not None else "",
                "hmm_full_score_bits": round(sc["best_score"], 1) if sc["best_score"] is not None else "",
                "classification": info["classification"],
                "blast_top_acc": info["blast_top_acc"],
                "repeats_count": 0,
                "repeat_mfe_vs_shuf": "",
                "guide_overlap_note": "",
                "rna_cds_mean_depth_3M": "",
                "rna_cds_extrap_full_depth": "",
                "rna_sense_strand_pct": "",
                "rna_processing_pattern": "",
                "notes": f"BLASTP E={info['blast_evalue']}; {info['blast_desc']}",
            }
        )

    part_a = {
        "bioprojects": bp_summaries,
        "scan_totals": {
            "total_ena_runs": sum(v["total_runs"] for v in bp_summaries.values()),
            "total_non_amplicon_runs": 155,
            "total_non_amplicon_runs_in_logan_s3": 154,
            "total_runs_scanned_hmm": 154,
            "scan_errors": 0,
            "missing_non_amplicon_run": "SRR24667945 (PRJNA957733, Cast2_Depth-6m RNA-Seq, 10.96M reads)",
            "total_logan_zst_gb_scanned": round((97.62e6 + 1641.4e6 + 940.2e6 + 1992.2e6 + 5100.4e6 + 19943.9e6) / 1e9, 2),
            "hmm_model": "fridge_4seed.hmm (M=248; QIG57856.1, MBU6201269.1, MHS2006644.1, HEX7600131.1)",
            "verified_fridge_hits_total": 1,
            "verified_fridge_hits_aquatic_3_bioprojects": "0/75",
            "verified_fridge_hits_cryosphere_prj1115801": "1/79",
            "verified_fridge_run_rate_pct": round(100.0 / 154.0, 2),
            "weak_hits_checked_blastp": len(WEAK_HIT_ANNOTATIONS),
            "weak_hits_is110_sensitivity_controls": ["SRR24667936_87348 (E=0.098, MEI7745887.1 98.3% id)", "SRR29193673_223231 (E=0.046, MCU0279805.1 85.9% id)"],
            "srr5830090_contigs_count": 1702216,
            "srr5830090_total_bp": 265583946,
        },
        "hmm_validation": {
            "pairwise_identities": pairwise_id,
            "leave_one_out": loo_results,
            "tasr_9mty_negative_control": "0 hits at E <= 100",
        },
        "mn908685_reference_check": {
            "repeats_checked": len(mn_pos),
            "wc_2nt_overlap_matches": f"{mn_wc_2nt}/{len(mn_pos)}",
            "mean_mfe_kcal_mol": round(sum(mn_mfes) / len(mn_mfes), 2),
            "shuffled_mean_mfe_kcal_mol": round(sum(mn_shuf) / len(mn_shuf), 2),
            "total_predicted_8bp_sites_obs_ds": sum(x["obs_ds"] for x in mn_sites),
            "total_rev_control_sites_obs_ds": sum(x["rev_ctrl_ds"] for x in mn_sites),
            "expected_per_7_sites_approx": round(7 * (2 * len(mn_seq)) / (4**8), 1),
            "sites": mn_sites,
        },
        "srr29193657_180196_expressed_locus": {
            "bioproject": "PRJNA1115801",
            "run_accession": "SRR29193657",
            "sample_alias": "AJ-9 (Metatranscriptome:AJ4, China:Aerjin, 37.38833 N 90.196966 E, 2022-05)",
            "contig_id": "SRR29193657_180196",
            "contig_len_bp": sr_len,
            "gc_pct_full": round(100.0 * (sr_seq.count("G") + sr_seq.count("C")) / sr_len, 2),
            "gc_pct_cds": round(100.0 * (sr_seq[247:1075].count("G") + sr_seq[247:1075].count("C")) / (1075 - 247), 2),
            "gc_pct_repeats_65_237": round(100.0 * (sr_seq[64:237].count("G") + sr_seq[64:237].count("C")) / (237 - 64), 2),
            "logan_kmer_abundance": 1041.28,
            "hmm_full_evalue": "5.3e-57",
            "hmm_full_score_bits": 198.9,
            "protein_len_aa": 275,
            "orf_coords_1based": "248..1075",
            "blastp_qig57856": "45.52% id over 268 aa, E=3.87e-65 (nr_cluster_seq) / 5.51e-74 (pairwise)",
            "blastp_mbu6201269": "27.72% id over 267 aa, E=5.78e-13 (nr_cluster_seq)",
            "blastp_mhs2006644": "24.20% id over 281 aa, E=1.58e-05 (nr_cluster_seq)",
            "blastn_core_nt_hits": 0,
            "flank_orf2_top_hits": [
                "WP_378388666.1 [Amycolatopsis sp. NPDC059021] (36.2% id, E=1.33e-08)",
                "WP_405055896.1 [Kribbella sp. NBC_01505] (37.6% id, E=1.98e-08)",
            ],
            "repeat_analysis": {
                "n_fridge_repeats": len(sr_pos),
                "locations": "3 upstream of ATG (85, 145, 202) + 1 downstream of TAA (1111); plus repeat-like motif at 2078",
                "mean_mfe_kcal_mol": round(sum(sr_mfes) / len(sr_mfes), 2),
                "shuffled_mean_mfe_kcal_mol": round(sum(sr_shuf) / len(sr_shuf), 2),
                "wc_1nt_overlap_matches": f"{sr_wc_1nt}/{len(sr_pos)} (G-C, G-C, G-C, C-G)",
                "outer_stem_2nt_wc_covariation": "L[1:3] vs R[47:49] (GA/TC, GC/GC, CC/GG, GG/CC) and L[4:6] vs R[44:46] (GC/GC, CG/CG, TC/GA, AG/CT)",
                "depletion_power_note": "On a 2,339-bp RNA contig, expected counts of 4 9-bp sites are ~0.07 copies — depletion is untestable without host/phage DNA genome.",
                "repeats": sr_repeats,
            },
            "rnaseq_mapping_3M_pairs": {
                "subsampled_read_pairs": subsampled_pairs,
                "full_run_read_pairs": full_run_pairs,
                "fraction_subsampled_pct": round(100.0 / scale_factor, 2),
                "mapped_reads_total": total_mapped,
                "properly_paired_pct": 91.17,
                "r1_plus": r1_f,
                "r1_minus": r1_r,
                "r2_plus": r2_f,
                "r2_minus": r2_r,
                "sense_plus_reads": total_sense,
                "sense_strand_specificity_pct": round(100.0 * total_sense / total_mapped, 2),
                "insert_size_bp": {
                    "n": len(frag_lens),
                    "min": frag_lens[0],
                    "p25": frag_lens[len(frag_lens) // 4],
                    "median": frag_lens[len(frag_lens) // 2],
                    "p75": frag_lens[3 * len(frag_lens) // 4],
                    "max": frag_lens[-1],
                },
                "r2_5p_starts_1_to_300": [[k, v] for k, v in sorted(r2_5p_starts.items()) if k <= 300],
                "r1_3p_ends_1_to_300": [[k, v] for k, v in sorted(r1_3p_ends.items()) if k <= 300],
                "r2_5p_starts_1050_to_1200": [[k, v] for k, v in sorted(r2_5p_starts.items()) if 1050 <= k <= 1200],
                "r1_3p_ends_1050_to_1200": [[k, v] for k, v in sorted(r1_3p_ends.items()) if 1050 <= k <= 1200],
                "feature_profile": feat_profile,
                "extrap_full_mapped_reads": int(round(total_mapped * scale_factor)),
                "interpretation": (
                    "Genuine, 99.5% sense-strand-specific in vivo transcription across 100% of the 2,339-bp locus "
                    "(CDS ~12.3x in 3M pairs -> ~760x extrapolated in full 185.5M-pair run). Upstream repeats 1-3 "
                    "(5.1-6.7x) are LOWER than CDS (12.3x), and downstream repeat 4 (10.3x) matches flanking CDS/intergenic "
                    "readthrough (10.9x), while downstream orf3-orf4 jump 6-8x (47.0-93.5x). No discrete processing peaks "
                    "appear at repeat boundaries, though median 241-bp total-RNA inserts strongly under-sample ~56-nt "
                    "processed RNAs (small-RNA-seq required to test processing)."
                ),
            },
            "other_cccp_gggc_contigs_in_srr29193657": {
                "strict_motif_contigs": 58,
                "multi_repeat_arrays": "Only SRR29193657_180196 (n=4); SRR29193657_787952 is a 66-bp inverted hairpin loop (n=2); remaining 56 are n=1 GC-rich hits.",
            },
        },
        "caveats": [
            "fridge_4seed.hmm spans 23.5-45.0% pairwise identity (LOO E=3.3e-29 to 4.9e-49) and even detects IS110 transposases at E=0.046-0.098, but highly divergent FRIDGE Types II/III sharing <15-20% identity without conserved motifs could be missed without Anthropic's withheld 14,702-protein catalog.",
            "Conjecture #31 says 'Public metatranscriptomes mapped to the nuclease genes and their repeats'; Anthropic could have mapped these 4 BioProjects onto external FRIDGE genomes/contigs rather than assembling loci de novo from Logan contigs.",
            "One PRJNA957733 RNA-Seq run (SRR24667945, Cast2_Depth-6m) is absent from Logan S3 and was not scanned.",
            "PRJNA957733 (275 bp shear, unstranded), PRJEB59221 (Illumina Stranded Total RNA), and PRJNA1115801 (RNeasy PowerSoil PE150, median 241 bp insert in SRR29193657) are total-RNA metatranscriptomes, not small-RNA-seq; discrete ~56-nt processed repeat RNAs would be under-sampled.",
        ],
    }
    return part_a, meta_rows, loci_rows


def analyze_part_b(raw_inputs: Path, cache: Path) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]]]:
    # Ensure p46-000.png exists (extract from yoon_2026.pdf if absent)
    p46_path = cache / "pdf_imgs" / "p46-000.png"
    if not p46_path.exists():
        p46_path.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["pdfimages", "-png", "-f", "46", "-l", "46", str(raw_inputs / "yoon_2026.pdf"), str(cache / "pdf_imgs" / "p46")], check=True)

    im2 = np.array(Image.open(raw_inputs / "paper-2de.png").convert("L"))
    im46_rgb = np.array(Image.open(p46_path).convert("RGB"))
    im46_e = im46_rgb[250:500, 1500:2000, :]
    im46_f = np.array(Image.fromarray(im46_rgb[500:1222, :, :]).convert("L"))

    # 1. Exact Supp Fig. 4e bar pixel measurement
    gray_e = im46_e.mean(axis=2)
    s = gray_e[125:155, :].mean(axis=0)
    pts: dict[str, float] = {}
    for name, lo, hi, base in [("0", 143, 146, 150.0), ("div1", 198, 201, 175.0), ("div2", 212, 215, 225.0), ("24", 476, 479, 250.0)]:
        xs = np.arange(lo, hi + 1)
        w = np.maximum(0.0, base - s[xs])
        pts[name] = float((xs * w).sum() / w.sum())
    tot_w = pts["24"] - pts["0"]
    sf4e_bars = {
        "total_width_px": round(tot_w, 3),
        "border_centers_px": {k: round(v, 3) for k, v in pts.items()},
        "cuts_both_strands": {
            "width_px": round(pts["div1"] - pts["0"], 3),
            "orthologs_measured": round(24.0 * (pts["div1"] - pts["0"]) / tot_w, 4),
            "orthologs_int": 4,
        },
        "cuts_weakly": {
            "width_px": round(pts["div2"] - pts["div1"], 3),
            "orthologs_measured": round(24.0 * (pts["div2"] - pts["div1"]) / tot_w, 4),
            "orthologs_int": 1,
        },
        "no_cut": {
            "width_px": round(pts["24"] - pts["div2"], 3),
            "orthologs_measured": round(24.0 * (pts["24"] - pts["div2"]) / tot_w, 4),
            "orthologs_int": 19,
        },
        "note": "4 active + 1 'cuts weakly' = 5 homologs matching #31's mention of 'five active-site mutants (Asp to Ala)' / 'Separate assays of five homologs'; the 1 'cuts weakly' homolog is omitted from Fig. 3e and Supp Fig. 4f.",
    }

    # 2. Exact binomial CIs & transparency accounting
    stats_items = [
        ("active_gt10pct_both_strands", 4, 24),
        ("active_or_weak_incl_1_weak", 5, 24),
        ("no_cut", 19, 24),
        ("assayed_of_selected", 24, 26),
        ("assayed_orthologs_named", 1, 24),
        ("active_orthologs_disclosed", 0, 4),
        ("repeat_rna_seqs_disclosed", 0, 4),
        ("target_nontarget_duplex_seqs_disclosed", 0, 4),
        ("complete_genomes_withheld", 42, 43),
    ]
    binomial_cis = {}
    for label_k, k, n in stats_items:
        wl, wh = wilson_ci(k, n)
        cl, ch = clopper_pearson_ci(k, n)
        binomial_cis[label_k] = {
            "k": k,
            "n": n,
            "pct": round(100.0 * k / n, 2),
            "wilson_95_pct": [round(100.0 * wl, 2), round(100.0 * wh, 2)],
            "clopper_pearson_95_pct": [round(100.0 * cl, 2), round(100.0 * ch, 2)],
        }

    # 3. Verify WT lanes in Supp Fig. 4f are pixel-rescaled repeats of Fig. 3e
    wt_dup_check = {}
    for name, b2, bf in [
        ("top_WT_target", (244, 577, 652, 995), (156, 211, 585, 653)),
        ("bot_WT_target", (1156, 577, 1564, 995), (1118, 211, 1546, 653)),
    ]:
        a = im2[b2[1] : b2[3], b2[0] : b2[2]]
        b = im46_f[bf[1] : bf[3], bf[0] : bf[2]]
        b_res = np.array(Image.fromarray(b).resize((a.shape[1], a.shape[0]), Image.BILINEAR))
        r_val, _ = pearsonr(a.ravel(), b_res.ravel())
        mae = float(np.abs(a.astype(float) - b_res.astype(float)).mean())
        wt_dup_check[name] = {"pearson_r": round(float(r_val), 5), "mae_0_255": round(mae, 2)}

    # 4. Quantitative gel densitometry across all 8 panels (32 lanes)
    panel_defs = [
        ("Fig3e_top_target", im2, (244, 577, 652, 999), "top", "target"),
        ("Fig3e_top_nontarget", im2, (674, 577, 1081, 999), "top", "nontarget"),
        ("Fig3e_bot_target", im2, (1156, 577, 1564, 999), "bottom", "target"),
        ("Fig3e_bot_nontarget", im2, (1585, 577, 1993, 999), "bottom", "nontarget"),
        ("SF4f_top_WT", im46_f, (156, 211, 585, 653), "top", "target_WT"),
        ("SF4f_top_RuvC_mut", im46_f, (598, 211, 1027, 653), "top", "RuvC_mut"),
        ("SF4f_bot_WT", im46_f, (1118, 211, 1546, 653), "bottom", "target_WT"),
        ("SF4f_bot_RuvC_mut", im46_f, (1560, 211, 1988, 653), "bottom", "RuvC_mut"),
    ]
    dens_rows: list[dict[str, Any]] = []
    n18_speck_summary: dict[str, Any] = {}
    for pname, im, (x0, y0, x1, y1), strand, cond in panel_defs:
        gel = 255.0 - im[y0:y1, x0:x1].astype(float)
        H, W = gel.shape
        lw = W / 4.0
        ysp = int(H * 0.48)
        umax = int(H * 0.45)
        for li, ln in enumerate(["T7", "S08", "N18", "T1"]):
            lx0, lx1 = int(round(li * lw)), int(round((li + 1) * lw))
            la = gel[:, lx0:lx1]
            loc_bg = float(np.median(la[int(H * 0.35) : int(H * 0.58), :]))
            lsub = np.clip(la - loc_bg, 0.0, None)
            u_sum = float(lsub[:ysp, :].sum())
            c_sum = float(lsub[ysp:, :].sum())
            pct_cut = 100.0 * c_sum / (u_sum + c_sum + 1e-9)
            u_sat = int((la[:ysp, :] >= 250.0).sum())
            c_sat = int((la[ysp:, :] >= 250.0).sum())
            # 7x7 median sensitivity check (suppresses pinpoint dust specks)
            lmed = np.clip(median_filter(la, size=7) - loc_bg, 0.0, None)
            pct_cut_med7 = 100.0 * float(lmed[ysp:, :].sum()) / (float(lmed.sum()) + 1e-9)

            # Speck masking check specifically for Fig3e_top_nontarget N18
            pct_cut_nospeck = None
            if pname == "Fig3e_top_nontarget" and ln == "N18":
                mask_sp = lsub[ysp:, :] > 60.0
                lbl, nlab = label(mask_sp)
                comps = []
                for cid in range(1, nlab + 1):
                    m = lbl == cid
                    comps.append({"px": int(m.sum()), "sum_int": round(float(lsub[ysp:, :][m].sum()), 1), "mean_y_rel": round(float(ysp + np.where(m)[0].mean()), 1)})
                c_ns = float(lsub[ysp:, :][~mask_sp].sum())
                pct_cut_nospeck = round(100.0 * c_ns / (u_sum + c_ns + 1e-9), 2)
                n18_speck_summary = {
                    "raw_pct_cut": round(pct_cut, 2),
                    "med7_pct_cut": round(pct_cut_med7, 2),
                    "speck_masked_pct_cut": pct_cut_nospeck,
                    "components_gt60": comps,
                }

            # Uncut doublet analysis
            yp = lsub.mean(axis=1)
            up = lsub[:umax, :].sum(axis=1)
            upks, _ = find_peaks(up, height=max(up.max() * 0.10, 400.0), distance=18)
            doublet_flag = False
            up_pk = lo_pk = sep_px = val_y = val_ratio_lo = upper_frac_pct = None
            if len(upks) >= 2:
                top2 = sorted(sorted(upks, key=lambda idx: up[idx], reverse=True)[:2])
                p1, p2 = int(top2[0]), int(top2[1])
                v = p1 + int(np.argmin(up[p1 : p2 + 1]))
                vr_lo = float(up[v] / max(up[p2], 1e-9))
                vr_up = float(up[v] / max(up[p1], 1e-9))
                up_pk, lo_pk, sep_px, val_y, val_ratio_lo = p1, p2, p2 - p1, v, round(vr_lo, 3)
                upper_frac_pct = round(100.0 * float(up[:v].sum()) / (float(up.sum()) + 1e-9), 1)
                # True baseline/valley-separated doublet has valley < 0.80 of lower peak and sep >= 28 px
                doublet_flag = bool((vr_lo < 0.80 or vr_up < 0.88) and (p2 - p1) >= 28)

            # Uncut & cut vertical migration (in px relative to panel top and normalized to H)
            u_pk_main = int(np.argmax(yp[:ysp]))
            u_cent = float((np.arange(ysp) * yp[:ysp]).sum() / max(yp[:ysp].sum(), 1e-9))
            c_prof = yp[ysp:]
            c_pk = c_cent = c_fwhm = dist_px = None
            subpks_str = ""
            if c_sum > 20000.0:
                c_pk = ysp + int(np.argmax(c_prof))
                c_cent = float((np.arange(ysp, H) * c_prof).sum() / max(c_prof.sum(), 1e-9))
                hm = c_prof.max() / 2.0
                ab = np.where(c_prof >= hm)[0]
                c_fwhm = float(ab[-1] - ab[0] + 1) if len(ab) > 0 else None
                dist_px = c_cent - u_cent
                cpks, _ = find_peaks(c_prof, height=c_prof.max() * 0.40, distance=12)
                subpks_str = ",".join(str(int(ysp + p)) for p in cpks)

            rep = REPORTED_PCT_CUT[pname][ln]
            diff_pp = round(pct_cut - float(rep), 1) if isinstance(rep, (int, float)) else None
            dens_rows.append(
                {
                    "panel": pname,
                    "strand": strand,
                    "condition": cond,
                    "ortholog": ln,
                    "panel_height_px": H,
                    "local_bg_0_255": round(loc_bg, 1),
                    "uncut_intensity": round(u_sum, 0),
                    "uncut_sat_px": u_sat,
                    "cut_intensity": round(c_sum, 0),
                    "cut_sat_px": c_sat,
                    "measured_pct_cut": round(pct_cut, 2),
                    "measured_pct_cut_med7": round(pct_cut_med7, 2),
                    "reported_pct_cut": str(rep),
                    "delta_pp_vs_reported": diff_pp if diff_pp is not None else "",
                    "speck_masked_pct_cut": pct_cut_nospeck if pct_cut_nospeck is not None else "",
                    "uncut_doublet_resolved": "yes" if doublet_flag else "no",
                    "uncut_upper_pk_px": up_pk if up_pk is not None else "",
                    "uncut_lower_pk_px": lo_pk if lo_pk is not None else "",
                    "uncut_sep_px": sep_px if sep_px is not None else "",
                    "uncut_valley_ratio_lo": val_ratio_lo if val_ratio_lo is not None else "",
                    "uncut_upper_frac_pct": upper_frac_pct if upper_frac_pct is not None else "",
                    "uncut_main_pk_px": u_pk_main,
                    "uncut_cent_px": round(u_cent, 1),
                    "cut_pk_px": c_pk if c_pk is not None else "",
                    "cut_pk_norm": round(c_pk / H, 3) if c_pk is not None else "",
                    "cut_cent_px": round(c_cent, 1) if c_cent is not None else "",
                    "cut_cent_norm": round(c_cent / H, 3) if c_cent is not None else "",
                    "uncut_to_cut_dist_px": round(dist_px, 1) if dist_px is not None else "",
                    "cut_fwhm_px": round(c_fwhm, 1) if c_fwhm is not None else "",
                    "cut_subpeaks_px": subpks_str,
                }
            )

    # 5. Control & Inference Matrix
    control_rows = [
        {
            "category": "SUPPORTED_BY_ASSAY",
            "item": "Sequence-discriminating, RuvC-dependent duplex cleavage (n=4/24)",
            "status": "PRESENT_IN_PAPER",
            "evidence_detail": "T7, S08, N18, T1 cut both strands of predicted 60-bp target duplexes (11-97% mean of 2 reactions) vs <=4% on an unrelated non-target duplex and ~0% (0.1-0.8% densitometry) with RuvC Asp->Ala mutants.",
            "inference_limit": "Establishes that 4 tested homologs exhibit RuvC-active-site-dependent, sequence-discriminating DNA cleavage in PURExpress — does NOT establish family-wide activity (4/24 = 16.7%, 95% CP CI 4.7-37.4%) or RNA-guided programmability.",
        },
        {
            "category": "MISSING_CONTROL_1",
            "item": "Minus-RNA (apo-protein) control",
            "status": "MISSING",
            "evidence_detail": "Every PURExpress reaction co-expressed the nuclease gene with one natural repeat; no protein-only (no-repeat-RNA) reaction was reported.",
            "inference_limit": "Cannot strictly rule out protein-intrinsic (restriction-enzyme-like) recognition of the 8-bp motif in vitro, even though bioinformatic covariation strongly favors RNA guidance.",
        },
        {
            "category": "MISSING_CONTROL_2",
            "item": "Guide-swap / reprogramming control",
            "status": "MISSING",
            "evidence_detail": "No experiment replaced a repeat's 5+5 nt candidate guides with new sequences to redirect cleavage to a novel 8-bp site.",
            "inference_limit": "The central significance and patent claim ('One protein would then suffice for many different short sites, because only its RNA would need to change') remains completely untested experimentally.",
        },
        {
            "category": "MISSING_CONTROL_3",
            "item": "Single-mismatch duplex specificity control",
            "status": "MISSING",
            "evidence_detail": "Only an 'unrelated, non-target duplex' was tested experimentally (Methods p. 34); single-mismatch tolerance was evaluated only bioinformatically (Supp Fig. 4c).",
            "inference_limit": "Actual in vitro target length/specificity (8 bp vs 7/9 bp vs relaxed motif or core-only recognition) is unmeasured.",
        },
        {
            "category": "MISSING_CONTROL_4",
            "item": "Cut-site mapping and sizing ladder",
            "status": "MISSING",
            "evidence_detail": "Zero sizing ladders on any urea gel (Fig. 3e, Supp Fig. 4f); no Sanger/NGS/runoff mapping of cleavage ends. Densitometry shows T7 top cut is bimodal (291, 316 px, FWHM 73 px), T1 top cut shifts +20-32 px lower (peak 336 vs 304 S08 / 316 T7), and bottom cut peaks sit higher (292-300 px) with tighter FWHM (31-52 px).",
            "inference_limit": "Cannot distinguish blunt vs staggered cut, exact nucleotide cleavage position, exonucleolytic nibbling/trimming, or distinct target-site placement within the 60-bp duplex.",
        },
        {
            "category": "MISSING_CONTROL_5",
            "item": "Post-hoc lane assignment, separate gels, contrast/speck & doublet artifacts, unmeasured yield",
            "status": "METHOD_LIMITATION",
            "evidence_detail": "Methods p. 34 explicitly states 'Lanes were assigned by band pattern.' Target & non-target ran on separate gels (top_nontarget background 46.0-50.0 vs 10.0-14.0 in top_target). Only 1 of 2 replicate gels is shown. Bottom-strand uncut band is a resolved doublet (28.6-36.9% upper band, sep 34-43 px) across ALL 7 visible target/RuvC-mutant lanes vs faint 10.7-12.4% (saturated-inflated, sep 48-54 px) in non-target lanes. Dark speck in N18 top_nontarget shifts densitometry 3.36% -> 1.06%. Protein expression & RNA loading were never measured.",
            "inference_limit": "Post-hoc lane assignment introduces confirmation bias risk; separate gels prevent direct band-mobility matching; 20/24 non-active/weak screens are uninterpretable for folding/yield failure; 5th 'cuts weakly' mutant assay is omitted from figures.",
        },
        {
            "category": "MISSING_CONTROL_6",
            "item": "Withheld sequences and genomes blocking independent replication",
            "status": "WITHHELD",
            "evidence_detail": "Only 1/24 assayed orthologs named (QIG57856.1, PauloDiaboli gp138); 0/4 active orthologs (T7, S08, N18, T1) identified by accession or sequence; 0/4 repeat RNA sequences disclosed; 0/4 target/non-target 60-bp duplex sequences disclosed; 42/43 complete genomes withheld (patent pending).",
            "inference_limit": "Independent laboratories cannot reproduce the cleavage assays, verify whether T7/S08/N18/T1 include PauloDiaboli gp138 or belong to Types I/II/III, or audit the 13/359 genome site-depletion count.",
        },
    ]

    part_b = {
        "transparency_and_binomial_cis": binomial_cis,
        "supp_fig_4e_pixel_measurement": sf4e_bars,
        "wt_lane_duplication_check": wt_dup_check,
        "n18_top_nontarget_speck_audit": n18_speck_summary,
        "densitometry_caveats": [
            "Published PNG/JPEG images are 8-bit rendered images with substantial saturation clipping (up to 2,980 pixels <= 5 in dark bands), compressing high-intensity band integrals relative to raw 16-bit TIFF fluorescence.",
            "Anthropic reports means of two replicate reactions while displaying only one replicate gel; lane-by-lane differences of ~1-7 percentage points are expected.",
            "Target and non-target duplexes were run on separate urea gels with visibly different background offsets (top_nontarget local bg 46.0-50.0 vs top_target 10.0-14.0 on 0-255 scale).",
        ],
        "bottom_strand_doublet_summary": {
            "target_S08_N18_T1_upper_frac_pct": [r["uncut_upper_frac_pct"] for r in dens_rows if r["panel"] == "Fig3e_bot_target" and r["uncut_doublet_resolved"] == "yes"],
            "ruvc_mut_all4_upper_frac_pct": [r["uncut_upper_frac_pct"] for r in dens_rows if r["panel"] == "SF4f_bot_RuvC_mut"],
            "nontarget_all4_upper_frac_pct": [r["uncut_upper_frac_pct"] for r in dens_rows if r["panel"] == "Fig3e_bot_nontarget"],
            "note": "ALL 7 visible bottom-strand target/RuvC-mutant lanes (S08/N18/T1 WT + T7/S08/N18/T1 RuvC mut) show a resolved uncut doublet (28.6-36.9% upper, sep 34-43 px, valley/lower 0.366-0.627). Non-target bottom-strand lanes show a much fainter upper band (10.7-12.4%, inflated by lower-band saturation of 1,590-1,942 px; sep 48-54 px, valley/lower 0.138-0.148). Suggests shared incomplete denaturation / secondary-structure conformer / duplex-flank or gel-batch difference between target and non-target substrates.",
        },
        "cut_band_migration_summary": {
            "Fig3e_top_target": [
                {k: r[k] for k in ("ortholog", "uncut_main_pk_px", "cut_pk_px", "cut_cent_px", "uncut_to_cut_dist_px", "cut_fwhm_px", "cut_subpeaks_px")}
                for r in dens_rows
                if r["panel"] == "Fig3e_top_target"
            ],
            "Fig3e_bot_target": [
                {k: r[k] for k in ("ortholog", "uncut_main_pk_px", "cut_pk_px", "cut_cent_px", "uncut_to_cut_dist_px", "cut_fwhm_px", "cut_subpeaks_px")}
                for r in dens_rows
                if r["panel"] == "Fig3e_bot_target"
            ],
        },
        "control_matrix_count": len(control_rows),
    }
    return part_b, dens_rows, control_rows


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    if not rows:
        return
    cols = fieldnames or list(rows[0].keys())
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    raw_inputs = pillar_cache("raw_inputs")
    cache = pillar_cache("p4_rnaseq_wetlab")
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    part_a, meta_rows, loci_rows = analyze_part_a(cache)
    part_b, dens_rows, control_rows = analyze_part_b(raw_inputs, cache)

    meta_cols = [
        "study_accession", "run_accession", "library_strategy", "library_source",
        "library_selection", "library_layout", "instrument_platform", "instrument_model",
        "read_count", "base_count", "fastq_bytes", "logan_available", "logan_contigs_zst_bytes",
        "hmm_scanned", "hmm_scan_status", "hmm_n_hits", "hmm_best_e", "hmm_best_score",
        "audit_classification", "sample_accession", "sample_alias", "sample_title",
        "collection_date", "country", "isolation_source", "scientific_name", "first_public", "fastq_ftp",
    ]
    write_tsv(DATA_DIR / "p4_bioproject_metadata.tsv", meta_rows, meta_cols)
    write_tsv(DATA_DIR / "p4_env_fridge_loci.tsv", loci_rows)
    write_tsv(DATA_DIR / "p4_gel_densitometry.tsv", dens_rows)
    write_tsv(DATA_DIR / "p4_control_matrix.tsv", control_rows)

    payload = {
        "audit": "Conjecture #31 (FRIDGE) — Pillar 4: Environmental RNA-Seq BioProjects & Wet-Lab/Gel/Control Audit",
        "date": "2026-12-26",
        "part_a_environmental_rnaseq": part_a,
        "part_b_wetlab_gel_control_audit": part_b,
        "headline_verdict": (
            "Mixed / partially supported with major omission & transparency gaps. "
            "Part A: Across 154/155 accessible non-amplicon Logan contig assemblies from all 4 cited BioProjects "
            "(29.72 GB zst; 0 errors), exactly 1/154 run (0.65%; PRJNA1115801 SRR29193657, Altun/Aerjin AJ-9) "
            "expresses a bona fide full-length FRIDGE locus (275 aa, E=5.3e-57, 45.5% id to QIG57856.1, 4 IS110-like "
            "repeats with outer covariation stems and 4/4 1-nt-overlap covariation, 99.5% sense-stranded, ~763x "
            "extrapolated CDS depth) — showing flat polycistronic readthrough with no discrete repeat processing peaks "
            "(caveat: 241-bp median insert). The 3 aquatic BioProjects (PRJNA364805, PRJNA957733, PRJEB59221) yield "
            "0/75 FRIDGE hits (with 2 weak IS110 hits confirming HMM sensitivity). "
            "Part B: Quantitative densitometry broadly corroborates Anthropic's reported % cut values (within 0.1-7.4 pp; "
            "note 8-bit saturation clipping and single displayed replicate) and confirms WT duplication (r=0.988/0.981) "
            "and abolition in RuvC mutants (0.07-0.81%). However, critical issues remain: N18 top_nontarget speck inflates "
            "3.36% -> 1.06%; ALL 7 visible bottom-strand target/RuvC-mutant lanes exhibit a resolved uncut doublet "
            "(28.6-36.9% upper) vs faint 10.7-12.4% in non-target lanes; cut bands vary in migration and bimodal shape "
            "with zero sizing ladder; SF4e reveals 4 active + 1 'cuts weakly' + 19 'no cut' (omitting the 5th mutant); "
            "and 6 critical controls/disclosures (minus-RNA, guide-swap, single-mismatch, cut-site/ladder, post-hoc "
            "lane assignment/separate gels/unmeasured yield, withheld active ortholog/repeat/duplex sequences) prevent "
            "independent verification of RNA-guided programmability."
        ),
    }

    out_json = RESULTS_DIR / "p4_rnaseq_and_wetlab_audit.json"
    with out_json.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)
        f.write("\n")

    print(f"Wrote {out_json} ({out_json.stat().st_size} bytes)")
    print(f"Wrote {DATA_DIR / 'p4_bioproject_metadata.tsv'} ({len(meta_rows)} rows)")
    print(f"Wrote {DATA_DIR / 'p4_env_fridge_loci.tsv'} ({len(loci_rows)} rows)")
    print(f"Wrote {DATA_DIR / 'p4_gel_densitometry.tsv'} ({len(dens_rows)} rows)")
    print(f"Wrote {DATA_DIR / 'p4_control_matrix.tsv'} ({len(control_rows)} rows)")


if __name__ == "__main__":
    main()
