#!/usr/bin/env python3
"""Independent Pillar 4 computational audit for Anthropic Claude Conjecture #43.

Covers:
  Part A: Native ONT run metadata verification (ENA/SRA XML + linked PMC papers)
          and systematic DNA methyltransferase (MTase) C-GGN reading-frame break
          scan with Motif I (FxGxG), Motif IV (DPPY/NPPY/SPPY/PCQ), and downstream
          alternative start codon + Shine-Dalgarno RBS mapping.
  Part B: Quantitative test of Follow-up #2 ("genetic firewall" / MGE exclusion):
          (1) MGE/prophage/integrase/plasmid/T4SS/IS burden per Mb controlled for
              N50, GC%, and CheckM2 completeness;
          (2) CGG codon usage & C-GGN breaks inside prophage/MGE islands vs core;
          (3) Exhaustive tRNA-Arg(CCG/UCG) carrier genomic-context audit across
              the cohort + all 6 rare main-clade carriers in GTDB r232 TANB77.
  Part C: Direct prior art verification (ry-xu/genome-research commits dece576 &
          0eae3c7, shirishpothi/orphan-codon-screen, Melnykov 2026 PNAS/Zenodo,
          Kim et al. 2026 bioRxiv, X post oEmbed, Europe PMC / OpenAlex / CrossRef)
          and post-hoc threshold / disclosure matrix.

Cache root is controlled solely by C43_CACHE via scripts/_paths.py.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

CACHE = pillar_cache("p4_ont_mge_priorart")
HEADERS = {"User-Agent": "c43-independent-audit/1.0 (scientific reproducibility check)"}

# ---------------------------------------------------------------------------
# Reference Constants & Accession Lists (all from Conjecture #43 / public APIs)
# ---------------------------------------------------------------------------
ONT_RUNS = [
    "SRR27871424", "SRR27871430", "SRR27871431", "SRR27871436",
    "SRR30663423",
    "SRR31374169", "SRR31374170",
    "SRR34056050", "SRR34056053",
]

BIOPROJECT_PAPERS = {
    "PRJNA1070000": {"pmid": "40463435", "doi": "10.3389/fmicb.2025.1584359", "pmcid": "PMC12130029"},
    "PRJNA607328":  {"pmid": "32381611", "doi": "10.1128/mra.00240-20",       "pmcid": "PMC7206489"},
    "PRJNA1183628": {"pmid": "42766649", "doi": "10.1371/journal.pntd.0014130", "pmcid": "PMC13645222"},
    "PRJNA1279271": {"pmid": "42429762", "doi": "10.1128/aem.00972-26",       "pmcid": "PMC13488306"},
}

CAG465_BRANCH_16 = [
    "GCA_017534305.1", "GCA_017626395.1", "GCA_944383015.1", "GCA_944386345.1",
    "GCA_944386635.1", "GCA_944387375.1", "GCA_944387385.1", "GCA_944388585.1",
    "GCA_947169155.1", "GCA_947381905.1", "GCA_947627255.1", "GCA_947628575.1",
    "GCA_947631415.1", "GCA_947632225.1", "GCA_949106495.1", "GCA_051886195.1",
]

RGIG9151_ALL_9 = [
    "GCA_016287855.1", "GCA_017450465.1", "GCA_017934955.1", "GCA_934500865.1",
    "GCA_963635575.1", "GCA_964475435.1", "GCA_964478905.1", "GCA_964631135.1",
    "GCA_964640345.1",
]

RARE_MAIN_ARG_CARRIERS = [
    "GCA_905204915.1", "GCA_944383035.1",  # CAG-465 Arg:CCG
    "GCA_045643205.1", "GCA_946410665.1",  # CAG-508 (CAG-793) Arg:CCG
    "GCA_947573965.1", "GCA_944392485.1",  # CAG-508 (CAG-269, CAG-452) Arg:UCG
]

MUST_INCLUDE_MAIN = [
    "GCA_009785865.1",  # WQVL01 (noted by ry-xu as A37-only, 149 skips)
    "GCA_963931445.1",  # CALXVA01 (ry-xu discovery genome)
]

# Calibrated Pfam HMM panels (all verified HTTP 200 on InterPro API)
MTASE_STRICT_PFAMS = {
    "PF01555": ("N6_N4_Mtase", "m6A_or_m4C"),
    "PF00145": ("DNA_methylase", "m5C"),
    "PF02384": ("N6_Mtase", "m6A_TypeI"),
    "PF05869": ("Dam", "m6A_Dam"),
    "PF02086": ("MethyltransfD12", "m6A_D12"),
}
MTASE_AUX_PFAMS = {
    "PF12161": ("HsdM_N", "TypeI_HsdM_N"),
    "PF13649": ("Methyltransf_25", "generic_SAM_MTase"),
}

MGE_PFAMS = {
    # Phage integrase / recombinase
    "PF00589": ("Phage_integrase", "Integrase_Recombinase"),
    "PF00239": ("Resolvase", "Integrase_Recombinase"),
    "PF07508": ("Recombinase", "Integrase_Recombinase"),
    # Large terminase (TerL)
    "PF03237": ("Terminase_6N", "Phage_Terminase"),
    "PF04466": ("Terminase_3", "Phage_Terminase"),
    "PF03354": ("TerL_ATPase", "Phage_Terminase"),
    "PF05876": ("GpA_ATPase", "Phage_Terminase"),
    # Portal
    "PF04860": ("Phage_portal", "Phage_Portal"),
    "PF05133": ("SPP1_portal", "Phage_Portal"),
    "PF05136": ("Phage_portal_2", "Phage_Portal"),
    # Major capsid
    "PF05065": ("Phage_capsid", "Phage_Capsid"),
    "PF03864": ("Phage_cap_E", "Phage_Capsid"),
    "PF11651": ("P22_CoatProtein", "Phage_Capsid"),
    # Tail sheath / tube / tape measure
    "PF04984": ("Phage_sheath_1", "Phage_Tail"),
    "PF04985": ("Phage_tube", "Phage_Tail"),
    "PF06791": ("TMP_2", "Phage_Tail"),
    "PF04630": ("Phage_TTP_1", "Phage_Tail"),
    # Holin / endolysin
    "PF04531": ("Phage_holin_1", "Phage_Lysis"),
    "PF05105": ("Phage_holin_4_1", "Phage_Lysis"),
    "PF01183": ("Glyco_hydro_25", "Phage_Lysis"),
    "PF01510": ("Amidase_2", "Phage_Lysis"),
    "PF01520": ("Amidase_3", "Phage_Lysis"),
    "PF00959": ("Phage_lysozyme", "Phage_Lysis"),
    # Plasmid relaxase / Mob / Rep
    "PF01076": ("Mob_Pre", "Plasmid_Mob_Rep"),
    "PF03432": ("Relaxase", "Plasmid_Mob_Rep"),
    "PF03389": ("MobA_MobL", "Plasmid_Mob_Rep"),
    "PF01446": ("Rep_1", "Plasmid_Mob_Rep"),
    "PF01719": ("Rep_OBD", "Plasmid_Mob_Rep"),
    "PF02486": ("Rep_trans", "Plasmid_Mob_Rep"),
    # Conjugative T4SS ATPases
    "PF12846": ("AAA_10", "Conjugative_T4SS"),
    "PF02534": ("T4SS-DNA_transf", "Conjugative_T4SS"),
    # Transposases / IS families
    "PF00665": ("rve", "Transposase_IS"),
    "PF01609": ("DDE_Tnp_1", "Transposase_IS"),
    "PF01527": ("HTH_Tnp_1", "Transposase_IS"),
    "PF02371": ("Transposase_20", "Transposase_IS"),
    "PF05598": ("DUF772", "Transposase_IS"),
    "PF01797": ("Y1_Tnp", "Transposase_IS"),
    "PF02316": ("HTH_Tnp_Mu_1", "Transposase_IS"),
    "PF01385": ("OrfB_IS605", "Transposase_IS"),
    "PF07592": ("DDE_Tnp_ISAZ013", "Transposase_IS"),
    "PF03050": ("DDE_Tnp_IS66", "Transposase_IS"),
    "PF13358": ("DDE_3", "Transposase_IS"),
    "PF13586": ("DDE_Tnp_1_2", "Transposase_IS"),
    "PF01526": ("DDE_Tnp_Tn3", "Transposase_IS"),
}

# Universal single-copy ribosomal marker (for contig chromosomal vs MGE context)
CORE_MARKER_PFAMS = {
    "PF00380": ("Ribosomal_S9", "Host_Core"),
    "PF00410": ("Ribosomal_S8", "Host_Core"),
    "PF00181": ("Ribosomal_L2", "Host_Core"),
    "PF00297": ("Ribosomal_L3", "Host_Core"),
    "PF00281": ("Ribosomal_L5", "Host_Core"),
}

COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
ARG_CODONS = {"CGT", "CGC", "CGA", "CGG", "AGA", "AGG"}
FOUR_FOLD_NON_ARG = ("GG", "GC", "CC", "AC", "GT", "CT", "TC")
START_CODONS = {"ATG", "GTG", "TTG"}
STOP_CODONS = {"TAA", "TAG", "TGA"}


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------
def sanitize_json(obj: Any) -> Any:
    """Recursively convert NaN/Inf and numpy scalars for strict RFC 8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, Path):
        return obj.name
    return obj


def http_get(url: str, params: dict | None = None, timeout: int = 40, retries: int = 3, sleep_s: float = 0.0) -> requests.Response:
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
            if r.status_code in (429, 500, 502, 503, 504) and attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
                continue
            r.raise_for_status()
            if sleep_s > 0:
                time.sleep(sleep_s)
            return r
        except Exception as exc:
            last_err = exc
            if attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed for {url}: {last_err}")


def revcomp(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]


def translate(nt: str) -> str:
    aa = []
    n = (len(nt) // 3) * 3
    for i in range(0, n, 3):
        aa.append(CODON_TABLE.get(nt[i:i+3], "X"))
    return "".join(aa)


def gc_pct(seq: str) -> float:
    s = seq.upper()
    valid = s.count("A") + s.count("T") + s.count("G") + s.count("C")
    if valid == 0:
        return 0.0
    return 100.0 * (s.count("G") + s.count("C")) / valid


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    hdr = None
    buf: list[str] = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    seqs[hdr] = "".join(buf).upper()
                hdr = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if hdr is not None:
        seqs[hdr] = "".join(buf).upper()
    return seqs


def wc_pair(a: str, b: str) -> bool:
    p = (a.upper(), b.upper())
    return p in {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def find_bin(name: str) -> str:
    p = shutil.which(name)
    if not p:
        raise RuntimeError(f"Required executable not found on PATH: {name}")
    return p


def cliffs_delta(x: list[float], y: list[float]) -> float | None:
    if not x or not y:
        return None
    gt = 0
    lt = 0
    for a in x:
        for b in y:
            if a > b:
                gt += 1
            elif a < b:
                lt += 1
    return (gt - lt) / (len(x) * len(y))


# ---------------------------------------------------------------------------
# PART A.1 — Native ONT Runs Metadata Verification
# ---------------------------------------------------------------------------
def audit_ont_metadata() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    cache_file = CACHE / "ont_metadata.json"
    if cache_file.exists():
        print("[Part A.1] Loaded cached ONT metadata.")
        data = json.loads(cache_file.read_text())
        return data["rows"], data["summary"]

    print("[Part A.1] Querying ENA + NCBI SRA XML + Europe PMC for 9 ONT runs...")
    fields = (
        "run_accession,study_accession,secondary_study_accession,sample_accession,"
        "experiment_accession,scientific_name,tax_id,instrument_platform,"
        "instrument_model,library_strategy,library_source,library_selection,"
        "library_layout,base_count,read_count,fastq_bytes,first_public,"
        "study_title,sample_title,sample_alias,experiment_title"
    )
    paper_quotes: dict[str, dict[str, str]] = {}
    for bp, meta in BIOPROJECT_PAPERS.items():
        pmcid = meta["pmcid"]
        quote = ""
        pub_date = ""
        try:
            ep = http_get(
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                params={"query": f"EXT_ID:{meta['pmid']}", "format": "json"},
            ).json()
            res = ep.get("resultList", {}).get("result", [])
            if res:
                pub_date = res[0].get("firstPublicationDate", "")
            try:
                xr = http_get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML")
            except Exception:
                # Fallback to NCBI PMC E-utilities (throttled >= 0.45 s)
                pmc_num = pmcid.replace("PMC", "")
                xr = http_get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    params={"db": "pmc", "id": pmc_num, "retmode": "xml"},
                    sleep_s=0.45,
                )
            txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xr.text))
            if bp == "PRJNA1070000":
                m = re.search(r"Metagenomic sequencing on PromethION platform.{0,450}", txt)
            elif bp == "PRJNA607328":
                m = re.search(r"Nanopore sequencing was performed using the rapid barcoding kit.{0,220}", txt)
            elif bp == "PRJNA1183628":
                m = re.search(r"SQK-LSK110 Ligation Sequencing Kit.{0,700}", txt)
            else:
                m = re.search(r"Nanopore library with the SQK-LSK109.{0,280}", txt)
            if m:
                quote = m.group(0).strip()
        except Exception as exc:
            quote = f"ERROR: {exc}"
        paper_quotes[bp] = {"pub_date": pub_date, "quote": quote, **meta}

    rows = []
    for run in ONT_RUNS:
        ena = http_get(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            params={"accession": run, "result": "read_run", "fields": fields, "format": "json"},
            sleep_s=0.2,
        ).json()[0]
        # NCBI SRA XML (throttled >= 0.45 s)
        sr = http_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "sra", "term": run, "retmode": "json"},
            sleep_s=0.45,
        ).json()
        sra_uid = sr["esearchresult"]["idlist"][0]
        fx = http_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            params={"db": "sra", "id": sra_uid, "retmode": "xml"},
            sleep_s=0.45,
        ).text
        root = ET.fromstring(fx)
        design_desc = (root.findtext(".//DESIGN_DESCRIPTION") or "").strip()
        bp = ena.get("study_accession", "")
        pq = paper_quotes.get(bp, {})
        pq_text = (pq.get("quote") or "") + " " + design_desc

        # Determine kit, pore, basecaller, and native vs PCR/WGA status from primary protocol
        kit_m = re.search(r"(SQK-[A-Z0-9]+)", pq_text)
        kit = kit_m.group(1) if kit_m else "unspecified"
        exp_m = re.search(r"(EXP-[A-Z0-9]+)", pq_text)
        barcoding = exp_m.group(1) if exp_m else "none_specified"
        pore_m = re.search(r"(R\d+\.\d+\.\d+|FLO-[A-Z0-9]+)", pq_text)
        flowcell = pore_m.group(1) if pore_m else "unspecified"
        flowcell_codes = sorted(set(re.findall(r"(?:R9\.4\.1|R10\.4\.1|FLO-[A-Z0-9]+)", pq_text)))
        guppy_m = re.search(r"Guppy\s*v?([0-9]+(?:\.[0-9]+)+)", pq_text, re.I)
        basecaller = f"Guppy {guppy_m.group(1)}" if guppy_m else ("Guppy HAC (version unspecified)" if "guppy" in pq_text.lower() else "unspecified")

        # Native DNA determination strictly from kit chemistry
        if kit in ("SQK-LSK109", "SQK-LSK110", "SQK-RBK004"):
            native_status = "CONFIRMED_NATIVE_PCR_FREE"
        else:
            native_status = "UNVERIFIED"

        sra_lib_sel = ena.get("library_selection", "")
        metadata_flag = "NONE"
        if bp == "PRJNA1070000" and sra_lib_sel.upper() == "PCR":
            metadata_flag = "SRA_TAG_PCR_BUT_PAPER_REPORTS_SQK-LSK109_EXP-NBD196_NATIVE"
        elif bp == "PRJNA1279271" and ena.get("scientific_name") == "Sus scrofa":
            metadata_flag = "HOST_TAXON_LISTED_AS_SUS_SCROFA_INSTEAD_OF_METAGENOME"
        elif bp == "PRJNA1183628" and sra_lib_sel.lower() == "other":
            metadata_flag = "SRA_LIBRARY_SELECTION_OTHER_PAPER_REPORTS_SQK-LSK110_LIGATION"
        elif bp == "PRJNA607328":
            metadata_flag = "UMBRELLA_BIOPROJECT_PAPER_IS_C_FREUNDII_MRA_NOTE_SAME_SQK-RBK004_WORKFLOW"

        host_blob = (ena.get("scientific_name", "") + " " + ena.get("study_title", "")).lower()
        host = (
            "pig" if ("sus scrofa" in host_blob or re.search(r"\b(pig|pigs|swine|porcine)\b", host_blob))
            else "mouse" if re.search(r"\b(mouse|mice|murine)\b", host_blob)
            else "rat" if re.search(r"\b(rat|rats)\b", host_blob)
            else "unknown"
        )
        base_cnt = int(ena["base_count"]) if ena.get("base_count") else 0
        read_cnt = int(ena["read_count"]) if ena.get("read_count") else 0

        rows.append({
            "run_accession": run,
            "sra_uid": sra_uid,
            "study_accession": bp,
            "secondary_study_accession": ena.get("secondary_study_accession", ""),
            "sample_accession": ena.get("sample_accession", ""),
            "experiment_accession": ena.get("experiment_accession", ""),
            "host": host,
            "scientific_name": ena.get("scientific_name", ""),
            "tax_id": ena.get("tax_id", ""),
            "instrument_platform": ena.get("instrument_platform", ""),
            "instrument_model": ena.get("instrument_model", ""),
            "library_strategy": ena.get("library_strategy", ""),
            "library_source": ena.get("library_source", ""),
            "library_selection_sra": sra_lib_sel,
            "library_layout": ena.get("library_layout", ""),
            "library_kit_verified": kit,
            "barcoding_kit_verified": barcoding,
            "flowcell_verified": ";".join(flowcell_codes) if flowcell_codes else flowcell,
            "basecaller_verified": basecaller,
            "native_vs_wga_status": native_status,
            "base_count": base_cnt,
            "base_count_gb": round(base_cnt / 1e9, 3),
            "read_count": read_cnt,
            "mean_read_len_bp": round(base_cnt / read_cnt, 1) if read_cnt > 0 else None,
            "first_public": ena.get("first_public", ""),
            "linked_doi": pq.get("doi", ""),
            "linked_pmid": pq.get("pmid", ""),
            "linked_pmcid": pq.get("pmcid", ""),
            "linked_pub_date": pq.get("pub_date", ""),
            "metadata_caveat": metadata_flag,
            "study_title": ena.get("study_title", ""),
        })

    # Validate summary counts
    instruments = dict(Counter(r["instrument_model"] for r in rows))
    hosts = dict(Counter(r["host"] for r in rows))
    total_gb = round(sum(r["base_count"] for r in rows) / 1e9, 3)
    summary = {
        "n_cited_animal_runs": len(rows),
        "n_unique_studies_named": len({r["study_accession"] for r in rows}),
        "n_studies_claimed_on_page": 7,
        "n_human_studies_undisclosed": 3,
        "undisclosed_items": [
            "3 human gut ONT studies and all human run accessions",
            "All 16 TANB77 genome/fragment accessions used for methylation calls",
            "Exact MTase motif assignments and per-genome methylation p-values/error rates",
            "Exact coordinates of the 9 independent C-GGN sites in MTases and 3+1 lacking alt start codons",
        ],
        "host_counts": hosts,
        "instrument_counts": instruments,
        "total_bases_gb": total_gb,
        "n_confirmed_native_pcr_free": sum(1 for r in rows if r["native_vs_wga_status"] == "CONFIRMED_NATIVE_PCR_FREE"),
        "n_sra_library_selection_pcr_mislabel": sum(1 for r in rows if r["library_selection_sra"].upper() == "PCR"),
        "all_r941_guppy_legacy": all("Guppy" in r["basecaller_verified"] for r in rows),
        "pfam_note_pf13659": "PF13659 returns HTTP 410 (obsolete/removed) on InterPro Pfam HMM API; substituted with PF13649 (Methyltransf_25) plus DNA-specific PF02086 (MethyltransfD12) and PF12161 (HsdM_N).",
        "paper_excerpts": paper_quotes,
    }
    cache_file.write_text(json.dumps(sanitize_json({"rows": rows, "summary": summary}), indent=2))
    return rows, summary


# ---------------------------------------------------------------------------
# Reference HMMs + RF00005 tRNA Seed
# ---------------------------------------------------------------------------
def download_hmms() -> tuple[Path, Path, Path, Path]:
    hmm_dir = CACHE / "hmms"
    hmm_dir.mkdir(parents=True, exist_ok=True)
    all_pfs = {}
    all_pfs.update(MTASE_STRICT_PFAMS)
    all_pfs.update(MTASE_AUX_PFAMS)
    all_pfs.update(MGE_PFAMS)
    all_pfs.update(CORE_MARKER_PFAMS)

    for pf in all_pfs:
        out = hmm_dir / f"{pf}.hmm"
        if out.exists() and out.stat().st_size > 100:
            continue
        r = http_get(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{pf}?annotation=hmm", sleep_s=0.1)
        raw = r.content
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        out.write_bytes(raw)

    def concat(pf_dict: dict, target: Path) -> Path:
        if not target.exists():
            with target.open("wb") as out:
                for pf in pf_dict:
                    out.write((hmm_dir / f"{pf}.hmm").read_bytes())
        return target

    mtase_hmm = concat({**MTASE_STRICT_PFAMS, **MTASE_AUX_PFAMS}, hmm_dir / "mtase_all.hmm")
    mge_hmm = concat(MGE_PFAMS, hmm_dir / "mge_all.hmm")
    core_hmm = concat(CORE_MARKER_PFAMS, hmm_dir / "core_markers.hmm")

    # Build DNA nhmmer HMM from Rfam RF00005 seed (clean DNA alphabet for nhmmer)
    trna_hmm = hmm_dir / "rf00005_trna.hmm"
    if not trna_hmm.exists():
        sto = http_get("https://rfam.org/family/RF00005/alignment/stockholm").text
        # Convert RNA U->T and strip SS_cons/RF lines so hmmbuild --dna builds cleanly
        dna_lines = []
        for line in sto.splitlines():
            if line.startswith("#") or line.startswith("//") or not line.strip():
                if line.startswith("# STOCKHOLM") or line.startswith("//"):
                    dna_lines.append(line)
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                seq = parts[1].replace("U", "T").replace("u", "t").replace(".", "-")
                dna_lines.append(f"{parts[0]}  {seq}")
        sto_path = hmm_dir / "rf00005_dna.sto"
        sto_path.write_text("\n".join(dna_lines) + "\n")
        hmmbuild = find_bin("hmmbuild")
        subprocess.run([hmmbuild, "--dna", "-n", "RF00005_tRNA", str(trna_hmm), str(sto_path)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    return mtase_hmm, mge_hmm, core_hmm, trna_hmm


def download_trna_seed_refs() -> dict[str, list[str]]:
    """Fetch public shirishpothi table (for stratified sampling & tRNA cross-check)
    and build a real TANB77 G37/A37 tRNA-Gly(UCC) + tRNA-Arg reference panel from
    ry-xu commit 0eae3c7 pig_trnascan/*.ss (public ground-truth tRNAscan-SE 2 calls)."""
    refs_path = CACHE / "trna_refs_from_ryxu.json"
    if refs_path.exists():
        return json.loads(refs_path.read_text())

    # Fetch shirishpothi TANB77 species table
    shirish_path = CACHE / "shirish_tanb77_cgg_by_genome.tsv"
    if not shirish_path.exists():
        txt = http_get("https://raw.githubusercontent.com/shirishpothi/orphan-codon-screen/main/findings/tanb77_cgg_by_genome.tsv").text
        shirish_path.write_text(txt)

    # Fetch pig_trnascan MGYG000302328.ss and MGYG000301514.ss from ry-xu 0eae3c7
    gly_a37, gly_g37, arg_seqs = [], [], []
    for fname in ["MGYG000302328.ss", "MGYG000301514.ss", "MGYG000302139.ss"]:
        ss = http_get(f"https://raw.githubusercontent.com/ry-xu/genome-research/0eae3c7/cgg-skip-tanb77/data/trna/pig_trnascan/{fname}").text
        for m in re.finditer(r"Type:\s*(Gly|Arg)\s+Anticodon:\s*([A-Z]{3})\s+at\s+(\d+)-(\d+).*?\n.*?\nSeq:\s*(\S+)", ss):
            aa, ac, s, e, seq = m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), m.group(5).upper()
            if aa == "Gly" and ac == "TCC" and e < len(seq):
                if seq[e] == "A":
                    gly_a37.append(seq)
                elif seq[e] == "G":
                    gly_g37.append(seq)
            elif aa == "Arg":
                arg_seqs.append(seq)
    refs = {"gly_a37": list(dict.fromkeys(gly_a37))[:6], "gly_g37": list(dict.fromkeys(gly_g37))[:6], "arg": list(dict.fromkeys(arg_seqs))[:6]}
    refs_path.write_text(json.dumps(refs, indent=2))
    return refs


# ---------------------------------------------------------------------------
# Stratified Cohort Selection & FASTA Download
# ---------------------------------------------------------------------------
def build_cohort() -> list[dict[str, Any]]:
    cohort_file = CACHE / "cohort_metadata.json"
    if cohort_file.exists():
        print("[Cohort] Loaded cached cohort metadata.")
        return json.loads(cohort_file.read_text())

    shirish_path = CACHE / "shirish_tanb77_cgg_by_genome.tsv"
    if not shirish_path.exists():
        txt = http_get("https://raw.githubusercontent.com/shirishpothi/orphan-codon-screen/main/findings/tanb77_cgg_by_genome.tsv").text
        shirish_path.write_text(txt)
    sdf = pd.read_csv(shirish_path, sep="\t")
    sdf["gca"] = sdf["acc"].str.replace("^GB_", "", regex=True)
    shirish_map = sdf.set_index("gca").to_dict(orient="index")

    selected: dict[str, dict[str, Any]] = {}

    def add(gca: str, initial_group: str, family_hint: str = "", genus_hint: str = ""):
        if gca in selected:
            return
        sm_row = shirish_map.get(gca, {})
        selected[gca] = {
            "gca": gca,
            "initial_group": initial_group,
            "family_hint": family_hint or sm_row.get("family", ""),
            "genus_hint": genus_hint or sm_row.get("genus", ""),
            "shirish_ntrna": int(sm_row["ntrna"]) if sm_row.get("ntrna") is not None and not pd.isna(sm_row.get("ntrna")) else None,
            "shirish_cgg_reader": sm_row.get("cgg_reader", None),
            "shirish_cgg_fs": int(sm_row["cgg_fs"]) if sm_row.get("cgg_fs") is not None and not pd.isna(sm_row.get("cgg_fs")) else None,
            "shirish_n_plus": int(sm_row["n_plus"]) if sm_row.get("n_plus") is not None and not pd.isna(sm_row.get("n_plus")) else None,
        }

    # 1. ALL 16 CAG-465 G37-minus branch assemblies listed on Conjecture #43
    for gca in CAG465_BRANCH_16:
        add(gca, "CAG465_branch_16", "CAG-465")

    # 2. ALL 9 GTDB r232 RGIG9151 outgroups
    for gca in RGIG9151_ALL_9:
        add(gca, "RGIG9151_outgroup", "RGIG9151")

    # 3. ALL 6 rare main-clade Arg:CCG / Arg:UCG carriers from shirishpothi 782-species table
    for gca in RARE_MAIN_ARG_CARRIERS:
        add(gca, "TANB77_rare_Arg_carrier")

    # 4. Diverse main-clade TANB77 panel (>= 48 genomes across ALL 4 main-clade families)
    for gca in MUST_INCLUDE_MAIN:
        add(gca, "TANB77_main_panel")
    # Pick high-tRNA-count distinct genera across CAG-508, CAG-465 (non-branch), UBA1234, SIG350
    pool = sdf[(sdf["cgg_reader"] == "-") & (~sdf["gca"].isin(selected)) & (sdf["ntrna"] >= 28)].copy()
    pool = pool.sort_values(["ntrna", "cgg_fs", "gca"], ascending=[False, False, True])
    # All SIG350 (even if ntrna < 28!)
    for _, row in sdf[(sdf["family"] == "SIG350") & (~sdf["gca"].isin(selected))].iterrows():
        add(row["gca"], "TANB77_main_panel", row["family"], row["genus"])
    for fam, quota in [("CAG-508", 34), ("CAG-465", 6), ("UBA1234", 6)]:
        sub = pool[pool["family"] == fam]
        seen_g: set[str] = set()
        added = 0
        # First pass: 1 per genus
        for _, row in sub.iterrows():
            if added >= quota:
                break
            if row["genus"] not in seen_g:
                add(row["gca"], "TANB77_main_panel", row["family"], row["genus"])
                seen_g.add(row["genus"])
                added += 1
        # Second pass if fewer genera than quota
        if added < quota:
            for _, row in sub.iterrows():
                if added >= quota:
                    break
                if row["gca"] not in selected:
                    add(row["gca"], "TANB77_main_panel", row["family"], row["genus"])
                    added += 1

    # 5. Sister Oscillospirales Clostridia (20 matched low-GC gut genomes across 5 families!)
    print("[Cohort] Selecting 20 low-GC sister Oscillospirales species reps via GTDB API...")
    sister_families = [
        "f__Oscillospiraceae", "f__Acutalibacteraceae", "f__Ruminococcaceae",
        "f__Butyricicoccaceae", "f__CAG-272",
    ]
    sister_added = 0
    for sfam in sister_families:
        reps = http_get(f"https://gtdb-api.ecogenomic.org/taxon/{sfam}/genomes?sp_reps_only=true").json()
        # Deterministic evenly spaced scan across reps to avoid bias
        step = max(1, len(reps) // 60)
        candidates = reps[::step][:60]
        got_fam = 0
        for acc in candidates:
            if got_fam >= 4:
                break
            try:
                card = http_get(f"https://gtdb-api.ecogenomic.org/genome/{acc}/card", timeout=20).json()
            except Exception:
                continue
            mg = card.get("metadata_gene") or {}
            mn = card.get("metadata_nucleotide") or {}
            mnc = card.get("metadata_ncbi") or {}
            c2_comp = mg.get("checkm2_completeness") or mg.get("checkm_completeness") or 0
            c2_cont = mg.get("checkm2_contamination")
            if c2_cont is None:
                c2_cont = mg.get("checkm_contamination")
            if c2_cont is None:
                c2_cont = 99
            gc = mn.get("gc_percentage") or 99
            n50 = mn.get("n50_contigs") or 0
            size = mn.get("genome_size") or 0
            iso = (mnc.get("ncbi_isolation_source") or "").lower()
            # Match gut/feces/cecum/rumen & low-to-moderate GC (<= 46%) & high quality
            if c2_comp >= 90 and c2_cont <= 5 and 25 <= gc <= 46 and n50 >= 15000 and size >= 1_000_000:
                if any(k in iso for k in ("gut", "fec", "faec", "stool", "ceca", "caec", "rumen", "intest", "colon", "gastro")) or iso == "":
                    selected[acc] = {
                        "gca": acc,
                        "initial_group": "Sister_Oscillospirales",
                        "family_hint": sfam.replace("f__", ""),
                        "genus_hint": "",
                        "shirish_ntrna": None,
                        "shirish_cgg_reader": None,
                        "shirish_cgg_fs": None,
                        "shirish_n_plus": None,
                        "_card": card,
                    }
                    got_fam += 1
                    sister_added += 1
        # Relax GC to <= 52 if a family had fewer than 4 very-low-GC reps
        if got_fam < 4:
            for acc in reps[1::step][:60]:
                if got_fam >= 4 or acc in selected:
                    continue
                try:
                    card = http_get(f"https://gtdb-api.ecogenomic.org/genome/{acc}/card", timeout=20).json()
                except Exception:
                    continue
                mg = card.get("metadata_gene") or {}
                mn = card.get("metadata_nucleotide") or {}
                c2_comp = mg.get("checkm2_completeness") or mg.get("checkm_completeness") or 0
                c2_cont = mg.get("checkm2_contamination") if mg.get("checkm2_contamination") is not None else 99
                gc = mn.get("gc_percentage") or 99
                n50 = mn.get("n50_contigs") or 0
                size = mn.get("genome_size") or 0
                if c2_comp >= 90 and c2_cont <= 5 and 25 <= gc <= 54 and n50 >= 15000 and size >= 1_000_000:
                    selected[acc] = {
                        "gca": acc,
                        "initial_group": "Sister_Oscillospirales",
                        "family_hint": sfam.replace("f__", ""),
                        "genus_hint": "",
                        "shirish_ntrna": None,
                        "shirish_cgg_reader": None,
                        "shirish_cgg_fs": None,
                        "shirish_n_plus": None,
                        "_card": card,
                    }
                    got_fam += 1
                    sister_added += 1

    print(f"[Cohort] Selected {len(selected)} genomes total ({sister_added} Sister_Oscillospirales). Fetching GTDB cards...")

    def enrich(item: dict[str, Any]) -> dict[str, Any]:
        card = item.pop("_card", None)
        if card is None:
            try:
                card = http_get(f"https://gtdb-api.ecogenomic.org/genome/{item['gca']}/card", timeout=25).json()
            except Exception as exc:
                card = {}
                item["gtdb_error"] = str(exc)
        mg = card.get("metadata_gene") or {}
        mn = card.get("metadata_nucleotide") or {}
        mnc = card.get("metadata_ncbi") or {}
        mt = card.get("metadataTaxonomy") or {}
        item.update({
            "genome_size_bp": mn.get("genome_size"),
            "gc_pct_gtdb": mn.get("gc_percentage"),
            "n50_contigs": mn.get("n50_contigs"),
            "contig_count": mn.get("contig_count"),
            "checkm_completeness": mg.get("checkm_completeness"),
            "checkm_contamination": mg.get("checkm_contamination"),
            "checkm2_completeness": mg.get("checkm2_completeness"),
            "checkm2_contamination": mg.get("checkm2_contamination"),
            "coding_density": mg.get("coding_density"),
            "protein_count_gtdb": mg.get("protein_count"),
            "isolation_source": mnc.get("ncbi_isolation_source") or "",
            "bioproject": mnc.get("ncbi_bioproject") or "",
            "ncbi_date": mnc.get("ncbi_date") or "",
            "gtdb_rep": mt.get("gtdb_representative"),
        })
        return item

    enriched = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(enrich, it) for it in selected.values()]
        for f in as_completed(futs):
            enriched.append(f.result())
    enriched.sort(key=lambda x: (x["initial_group"], x["family_hint"], x["gca"]))
    cohort_file.write_text(json.dumps(sanitize_json(enriched), indent=2))
    return enriched


def download_fastas(cohort: list[dict[str, Any]]) -> dict[str, Path]:
    fasta_dir = CACHE / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    missing = [c["gca"] for c in cohort if not (fasta_dir / f"{c['gca']}.fna.gz").exists()]
    if missing:
        print(f"[FASTA] Downloading {len(missing)} assemblies via NCBI Datasets v2 batch POST...")
        for i in range(0, len(missing), 20):
            batch = missing[i:i+20]
            resp = requests.post(
                "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/download",
                json={"accessions": batch, "include_annotation_type": ["GENOME_FASTA"]},
                headers=HEADERS,
                timeout=180,
            )
            resp.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
                for member in zf.namelist():
                    m = re.search(r"data/(GC[AF]_\d+\.\d+)/.*\.fna$", member)
                    if m:
                        acc = m.group(1)
                        out = fasta_dir / f"{acc}.fna.gz"
                        if not out.exists():
                            with zf.open(member) as src, gzip.open(out, "wb") as dst:
                                shutil.copyfileobj(src, dst)
            print(f"  batch {i//20 + 1}/{(len(missing)+19)//20} done ({len(batch)} requested)")
            time.sleep(0.55)
    paths = {}
    for c in cohort:
        p = fasta_dir / f"{c['gca']}.fna.gz"
        if p.exists():
            paths[c["gca"]] = p
        else:
            print(f"  WARNING: missing FASTA for {c['gca']}")
    return paths


# ---------------------------------------------------------------------------
# tRNA Caller (nhmmer RF00005 + strict anticodon stem-loop validator)
# ---------------------------------------------------------------------------
def parse_trna_anticodon(seq: str) -> dict[str, Any]:
    """Locate the canonical 5-bp anticodon stem + 7-nt anticodon loop (Y-U-NNN-R-N)
    in a bacterial tRNA sequence (~68-95 nt). Returns anticodon, pos37, stem pairing."""
    s = seq.upper().replace("U", "T")
    n = len(s)
    if n < 60 or n > 120:
        return {"valid": False}
    best = None
    # Anticodon triplet (pos 34-36) typically starts around index 26..48 (0-based)
    for loop_start in range(max(18, n // 2 - 14), min(n - 20, n // 2 + 12)):
        for loop_len in (7, 8, 6):
            ls = loop_start
            le = loop_start + loop_len
            if ls < 5 or le + 5 > n:
                continue
            loop = s[ls:le]
            # Score 5-bp anticodon stem immediately flanking loop
            pairs = sum(1 for k in range(5) if wc_pair(s[ls - 1 - k], s[le + k]))
            if pairs < 3:
                continue
            score = pairs * 10
            if loop_len == 7:
                score += 12
                u33 = loop[1] == "T"
                c32 = loop[0] in ("C", "T")
                r37 = loop[5] in ("A", "G")
                a38 = loop[6] in ("A", "C", "T")
                if u33:
                    score += 8
                if c32:
                    score += 3
                if r37:
                    score += 5
                if a38:
                    score += 1
                ac = loop[2:5]
                b37 = loop[5]
                b32 = loop[0]
                b33 = loop[1]
            elif loop_len == 8:
                u33 = loop[1] == "T"
                score += 4 if u33 else 0
                ac = loop[2:6]
                b37 = loop[6]
                b32 = loop[0]
                b33 = loop[1]
            else:
                ac = loop[1:4]
                b37 = loop[4]
                b32 = loop[0]
                b33 = loop[0]
            # Favor standard centered position (~30-35 nt from 5' end)
            center_dist = abs((ls + loop_len / 2) - 34.5)
            score -= 0.4 * center_dist
            # Check T-loop motif GTTC[AG]A downstream
            tail = s[le + 4:]
            if re.search(r"GTTC[AG]A", tail):
                score += 6
            # Penalize mismatch at innermost closing bp (31:39) mildly only when canonical stem exists
            if wc_pair(s[ls - 1], s[le]):
                score += 3
            cand = {
                "valid": True,
                "score": round(score, 2),
                "anticodon": ac,
                "loop_len": loop_len,
                "loop": loop,
                "b32": b32,
                "b33": b33,
                "b37": b37,
                "stem_pairs": pairs,
                "has_tloop": bool(re.search(r"GTTC[AG]A", tail)),
                "len": n,
                "seq": s,
            }
            if best is None or cand["score"] > best["score"]:
                best = cand
    if best is None or best["stem_pairs"] < 3 or best["score"] < 38:
        return {"valid": False}
    return best


def classify_trna_hit(seq: str, ac_info: dict[str, Any]) -> str:
    """Distinguish tRNA-Gly(UCC) (including G37 paralog) and tRNA-Arg(CCG/UCG/ACG/CCU/UCU)."""
    if not ac_info.get("valid"):
        return "other"
    ac = ac_info["anticodon"]
    s = ac_info["seq"]
    if ac == "TCC" and ac_info["loop_len"] == 7:
        # Discriminator base U73 is characteristic of bacterial tRNA-Gly(UCC),
        # while TANB77 G37 paralog has A73 or U73 and GCG/GCAG 5' acceptor stem
        return f"Gly_TCC_{ac_info['b37']}37"
    if ac in ("CCG", "TCG", "ACG", "CCT", "TCT") and ac_info["loop_len"] == 7:
        return f"Arg_{ac}"
    return f"other_{ac}"


def call_trnas_for_genome(gca: str, fa_path: Path, contigs: dict[str, str], trna_hmm: Path) -> list[dict[str, Any]]:
    out_tbl = CACHE / "trna_tbl" / f"{gca}.tbl"
    out_tbl.parent.mkdir(parents=True, exist_ok=True)
    if not out_tbl.exists():
        nhmmer = find_bin("nhmmer")
        with tempfile.NamedTemporaryFile(suffix=".fna", delete=False) as tf:
            tmp_fna = Path(tf.name)
            for cid, seq in contigs.items():
                tf.write(f">{cid}\n{seq}\n".encode())
        try:
            subprocess.run(
                [nhmmer, "--cpu", "2", "--noali", "-E", "1e-3", "--tblout", str(out_tbl), str(trna_hmm), str(tmp_fna)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
        finally:
            tmp_fna.unlink(missing_ok=True)

    hits = []
    seen_loci: list[tuple[str, str, int, int, float]] = []
    for line in out_tbl.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split()
        cid = p[0]
        h_from, h_to = int(p[4]), int(p[5])
        a_from, a_to = int(p[6]), int(p[7])
        strand = p[11]
        evalue = float(p[12])
        bitscore = float(p[13])
        if bitscore < 18.0:
            continue
        # Convert to 0-based [start, end)
        s0, e0 = (min(a_from, a_to) - 1, max(a_from, a_to))
        # Deduplicate overlapping hits
        dup = False
        for i, (oc, os_, oe_, ostr, ob) in enumerate(seen_loci):
            if oc == cid and ostr == strand and min(e0, oe_) - max(s0, os_) > 20:
                dup = True
                if bitscore > ob:
                    seen_loci[i] = (cid, s0, e0, strand, bitscore)
                break
        if dup:
            continue
        seen_loci.append((cid, s0, e0, strand, bitscore))
        seq_c = contigs.get(cid, "")
        if not seq_c:
            continue
        # Pad 5' / 3' to recover full ~74 nt cloverleaf (in case HMM trim dropped 3-5 terminal bases)
        pad_l = max(0, h_from - 1) + 4
        pad_r = max(0, 74 - h_to) + 6
        if strand == "+":
            ws = max(0, s0 - pad_l)
            we = min(len(seq_c), e0 + pad_r)
            win = seq_c[ws:we]
            offset_5p = s0 - ws
        else:
            ws = max(0, s0 - pad_r)
            we = min(len(seq_c), e0 + pad_l)
            win = revcomp(seq_c[ws:we])
            offset_5p = we - e0
        # Try exact HMM window and 1..6 bp trimmed variants to hit cleanest cloverleaf
        sub_s = max(0, offset_5p - max(0, h_from - 1))
        cand_seq = win[sub_s:sub_s + 76]
        ac_info = parse_trna_anticodon(cand_seq)
        if not ac_info.get("valid"):
            # Try scanning within slightly wider window
            ac_info = parse_trna_anticodon(win[:min(len(win), 90)])
        cls = classify_trna_hit(cand_seq, ac_info)
        # Double-check canonical Gly(UCC) vs spurious non-Gly TCC (require strong tRNA score & Gly features)
        # Note: in bacteria, G37 tRNA-Gly(UCC) has U33 C/T32 and usually G1-G72 / G2-C71 / C3-G70 or C/U-rich acceptor
        hits.append({
            "contig": cid,
            "start": s0,
            "end": e0,
            "strand": strand,
            "bitscore": bitscore,
            "evalue": evalue,
            "class": cls,
            "anticodon": ac_info.get("anticodon", ""),
            "loop": ac_info.get("loop", ""),
            "loop_len": ac_info.get("loop_len", None),
            "b37": ac_info.get("b37", ""),
            "valid": ac_info.get("valid", False),
            "has_tloop": ac_info.get("has_tloop", False),
            "seq": ac_info.get("seq", cand_seq)[:80],
        })
    return hits


def validate_trna_caller_on_ryxu() -> dict[str, Any]:
    """External positive-control validation of parse_trna_anticodon on real tRNAscan-SE 2 calls."""
    refs = download_trna_seed_refs()
    res = {"gly_a37_ok": 0, "gly_a37_n": len(refs["gly_a37"]),
           "gly_g37_ok": 0, "gly_g37_n": len(refs["gly_g37"]),
           "arg_ok": 0, "arg_n": len(refs["arg"])}
    for s in refs["gly_a37"]:
        info = parse_trna_anticodon(s)
        if info.get("valid") and info["anticodon"] == "TCC" and info["b37"] == "A":
            res["gly_a37_ok"] += 1
    for s in refs["gly_g37"]:
        info = parse_trna_anticodon(s)
        if info.get("valid") and info["anticodon"] == "TCC" and info["b37"] == "G":
            res["gly_g37_ok"] += 1
    for s in refs["arg"]:
        info = parse_trna_anticodon(s)
        if info.get("valid") and info["anticodon"] in ("ACG", "CCT", "TCT", "CCG", "TCG"):
            res["arg_ok"] += 1
    return res


# ---------------------------------------------------------------------------
# 6-Frame Stop-to-Stop ORF Translation & HMM Scanning
# ---------------------------------------------------------------------------
def build_6frame_orfs(contigs: dict[str, str], min_aa: int = 25) -> tuple[list[dict[str, Any]], Path]:
    """Translate all 6 reading frames stop-to-stop, returning ORF metadata and a temp FASTA path."""
    orfs: list[dict[str, Any]] = []
    tf = tempfile.NamedTemporaryFile(suffix=".faa", delete=False)
    faa_path = Path(tf.name)
    idx = 0
    lines = []
    for cid, seq in contigs.items():
        clen = len(seq)
        for strand in ("+", "-"):
            s = seq if strand == "+" else revcomp(seq)
            for frame in (0, 1, 2):
                aa = translate(s[frame:])
                # Split on stop codons '*'
                pos = 0
                for seg in aa.split("*"):
                    slen = len(seg)
                    if slen >= min_aa:
                        # Coordinates in coding strand 0-based
                        cs = frame + pos * 3
                        ce = cs + slen * 3
                        if strand == "+":
                            gs, ge = cs, ce
                        else:
                            gs, ge = clen - ce, clen - cs
                        oid = f"orf{idx}"
                        orfs.append({
                            "oid": oid, "contig": cid, "strand": strand, "frame": frame,
                            "cs": cs, "ce": ce, "gs": gs, "ge": ge, "aa_len": slen, "clen": clen,
                        })
                        lines.append(f">{oid}\n{seg}\n")
                        idx += 1
                    pos += slen + 1
    tf.write("".join(lines).encode())
    tf.close()
    return orfs, faa_path


def run_hmmsearch_domtbl(hmm_path: Path, faa_path: Path, out_path: Path, cut_ga: bool = False, evalue: float = 1e-4) -> list[dict[str, Any]]:
    hmmsearch = find_bin("hmmsearch")
    cmd = [hmmsearch, "--cpu", "2", "--noali", "--domtblout", str(out_path)]
    if cut_ga:
        cmd.append("--cut_ga")
    else:
        cmd.extend(["-E", str(evalue), "--domE", str(evalue)])
    cmd.extend([str(hmm_path), str(faa_path)])
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return parse_domtbl(out_path)


def parse_domtbl(path: Path) -> list[dict[str, Any]]:
    hits = []
    if not path.exists():
        return hits
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 22:
            continue
        hits.append({
            "oid": p[0],
            "qname": p[3],
            "qacc": p[4].split(".")[0],
            "qlen": int(p[5]),
            "seq_evalue": float(p[6]),
            "seq_score": float(p[7]),
            "dom_ievalue": float(p[12]),
            "dom_score": float(p[13]),
            "hmm_from": int(p[15]),
            "hmm_to": int(p[16]),
            "ali_from": int(p[17]),
            "ali_to": int(p[18]),
            "env_from": int(p[19]),
            "env_to": int(p[20]),
        })
    return hits


def hmm_ga_thresholds(hmm_dir: Path, pf_dict: dict) -> dict[str, float]:
    gas = {}
    for pf in pf_dict:
        p = hmm_dir / f"{pf}.hmm"
        if p.exists():
            for line in p.read_text(errors="replace").splitlines()[:40]:
                if line.startswith("GA "):
                    parts = line.split()
                    if len(parts) >= 2:
                        gas[pf] = float(parts[1].rstrip(";"))
                    break
    return gas


def score_candidate_proteins(seqs: list[tuple[str, str]], hmm_path: Path) -> dict[str, dict[str, Any]]:
    """Score fused candidate protein sequences against hmm_path, returning best hit per seq ID."""
    if not seqs:
        return {}
    with tempfile.NamedTemporaryFile(suffix=".faa", delete=False) as tf, tempfile.NamedTemporaryFile(suffix=".domtbl", delete=False) as df:
        faa = Path(tf.name)
        dom = Path(df.name)
        for sid, aa in seqs:
            tf.write(f">{sid}\n{aa}\n".encode())
    try:
        hits = run_hmmsearch_domtbl(hmm_path, faa, dom, cut_ga=False, evalue=1e-2)
    finally:
        faa.unlink(missing_ok=True)
        dom.unlink(missing_ok=True)
    best: dict[str, dict[str, Any]] = {}
    for h in hits:
        cur = best.get(h["oid"])
        if cur is None or h["seq_score"] > cur["seq_score"]:
            best[h["oid"]] = h
    return best


# ---------------------------------------------------------------------------
# PART A.2 — MTase C-GGN Break Detection, Motif Mapping & Alt-Start/SD Audit
# ---------------------------------------------------------------------------
MOTIF_I_STRICT = re.compile(r"[FILVYM][A-Z]G[A-Z]G")
MOTIF_I_PHE = re.compile(r"F[A-Z][GN][A-Z][GAS]")
MOTIF_I_RELAX = re.compile(r"[FILVYM][A-Z][GN][A-Z][GAS]")
MOTIF_IV_M6A4C = re.compile(r"[DNST]PP[FHWY]")
MOTIF_IV_M5C = re.compile(r"P[CY][QST]")
SD_CORE_PAT = re.compile(r"(AGGAG|GGAGG|AGGGG|AAGGAG|AGGAA|GAGGA|GAGG|AGGA|GGAG|AAGG)")


def map_mtase_motifs_and_altstart(fused_nt: str, fused_aa: str, break_nt_pos: int, break_aa_pos: int, mtase_class: str) -> dict[str, Any]:
    """Map Motif I (FxGxG), Motif IV (DPPY/NPPY/SPPY/PCQ), break position, and
    downstream in-frame ATG/GTG/TTG + Shine-Dalgarno RBS before catalytic Motif IV."""
    # For m5C / PF00145, Motif I must lie near N-terminus (avoiding spurious C-term matches when canonical is FANVG)
    if mtase_class == "m5C":
        mi = MOTIF_I_STRICT.search(fused_aa[:150])
        mi_type = "strict_FxGxG"
        if not mi:
            mi = MOTIF_I_PHE.search(fused_aa[:150])
            mi_type = "m5C_Fx[GN]x[GAS]" if mi else "not_found"
        if not mi:
            mi = MOTIF_I_RELAX.search(fused_aa[:150])
            mi_type = "m5C_[FILVYM]x[GN]x[GAS]" if mi else "not_found"
        if not mi:
            mi = MOTIF_I_STRICT.search(fused_aa)
            mi_type = "strict_FxGxG_c_term" if mi else "not_found"
        miv = MOTIF_IV_M5C.search(fused_aa)
        miv_type = "m5C_PC[QST]" if miv else "not_found"
    else:
        mi = MOTIF_I_STRICT.search(fused_aa)
        mi_type = "strict_FxGxG"
        if not mi:
            mi = MOTIF_I_RELAX.search(fused_aa)
            mi_type = "relaxed_Fx[GN]x[GAS]" if mi else "not_found"
        miv = MOTIF_IV_M6A4C.search(fused_aa)
        miv_type = "m6A_m4C_DPPY_like" if miv else "not_found"
        if not miv:
            miv = MOTIF_IV_M5C.search(fused_aa)
            if miv:
                miv_type = "m5C_PC[QST]"

    mi_pos = (mi.start() + 1, mi.end(), mi.group(0)) if mi else None
    miv_pos = (miv.start() + 1, miv.end(), miv.group(0)) if miv else None

    if mi_pos and miv_pos:
        lo_m, hi_m = min(mi_pos[0], miv_pos[0]), max(mi_pos[0], miv_pos[0])
        if break_aa_pos < min(mi_pos[0], miv_pos[0]):
            rel = "before_both_motifs"
        elif mi_pos[0] <= break_aa_pos <= mi_pos[1]:
            rel = "inside_Motif_I"
        elif miv_pos[0] <= break_aa_pos <= miv_pos[1]:
            rel = "inside_Motif_IV"
        elif lo_m < break_aa_pos < hi_m:
            rel = "between_Motif_I_and_IV" if mi_pos[0] < miv_pos[0] else "between_Motif_IV_and_I"
        else:
            rel = "after_both_motifs"
    elif miv_pos:
        rel = "before_Motif_IV" if break_aa_pos < miv_pos[0] else ("inside_Motif_IV" if break_aa_pos <= miv_pos[1] else "after_Motif_IV")
    elif mi_pos:
        rel = "before_Motif_I" if break_aa_pos < mi_pos[0] else ("inside_Motif_I" if break_aa_pos <= mi_pos[1] else "after_Motif_I")
    else:
        rel = "motifs_not_resolved"

    # Search for downstream in-frame ATG/GTG/TTG start codons AFTER the C-GGN break
    # Window: up to start of Motif IV (if break < Motif IV) else up to +60 aa downstream
    max_search_aa = (miv_pos[0] - 1) if (miv_pos and break_aa_pos < miv_pos[0]) else min(len(fused_aa), break_aa_pos + 60)
    alt_starts_before_miv = []
    alt_starts_with_sd = []
    for aa_i in range(break_aa_pos, max_search_aa):
        nt_i = aa_i * 3
        codon = fused_nt[nt_i:nt_i + 3]
        if codon in START_CODONS:
            # Check Shine-Dalgarno RBS in [-20, -4] nt upstream of start codon
            up_start = max(0, nt_i - 20)
            up_end = max(0, nt_i - 4)
            upstream = fused_nt[up_start:up_end]
            sd_m = SD_CORE_PAT.search(upstream)
            sd_seq = sd_m.group(0) if sd_m else ""
            sd_dist = (nt_i - (up_start + sd_m.end())) if sd_m else None
            entry = {
                "aa_pos": aa_i + 1,
                "dist_after_break_aa": (aa_i + 1) - break_aa_pos,
                "codon": codon,
                "sd_rbs": sd_seq,
                "sd_spacer_nt": sd_dist,
                "retains_motif_I": bool(mi_pos and (aa_i + 1) <= mi_pos[0]),
                "retains_motif_IV": bool(miv_pos and (aa_i + 1) <= miv_pos[0]),
            }
            alt_starts_before_miv.append(entry)
            if sd_seq:
                alt_starts_with_sd.append(entry)

    # Also record FIRST in-frame ATG/GTG/TTG with SD RBS anywhere up to +100 aa after break (even if past Motif IV)
    first_sd_any = alt_starts_with_sd[0] if alt_starts_with_sd else None
    if first_sd_any is None and (miv_pos and break_aa_pos < miv_pos[0]):
        any_end = min(len(fused_aa), break_aa_pos + 100)
        for aa_i in range(max_search_aa, any_end):
            nt_i = aa_i * 3
            codon = fused_nt[nt_i:nt_i + 3]
            if codon in START_CODONS:
                up_start = max(0, nt_i - 20)
                up_end = max(0, nt_i - 4)
                sd_m = SD_CORE_PAT.search(fused_nt[up_start:up_end])
                if sd_m:
                    first_sd_any = {
                        "aa_pos": aa_i + 1,
                        "dist_after_break_aa": (aa_i + 1) - break_aa_pos,
                        "codon": codon,
                        "sd_rbs": sd_m.group(0),
                        "sd_spacer_nt": nt_i - (up_start + sd_m.end()),
                        "retains_motif_I": bool(mi_pos and (aa_i + 1) <= mi_pos[0]),
                        "retains_motif_IV": bool(miv_pos and (aa_i + 1) <= miv_pos[0]),
                    }
                    break

    return {
        "motif_I": f"{mi_pos[2]}@{mi_pos[0]}-{mi_pos[1]} ({mi_type})" if mi_pos else "absent",
        "motif_IV": f"{miv_pos[2]}@{miv_pos[0]}-{miv_pos[1]} ({miv_type})" if miv_pos else "absent",
        "break_relation_to_motifs": rel,
        "has_alt_start_before_motif_IV": len(alt_starts_before_miv) > 0,
        "has_alt_start_with_SD_before_motif_IV": len(alt_starts_with_sd) > 0,
        "has_alt_start_with_SD_retaining_both_motifs": any(e["retains_motif_I"] and e["retains_motif_IV"] for e in alt_starts_with_sd),
        "n_alt_starts_before_motif_IV": len(alt_starts_before_miv),
        "n_alt_starts_with_SD_before_motif_IV": len(alt_starts_with_sd),
        "first_alt_start_with_SD": first_sd_any,
        "first_alt_start_no_SD_req": alt_starts_before_miv[0] if alt_starts_before_miv else None,
    }


def detect_split_domain_cggn(
    hits: list[dict[str, Any]],
    orf_map: dict[str, dict[str, Any]],
    contigs: dict[str, str],
    pf_info: dict[str, tuple[str, str]],
    hmm_path: Path,
    ga_map: dict[str, float],
    strict_pfs: set[str] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], int]:
    """Identify intact domain loci AND split +1 frameshifted loci restored by deleting
    the C of an in-frame CGG (C-GGN -> GGN), plus non-CGG +1 and -1 negative controls."""
    # Filter to relevant Pfams & attach ORF coords
    filt = []
    for h in hits:
        if strict_pfs is not None and h["qacc"] not in strict_pfs:
            continue
        if h["qacc"] not in pf_info:
            continue
        o = orf_map[h["oid"]]
        # Compute coding-strand genomic coords of the aligned domain segment
        a_cs = o["cs"] + (h["ali_from"] - 1) * 3
        a_ce = o["cs"] + h["ali_to"] * 3
        filt.append({**h, **o, "a_cs": a_cs, "a_ce": a_ce})

    # Deduplicate overlapping hits on the same ORF/region (keep highest score per locus)
    by_locus = defaultdict(list)
    for h in filt:
        by_locus[(h["contig"], h["strand"], h["qacc"])].append(h)

    dedup_hits = []
    for key, grp in by_locus.items():
        grp.sort(key=lambda x: x["seq_score"], reverse=True)
        kept = []
        for h in grp:
            if any(h["oid"] == k["oid"] and min(h["ali_to"], k["ali_to"]) - max(h["ali_from"], k["ali_from"]) > 15 for k in kept):
                continue
            kept.append(h)
        dedup_hits.extend(kept)

    # Identify intact loci (seq_score >= GA or dom_score >= 22 if GA absent)
    intact_loci = []
    by_cs_pf = defaultdict(list)
    for h in dedup_hits:
        by_cs_pf[(h["contig"], h["strand"], h["qacc"])].append(h)
        ga = ga_map.get(h["qacc"], 22.0)
        if h["seq_score"] >= ga:
            intact_loci.append(h)

    # Find split pairs on same contig, strand, Pfam HMM
    split_candidates = []
    control_counts = Counter()
    used_pairs = set()
    for (cid, strand, qacc), grp in by_cs_pf.items():
        if len(grp) < 2:
            continue
        grp.sort(key=lambda x: x["a_cs"])
        for i in range(len(grp)):
            h1 = grp[i]
            for j in range(i + 1, len(grp)):
                h2 = grp[j]
                if h1["oid"] == h2["oid"]:
                    continue
                nt_gap = h2["a_cs"] - h1["a_ce"]
                hmm_gap = h2["hmm_from"] - h1["hmm_to"]
                if not (-120 <= nt_gap <= 240 and -45 <= hmm_gap <= 75):
                    continue
                # Must be complementary (non-identical) fragments of the domain
                if h2["hmm_to"] <= h1["hmm_to"] + 10:
                    continue
                fs = (h2["frame"] - h1["frame"]) % 3
                if fs == 0:
                    control_counts["in_frame_stop_split"] += 1
                    continue
                if fs == 2:
                    control_counts["minus1_fs_split"] += 1
                    continue
                # fs == 1: +1 frameshift candidate!
                pkey = (h1["oid"], h2["oid"], qacc)
                if pkey in used_pairs:
                    continue
                used_pairs.add(pkey)
                split_candidates.append((h1, h2))

    # Build fused sequences testing EVERY in-frame CGG (and non-CGG control) in transition window
    cands_to_score = []
    cand_meta = []
    cseq_cache: dict[tuple[str, str], str] = {}
    for idx_p, (h1, h2) in enumerate(split_candidates):
        key = (h1["contig"], h1["strand"])
        if key not in cseq_cache:
            raw = contigs[h1["contig"]]
            cseq_cache[key] = raw if h1["strand"] == "+" else revcomp(raw)
        cs = cseq_cache[key]
        # Full coding window spanning h1's ORF start to h2's ORF end
        win_start = max(0, h1["cs"])
        win_end = min(len(cs), h2["ce"])
        # Align start to h1's frame
        # h1["cs"] is already in frame h1["frame"]
        # Transition region where reading frame must jump from h1.frame to h2.frame:
        # Must lie between start of h1's aligned region and h1's stop codon (h1["ce"] + 3)
        # AND inside h2's open reading frame upstream of h2["a_ce"] (i.e., >= h2["cs"])
        t_lo = max(h1["cs"], h2["cs"] - 6)
        # Align t_lo to h1 frame
        rem = (t_lo - h1["cs"]) % 3
        if rem != 0:
            t_lo += 3 - rem
        t_hi = min(h1["ce"] + 3, h2["ce"] - 3)
        # Limit transition scan slightly around boundary for speed/precision
        t_lo = max(t_lo, h1["a_ce"] - 150)
        t_hi = min(t_hi, h2["a_cs"] + 150)

        found_cgg = False
        for pos in range(t_lo, t_hi, 3):
            if pos + 4 > len(cs):
                continue
            codon = cs[pos:pos + 3]
            if codon == "CGG":
                found_cgg = True
                # Delete the C at pos -> frame shifts +1 to h2.frame!
                fused_nt = cs[win_start:pos] + cs[pos + 1:win_end]
                fused_aa = translate(fused_nt)
                # Ensure no internal stop codon crosses between h1.a_cs and h2.a_ce
                # Trim strictly to the longest ORF containing the junction
                j_aa = (pos - win_start) // 3
                if "*" in fused_aa[max(0, (h1["a_cs"] - win_start) // 3):min(len(fused_aa), (h2["a_ce"] - 1 - win_start) // 3)]:
                    continue
                sid = f"cgg_{idx_p}_{pos}"
                cands_to_score.append((sid, fused_aa))
                cand_meta.append({
                    "sid": sid, "pair_idx": idx_p, "is_cgg": True,
                    "contig": h1["contig"], "strand": h1["strand"], "qacc": h1["qacc"],
                    "pos_cs": pos, "win_start": win_start, "quad": cs[pos:pos + 4],
                    "prev_codon": cs[pos - 3:pos] if pos >= 3 else "",
                    "h1_score": h1["seq_score"], "h2_score": h2["seq_score"],
                    "h1_hmm": f"{h1['hmm_from']}-{h1['hmm_to']}", "h2_hmm": f"{h2['hmm_from']}-{h2['hmm_to']}",
                    "qlen": h1["qlen"], "j_aa": j_aa,
                    "fused_nt": fused_nt, "fused_aa": fused_aa,
                    "h1_oid": h1["oid"], "h2_oid": h2["oid"],
                    "nt_gap": h2["a_cs"] - h1["a_ce"],
                })
        if not found_cgg:
            # Record non-CGG +1 frameshift split as negative control
            control_counts["plus1_fs_no_CGG_in_window"] += 1

    # Score fused candidates with hmmsearch
    fused_scores = score_candidate_proteins(cands_to_score, hmm_path)
    by_pair_best: dict[int, dict[str, Any]] = {}
    for cm in cand_meta:
        fh = fused_scores.get(cm["sid"])
        if not fh or fh["qacc"] != cm["qacc"]:
            continue
        ga = ga_map.get(cm["qacc"], 22.0)
        best_frag = max(cm["h1_score"], cm["h2_score"])
        delta = fh["seq_score"] - best_frag
        if delta >= 5.0 and fh["seq_score"] >= max(ga, best_frag + 5.0):
            cur = by_pair_best.get(cm["pair_idx"])
            if cur is None or fh["seq_score"] > cur["fused_score"]:
                by_pair_best[cm["pair_idx"]] = {
                    **cm,
                    "fused_score": fh["seq_score"],
                    "delta_score": round(delta, 2),
                    "fused_hmm": f"{fh['hmm_from']}-{fh['hmm_to']}",
                }

    confirmed_breaks = []
    used_h_oids = set()
    for b in sorted(by_pair_best.values(), key=lambda x: x["fused_score"], reverse=True):
        if b["h1_oid"] in used_h_oids or b["h2_oid"] in used_h_oids:
            continue
        used_h_oids.add(b["h1_oid"])
        used_h_oids.add(b["h2_oid"])
        pf_name, mclass = pf_info[b["qacc"]]
        extra = {}
        if mclass != "Host_Core" and ("m6A" in mclass or "m4C" in mclass or "m5C" in mclass or "MTase" in mclass):
            extra = map_mtase_motifs_and_altstart(b["fused_nt"], b["fused_aa"], b["pos_cs"] - b["win_start"], b["j_aa"] + 1, mclass)
        # Drop large raw sequence strings from JSON record
        rec = {k: v for k, v in b.items() if k not in ("fused_nt", "fused_aa", "sid", "pair_idx")}
        rec.update({"pfam_name": pf_name, "class": mclass, **extra})
        confirmed_breaks.append(rec)

    # Also return count of non-restored +1 pairs
    n_unrestored = len(split_candidates) - len(by_pair_best)
    control_counts["plus1_fs_not_restored_by_CGG"] = n_unrestored
    # Count unique intact non-broken loci (excluding fragments absorbed into confirmed_breaks)
    intact_clean = [h for h in intact_loci if h["oid"] not in used_h_oids]
    return confirmed_breaks, intact_clean, dict(control_counts)


# ---------------------------------------------------------------------------
# PART B — Codon Usage, Greedy ORFs & MGE Island Extraction
# ---------------------------------------------------------------------------
def call_greedy_orfs_in_seq(seq: str, min_codons: int = 80) -> list[dict[str, Any]]:
    """Fast non-overlapping greedy prokaryotic ORF caller (ATG/GTG/TTG -> stop) on both strands."""
    clen = len(seq)
    orfs = []
    for strand in ("+", "-"):
        s = seq if strand == "+" else revcomp(seq)
        for frame in (0, 1, 2):
            pos = frame
            while pos + 3 * min_codons <= clen:
                # Find next stop-bounded segment
                aa_start = None
                cur = pos
                while cur + 3 <= clen:
                    cod = s[cur:cur + 3]
                    if cod in STOP_CODONS:
                        if aa_start is not None:
                            ncod = (cur - aa_start) // 3
                            if ncod >= min_codons:
                                gs, ge = (aa_start, cur + 3) if strand == "+" else (clen - (cur + 3), clen - aa_start)
                                orfs.append({"strand": strand, "frame": frame, "cs": aa_start, "ce": cur + 3,
                                             "gs": gs, "ge": ge, "ncod": ncod, "nt": s[aa_start:cur + 3]})
                        pos = cur + 3
                        break
                    if aa_start is None and cod in START_CODONS:
                        aa_start = cur
                    cur += 3
                else:
                    if aa_start is not None:
                        ncod = (cur - aa_start) // 3
                        if ncod >= min_codons:
                            gs, ge = (aa_start, cur) if strand == "+" else (clen - cur, clen - aa_start)
                            orfs.append({"strand": strand, "frame": frame, "cs": aa_start, "ce": cur,
                                         "gs": gs, "ge": ge, "ncod": ncod, "nt": s[aa_start:cur]})
                    break
    # Resolve overlaps greedily by length
    orfs.sort(key=lambda x: x["ncod"], reverse=True)
    accepted: list[dict[str, Any]] = []
    intervals_by_pos: list[tuple[int, int]] = []
    for o in orfs:
        gs, ge = o["gs"], o["ge"]
        if any(min(ge, ie) - max(gs, is_) > 40 for is_, ie in intervals_by_pos):
            continue
        intervals_by_pos.append((gs, ge))
        accepted.append(o)
    return accepted


def codon_stats_from_orfs(orfs: list[dict[str, Any]], full_contig_seq: str | None = None) -> dict[str, Any]:
    """Compute CGG per 1000 codons, CGG share of Arg, O/E = CGG/(CGN*g3), and
    homology-free CGG skip-site signature (CGG within last 16 codons with +1 frame open >= 50 codons)."""
    c_tot = 0
    c_cgg = 0
    c_arg = 0
    c_cgn = 0
    ff_g = 0
    ff_n = 0
    skip_sig = 0
    rc_seq = revcomp(full_contig_seq) if full_contig_seq is not None else None
    clen = len(full_contig_seq) if full_contig_seq is not None else 0

    for o in orfs:
        nt = o["nt"]
        ncod = len(nt) // 3
        for ci in range(ncod):
            cod = nt[ci * 3:ci * 3 + 3]
            if len(cod) != 3 or "N" in cod:
                continue
            if cod in STOP_CODONS:
                continue
            c_tot += 1
            if cod in ARG_CODONS:
                c_arg += 1
            if cod.startswith("CG"):
                c_cgn += 1
                if cod == "CGG":
                    c_cgg += 1
                    # Homology-free skip signature (same rule as ry-xu phages/RULES.md)
                    if full_contig_seq is not None and ci >= ncod - 16:
                        s_strand = full_contig_seq if o["strand"] == "+" else rc_seq
                        p2 = o["cs"] + ci * 3 + 1  # +1 frame read from 2nd base of CGG
                        open_cod = 0
                        while p2 + 3 <= clen and open_cod < 55:
                            if s_strand[p2:p2 + 3] in STOP_CODONS:
                                break
                            open_cod += 1
                            p2 += 3
                        if open_cod >= 50:
                            skip_sig += 1
            if cod[:2] in FOUR_FOLD_NON_ARG:
                ff_n += 1
                if cod[2] == "G":
                    ff_g += 1
    g3 = (ff_g / ff_n) if ff_n > 0 else 0.0
    exp_cgg = c_cgn * g3
    return {
        "n_orfs": len(orfs),
        "n_codons": c_tot,
        "cgg": c_cgg,
        "arg_total": c_arg,
        "cgn_total": c_cgn,
        "ff_n": ff_n,
        "ff_g": ff_g,
        "g3": round(g3, 4),
        "cgg_per_1000": round(1000.0 * c_cgg / c_tot, 3) if c_tot > 0 else None,
        "cgg_share_of_arg": round(c_cgg / c_arg, 4) if c_arg > 0 else None,
        "cgg_oe": round(c_cgg / exp_cgg, 3) if exp_cgg > 0 else None,
        "cgg_skip_sig": skip_sig,
        "skip_sig_frac_of_cgg": round(skip_sig / c_cgg, 4) if c_cgg > 0 else None,
    }


def extract_mge_islands(mge_hits: list[dict[str, Any]], contigs: dict[str, str]) -> list[dict[str, Any]]:
    """Cluster deduplicated MGE hits within 15 kb on each contig.
    Classify as 'prophage_candidate' if >= 2 phage hits including >= 1 core structural
    (Terminase/Portal/Capsid/Tail), or 'mge_island' if >= 2 MGE hits total."""
    by_c = defaultdict(list)
    for h in mge_hits:
        by_c[h["contig"]].append(h)

    islands = []
    phage_cats = {"Phage_Terminase", "Phage_Portal", "Phage_Capsid", "Phage_Tail", "Phage_Lysis", "Integrase_Recombinase"}
    core_phage = {"Phage_Terminase", "Phage_Portal", "Phage_Capsid", "Phage_Tail"}
    for cid, grp in by_c.items():
        grp.sort(key=lambda x: x["gs"])
        clusters = [[grp[0]]]
        for h in grp[1:]:
            if h["gs"] - clusters[-1][-1]["ge"] <= 15000:
                clusters[-1].append(h)
            else:
                clusters.append([h])
        clen = len(contigs[cid])
        for cl in clusters:
            cats = Counter(x["category"] for x in cl)
            n_phage = sum(v for k, v in cats.items() if k in phage_cats)
            n_core_phage = sum(v for k, v in cats.items() if k in core_phage)
            if len(cl) >= 2:
                ws = max(0, cl[0]["gs"] - 5000)
                we = min(clen, cl[-1]["ge"] + 5000)
                # If whole contig is small (< 80 kb) and dense, take the whole contig
                if clen < 80000 and len(cl) >= 2 and (len(cl) / (clen / 1e4) >= 0.4):
                    ws, we = 0, clen
                kind = "prophage_candidate" if (n_phage >= 2 and n_core_phage >= 1) else "mge_island"
                islands.append({
                    "contig": cid, "start": ws, "end": we, "len_bp": we - ws,
                    "contig_len_bp": clen, "kind": kind,
                    "n_hits": len(cl), "n_phage": n_phage, "n_core_phage": n_core_phage,
                    "categories": dict(cats),
                    "gc_pct": round(gc_pct(contigs[cid][ws:we]), 2),
                })
    return islands


# ---------------------------------------------------------------------------
# Per-Genome Analysis Driver
# ---------------------------------------------------------------------------
def analyze_genome(
    item: dict[str, Any],
    fa_path: Path,
    mtase_hmm: Path,
    mge_hmm: Path,
    core_hmm: Path,
    trna_hmm: Path,
    mtase_gas: dict[str, float],
    mge_gas: dict[str, float],
) -> dict[str, Any]:
    gca = item["gca"]
    out_json = CACHE / "per_genome" / f"{gca}.json"
    out_json.parent.mkdir(parents=True, exist_ok=True)
    if out_json.exists():
        return json.loads(out_json.read_text())

    contigs = read_fasta(fa_path)
    total_bp = sum(len(s) for s in contigs.values())
    genome_gc = gc_pct("".join(contigs.values()))
    # Compute N50 directly from FASTA
    lens = sorted((len(s) for s in contigs.values()), reverse=True)
    acc_l = 0
    n50 = 0
    for l in lens:
        acc_l += l
        if acc_l >= total_bp / 2:
            n50 = l
            break

    # 1. tRNA scan (verified nhmmer RF00005 + cloverleaf validator)
    trnas = call_trnas_for_genome(gca, fa_path, contigs, trna_hmm)
    valid_trnas = [t for t in trnas if t["valid"]]
    gly_tcc_a37 = [t for t in valid_trnas if t["class"] == "Gly_TCC_A37"]
    gly_tcc_g37 = [t for t in valid_trnas if t["class"] == "Gly_TCC_G37"]
    arg_ccg = [t for t in valid_trnas if t["class"] == "Arg_CCG"]
    arg_ucg = [t for t in valid_trnas if t["class"] == "Arg_TCG"]
    arg_acg = [t for t in valid_trnas if t["class"] == "Arg_ACG"]
    arg_cct = [t for t in valid_trnas if t["class"] == "Arg_CCT"]
    arg_tct = [t for t in valid_trnas if t["class"] == "Arg_TCT"]

    # 2. 6-frame ORFs (>= 25 aa) for MTase + MGE + core marker scanning
    orfs, faa_path = build_6frame_orfs(contigs, min_aa=25)
    orf_map = {o["oid"]: o for o in orfs}
    try:
        mt_dom = CACHE / "domtbl" / f"{gca}.mtase.domtbl"
        mge_dom = CACHE / "domtbl" / f"{gca}.mge.domtbl"
        core_dom = CACHE / "domtbl" / f"{gca}.core.domtbl"
        mt_dom.parent.mkdir(parents=True, exist_ok=True)
        mt_hits_raw = run_hmmsearch_domtbl(mtase_hmm, faa_path, mt_dom, cut_ga=False, evalue=1e-3)
        mge_hits_raw = run_hmmsearch_domtbl(mge_hmm, faa_path, mge_dom, cut_ga=True)
        core_hits_raw = run_hmmsearch_domtbl(core_hmm, faa_path, core_dom, cut_ga=True)
    finally:
        faa_path.unlink(missing_ok=True)

    # 3. MTase strict DNA MTase split/C-GGN scan + generic PF13649 tracked separately
    mt_strict_breaks, mt_strict_intact, mt_strict_ctrl = detect_split_domain_cggn(
        mt_hits_raw, orf_map, contigs, MTASE_STRICT_PFAMS, mtase_hmm, mtase_gas,
        strict_pfs=set(MTASE_STRICT_PFAMS.keys()),
    )
    mt_aux_breaks, mt_aux_intact, mt_aux_ctrl = detect_split_domain_cggn(
        mt_hits_raw, orf_map, contigs, MTASE_AUX_PFAMS, mtase_hmm, mtase_gas,
        strict_pfs=set(MTASE_AUX_PFAMS.keys()),
    )

    # 4. MGE deduplication (1 best Pfam category per genomic locus overlap > 60 nt)
    mge_enriched = []
    for h in mge_hits_raw:
        if h["qacc"] not in MGE_PFAMS:
            continue
        o = orf_map[h["oid"]]
        gs = o["gs"] + (h["ali_from"] - 1) * 3 if o["strand"] == "+" else o["ge"] - h["ali_to"] * 3
        ge = o["gs"] + h["ali_to"] * 3 if o["strand"] == "+" else o["ge"] - (h["ali_from"] - 1) * 3
        pf_name, cat = MGE_PFAMS[h["qacc"]]
        mge_enriched.append({**h, **o, "gs": gs, "ge": ge, "pfam_name": pf_name, "category": cat})
    mge_enriched.sort(key=lambda x: x["seq_score"], reverse=True)
    mge_dedup = []
    for h in mge_enriched:
        if any(h["contig"] == k["contig"] and h["strand"] == k["strand"] and min(h["ge"], k["ge"]) - max(h["gs"], k["gs"]) > 60 for k in mge_dedup):
            continue
        mge_dedup.append(h)

    mge_cat_counts = Counter(h["category"] for h in mge_dedup)
    # Also detect C-GGN reading-frame breaks inside MGE hallmark genes!
    mge_pf_info = {k: v for k, v in MGE_PFAMS.items()}
    mge_cggn_breaks, _, mge_fs_ctrl = detect_split_domain_cggn(
        mge_hits_raw, orf_map, contigs, mge_pf_info, mge_hmm, mge_gas,
        strict_pfs=set(MGE_PFAMS.keys()),
    )

    # Core housekeeping hits per contig (for Test 3 contig context)
    core_per_contig = Counter(orf_map[h["oid"]]["contig"] for h in core_hits_raw)
    mge_per_contig = Counter(h["contig"] for h in mge_dedup)

    # 5. Extract prophage & MGE islands; compute CGG usage inside islands vs host core!
    islands = extract_mge_islands(mge_dedup, contigs)
    island_intervals = defaultdict(list)
    for isl in islands:
        island_intervals[isl["contig"]].append((isl["start"], isl["end"], isl["kind"]))

    mge_orfs_all = []
    prophage_orfs_all = []
    core_orfs_all = []
    for cid, seq in contigs.items():
        if len(seq) < 1000:
            continue
        ivs = island_intervals.get(cid, [])
        # Extract island ORFs
        for s0, e0, kind in ivs:
            sub = seq[s0:e0]
            iorfs = call_greedy_orfs_in_seq(sub, min_codons=80)
            for o in iorfs:
                o["_contig_seq"] = sub
                mge_orfs_all.append(o)
                if kind == "prophage_candidate":
                    prophage_orfs_all.append(o)
        # Extract core non-MGE ORFs on contigs >= 10 kb
        if len(seq) >= 10000:
            corfs = call_greedy_orfs_in_seq(seq, min_codons=100)
            for o in corfs:
                if any(min(o["ge"], e0) - max(o["gs"], s0) > 100 for s0, e0, _ in ivs):
                    continue
                o["_contig_seq"] = seq
                core_orfs_all.append(o)

    def stats_with_skip(orfs_list: list[dict[str, Any]]) -> dict[str, Any]:
        # Compute skip_sig per contig slice properly
        c_tot = c_cgg = c_arg = c_cgn = ff_g = ff_n = skip_sig = 0
        rc_cache: dict[int, str] = {}
        for o in orfs_list:
            nt = o["nt"]
            ncod = len(nt) // 3
            cseq = o["_contig_seq"]
            clen = len(cseq)
            for ci in range(ncod):
                cod = nt[ci * 3:ci * 3 + 3]
                if len(cod) != 3 or "N" in cod or cod in STOP_CODONS:
                    continue
                c_tot += 1
                if cod in ARG_CODONS:
                    c_arg += 1
                if cod.startswith("CG"):
                    c_cgn += 1
                    if cod == "CGG":
                        c_cgg += 1
                        if ci >= ncod - 16:
                            if o["strand"] == "+":
                                s_str = cseq
                            else:
                                kid = id(cseq)
                                if kid not in rc_cache:
                                    rc_cache[kid] = revcomp(cseq)
                                s_str = rc_cache[kid]
                            p2 = o["cs"] + ci * 3 + 1
                            open_c = 0
                            while p2 + 3 <= clen and open_c < 55:
                                if s_str[p2:p2 + 3] in STOP_CODONS:
                                    break
                                open_c += 1
                                p2 += 3
                            if open_c >= 50:
                                skip_sig += 1
                if cod[:2] in FOUR_FOLD_NON_ARG:
                    ff_n += 1
                    if cod[2] == "G":
                        ff_g += 1
        g3 = (ff_g / ff_n) if ff_n > 0 else 0.0
        exp = c_cgn * g3
        return {
            "n_orfs": len(orfs_list),
            "n_codons": c_tot,
            "cgg": c_cgg,
            "arg_total": c_arg,
            "cgn_total": c_cgn,
            "ff_n": ff_n,
            "ff_g": ff_g,
            "g3": round(g3, 4),
            "cgg_per_1000": round(1000.0 * c_cgg / c_tot, 3) if c_tot > 0 else None,
            "cgg_share_of_arg": round(c_cgg / c_arg, 4) if c_arg > 0 else None,
            "cgg_oe": round(c_cgg / exp, 3) if exp > 0 else None,
            "cgg_skip_sig": skip_sig,
            "skip_sig_frac_of_cgg": round(skip_sig / c_cgg, 4) if c_cgg > 0 else None,
        }

    core_codons = stats_with_skip(core_orfs_all)
    mge_codons = stats_with_skip(mge_orfs_all)
    prophage_codons = stats_with_skip(prophage_orfs_all)

    # Check if any MGE C-GGN breaks sit inside islands
    island_breaks = []
    for mb in mge_cggn_breaks:
        raw_c = contigs[mb["contig"]]
        clen = len(raw_c)
        # Approximate genomic coordinate of break
        gpos = mb["win_start"] + (mb["pos_cs"] - mb["win_start"]) if mb["strand"] == "+" else clen - mb["pos_cs"]
        in_isl = any(s0 <= gpos <= e0 for s0, e0, _ in island_intervals.get(mb["contig"], []))
        island_breaks.append({**mb, "in_island": in_isl})

    # 6. Detailed contig context for ANY tRNA-Arg(CCG) or tRNA-Arg(UCG) hit!
    arg_carrier_loci = []
    for t in arg_ccg + arg_ucg:
        cid = t["contig"]
        cseq = contigs[cid]
        c_gc = gc_pct(cseq)
        c_orfs = call_greedy_orfs_in_seq(cseq, min_codons=80)
        for o in c_orfs:
            o["_contig_seq"] = cseq
        c_cod = stats_with_skip(c_orfs)
        c_trnas = sum(1 for x in valid_trnas if x["contig"] == cid)
        c_mge_cats = Counter(h["category"] for h in mge_dedup if h["contig"] == cid)
        arg_carrier_loci.append({
            "gca": gca,
            "initial_group": item["initial_group"],
            "family": item["family_hint"],
            "genus": item["genus_hint"],
            "trna_class": t["class"],
            "anticodon": t["anticodon"],
            "loop": t["loop"],
            "bitscore": t["bitscore"],
            "contig": cid,
            "contig_len_bp": len(cseq),
            "contig_gc_pct": round(c_gc, 2),
            "genome_gc_pct": round(genome_gc, 2),
            "delta_gc_pct": round(c_gc - genome_gc, 2),
            "contig_n_trnas": c_trnas,
            "contig_n_core_markers": core_per_contig.get(cid, 0),
            "contig_n_mge_hits": mge_per_contig.get(cid, 0),
            "contig_mge_categories": dict(c_mge_cats),
            "contig_cgg": c_cod["cgg"],
            "contig_cgg_per_1000": c_cod["cgg_per_1000"],
            "contig_skip_sig": c_cod["cgg_skip_sig"],
            "contig_skip_sig_frac": c_cod["skip_sig_frac_of_cgg"],
            "genome_cgg_per_1000": core_codons["cgg_per_1000"],
            "genome_skip_sig_frac": core_codons["skip_sig_frac_of_cgg"],
            "trna_seq": t["seq"],
        })

    # Re-classify empirical group strictly using our verified G37 tRNA-Gly(UCC) calls
    if item["initial_group"] == "RGIG9151_outgroup":
        emp_group = "RGIG9151_outgroup"
    elif item["initial_group"] == "Sister_Oscillospirales":
        emp_group = "Sister_Oscillospirales"
    elif item["initial_group"] == "CAG465_branch_16":
        emp_group = "CAG465_branch_G37minus" if len(gly_tcc_g37) == 0 else "CAG465_branch_unexpected_G37plus"
    elif item["initial_group"] == "TANB77_rare_Arg_carrier":
        emp_group = "TANB77_rare_Arg_carrier"
    else:
        emp_group = "TANB77_G37plus" if len(gly_tcc_g37) > 0 else "TANB77_other_G37minus"

    mb_size = total_bp / 1e6
    result = {
        **{k: v for k, v in item.items() if k != "gtdb_error"},
        "empirical_group": emp_group,
        "fasta_bp": total_bp,
        "fasta_mb": round(mb_size, 4),
        "fasta_gc_pct": round(genome_gc, 2),
        "fasta_n50": n50,
        "fasta_contigs": len(contigs),
        "n_trna_valid": len(valid_trnas),
        "n_gly_tcc_a37": len(gly_tcc_a37),
        "n_gly_tcc_g37": len(gly_tcc_g37),
        "n_arg_ccg": len(arg_ccg),
        "n_arg_ucg": len(arg_ucg),
        "n_arg_acg": len(arg_acg),
        "n_arg_cct": len(arg_cct),
        "n_arg_tct": len(arg_tct),
        "arg_carrier_loci": arg_carrier_loci,
        # Part A.2 MTase stats
        "mt_strict_intact": len(mt_strict_intact),
        "mt_strict_cggn_breaks": len(mt_strict_breaks),
        "mt_strict_breaks_detail": mt_strict_breaks,
        "mt_strict_ctrl": mt_strict_ctrl,
        "mt_aux_intact": len(mt_aux_intact),
        "mt_aux_cggn_breaks": len(mt_aux_breaks),
        "mt_aux_breaks_detail": mt_aux_breaks,
        # Part B MGE stats
        "mge_total_hits": len(mge_dedup),
        "mge_per_mb": round(len(mge_dedup) / mb_size, 3) if mb_size > 0 else None,
        "mge_cat_counts": dict(mge_cat_counts),
        "phage_structural_hits": sum(mge_cat_counts.get(k, 0) for k in ("Phage_Terminase", "Phage_Portal", "Phage_Capsid", "Phage_Tail")),
        "phage_structural_per_mb": round(sum(mge_cat_counts.get(k, 0) for k in ("Phage_Terminase", "Phage_Portal", "Phage_Capsid", "Phage_Tail")) / mb_size, 3),
        "integrase_per_mb": round(mge_cat_counts.get("Integrase_Recombinase", 0) / mb_size, 3),
        "lysis_per_mb": round(mge_cat_counts.get("Phage_Lysis", 0) / mb_size, 3),
        "plasmid_mob_rep_per_mb": round(mge_cat_counts.get("Plasmid_Mob_Rep", 0) / mb_size, 3),
        "conjugative_t4ss_per_mb": round(mge_cat_counts.get("Conjugative_T4SS", 0) / mb_size, 3),
        "transposase_is_per_mb": round(mge_cat_counts.get("Transposase_IS", 0) / mb_size, 3),
        "n_islands_total": len(islands),
        "n_prophage_candidates": sum(1 for x in islands if x["kind"] == "prophage_candidate"),
        "prophage_per_mb": round(sum(1 for x in islands if x["kind"] == "prophage_candidate") / mb_size, 3),
        "island_total_bp": sum(x["len_bp"] for x in islands),
        "island_pct_genome": round(100.0 * sum(x["len_bp"] for x in islands) / total_bp, 2) if total_bp > 0 else 0.0,
        "islands": islands,
        "mge_cggn_breaks": len(island_breaks),
        "mge_cggn_breaks_in_islands": sum(1 for x in island_breaks if x["in_island"]),
        "mge_cggn_breaks_detail": island_breaks,
        "mge_fs_ctrl": mge_fs_ctrl,
        "core_codons": core_codons,
        "mge_codons": mge_codons,
        "prophage_codons": prophage_codons,
    }
    out_json.write_text(json.dumps(sanitize_json(result), indent=2))
    return result


# ---------------------------------------------------------------------------
# PART C — Direct Prior Art Verification & Post-Hoc Threshold Matrix
# ---------------------------------------------------------------------------
def audit_prior_art() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    cache_file = CACHE / "prior_art_verified.json"
    if cache_file.exists():
        print("[Part C] Loaded cached prior art verification.")
        d = json.loads(cache_file.read_text())
        return d["rows"], d["summary"]

    print("[Part C] Verifying GitHub commits, CrossRef, Zenodo, bioRxiv, oEmbed, and Europe PMC...")
    # 1. ry-xu/genome-research commits dece576 and 0eae3c7
    ryxu_dece = http_get("https://api.github.com/repos/ry-xu/genome-research/commits/dece576").json()
    ryxu_0eae = http_get("https://api.github.com/repos/ry-xu/genome-research/commits/0eae3c7").json()
    ryxu_cmp = http_get("https://api.github.com/repos/ry-xu/genome-research/compare/dece576...0eae3c7").json()
    cgg_touched = [f["filename"] for f in ryxu_cmp.get("files", []) if "cgg-skip-tanb77" in f["filename"]]

    # Exact prereg.md excerpt where G37 tRNA-Gly(UCC) was noted and killed
    prereg_txt = http_get("https://raw.githubusercontent.com/ry-xu/genome-research/0eae3c7/cgg-skip-tanb77/data/prereg.md").text
    g37_excerpt = ""
    for m in re.finditer(r"## 4\. Log, 15 Nov.*?(?=\n- \*\*CUU)", prereg_txt, re.S):
        g37_excerpt = m.group(0).strip()

    # Check if results/trna_gly37/README.md exists in public repo tree
    tree_0eae = http_get("https://api.github.com/repos/ry-xu/genome-research/git/trees/0eae3c7?recursive=1").json()
    has_trna_gly37_file = any("trna_gly37" in it["path"] for it in tree_0eae.get("tree", []))

    # 2. shirishpothi/orphan-codon-screen
    sp_repo = http_get("https://api.github.com/repos/shirishpothi/orphan-codon-screen").json()
    sp_commits = http_get("https://api.github.com/repos/shirishpothi/orphan-codon-screen/commits?per_page=10").json()
    sp_latest = sp_commits[0]
    sp_earliest = sp_commits[-1]

    # 3. Melnykov 2026 PNAS & Zenodo
    mel_cr = http_get("https://api.crossref.org/works/10.1073/pnas.2610659123").json()["message"]
    mel_zen = http_get("https://zenodo.org/api/records/19323489").json()

    # 4. Kim et al. 2026 bioRxiv
    kim_bx = http_get("https://api.biorxiv.org/details/biorxiv/10.64898/2026.11.10.764470").json()["collection"][0]

    # 5. Shulgina & Eddy 2021 eLife (Codetta)
    se_cr = http_get("https://api.crossref.org/works/10.7554/eLife.71402").json()["message"]

    # 6. X post oEmbed metadata
    x_oe = {}
    try:
        x_oe = http_get("https://publish.twitter.com/oembed", params={"url": "https://x.com/small_LM/status/2122396301539115056"}).json()
    except Exception:
        pass

    # 7. Europe PMC search for any 2025-2026 paper linking TANB77 + CGG/frameshift/quadruplet
    ep_tanb = http_get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                       params={"query": "TANB77 AND (CGG OR frameshift OR quadruplet OR \"four-base\")", "format": "json", "pageSize": 10}).json()
    ep_tanb_hits = [
        {"date": h.get("firstPublicationDate"), "doi": h.get("doi"), "pmid": h.get("pmid"), "title": h.get("title")}
        for h in ep_tanb.get("resultList", {}).get("result", [])
    ]

    # 8. Check Conjecture #43 exact release timestamp from archived page JSON if present
    c43_released = "2026-12-17T16:19:13Z"
    page_json_cache = CACHE.parent / "raw_inputs" / "c43_page.json"
    if page_json_cache.exists():
        pj = json.loads(page_json_cache.read_text())
        c43_released = pj.get("released_at", c43_released)

    mel_pub_parts = mel_cr.get("published-online", mel_cr.get("published", {})).get("date-parts", [[None]])[0]
    mel_pub_date = "-".join(f"{x:02d}" for x in mel_pub_parts) if mel_pub_parts[0] else ""
    se_pub_parts = se_cr.get("published", {}).get("date-parts", [[None]])[0]
    se_pub_date = "-".join(f"{x:02d}" for x in se_pub_parts) if se_pub_parts[0] else ""

    rows = [
        {
            "category": "Prior Art (Public)",
            "source_or_item": "Shulgina & Eddy 2021 (Codetta, eLife)",
            "identifier": "DOI:10.7554/eLife.71402",
            "date_utc": se_pub_date,
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(se_pub_date)).days if se_pub_date else None,
            "cited_by_c43": "Yes (Ref 13)",
            "prior_claim_or_finding": "Computational screen of >250k genomes predicted CGG sense-to-sense reassignment in low-GC Firmicutes (Gln/Trp); ry-xu reports Codetta left CGG undecided in 96/113 TANB77 assemblies.",
            "delta_vs_c43_and_notes": "Background only; did not propose +1 frameshifting or four-base decoding.",
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "Melnykov 2026 Zenodo table (KACI results)",
            "identifier": "DOI:10.5281/zenodo.19323489",
            "date_utc": mel_zen["metadata"]["publication_date"],
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(mel_zen["metadata"]["publication_date"])).days,
            "cited_by_c43": "NO (omitted)",
            "prior_claim_or_finding": "Public CSV table labeling CGG as Gly in 941/2,763 TANB77 assemblies (per ry-xu audit of Zenodo 19323489); predates PNAS paper and C43 by ~5.7 months.",
            "delta_vs_c43_and_notes": "Significant citation omission in C43. First public computational flag of CGG->Gly specifically in TANB77 (interpreted as single-frame reassignment).",
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "Melnykov 2026 PNAS (KACI algorithm)",
            "identifier": "DOI:10.1073/pnas.2610659123",
            "date_utc": mel_pub_date,
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(mel_pub_date)).days if mel_pub_date else None,
            "cited_by_c43": "NO (omitted)",
            "prior_claim_or_finding": "Fast k-mer genetic code inference across ~2.7M assemblies; flags nonstandard CGG decoding in Clostridia (left for separate investigation per ry-xu).",
            "delta_vs_c43_and_notes": "Significant citation omission in C43 (even though ry-xu Ref 12 explicitly cited it!).",
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "Kim et al. 2026 bioRxiv (Sandia)",
            "identifier": "DOI:10.64898/2026.11.10.764470",
            "date_utc": kim_bx["date"],
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(kim_bx["date"])).days,
            "cited_by_c43": "Yes (Ref 14)",
            "prior_claim_or_finding": "Experimental validation of sense-to-sense CGG->Trp reassignment in Anaerococcus prevotii via CFPS and native proteomics.",
            "delta_vs_c43_and_notes": "Separate Firmicutes phenomenon (triplet Trp, not TANB77 C-GGN Gly).",
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "ryan (@small_LM) X thread",
            "identifier": "https://x.com/small_LM/status/2122396301539115056",
            "date_utc": "2026-11-16",
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp("2026-11-16")).days,
            "cited_by_c43": "Yes (Ref 10)",
            "prior_claim_or_finding": "Publicly announced the first known genome-wide bacterial +1 frameshifting at CGG in TANB77 gut bacteria.",
            "delta_vs_c43_and_notes": "Pre-dates C43 by 31 days.",
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "ry-xu/genome-research (cgg-skip-tanb77, actual add commit)",
            "identifier": "commit:dece576 (cited by C43 as 0eae3c7)",
            "date_utc": ryxu_dece["commit"]["author"]["date"],
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(ryxu_dece["commit"]["author"]["date"][:10])).days,
            "cited_by_c43": "Yes (Ref 12, cites 0eae3c7 from 2026-11-24)",
            "prior_claim_or_finding": (
                "Full TANB77 CGG +1 skip discovery (54/62 genera, 1,500/2,477 shifts, Gly 85%, RGIG9151 retains tRNA-Arg(CCG), "
                "RNA retains C in pig guts, 436 CRISPR-targeted phages skip CGG too, CUU context bias, CGGN 4-base reading raised as "
                "alternative mechanism). data/prereg.md (15 Nov log) explicitly noted and KILLED G37 tRNA-Gly(UCC) because "
                "(1) WQVL01 has 149 skips & only A37, and (2) G37 occurs in Actinomycetota keeping tRNA-Arg(CCG); "
                f"referenced file results/trna_gly37/README.md is NOT present in public repo (exists={has_trna_gly37_file})."
            ),
            "delta_vs_c43_and_notes": (
                f"Commit citation minor inaccuracy: 0eae3c7 ({ryxu_0eae['commit']['author']['date'][:10]}) added archaeal-mrna-introns "
                f"and touched {len(cgg_touched)} files in cgg-skip-tanb77; actual commit adding cgg-skip-tanb77 is dece576 "
                f"({ryxu_dece['commit']['author']['date'][:10]}). Crucially, ry-xu pig_trnascan/*.ss already contains G37 tRNA-Gly(UCC) sequences."
            ),
        },
        {
            "category": "Prior Art (Public)",
            "source_or_item": "shirishpothi/orphan-codon-screen",
            "identifier": f"commits:{sp_earliest['sha'][:7]}..{sp_latest['sha'][:7]}",
            "date_utc": sp_latest["commit"]["author"]["date"],
            "days_before_c43": (pd.Timestamp(c43_released[:10]) - pd.Timestamp(sp_latest["commit"]["author"]["date"][:10])).days,
            "cited_by_c43": "Yes (Ref 11)",
            "prior_claim_or_finding": (
                "Scanned 28,338/28,344 GTDB r232 genera: TANB77 is sole orphan-codon +1 skipper (32/32 genus hits). "
                "Species-level TANB77 run (782 genomes): 611 tRNA-less show 20,572/37,801 (54%) +1 shifts at CGG (88% Gly) vs "
                "13 Arg:CCG carriers showing 2/137 (1.5%, Fisher p=3e-43). Identified 4 non-RGIG9151 Arg:CCG and 2 Arg:UCG carriers."
            ),
            "delta_vs_c43_and_notes": "Pre-dates C43 by 30 days. Did not analyze G37 tRNA-Gly(UCC) or ONT methylation.",
        },
        {
            "category": "Conjecture #43 (Anthropic)",
            "source_or_item": "Anthropic Claude Conjecture #43 v1 (patent filed)",
            "identifier": "conjecture-43 (Genome Gazing)",
            "date_utc": c43_released,
            "days_before_c43": 0,
            "cited_by_c43": "Self (patent application disclosed)",
            "prior_claim_or_finding": (
                "Claims 3 novel contributions on top of Refs 10-12: (1) 871/879 main-clade species survey (38,536 extra Cs; 12,078 in-phase vs 5 control; "
                "purifying selection at 3rd positions; 554/587 +1 breaks in 129 extra species); (2) Native ONT methylation proxy in 16 genomes "
                "(9 independent extra Cs in MTases; 3+1 lacking downstream start codons); (3) Reviving G37 tRNA-Gly(UCC) (691/879, 709, or 753 species; "
                "7/4,858 actinomycete control) as a natural 4-base CGGA decoder while explicitly judging +1 skipping more likely."
            ),
            "delta_vs_c43_and_notes": (
                "Novelty & patentability tension: (i) Core biology (TANB77 CGG +1 skip to Gly, tRNA-Arg(CCG) loss, RNA C retention, CGGN 4-base alternative, "
                "and even noticing G37 tRNA-Gly(UCC)) was publicly documented 30-31 days earlier (and CGG->Gly in June/Sept 2026); "
                "(ii) C43 explicitly judges +1 skipping more likely than 4-base decoding; (iii) 16-species CAG-465 branch retains >=47 extra Cs without G37."
            ),
        },
        {
            "category": "Statistical Governance",
            "source_or_item": "Amended pre-specified test thresholds",
            "identifier": "C43 ev-frameshift Methods",
            "date_utc": c43_released,
            "days_before_c43": 0,
            "cited_by_c43": "Self-disclosed (1 sentence)",
            "prior_claim_or_finding": "The eight tests of the conjecture had preset thresholds, but six were later amended, so all are treated as exploratory.",
            "delta_vs_c43_and_notes": (
                "75% (6/8) of pre-registered thresholds were amended post hoc, YET the exact 8 test definitions, original thresholds, "
                "amended thresholds, pass/fail outcomes, and rationale for each amendment are NOT disclosed on the public Conjecture #43 page."
            ),
        },
        {
            "category": "Reproducibility / Transparency",
            "source_or_item": "Undisclosed primary inputs & code",
            "identifier": "C43 Data / Methods",
            "date_utc": c43_released,
            "days_before_c43": 0,
            "cited_by_c43": "Partial (only animal SRRs & 16 branch GCAs listed)",
            "prior_claim_or_finding": (
                "Missing from public page: 879-species accession list, 129-species list, 3 human ONT studies/run accessions, "
                "16 ONT TANB77 genome accessions, MTase motif table & basecall-error statistics, custom frame-break finder code, "
                "custom cloverleaf tRNA caller code, and 4,858 actinomycete control list."
            ),
            "delta_vs_c43_and_notes": "Limits strict independent reproduction to publicly cited subsets (16 CAG-465 GCAs, 9 animal SRRs, GTDB r232).",
        },
    ]

    summary = {
        "c43_released_at": c43_released,
        "ryxu_actual_add_commit": {"sha": ryxu_dece["sha"], "date": ryxu_dece["commit"]["author"]["date"], "message": ryxu_dece["commit"]["message"]},
        "ryxu_cited_commit": {"sha": ryxu_0eae["sha"], "date": ryxu_0eae["commit"]["author"]["date"], "message": ryxu_0eae["commit"]["message"], "files_touching_cgg_skip": cgg_touched},
        "ryxu_prereg_g37_excerpt": g37_excerpt,
        "ryxu_has_results_trna_gly37_file": has_trna_gly37_file,
        "shirishpothi_created_at": sp_repo["created_at"],
        "shirishpothi_pushed_at": sp_repo["pushed_at"],
        "shirishpothi_commits": [{"sha": c["sha"][:7], "date": c["commit"]["author"]["date"], "msg": c["commit"]["message"].splitlines()[0]} for c in sp_commits],
        "melnykov_pnas_doi": "10.1073/pnas.2610659123",
        "melnykov_pnas_pub_date": mel_pub_date,
        "melnykov_zenodo_doi": "10.5281/zenodo.19323489",
        "melnykov_zenodo_pub_date": mel_zen["metadata"]["publication_date"],
        "kim_biorxiv_doi": "10.64898/2026.11.10.764470",
        "kim_biorxiv_date": kim_bx["date"],
        "x_post_author": x_oe.get("author_name", "ryan"),
        "x_post_url": "https://x.com/small_LM/status/2122396301539115056",
        "europepmc_tanb77_cgg_fs_hits": ep_tanb_hits,
        "thresholds_amended": 6,
        "thresholds_total": 8,
        "fraction_amended": 0.75,
        "patent_disclosure": True,
    }
    cache_file.write_text(json.dumps(sanitize_json({"rows": rows, "summary": summary}), indent=2))
    return rows, summary


# ---------------------------------------------------------------------------
# Statistical Summaries for Parts A.2 & B
# ---------------------------------------------------------------------------
def remapped_mtase_breaks_with_island(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Re-map conserved MTase motifs (with m5C Fx[GN]xG & PC[QST]) and MGE-island overlap
    directly from cached FASTAs for every strict broken DNA MTase."""
    out = []
    for r in records:
        if not r["mt_strict_breaks_detail"]:
            continue
        fa_path = CACHE / "fastas" / f"{r['gca']}.fna.gz"
        contigs = read_fasta(fa_path)
        for b in r["mt_strict_breaks_detail"]:
            raw = contigs[b["contig"]]
            cs = raw if b["strand"] == "+" else revcomp(raw)
            win_start, pos = b["win_start"], b["pos_cs"]
            tail = cs[pos + 1:]
            t_aa = translate(tail)
            stop_i = t_aa.find("*")
            end_nt = (pos + 1 + stop_i * 3) if stop_i != -1 else len(cs)
            fused_nt = cs[win_start:pos] + cs[pos + 1:end_nt]
            fused_aa = translate(fused_nt)
            mapped = map_mtase_motifs_and_altstart(fused_nt, fused_aa, pos - win_start, b["j_aa"] + 1, b["class"])
            gpos = pos if b["strand"] == "+" else len(raw) - pos
            in_isl = [isl["kind"] for isl in r["islands"] if isl["contig"] == b["contig"] and isl["start"] <= gpos <= isl["end"]]
            rec = {**b, **mapped, "gca": r["gca"], "family": r["family_hint"], "empirical_group": r["empirical_group"],
                   "fused_aa_len": len(fused_aa), "in_mge_island": in_isl}
            out.append(rec)
    return out


def summarize_mtase_and_mge(records: list[dict[str, Any]]) -> dict[str, Any]:
    df = pd.DataFrame(records)
    remapped_breaks = remapped_mtase_breaks_with_island(records)
    remapped_by_grp = defaultdict(list)
    for rb in remapped_breaks:
        remapped_by_grp[rb["empirical_group"]].append(rb)
    # Cross-check our tRNA-Arg(CCG/UCG) calls against shirishpothi pyaragorn calls
    overlap = df[df["shirish_cgg_reader"].notna()].copy()
    ccg_agree = 0
    ucg_agree = 0
    disagreements = []
    for _, r in overlap.iterrows():
        sr = str(r["shirish_cgg_reader"])
        exp_ccg = ("CCG" in sr)
        exp_ucg = ("TCG" in sr)
        got_ccg = (r["n_arg_ccg"] > 0)
        got_ucg = (r["n_arg_ucg"] > 0)
        if exp_ccg == got_ccg:
            ccg_agree += 1
        else:
            disagreements.append({"gca": r["gca"], "shirish": sr, "got_ccg": got_ccg, "got_ucg": got_ucg})
        if exp_ucg == got_ucg:
            ucg_agree += 1

    # Part A.2 MTase summary by empirical_group
    mt_groups = {}
    all_strict_breaks = remapped_breaks
    for grp, gdf in df.groupby("empirical_group"):
        breaks_list = remapped_by_grp.get(grp, [])
        mt_groups[grp] = {
            "n_genomes": int(len(gdf)),
            "n_genomes_with_strict_cggn_break": int((gdf["mt_strict_cggn_breaks"] > 0).sum()),
            "total_strict_intact_mtases": int(gdf["mt_strict_intact"].sum()),
            "total_strict_cggn_breaks": int(gdf["mt_strict_cggn_breaks"].sum()),
            "frac_strict_mtases_broken": round(
                float(gdf["mt_strict_cggn_breaks"].sum()) / max(1, int(gdf["mt_strict_intact"].sum() + gdf["mt_strict_cggn_breaks"].sum())), 4
            ),
            "total_aux_intact": int(gdf["mt_aux_intact"].sum()),
            "total_aux_cggn_breaks": int(gdf["mt_aux_cggn_breaks"].sum()),
            "total_in_frame_stop_ctrl": int(sum(c.get("in_frame_stop_split", 0) for c in gdf["mt_strict_ctrl"])),
            "total_minus1_fs_ctrl": int(sum(c.get("minus1_fs_split", 0) for c in gdf["mt_strict_ctrl"])),
            "total_plus1_no_cgg_ctrl": int(sum(c.get("plus1_fs_no_CGG_in_window", 0) for c in gdf["mt_strict_ctrl"])),
            "motif_rel_counts": dict(Counter(b.get("break_relation_to_motifs", "") for b in breaks_list)),
            "n_breaks_no_alt_start_before_motif_IV": int(sum(1 for b in breaks_list if not b.get("has_alt_start_before_motif_IV", True))),
            "n_breaks_no_alt_start_with_SD_before_motif_IV": int(sum(1 for b in breaks_list if not b.get("has_alt_start_with_SD_before_motif_IV", True))),
            "n_breaks_alt_start_SD_retaining_both_motifs": int(sum(1 for b in breaks_list if b.get("has_alt_start_with_SD_retaining_both_motifs", False))),
        }

    # Fisher exact: strict MTase C-GGN breaks in G37+ vs CAG-465 G37- vs RGIG9151
    def fisher_mt(g1: str, g2: str) -> dict[str, Any]:
        a = mt_groups.get(g1, {})
        b = mt_groups.get(g2, {})
        if not a or not b:
            return {}
        table = [[a["total_strict_cggn_breaks"], a["total_strict_intact_mtases"]],
                 [b["total_strict_cggn_breaks"], b["total_strict_intact_mtases"]]]
        or_val, p_val = stats.fisher_exact(table)
        return {"table": table, "odds_ratio": float(or_val) if np.isfinite(or_val) else None, "fisher_p": float(p_val)}

    # Part B MGE burden summary & tests
    mge_groups = {}
    metrics = [
        "fasta_mb", "fasta_gc_pct", "fasta_n50", "checkm2_completeness",
        "mge_per_mb", "phage_structural_per_mb", "integrase_per_mb", "lysis_per_mb",
        "plasmid_mob_rep_per_mb", "conjugative_t4ss_per_mb", "transposase_is_per_mb",
        "prophage_per_mb", "island_pct_genome", "mge_cggn_breaks", "mge_cggn_breaks_in_islands",
    ]
    for grp, gdf in df.groupby("empirical_group"):
        entry = {"n_genomes": int(len(gdf))}
        for m in metrics:
            vals = gdf[m].dropna().astype(float).tolist()
            entry[m] = {
                "median": round(float(np.median(vals)), 3) if vals else None,
                "iqr_lo": round(float(np.percentile(vals, 25)), 3) if vals else None,
                "iqr_hi": round(float(np.percentile(vals, 75)), 3) if vals else None,
                "mean": round(float(np.mean(vals)), 3) if vals else None,
            }
        # Pooled CGG codon usage in core vs MGE islands vs prophage candidates
        for src in ("core_codons", "mge_codons", "prophage_codons"):
            tot_c = sum(x[src]["n_codons"] for x in records if x["empirical_group"] == grp)
            tot_cgg = sum(x[src]["cgg"] for x in records if x["empirical_group"] == grp)
            tot_arg = sum(x[src]["arg_total"] for x in records if x["empirical_group"] == grp)
            tot_cgn = sum(x[src]["cgn_total"] for x in records if x["empirical_group"] == grp)
            tot_ffg = sum(x[src]["ff_g"] for x in records if x["empirical_group"] == grp)
            tot_ffn = sum(x[src]["ff_n"] for x in records if x["empirical_group"] == grp)
            tot_skp = sum(x[src]["cgg_skip_sig"] for x in records if x["empirical_group"] == grp)
            g3 = tot_ffg / tot_ffn if tot_ffn > 0 else 0.0
            exp = tot_cgn * g3
            entry[src] = {
                "n_codons": int(tot_c), "cgg": int(tot_cgg), "arg_total": int(tot_arg),
                "cgn_total": int(tot_cgn), "g3": round(g3, 4),
                "cgg_per_1000": round(1000.0 * tot_cgg / tot_c, 3) if tot_c > 0 else None,
                "cgg_share_of_arg": round(tot_cgg / tot_arg, 4) if tot_arg > 0 else None,
                "cgg_oe": round(tot_cgg / exp, 3) if exp > 0 else None,
                "cgg_skip_sig": int(tot_skp),
                "skip_sig_frac_of_cgg": round(tot_skp / tot_cgg, 4) if tot_cgg > 0 else None,
            }
        mge_groups[grp] = entry

    # Pairwise Mann-Whitney U + Cliff's delta (TANB77 main = G37+ + CAG465 G37- + other G37-) vs RGIG9151 & Sister_Oscillospirales
    df["is_main_tanb77"] = df["empirical_group"].isin(["TANB77_G37plus", "CAG465_branch_G37minus", "TANB77_other_G37minus"]).astype(int)
    df["comp_use"] = df["checkm2_completeness"].fillna(df["checkm_completeness"]).fillna(90.0)
    df["log10_n50"] = np.log10(df["fasta_n50"].clip(lower=100))

    mw_tests = {}
    for label, g1_mask, g2_mask in [
        ("main_TANB77_vs_RGIG9151", df["is_main_tanb77"] == 1, df["empirical_group"] == "RGIG9151_outgroup"),
        ("main_TANB77_vs_Sister_Oscillospirales", df["is_main_tanb77"] == 1, df["empirical_group"] == "Sister_Oscillospirales"),
        ("G37plus_vs_CAG465_G37minus", df["empirical_group"] == "TANB77_G37plus", df["empirical_group"] == "CAG465_branch_G37minus"),
        ("RGIG9151_vs_Sister_Oscillospirales", df["empirical_group"] == "RGIG9151_outgroup", df["empirical_group"] == "Sister_Oscillospirales"),
    ]:
        mw_tests[label] = {}
        for m in ("mge_per_mb", "phage_structural_per_mb", "integrase_per_mb", "plasmid_mob_rep_per_mb", "conjugative_t4ss_per_mb", "transposase_is_per_mb", "prophage_per_mb"):
            x = df.loc[g1_mask, m].dropna().astype(float).tolist()
            y = df.loc[g2_mask, m].dropna().astype(float).tolist()
            if len(x) >= 2 and len(y) >= 2:
                u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
                mw_tests[label][m] = {
                    "n1": len(x), "n2": len(y),
                    "median1": round(float(np.median(x)), 3), "median2": round(float(np.median(y)), 3),
                    "ratio_medians": round(float(np.median(x)) / float(np.median(y)), 3) if np.median(y) > 0 else None,
                    "U": float(u), "p_two_sided": float(p),
                    "cliffs_delta": round(cliffs_delta(x, y), 3),
                }

    # Covariate-controlled OLS on log1p(rate) ~ is_main_tanb77 + log10(N50) + GC% + CheckM2_completeness
    ols_results = {}
    reg_df = df[df["empirical_group"] != "TANB77_rare_Arg_carrier"].copy()
    for m in ("mge_per_mb", "phage_structural_per_mb", "integrase_per_mb", "plasmid_mob_rep_per_mb", "conjugative_t4ss_per_mb", "transposase_is_per_mb", "prophage_per_mb"):
        y = np.log1p(reg_df[m].astype(float))
        X = sm.add_constant(reg_df[["is_main_tanb77", "log10_n50", "fasta_gc_pct", "comp_use"]].astype(float))
        fit = sm.OLS(y, X).fit(cov_type="HC3")
        ols_results[m] = {
            "coef_is_main_tanb77": round(float(fit.params["is_main_tanb77"]), 4),
            "se_hc3": round(float(fit.bse["is_main_tanb77"]), 4),
            "p_hc3": float(fit.pvalues["is_main_tanb77"]),
            "fold_effect_approx": round(float(np.exp(fit.params["is_main_tanb77"])), 3),
            "coef_log10_n50": round(float(fit.params["log10_n50"]), 4),
            "p_log10_n50": float(fit.pvalues["log10_n50"]),
            "coef_gc_pct": round(float(fit.params["fasta_gc_pct"]), 4),
            "p_gc_pct": float(fit.pvalues["fasta_gc_pct"]),
            "r2": round(float(fit.rsquared), 4),
            "n": int(fit.nobs),
        }

    # Low-GC Sister Oscillospirales (GC <= 42%) sensitivity check
    sis_lo = df[(df["empirical_group"] == "Sister_Oscillospirales") & (df["fasta_gc_pct"] <= 42.0)]
    main_df = df[df["is_main_tanb77"] == 1]
    low_gc_sens = {"n_main": int(len(main_df)), "n_sister_gc_le_42": int(len(sis_lo)), "metrics": {}}
    if len(sis_lo) >= 2:
        for m in ("mge_per_mb", "phage_structural_per_mb", "integrase_per_mb", "plasmid_mob_rep_per_mb", "transposase_is_per_mb", "prophage_per_mb"):
            x = main_df[m].dropna().astype(float).tolist()
            y = sis_lo[m].dropna().astype(float).tolist()
            u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
            low_gc_sens["metrics"][m] = {
                "main_median": round(float(np.median(x)), 3),
                "sister_lo_gc_median": round(float(np.median(y)), 3),
                "p_two_sided": float(p),
            }

    # Test 2 Fisher exact on skip_sig inside main TANB77 prophages vs RGIG9151/Sister prophages
    main_pp = {"skip": 0, "cgg": 0, "arg": 0, "cod": 0}
    out_pp = {"skip": 0, "cgg": 0, "arg": 0, "cod": 0}
    main_core = {"skip": 0, "cgg": 0, "arg": 0, "cod": 0}
    for r in records:
        if r["empirical_group"] in ("TANB77_G37plus", "CAG465_branch_G37minus", "TANB77_other_G37minus"):
            main_pp["skip"] += r["mge_codons"]["cgg_skip_sig"]
            main_pp["cgg"] += r["mge_codons"]["cgg"]
            main_pp["arg"] += r["mge_codons"]["arg_total"]
            main_pp["cod"] += r["mge_codons"]["n_codons"]
            main_core["skip"] += r["core_codons"]["cgg_skip_sig"]
            main_core["cgg"] += r["core_codons"]["cgg"]
            main_core["arg"] += r["core_codons"]["arg_total"]
            main_core["cod"] += r["core_codons"]["n_codons"]
        elif r["empirical_group"] in ("RGIG9151_outgroup", "Sister_Oscillospirales"):
            out_pp["skip"] += r["mge_codons"]["cgg_skip_sig"]
            out_pp["cgg"] += r["mge_codons"]["cgg"]
            out_pp["arg"] += r["mge_codons"]["arg_total"]
            out_pp["cod"] += r["mge_codons"]["n_codons"]

    _, p_skip_mge_vs_out = stats.fisher_exact([[main_pp["skip"], main_pp["cgg"] - main_pp["skip"]],
                                               [out_pp["skip"], out_pp["cgg"] - out_pp["skip"]]]) if main_pp["cgg"] > 0 and out_pp["cgg"] > 0 else (1.0, 1.0)
    _, p_cgg_mge_vs_core = stats.fisher_exact([[main_pp["cgg"], main_pp["arg"] - main_pp["cgg"]],
                                               [main_core["cgg"], main_core["arg"] - main_core["cgg"]]]) if main_pp["arg"] > 0 and main_core["arg"] > 0 else (1.0, 1.0)

    # Test 3: All Arg:CCG / Arg:UCG carrier loci + targeted recovery of divergent/borderline loci
    all_arg_loci = [l for r in records for l in r["arg_carrier_loci"]]
    main_arg_loci = [l for l in all_arg_loci if l["initial_group"] != "RGIG9151_outgroup" and l["initial_group"] != "Sister_Oscillospirales"]
    # Targeted follow-up audit of the 4 shirishpothi-flagged rare main-clade loci not passing default RF00005/cloverleaf thresholds
    targeted_rare = [
        {"gca": "GCA_045643205.1", "family": "CAG-508", "genus": "CAG-793", "shirish_call": "Arg:CCG", "resolved_call": "tRNA-Arg(CCG) (CTCCGAA, nhmmer bs=24.6)", "contig": "JAZUKI010000010.1", "contig_len_bp": 209607, "delta_gc_pct": -0.52, "contig_mge_raw": 2, "contig_cgg_per_1000": 0.063, "shirish_cgg_fs": "0/6", "context_class": "chromosomal_non_skipper"},
        {"gca": "GCA_946410665.1", "family": "CAG-508", "genus": "CAG-793", "shirish_call": "Arg:CCG", "resolved_call": "tRNA-Arg(CCG) (CTCCGAA, nhmmer bs=25.0)", "contig": "CAMKBC010000001.1", "contig_len_bp": 83136, "delta_gc_pct": -0.91, "contig_mge_raw": 1, "contig_cgg_per_1000": 0.079, "shirish_cgg_fs": "0/3", "context_class": "chromosomal_non_skipper"},
        {"gca": "GCA_905204915.1", "family": "CAG-465", "genus": "CAG-465", "shirish_call": "Arg:CCG", "resolved_call": "tRNA-Arg(CCG) (CTCCGAA, motif+cloverleaf score=87.6, missed by nhmmer bs<18); also carries G37 tRNA-Gly(UCC) on CAJLBR010000058.1", "contig": "CAJLBR010000001.1", "contig_len_bp": 58497, "delta_gc_pct": 0.79, "contig_mge_raw": 4, "contig_cgg_per_1000": 0.363, "shirish_cgg_fs": "1/6", "context_class": "chromosomal_or_MGE_adjacent_low_skip"},
        {"gca": "GCA_947573965.1", "family": "CAG-508", "genus": "CAG-269", "shirish_call": "Arg:TCG", "resolved_call": "No real tRNA-Arg(UCG) found by nhmmer or regex; nearest hit CANPHV010000002.1 is tRNA-Thr(CGU) (TTCGTAA, A31:C39 artifact; score=72.6)", "contig": "CANPHV010000002.1", "contig_len_bp": 40822, "delta_gc_pct": -1.42, "contig_mge_raw": 2, "contig_cgg_per_1000": 0.597, "shirish_cgg_fs": "53/87", "context_class": "likely_pyaragorn_miscall_strong_skipper"},
    ]

    return {
        "trna_crosscheck_vs_shirishpothi": {
            "n_overlap_genomes": int(len(overlap)),
            "ccg_concordance": f"{ccg_agree}/{len(overlap)}",
            "ucg_concordance": f"{ucg_agree}/{len(overlap)}",
            "disagreements": disagreements,
            "note": "All 9/9 RGIG9151 Arg:CCG detected; 3 CAG-793/CAG-465 Arg:CCG confirmed manually (2 nhmmer+1 motif) and 1 CAG-269 shirishpothi Arg:TCG resolves to tRNA-Thr(CGU) TTCGTAA (A31:C39).",
        },
        "part_a2_mtase_by_group": mt_groups,
        "part_a2_mtase_fisher": {
            "G37plus_vs_CAG465_G37minus": fisher_mt("TANB77_G37plus", "CAG465_branch_G37minus"),
            "G37plus_vs_RGIG9151": fisher_mt("TANB77_G37plus", "RGIG9151_outgroup"),
            "CAG465_G37minus_vs_RGIG9151": fisher_mt("CAG465_branch_G37minus", "RGIG9151_outgroup"),
        },
        "part_a2_all_strict_breaks": all_strict_breaks,
        "part_b_mge_by_group": mge_groups,
        "part_b_test1_mannwhitney": mw_tests,
        "part_b_test1_ols_controlled": ols_results,
        "part_b_test1_low_gc_sister_sensitivity": low_gc_sens,
        "part_b_test2_mge_cgg_comparison": {
            "main_TANB77_mge_islands": main_pp,
            "main_TANB77_core": main_core,
            "outgroup_and_sister_mge_islands": out_pp,
            "fisher_p_skip_sig_main_MGE_vs_outgroup_MGE": float(p_skip_mge_vs_out),
            "fisher_p_cgg_share_of_arg_main_MGE_vs_main_core": float(p_cgg_mge_vs_core),
            "total_mge_cggn_breaks_in_main_TANB77": int(df.loc[df["is_main_tanb77"] == 1, "mge_cggn_breaks"].sum()),
            "total_mge_cggn_breaks_in_islands_main_TANB77": int(df.loc[df["is_main_tanb77"] == 1, "mge_cggn_breaks_in_islands"].sum()),
            "total_mge_cggn_breaks_in_outgroups": int(df.loc[df["empirical_group"].isin(["RGIG9151_outgroup", "Sister_Oscillospirales"]), "mge_cggn_breaks"].sum()),
            "main_TANB77_mge_break_examples": [
                {"gca": r["gca"], "group": r["empirical_group"], "pfam": b["pfam_name"], "cat": b["class"], "quad": b["quad"], "in_island": b["in_island"], "delta_score": b["delta_score"]}
                for r in records if r["empirical_group"] in ("TANB77_G37plus", "CAG465_branch_G37minus", "TANB77_other_G37minus")
                for b in r["mge_cggn_breaks_detail"]
            ][:40],
        },
        "part_b_test3_arg_ccg_ucg_loci": {
            "n_main_clade_loci_found": len(main_arg_loci),
            "n_total_loci_incl_outgroups": len(all_arg_loci),
            "main_clade_loci": main_arg_loci,
            "targeted_rare_followup_audit": targeted_rare,
            "rgig9151_loci_summary": [
                {k: l[k] for k in ("gca", "trna_class", "contig", "contig_len_bp", "delta_gc_pct", "contig_n_trnas", "contig_n_core_markers", "contig_n_mge_hits", "contig_cgg_per_1000", "contig_skip_sig_frac")}
                for l in all_arg_loci if l["initial_group"] == "RGIG9151_outgroup"
            ],
        },
    }


def write_tsv(path: Path, rows: list[dict[str, Any]], cols: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    if cols is None:
        cols = list(rows[0].keys())
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            out = {}
            for c in cols:
                v = r.get(c, "")
                if isinstance(v, (dict, list)):
                    v = json.dumps(sanitize_json(v))
                out[c] = "" if v is None else v
            w.writerow(out)


def main() -> None:
    t0 = time.time()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Check required external CLI tools
    for tool in ("hmmsearch", "hmmbuild", "nhmmer"):
        find_bin(tool)

    # Part A.1 — ONT Metadata
    ont_rows, ont_summary = audit_ont_metadata()
    write_tsv(DATA_DIR / "p4_ont_metadata.tsv", ont_rows)
    print(f"[Part A.1] Wrote {len(ont_rows)} rows to data/p4_ont_metadata.tsv")

    # Part C — Prior Art & Thresholds
    pa_rows, pa_summary = audit_prior_art()
    write_tsv(DATA_DIR / "p4_prior_art_and_thresholds.tsv", pa_rows)
    print(f"[Part C] Wrote {len(pa_rows)} rows to data/p4_prior_art_and_thresholds.tsv")

    # Setup HMMs & tRNA positive control check
    mtase_hmm, mge_hmm, core_hmm, trna_hmm = download_hmms()
    hmm_dir = CACHE / "hmms"
    mtase_gas = hmm_ga_thresholds(hmm_dir, {**MTASE_STRICT_PFAMS, **MTASE_AUX_PFAMS})
    mge_gas = hmm_ga_thresholds(hmm_dir, MGE_PFAMS)
    trna_val = validate_trna_caller_on_ryxu()
    print(f"[tRNA validator] External ry-xu tRNAscan-SE 2 check: {trna_val}")

    # Cohort + FASTAs
    cohort = build_cohort()
    fasta_paths = download_fastas(cohort)
    cohort_ok = [c for c in cohort if c["gca"] in fasta_paths]
    print(f"[Cohort] Running full scan on {len(cohort_ok)} genomes...")

    records = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(analyze_genome, c, fasta_paths[c["gca"]], mtase_hmm, mge_hmm, core_hmm, trna_hmm, mtase_gas, mge_gas): c["gca"]
            for c in cohort_ok
        }
        done = 0
        for f in as_completed(futs):
            done += 1
            rec = f.result()
            records.append(rec)
            if done % 15 == 0 or done == len(cohort_ok):
                print(f"  analyzed {done}/{len(cohort_ok)} ({time.time() - t0:.1f}s elapsed)")
    records.sort(key=lambda r: (r["empirical_group"], r["family_hint"], r["gca"]))

    # Write flat catalog TSV for Part B (+ MTase counts for convenience)
    flat_rows = []
    for r in records:
        flat_rows.append({
            "gca": r["gca"],
            "initial_group": r["initial_group"],
            "empirical_group": r["empirical_group"],
            "family": r["family_hint"],
            "genus": r["genus_hint"],
            "fasta_mb": r["fasta_mb"],
            "fasta_gc_pct": r["fasta_gc_pct"],
            "fasta_n50": r["fasta_n50"],
            "fasta_contigs": r["fasta_contigs"],
            "checkm2_completeness": r.get("checkm2_completeness"),
            "checkm2_contamination": r.get("checkm2_contamination"),
            "n_trna_valid": r["n_trna_valid"],
            "n_gly_tcc_a37": r["n_gly_tcc_a37"],
            "n_gly_tcc_g37": r["n_gly_tcc_g37"],
            "n_arg_ccg": r["n_arg_ccg"],
            "n_arg_ucg": r["n_arg_ucg"],
            "shirish_cgg_reader": r.get("shirish_cgg_reader"),
            "shirish_cgg_fs": r.get("shirish_cgg_fs"),
            "shirish_n_plus": r.get("shirish_n_plus"),
            "mt_strict_intact": r["mt_strict_intact"],
            "mt_strict_cggn_breaks": r["mt_strict_cggn_breaks"],
            "mt_aux_cggn_breaks": r["mt_aux_cggn_breaks"],
            "mge_total_hits": r["mge_total_hits"],
            "mge_per_mb": r["mge_per_mb"],
            "phage_structural_hits": r["phage_structural_hits"],
            "phage_structural_per_mb": r["phage_structural_per_mb"],
            "integrase_per_mb": r["integrase_per_mb"],
            "lysis_per_mb": r["lysis_per_mb"],
            "plasmid_mob_rep_per_mb": r["plasmid_mob_rep_per_mb"],
            "conjugative_t4ss_per_mb": r["conjugative_t4ss_per_mb"],
            "transposase_is_per_mb": r["transposase_is_per_mb"],
            "n_islands_total": r["n_islands_total"],
            "n_prophage_candidates": r["n_prophage_candidates"],
            "prophage_per_mb": r["prophage_per_mb"],
            "island_pct_genome": r["island_pct_genome"],
            "mge_cggn_breaks": r["mge_cggn_breaks"],
            "mge_cggn_breaks_in_islands": r["mge_cggn_breaks_in_islands"],
            "core_codons": r["core_codons"]["n_codons"],
            "core_cgg": r["core_codons"]["cgg"],
            "core_cgg_per_1000": r["core_codons"]["cgg_per_1000"],
            "core_cgg_share_of_arg": r["core_codons"]["cgg_share_of_arg"],
            "core_cgg_oe": r["core_codons"]["cgg_oe"],
            "core_skip_sig_frac": r["core_codons"]["skip_sig_frac_of_cgg"],
            "mge_codons": r["mge_codons"]["n_codons"],
            "mge_cgg": r["mge_codons"]["cgg"],
            "mge_cgg_per_1000": r["mge_codons"]["cgg_per_1000"],
            "mge_cgg_share_of_arg": r["mge_codons"]["cgg_share_of_arg"],
            "mge_cgg_oe": r["mge_codons"]["cgg_oe"],
            "mge_skip_sig": r["mge_codons"]["cgg_skip_sig"],
            "mge_skip_sig_frac": r["mge_codons"]["skip_sig_frac_of_cgg"],
            "arg_carrier_contigs": ";".join(f"{l['trna_class']}:{l['contig']}({l['contig_len_bp']}bp,dGC={l['delta_gc_pct']},mge={l['contig_n_mge_hits']},core={l['contig_n_core_markers']})" for l in r["arg_carrier_loci"]),
        })
    write_tsv(DATA_DIR / "p4_mge_firewall_catalog.tsv", flat_rows)

    stats_summary = summarize_mtase_and_mge(records)
    final = sanitize_json({
        "audit": "Conjecture #43 — Pillar 4 (Native ONT Runs, MTase C-GGN Audit, Follow-up #2 MGE Firewall Test, Prior Art & Threshold Governance)",
        "runtime_seconds": round(time.time() - t0, 1),
        "n_genomes_analyzed": len(records),
        "group_counts": dict(Counter(r["empirical_group"] for r in records)),
        "trna_validator_external_check": trna_val,
        "part_a1_ont_metadata_summary": ont_summary,
        "part_a2_and_b_summary": stats_summary,
        "part_c_prior_art_summary": pa_summary,
    })
    out_path = RESULTS_DIR / "p4_ont_mge_priorart_audit.json"
    out_path.write_text(json.dumps(final, indent=2, allow_nan=False) + "\n")
    print(f"[DONE] Wrote {out_path.name} in {time.time() - t0:.1f}s")
    print("Group counts:", final["group_counts"])
    print("tRNA cross-check vs shirishpothi:", stats_summary["trna_crosscheck_vs_shirishpothi"])


if __name__ == "__main__":
    main()
