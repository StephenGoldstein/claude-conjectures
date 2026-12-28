#!/usr/bin/env python3
"""Expansion Pillar 5 audit for Conjecture #216:
Holmes & Duchene (2019) substitution-saturation diagnostics and 5-phylum
Orthornavirae constrained-topology AU tests on full-length Lineage 1 /
Supergroup025 A-B-C RdRps.

Tests whether deep phylogenetic placement of Lineage 1 / Supergroup025 (and
Anthropic's conditional "Significance if true" implication about eukaryote RNA
virus inheritance from an archaeal ancestor) is statistically identifiable from
RdRp sequences alone.

All external scratch files are resolved via scripts/_paths.py (C216_CACHE).
Outputs:
  - data/p5_5phylum_rdrp_alignment.faa
  - data/p5_au_topology_tests.tsv
  - results/p5_orthornavirae_saturation_audit.json
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import json
import math
import re
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from Bio import AlignIO, Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import spearmanr

from _paths import DATA_DIR, RESULTS_DIR, pillar_cache

NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
INTERPRO_PFAM = "https://www.ebi.ac.uk/interpro/api/entry/pfam/"
NCBI_DELAY = 0.45

RDRP_PFAMS = [
    "PF00680",  # RdRP_1 (Picornaviridae, Caliciviridae, Potyviridae, Coronaviridae)
    "PF00978",  # RdRP_2 (Togaviridae, Virgaviridae, Hepeviridae)
    "PF00998",  # RdRP_3 (Tombusviridae)
    "PF02123",  # RdRP_4 (Partiti, Picobirna, Amalga, Curvula, Toti, Chryso)
    "PF07925",  # RdRP_5 (Reovirales)
    "PF05919",  # Mitovir_RNA_pol (Mitoviridae, Narnaviridae, Botourmiaviridae)
    "PF00972",  # Flavi_NS5 (Flaviviridae)
    "PF00946",  # Mononeg_RNA_pol (Rhabdoviridae, Filoviridae, Paramyxoviridae)
    "PF04196",  # Bunya_RdRp (Peribunyaviridae)
    "PF00602",  # Flu_PB1 (Orthomyxoviridae)
    "PF06317",  # Arena_RNA_pol (Arenaviridae)
    "PF04197",  # Birna_RdRp_palm
    "PF05183",  # RdRP (additional viral RdRp HMM)
    "PF12426",  # DUF3674 (viral RdRp)
]
RT_PFAMS = [
    "PF00078",  # RVT_1
    "PF07727",  # RVT_2
]
ALL_PFAMS = RDRP_PFAMS + RT_PFAMS

# Curated, balanced 5-phylum Orthornavirae RefSeq RdRp panel (n=100)
# plus 4 RT outgroups (used ONLY in outgroup sensitivity panel).
# Tuple: (short_id, accession, phylum, family, subclade, is_polyprotein_hint)
CURATED_REFS: list[tuple[str, str, str, str, str, bool]] = [
    # --- Lenarviricota (n=19) ---
    ("Len_Levi_Qbeta_NP_046752", "NP_046752.1", "Lenarviricota", "Fiersviridae", "Leviviricetes", False),
    ("Len_Levi_MS2_YP_009640127", "YP_009640127.1", "Lenarviricota", "Fiersviridae", "Leviviricetes", False),
    ("Len_Levi_Gulm1_YP_013613608", "YP_013613608.1", "Lenarviricota", "Leviviricetes", "Leviviricetes", False),
    ("Len_Levi_Gulm2_YP_013613605", "YP_013613605.1", "Lenarviricota", "Leviviricetes", "Leviviricetes", False),
    ("Len_Levi_Gulm3_YP_013613602", "YP_013613602.1", "Lenarviricota", "Leviviricetes", "Leviviricetes", False),
    ("Len_Levi_Hamp1_YP_013613599", "YP_013613599.1", "Lenarviricota", "Leviviricetes", "Leviviricetes", False),
    ("Len_Narna_Sc20S_NP_660178", "NP_660178.1", "Lenarviricota", "Narnaviridae", "Euk_Lenar", False),
    ("Len_Narna_Lept_YP_009553325", "YP_009553325.1", "Lenarviricota", "Narnaviridae", "Euk_Lenar", False),
    ("Len_Narna_Blec1_YP_009553634", "YP_009553634.1", "Lenarviricota", "Narnaviridae", "Euk_Lenar", False),
    ("Len_Narna_Blec2_YP_009552755", "YP_009552755.1", "Lenarviricota", "Narnaviridae", "Euk_Lenar", False),
    ("Len_Narna_Diat_YP_009552796", "YP_009552796.1", "Lenarviricota", "Narnaviridae", "Euk_Lenar", False),
    ("Len_Mito_BdMV_YP_010800717", "YP_010800717.1", "Lenarviricota", "Mitoviridae", "Euk_Lenar", False),
    ("Len_Mito_FaMV_YP_010800715", "YP_010800715.1", "Lenarviricota", "Mitoviridae", "Euk_Lenar", False),
    ("Len_Mito_FvMV_YP_010800714", "YP_010800714.1", "Lenarviricota", "Mitoviridae", "Euk_Lenar", False),
    ("Len_Mito_DrMV_YP_010800592", "YP_010800592.1", "Lenarviricota", "Mitoviridae", "Euk_Lenar", False),
    ("Len_Botour_EnOL_YP_010805673", "YP_010805673.1", "Lenarviricota", "Botourmiaviridae", "Euk_Lenar", False),
    ("Len_Botour_Bc19_YP_010805643", "YP_010805643.1", "Lenarviricota", "Botourmiaviridae", "Euk_Lenar", False),
    ("Len_Botour_Bc18_YP_010805642", "YP_010805642.1", "Lenarviricota", "Botourmiaviridae", "Euk_Lenar", False),
    ("Len_Botour_HoOL_YP_010805279", "YP_010805279.1", "Lenarviricota", "Botourmiaviridae", "Euk_Lenar", False),
    # --- Pisuviricota (n=26: 14 Durnavirales + 12 Pisoniviricetes/Stelpaviricetes) ---
    ("Pis_Durna_AlphaP_YP_009665969", "YP_009665969.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_AlphaP_YP_009508058", "YP_009508058.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_BetaP_YP_009665970", "YP_009665970.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_GammaP_YP_009665972", "YP_009665972.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_DeltaP_YP_009665971", "YP_009665971.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_Cryspo_YP_009508065", "YP_009508065.1", "Pisuviricota", "Partitiviridae", "Durnavirales", False),
    ("Pis_Durna_PicoB1_YP_009351841", "YP_009351841.1", "Pisuviricota", "Picobirnaviridae", "Durnavirales", False),
    ("Pis_Durna_PicoB2_YP_009361996", "YP_009361996.1", "Pisuviricota", "Picobirnaviridae", "Durnavirales", False),
    ("Pis_Durna_PicoB3_YP_009551574", "YP_009551574.1", "Pisuviricota", "Picobirnaviridae", "Durnavirales", False),
    ("Pis_Durna_Amalg1_YP_009388304", "YP_009388304.1", "Pisuviricota", "Amalgaviridae", "Durnavirales", True),
    ("Pis_Durna_Amalg2_YP_010790416", "YP_010790416.1", "Pisuviricota", "Amalgaviridae", "Durnavirales", True),
    ("Pis_Durna_Curvu1_YP_010840165", "YP_010840165.1", "Pisuviricota", "Curvulaviridae", "Durnavirales", False),
    ("Pis_Durna_Curvu2_YP_010840156", "YP_010840156.1", "Pisuviricota", "Curvulaviridae", "Durnavirales", False),
    ("Pis_Durna_Curvu3_YP_009273017", "YP_009273017.1", "Pisuviricota", "Curvulaviridae", "Durnavirales", False),
    ("Pis_Picor_Polio_NP_740478", "NP_740478.2", "Pisuviricota", "Picornaviridae", "NonDurna_Pisu", False),
    ("Pis_Picor_EMCV_NP_740411", "NP_740411.1", "Pisuviricota", "Picornaviridae", "NonDurna_Pisu", False),
    ("Pis_Picor_HAV_NP_740559", "NP_740559.1", "Pisuviricota", "Picornaviridae", "NonDurna_Pisu", False),
    ("Pis_Coron_SC2_YP_009725307", "YP_009725307.1", "Pisuviricota", "Coronaviridae", "NonDurna_Pisu", False),
    ("Pis_Coron_MHV_YP_009915683", "YP_009915683.1", "Pisuviricota", "Coronaviridae", "NonDurna_Pisu", False),
    ("Pis_Coron_MERS_YP_009944302", "YP_009944302.1", "Pisuviricota", "Coronaviridae", "NonDurna_Pisu", True),
    ("Pis_Poty_TEV_NP_734205", "NP_734205.1", "Pisuviricota", "Potyviridae", "NonDurna_Pisu", False),
    ("Pis_Poty_PVY_NP_734249", "NP_734249.1", "Pisuviricota", "Potyviridae", "NonDurna_Pisu", False),
    ("Pis_Poty_AshMV_YP_010809067", "YP_010809067.1", "Pisuviricota", "Potyviridae", "NonDurna_Pisu", False),
    ("Pis_Calic_NoroGI_YP_009700102", "YP_009700102.2", "Pisuviricota", "Caliciviridae", "NonDurna_Pisu", True),
    ("Pis_Calic_Cowd_NP_051035", "NP_051035.1", "Pisuviricota", "Caliciviridae", "NonDurna_Pisu", True),
    ("Pis_Calic_ChikC_YP_010790303", "YP_010790303.1", "Pisuviricota", "Caliciviridae", "NonDurna_Pisu", True),
    # --- Kitrinoviricota (n=18) ---
    ("Kit_Flavi_YFV_NP_776009", "NP_776009.1", "Kitrinoviricota", "Flaviviridae", "Kitrinoviricota", False),
    ("Kit_Flavi_DENV2_NP_739590", "NP_739590.2", "Kitrinoviricota", "Flaviviridae", "Kitrinoviricota", False),
    ("Kit_Flavi_HCV_YP_009506357", "YP_009506357.1", "Kitrinoviricota", "Flaviviridae", "Kitrinoviricota", True),
    ("Kit_Flavi_BVDV_NP_040937", "NP_040937.1", "Kitrinoviricota", "Flaviviridae", "Kitrinoviricota", True),
    ("Kit_Toga_SINV_NP_740669", "NP_740669.1", "Kitrinoviricota", "Togaviridae", "Kitrinoviricota", False),
    ("Kit_Toga_CHIKV_NP_690588", "NP_690588.1", "Kitrinoviricota", "Togaviridae", "Kitrinoviricota", True),
    ("Kit_Toga_Rub_YP_010809075", "YP_010809075.1", "Kitrinoviricota", "Togaviridae", "Kitrinoviricota", True),
    ("Kit_Virga_TMV_NP_597746", "NP_597746.1", "Kitrinoviricota", "Virgaviridae", "Kitrinoviricota", True),
    ("Kit_Virga_TSAMV_YP_009254747", "YP_009254747.1", "Kitrinoviricota", "Virgaviridae", "Kitrinoviricota", True),
    ("Kit_Virga_CPSBV_YP_009220366", "YP_009220366.1", "Kitrinoviricota", "Virgaviridae", "Kitrinoviricota", True),
    ("Kit_Virga_DrakA_YP_009665974", "YP_009665974.1", "Kitrinoviricota", "Virgaviridae", "Kitrinoviricota", True),
    ("Kit_Tombus_TBSV_NP_062897", "NP_062897.1", "Kitrinoviricota", "Tombusviridae", "Kitrinoviricota", False),
    ("Kit_Tombus_TCV_NP_620720", "NP_620720.3", "Kitrinoviricota", "Tombusviridae", "Kitrinoviricota", False),
    ("Kit_Tombus_CarMV_YP_009032645", "YP_009032645.1", "Kitrinoviricota", "Tombusviridae", "Kitrinoviricota", False),
    ("Kit_Tombus_EldAV_YP_010797628", "YP_010797628.1", "Kitrinoviricota", "Tombusviridae", "Kitrinoviricota", False),
    ("Kit_Hepe_HEV_YP_010799225", "YP_010799225.1", "Kitrinoviricota", "Hepeviridae", "Kitrinoviricota", True),
    ("Kit_Hepe_Roca_YP_010799312", "YP_010799312.1", "Kitrinoviricota", "Hepeviridae", "Kitrinoviricota", True),
    ("Kit_Hepe_AvHEV_YP_009001465", "YP_009001465.1", "Kitrinoviricota", "Hepeviridae", "Kitrinoviricota", True),
    # --- Duplornaviricota (n=19) ---
    ("Dup_Cysto_phi6_NP_620346", "NP_620346.1", "Duplornaviricota", "Cystoviridae", "Cystoviridae", False),
    ("Dup_Cysto_phi8_NP_524561", "NP_524561.1", "Duplornaviricota", "Cystoviridae", "Cystoviridae", False),
    ("Dup_Cysto_phi12_NP_690823", "NP_690823.1", "Duplornaviricota", "Cystoviridae", "Cystoviridae", False),
    ("Dup_Cysto_phi13_NP_690817", "NP_690817.1", "Duplornaviricota", "Cystoviridae", "Cystoviridae", False),
    ("Dup_Cysto_phi2954_YP_002600763", "YP_002600763.2", "Duplornaviricota", "Cystoviridae", "Cystoviridae", False),
    ("Dup_Toti_ScVLA_NP_620495", "NP_620495.1", "Duplornaviricota", "Totiviridae", "Euk_Duplo", False),
    ("Dup_Toti_ToCam_YP_013029273", "YP_013029273.1", "Duplornaviricota", "Totiviridae", "Euk_Duplo", False),
    ("Dup_Toti_ChTV_YP_013029271", "YP_013029271.1", "Duplornaviricota", "Totiviridae", "Euk_Duplo", False),
    ("Dup_Toti_PvTV_YP_013609990", "YP_013609990.1", "Duplornaviricota", "Totiviridae", "Euk_Duplo", False),
    ("Dup_Toti_MsMV_YP_013025465", "YP_013025465.1", "Duplornaviricota", "Totiviridae", "Euk_Duplo", False),
    ("Dup_Reo_MRV3_YP_010839451", "YP_010839451.1", "Duplornaviricota", "Reovirales", "Euk_Duplo", True),
    ("Dup_Reo_RotaA_YP_002302227", "YP_002302227.1", "Duplornaviricota", "Reovirales", "Euk_Duplo", True),
    ("Dup_Reo_RotaL_YP_013607744", "YP_013607744.1", "Duplornaviricota", "Reovirales", "Euk_Duplo", True),
    ("Dup_Reo_RotaK_YP_013607590", "YP_013607590.1", "Duplornaviricota", "Reovirales", "Euk_Duplo", True),
    ("Dup_Reo_RotaI_YP_009130674", "YP_009130674.1", "Duplornaviricota", "Reovirales", "Euk_Duplo", True),
    ("Dup_Chry_BdCV_YP_010839423", "YP_010839423.1", "Duplornaviricota", "Chrysoviridae", "Euk_Duplo", True),
    ("Dup_Chry_SalV_YP_010840145", "YP_010840145.1", "Duplornaviricota", "Chrysoviridae", "Euk_Duplo", True),
    ("Dup_Chry_CcCV_YP_010088084", "YP_010088084.1", "Duplornaviricota", "Chrysoviridae", "Euk_Duplo", True),
    ("Dup_Chry_NpCV_YP_010088052", "YP_010088052.1", "Duplornaviricota", "Chrysoviridae", "Euk_Duplo", True),
    # --- Negarnaviricota (n=18) ---
    ("Neg_Ortho_FluA_YP_009118628", "YP_009118628.1", "Negarnaviricota", "Orthomyxoviridae", "Negarnaviricota", False),
    ("Neg_Ortho_FluB_NP_056657", "NP_056657.1", "Negarnaviricota", "Orthomyxoviridae", "Negarnaviricota", False),
    ("Neg_Ortho_Thogo_YP_145794", "YP_145794.1", "Negarnaviricota", "Orthomyxoviridae", "Negarnaviricota", False),
    ("Neg_Ortho_ISAV_YP_145804", "YP_145804.1", "Negarnaviricota", "Orthomyxoviridae", "Negarnaviricota", False),
    ("Neg_Rhab_VSV_NP_041716", "NP_041716.1", "Negarnaviricota", "Rhabdoviridae", "Negarnaviricota", True),
    ("Neg_Rhab_RABV_NP_056797", "NP_056797.1", "Negarnaviricota", "Rhabdoviridae", "Negarnaviricota", True),
    ("Neg_Rhab_IHNV_NP_042681", "NP_042681.1", "Negarnaviricota", "Rhabdoviridae", "Negarnaviricota", True),
    ("Neg_Rhab_SYNV_NP_042286", "NP_042286.1", "Negarnaviricota", "Rhabdoviridae", "Negarnaviricota", True),
    ("Neg_Filo_EBOV_NP_066251", "NP_066251.1", "Negarnaviricota", "Filoviridae", "Negarnaviricota", True),
    ("Neg_Filo_MARV_YP_001531159", "YP_001531159.2", "Negarnaviricota", "Filoviridae", "Negarnaviricota", True),
    ("Neg_Filo_LLOV_YP_004928143", "YP_004928143.1", "Negarnaviricota", "Filoviridae", "Negarnaviricota", True),
    ("Neg_Param_MeV_NP_056924", "NP_056924.1", "Negarnaviricota", "Paramyxoviridae", "Negarnaviricota", True),
    ("Neg_Param_NiV_NP_112028", "NP_112028.1", "Negarnaviricota", "Paramyxoviridae", "Negarnaviricota", True),
    ("Neg_Param_SeV_NP_056879", "NP_056879.1", "Negarnaviricota", "Paramyxoviridae", "Negarnaviricota", True),
    ("Neg_Perib_LACV_NP_671968", "NP_671968.1", "Negarnaviricota", "Peribunyaviridae", "Negarnaviricota", True),
    ("Neg_Perib_NORV_YP_010839645", "YP_010839645.1", "Negarnaviricota", "Peribunyaviridae", "Negarnaviricota", True),
    ("Neg_Arena_LASV_NP_694872", "NP_694872.1", "Negarnaviricota", "Arenaviridae", "Negarnaviricota", True),
    ("Neg_Arena_LCMV_NP_694845", "NP_694845.1", "Negarnaviricota", "Arenaviridae", "Negarnaviricota", True),
]

RT_OUTGROUPS: list[tuple[str, str, str, str, str, bool]] = [
    ("RT_G2I_LtrA_WP_011835237", "WP_011835237.1", "RT_Outgroup", "GroupII_Intron", "RT_Outgroup", False),
    ("RT_HIV1_NP_705927", "NP_705927.1", "RT_Outgroup", "Retroviridae", "RT_Outgroup", True),
    ("RT_TERT_Hs_NP_937983", "NP_937983.2", "RT_Outgroup", "Telomerase", "RT_Outgroup", True),
    ("RT_Retron_Bact_WP_065762841", "WP_065762841.1", "RT_Outgroup", "Retron", "RT_Outgroup", False),
]

PHYLA = ["Lenarviricota", "Pisuviricota", "Kitrinoviricota", "Duplornaviricota", "Negarnaviricota"]
HOLMES_DUCHENE_MEAN_ID = 0.077
UNIFORM_RANDOM_ID = 0.05
WOLF_RT_RDRP_CEILING = 5.0


def run_cmd(cmd: list[str], stdout_path: Path | None = None, stderr_path: Path | None = None) -> subprocess.CompletedProcess:
    if stdout_path is not None:
        with stdout_path.open("w") as out_f, (stderr_path.open("w") if stderr_path else open("/dev/null", "w")) as err_f:
            res = subprocess.run(cmd, stdout=out_f, stderr=err_f, check=True, text=True)
        return res
    return subprocess.run(cmd, check=True, capture_output=True, text=True)


def ensure_pfam_hmms(pfam_dir: Path) -> Path:
    pfam_dir.mkdir(parents=True, exist_ok=True)
    for pf in ALL_PFAMS:
        out = pfam_dir / f"{pf}.hmm"
        if not out.exists() or out.stat().st_size < 100:
            url = f"{INTERPRO_PFAM}{pf}/?annotation=hmm"
            with urllib.request.urlopen(url, timeout=30) as r:
                out.write_bytes(gzip.decompress(r.read()))
            time.sleep(0.15)
    combined = pfam_dir / "all_rdrp_rt.hmm"
    if not combined.exists() or combined.stat().st_size < 1000:
        with combined.open("wb") as w:
            for pf in ALL_PFAMS:
                w.write((pfam_dir / f"{pf}.hmm").read_bytes())
    return combined


def fetch_ncbi_proteins(entries: list[tuple[str, str, str, str, str, bool]], raw_fa: Path, meta_json: Path) -> None:
    if raw_fa.exists() and meta_json.exists() and raw_fa.stat().st_size > 1000:
        recs = list(SeqIO.parse(raw_fa, "fasta"))
        if len(recs) == len(entries):
            return
    accs = [e[1] for e in entries]
    seqs: dict[str, str] = {}
    meta: dict[str, dict[str, Any]] = {}
    for i in range(0, len(accs), 40):
        chunk = accs[i:i + 40]
        params = urllib.parse.urlencode({"db": "protein", "id": ",".join(chunk), "rettype": "fasta", "retmode": "text"})
        with urllib.request.urlopen(f"{NCBI_BASE}efetch.fcgi?{params}", timeout=60) as r:
            text = r.read().decode("utf-8")
        time.sleep(NCBI_DELAY)
        cur_id = None
        buf: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                if cur_id:
                    seqs[cur_id] = "".join(buf).upper()
                cur_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur_id:
            seqs[cur_id] = "".join(buf).upper()

        params = urllib.parse.urlencode({"db": "protein", "id": ",".join(chunk), "retmode": "json"})
        with urllib.request.urlopen(f"{NCBI_BASE}esummary.fcgi?{params}", timeout=60) as r:
            d = json.load(r)["result"]
        time.sleep(NCBI_DELAY)
        for uid in d.get("uids", []):
            rec = d[uid]
            av = rec.get("accessionversion", "")
            meta[av] = {
                "accession": av,
                "organism": rec.get("organism", ""),
                "title": rec.get("title", ""),
                "taxid": rec.get("taxid", 0),
                "full_len_aa": rec.get("slen", 0),
            }

    out_recs: list[SeqRecord] = []
    full_meta: dict[str, dict[str, Any]] = {}
    for sid, acc, phylum, family, subclade, is_poly in entries:
        seq = seqs.get(acc)
        if not seq:
            raise RuntimeError(f"Failed to fetch {acc} ({sid}) from NCBI")
        # Strip terminal stop or ambiguous symbols into X if non-standard
        seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", seq.replace("*", ""))
        out_recs.append(SeqRecord(Seq(seq), id=sid, description=f"{acc}|{phylum}|{family}"))
        info = dict(meta.get(acc, {}))
        info.update({
            "short_id": sid,
            "accession": acc,
            "phylum": phylum,
            "family": family,
            "subclade": subclade,
            "polyprotein_hint": is_poly,
            "fetched_len_aa": len(seq),
        })
        full_meta[sid] = info

    SeqIO.write(out_recs, raw_fa, "fasta")
    meta_json.write_text(json.dumps(full_meta, indent=2))


def parse_domtbl(path: Path) -> dict[str, list[dict[str, Any]]]:
    hits: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with path.open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split()
            qname = c[0]
            hmm_name = c[3]
            hmm_acc = c[4].split(".")[0]
            i_evalue = float(c[12])
            dom_score = float(c[13])
            env_from = int(c[19])
            env_to = int(c[20])
            hits[qname].append({
                "hmm_name": hmm_name,
                "hmm_acc": hmm_acc,
                "i_evalue": i_evalue,
                "dom_score": dom_score,
                "env_from": env_from,
                "env_to": env_to,
                "dom_len": env_to - env_from + 1,
            })
    return hits


def find_canonical_neg_motif_c(sid: str, seq: str) -> int:
    """Locate 0-based start of canonical catalytic Motif C triad in giant
    multi-domain Negarnaviricota L proteins (PF00946 Mononegavirales,
    PF04196 Peribunyaviridae, PF06317 Arenaviridae) so trimming isolates
    the ~480-aa RdRp palm/fingers/thumb core and strips PRNTase/MTase/endo."""
    if any(sid.startswith(p) for p in ("Neg_Rhab_", "Neg_Filo_", "Neg_Param_")):
        hits = [m.start() + 1 for m in re.finditer(r"QGDN[QE]", seq) if 500 <= m.start() <= 1000]
        if not hits:
            hits = [m.start() for m in re.finditer(r"GDN", seq) if 500 <= m.start() <= 1000]
        if not hits:
            raise RuntimeError(f"Canonical GDN not found in {sid}")
        return hits[0]
    if sid.startswith("Neg_Perib_"):
        hits = [
            m.start() for m in re.finditer(r"SDD", seq)
            if 950 <= m.start() <= 1400 and "QG" in seq[max(0, m.start() - 60):m.start()]
        ]
        if not hits:
            raise RuntimeError(f"Canonical SDD not found in {sid}")
        return hits[0]
    if sid.startswith("Neg_Arena_"):
        hits = [m.start() for m in re.finditer(r"SDD", seq) if 1150 <= m.start() <= 1500]
        if not hits:
            raise RuntimeError(f"Canonical SDD not found in {sid}")
        return hits[0]
    raise ValueError(f"Unexpected giant Negarnaviricota ID: {sid}")


def merge_and_trim_domains(
    raw_fa: Path,
    meta_json: Path,
    combined_hmm: Path,
    domtbl_path: Path,
    trimmed_fa: Path,
    trim_report_json: Path,
    is_rt: bool = False,
) -> list[dict[str, Any]]:
    run_cmd([
        "hmmsearch", "--cpu", "4", "--noali",
        "-E", "1e-2", "--domE", "1e-2",
        "--domtblout", str(domtbl_path),
        str(combined_hmm), str(raw_fa),
    ], stdout_path=domtbl_path.with_suffix(".stdout"))

    dom_hits = parse_domtbl(domtbl_path)
    meta = json.loads(meta_json.read_text())
    allowed_pfams = set(RT_PFAMS) if is_rt else set(RDRP_PFAMS)

    trimmed_recs: list[SeqRecord] = []
    report: list[dict[str, Any]] = []

    for rec in SeqIO.parse(raw_fa, "fasta"):
        seq = str(rec.seq)
        L = len(seq)
        m = meta[rec.id]
        cand = [h for h in dom_hits.get(rec.id, []) if h["hmm_acc"] in allowed_pfams]
        chosen_hmm = None
        start, end = 1, L
        trimmed_flag = False
        trim_strategy = "full_length"
        if cand:
            by_hmm: dict[str, list[dict[str, Any]]] = defaultdict(list)
            for h in cand:
                by_hmm[h["hmm_acc"]].append(h)
            best_acc = max(by_hmm, key=lambda a: sum(x["dom_score"] for x in by_hmm[a]))
            hs = sorted(by_hmm[best_acc], key=lambda x: x["env_from"])
            best_single = max(hs, key=lambda x: x["dom_score"])
            env_s, env_e = best_single["env_from"], best_single["env_to"]
            for h in hs:
                if h["env_from"] <= env_e + 250 and h["env_to"] >= env_s - 250:
                    env_s = min(env_s, h["env_from"])
                    env_e = max(env_e, h["env_to"])
            span = env_e - env_s + 1
            chosen_hmm = f"{best_single['hmm_acc']}:{best_single['hmm_name']}(E={best_single['i_evalue']:.1e})"
            if is_rt:
                pad = 80 if span < 350 else 50
                if L > span + 120:
                    start = max(1, env_s - pad)
                    end = min(L, env_e + pad)
                    trimmed_flag = True
                    trim_strategy = "pfam_rt_envelope"
            elif (not is_rt) and rec.id.startswith("Neg_") and not rec.id.startswith("Neg_Ortho_"):
                # Isolate the ~480-aa RdRp palm/fingers/thumb core inside giant L-proteins
                # (PF00946 includes PRNTase/capping; PF04196/PF06317 include N/C flanks).
                cpos = find_canonical_neg_motif_c(rec.id, seq)
                start = max(1, cpos - 335 + 1)
                end = min(L, cpos + 145)
                trimmed_flag = True
                trim_strategy = "neg_L_palm_core_motifC_anchored"
            elif m["polyprotein_hint"] or L > 850:
                if span >= 750:
                    pad = 30
                elif span >= 450:
                    pad = 80
                else:
                    pad = 130
                new_s = max(1, env_s - pad)
                new_e = min(L, env_e + pad)
                if (new_e - new_s + 1) < L - 80:
                    start, end = new_s, new_e
                    trimmed_flag = True
                    trim_strategy = "pfam_rdrp_envelope"
        sub = seq[start - 1:end]
        motifs_found = sorted(set(re.findall(r"(?:GDD|SDD|GDN|IDD|ADD|VDD|YDD|MDD|QDD|NDD|HDD)", sub)))
        trimmed_recs.append(SeqRecord(Seq(sub), id=rec.id, description=f"{m['accession']}|{m['phylum']}|{m['family']}|{start}-{end}"))
        report.append({
            "short_id": rec.id,
            "accession": m["accession"],
            "phylum": m["phylum"],
            "family": m["family"],
            "subclade": m["subclade"],
            "organism": m.get("organism", ""),
            "full_len_aa": L,
            "trimmed": trimmed_flag,
            "trim_strategy": trim_strategy,
            "trim_start": start,
            "trim_end": end,
            "trimmed_len_aa": len(sub),
            "best_pfam": chosen_hmm,
            "catalytic_triads_found": motifs_found,
        })

    SeqIO.write(trimmed_recs, trimmed_fa, "fasta")
    trim_report_json.write_text(json.dumps(report, indent=2))
    return report


SG025_TRACKED_A3M_REPS: list[tuple[str, str, str]] = [
    ("SG025_C006_SRR11829261_46392", "LP_SG025_Clstr006|SRR11829261_k141_46392", "SG025_Clstr006"),
    ("SG025_C006_SRR7007033_103160", "LP_SG025_Clstr006|SRR7007033_k141_103160", "SG025_Clstr006"),
    ("SG025_C099_SRR11828994_13510", "LP_SG025_Clstr099|SRR11828994_k141_13510", "SG025_Clstr099"),
    ("SG025_C522_SRR11241198_1972", "LP_SG025_Clstr522|SRR11241198_k141_1972", "SG025_Clstr522"),
]


def load_focal_l1_sg025_unaligned() -> tuple[list[SeqRecord], dict[str, dict[str, Any]]]:
    """Load 16 non-redundant unspliced full-length Lineage 1 RdRps (14 L1a + 2 L1b,
    499-563 aa, dropping only 99.68%-identical duplicate SRR26215707_122929) from
    tracked data/p6_lineage1_complete_orfs.faa, plus 4 diverse full-length
    Supergroup025 A-B-C sister RdRps (2 Clstr006, 1 Clstr099, 1 Clstr522; 523-559 aa)
    from tracked data/custom_msas/l1_22760_rdrp_custom.a3m."""
    p6_fa = DATA_DIR / "p6_lineage1_complete_orfs.faa"
    a3m_fa = DATA_DIR / "custom_msas" / "l1_22760_rdrp_custom.a3m"
    recs: list[SeqRecord] = []
    meta: dict[str, dict[str, Any]] = {}

    for rec in SeqIO.parse(p6_fa, "fasta"):
        if not rec.id.startswith("L1_RDRP_FULL|"):
            continue
        contig = rec.id.split("|", 1)[1]
        if contig == "SRR26215707_122929":
            continue  # 99.68% identical to SRR26215706_57778
        m_sub = re.search(r"subclade=(L1[ab])", rec.description)
        sub = m_sub.group(1) if m_sub else "L1"
        sid = f"L1_{sub}_{contig}"
        seq = str(rec.seq).replace("-", "").upper()
        if len(seq) < 490:
            raise RuntimeError(f"Unexpected short L1 RdRp {sid}: {len(seq)} aa")
        recs.append(SeqRecord(Seq(seq), id=sid, description=f"Lineage_1|{sub}"))
        meta[sid] = {
            "short_id": sid,
            "accession": contig,
            "phylum": "Lineage_1",
            "family": "Supergroup025",
            "subclade": sub,
            "source_file": "data/p6_lineage1_complete_orfs.faa",
            "organism": f"Sediment RNA virus Lineage 1 ({sub})",
            "trimmed_len_aa": len(seq),
        }

    if len(recs) != 16:
        raise RuntimeError(f"Expected 16 non-redundant full-length L1 RdRps, got {len(recs)}")

    a3m_all = list(SeqIO.parse(a3m_fa, "fasta"))
    for sid, pref, sub in SG025_TRACKED_A3M_REPS:
        matches = [r for r in a3m_all if r.id.startswith(pref)]
        if not matches:
            raise RuntimeError(f"Tracked SG025 sequence {pref} not found in {a3m_fa}")
        seq = re.sub(r"[-.]", "", str(matches[0].seq)).upper()
        recs.append(SeqRecord(Seq(seq), id=sid, description=f"Supergroup025|{sub}"))
        meta[sid] = {
            "short_id": sid,
            "accession": matches[0].id,
            "phylum": "Lineage_1",
            "family": "Supergroup025",
            "subclade": sub,
            "source_file": "data/custom_msas/l1_22760_rdrp_custom.a3m",
            "organism": f"LucaProt Supergroup025 A-B-C ({sub})",
            "trimmed_len_aa": len(seq),
        }

    return recs, meta


def build_mafft_alignment(
    input_fa: Path,
    out_fa: Path,
    mode: str = "ginsi_ep0123",
    threads: int = 8,
    add_to_aln: Path | None = None,
) -> None:
    if out_fa.exists() and out_fa.stat().st_size > 1000:
        return
    det_threads = ["--thread", str(threads), "--threadtb", str(threads), "--threadit", "0"]
    if add_to_aln is not None:
        cmd = [
            "mafft", "--localpair", "--ep", "0.123", "--maxiterate", "1000",
            *det_threads, "--add", str(input_fa), str(add_to_aln),
        ]
    elif mode == "ginsi_ep0123":
        cmd = ["mafft", "--globalpair", "--ep", "0.123", "--maxiterate", "1000", *det_threads, str(input_fa)]
    elif mode == "linsi_ep0123":
        cmd = ["mafft", "--localpair", "--ep", "0.123", "--maxiterate", "1000", *det_threads, str(input_fa)]
    elif mode == "linsi":
        cmd = ["mafft", "--localpair", "--maxiterate", "1000", *det_threads, str(input_fa)]
    elif mode == "einsi":
        cmd = ["mafft", "--ep", "0", "--genafpair", "--maxiterate", "1000", *det_threads, str(input_fa)]
    elif mode == "auto":
        cmd = ["mafft", "--auto", *det_threads, str(input_fa)]
    else:
        raise ValueError(f"Unknown mafft mode: {mode}")
    run_cmd(cmd, stdout_path=out_fa, stderr_path=out_fa.with_suffix(".mafft.log"))


def trim_alignment_by_occupancy(in_aln: Path, out_aln: Path, min_occ: float) -> tuple[int, int]:
    aln = AlignIO.read(in_aln, "fasta")
    n_seq = len(aln)
    n_col = aln.get_alignment_length()
    keep_cols = []
    arr = np.array([list(str(r.seq).upper()) for r in aln])
    non_gap_frac = np.mean((arr != "-") & (arr != "X"), axis=0)
    keep_idx = np.where(non_gap_frac >= min_occ)[0]
    out_recs = [
        SeqRecord(Seq("".join(arr[i, keep_idx])), id=aln[i].id, description="")
        for i in range(n_seq)
    ]
    SeqIO.write(out_recs, out_aln, "fasta")
    return n_col, len(keep_idx)


def empirical_random_identity(arr: np.ndarray) -> float:
    aa_set = list("ACDEFGHIKLMNPQRSTVWY")
    flat = arr.ravel()
    valid = flat[np.isin(flat, aa_set)]
    if valid.size == 0:
        return 0.05
    counts = np.array([np.sum(valid == a) for a in aa_set], dtype=float)
    freqs = counts / counts.sum()
    return float(np.sum(freqs * freqs))


def pairwise_identity_matrix(arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (id_shared_nongap, id_all_cols) symmetric matrices with NaN diagonal."""
    n_seq, n_col = arr.shape
    valid_aa = (arr != "-") & (arr != "X") & (arr != ".")
    id_shared = np.full((n_seq, n_seq), np.nan, dtype=float)
    id_total = np.full((n_seq, n_seq), np.nan, dtype=float)
    # Encode characters as uint8 codes for fast vectorized comparison
    codes = np.frombuffer(arr.astype("S1").tobytes(), dtype=np.uint8).reshape(n_seq, n_col)
    for i in range(n_seq):
        vi = valid_aa[i]
        ci = codes[i]
        both = vi & valid_aa[i + 1:]
        same = (ci == codes[i + 1:]) & both
        denom = both.sum(axis=1)
        matches = same.sum(axis=1)
        vals = np.where(denom > 0, matches / np.maximum(denom, 1), np.nan)
        tvals = matches / float(n_col)
        id_shared[i, i + 1:] = vals
        id_shared[i + 1:, i] = vals
        id_total[i, i + 1:] = tvals
        id_total[i + 1:, i] = tvals
    return id_shared, id_total


def stats_summary(vals: np.ndarray) -> dict[str, Any]:
    v = vals[np.isfinite(vals)]
    if v.size == 0:
        return {"n": 0}
    return {
        "n": int(v.size),
        "mean": round(float(np.mean(v)), 5),
        "median": round(float(np.median(v)), 5),
        "std": round(float(np.std(v, ddof=1)) if v.size > 1 else 0.0, 5),
        "min": round(float(np.min(v)), 5),
        "q25": round(float(np.percentile(v, 25)), 5),
        "q75": round(float(np.percentile(v, 75)), 5),
        "max": round(float(np.max(v)), 5),
    }


def check_motif_alignment(aln_path: Path, taxon_group: dict[str, str]) -> dict[str, Any]:
    """Scan aligned columns for conserved catalytic Motif C ([G/S/A][D][D/N]),
    upstream Motif B (SG...T), and Motif A (D...D/S/K)."""
    aln = AlignIO.read(aln_path, "fasta")
    names = [r.id for r in aln]
    seqs = [str(r.seq).upper() for r in aln]
    n_seq, n_col = len(seqs), aln.get_alignment_length()

    c_aligned_triples = ("GDD", "SDD", "GDN", "IDD", "ADD", "CDD", "VDD", "YDD", "MDD")
    best_c_col = -1
    best_c_hits = -1
    best_c_by_group: dict[str, int] = {}
    for j in range(n_col - 2):
        hits = 0
        grp_hits: Counter[str] = Counter()
        for i, s in enumerate(seqs):
            tri = s[j:j + 3]
            if tri in c_aligned_triples:
                hits += 1
                grp_hits[taxon_group[names[i]]] += 1
        if hits > best_c_hits:
            best_c_hits = hits
            best_c_col = j
            best_c_by_group = dict(grp_hits)

    # Check exact Motif C residue triple distribution at best_c_col (with ungapped check)
    c_triples: Counter[str] = Counter()
    c_by_phylum_total: Counter[str] = Counter()
    c_l1_triples: Counter[str] = Counter()
    for i, s in enumerate(seqs):
        g = taxon_group[names[i]]
        c_by_phylum_total[g] += 1
        tri = s[best_c_col:best_c_col + 3] if best_c_col >= 0 else ""
        if g == "Lineage_1":
            c_l1_triples[tri] += 1
        c_triples[tri] += 1

    # Also check how many taxa carry canonical triad within +/- 5 cols of best_c_col
    c_within_5 = 0
    c_within_5_by_group: Counter[str] = Counter()
    if best_c_col >= 0:
        for i, s in enumerate(seqs):
            win = s[max(0, best_c_col - 5):min(n_col, best_c_col + 8)]
            if any(t in win for t in c_aligned_triples):
                c_within_5 += 1
                c_within_5_by_group[taxon_group[names[i]]] += 1

    # Scan for conserved Motif B catalytic Glycine (SG/MG/GG/TG/QG/CG/AG across all 5 phyla)
    best_b_col = -1
    best_b_hits = -1
    best_b_by_group: dict[str, int] = {}
    best_b_sg_hits = 0
    best_b_sg_by_group: dict[str, int] = {}
    if best_c_col > 10:
        for j in range(max(0, best_c_col - 400), best_c_col - 5):
            hits = 0
            sg_hits = 0
            grp_hits: Counter[str] = Counter()
            grp_sg: Counter[str] = Counter()
            for i, s in enumerate(seqs):
                if s[j + 1] == "G":
                    hits += 1
                    grp_hits[taxon_group[names[i]]] += 1
                    if s[j:j + 2] == "SG":
                        sg_hits += 1
                        grp_sg[taxon_group[names[i]]] += 1
            if hits > best_b_hits:
                best_b_hits = hits
                best_b_col = j
                best_b_by_group = dict(grp_hits)
                best_b_sg_hits = sg_hits
                best_b_sg_by_group = dict(grp_sg)

    b_within_3 = 0
    if best_b_col >= 0:
        for s in seqs:
            if "G" in s[max(0, best_b_col - 2):min(n_col, best_b_col + 5)]:
                b_within_3 += 1

    # Scan for conserved D at Motif A (single most D-enriched col upstream of Motif B)
    best_a_col = -1
    best_a_hits = -1
    best_a_by_group: dict[str, int] = {}
    if best_c_col > 20:
        for j in range(max(0, best_c_col - 500), best_b_col if best_b_col > 0 else best_c_col - 15):
            hits = 0
            grp_hits: Counter[str] = Counter()
            for i, s in enumerate(seqs):
                if s[j] == "D":
                    hits += 1
                    grp_hits[taxon_group[names[i]]] += 1
            if hits > best_a_hits:
                best_a_hits = hits
                best_a_col = j
                best_a_by_group = dict(grp_hits)

    return {
        "n_seq": n_seq,
        "n_col": n_col,
        "motif_C_best_col_1idx": best_c_col + 1 if best_c_col >= 0 else None,
        "motif_C_exact_hits": best_c_hits,
        "motif_C_exact_pct": round(100.0 * best_c_hits / n_seq, 2),
        "motif_C_hits_by_group": best_c_by_group,
        "group_totals": dict(c_by_phylum_total),
        "motif_C_l1_triples": dict(c_l1_triples),
        "motif_C_within_5cols_hits": c_within_5,
        "motif_C_within_5cols_by_group": dict(c_within_5_by_group),
        "motif_B_G_best_col_1idx": best_b_col + 2 if best_b_col >= 0 else None,
        "motif_B_G_exact_hits": best_b_hits,
        "motif_B_G_exact_pct": round(100.0 * best_b_hits / n_seq, 2),
        "motif_B_G_within_3cols_hits": b_within_3,
        "motif_B_G_within_3cols_pct": round(100.0 * b_within_3 / n_seq, 2),
        "motif_B_G_by_group": best_b_by_group,
        "motif_B_SG_best_col_1idx": best_b_col + 1 if best_b_col >= 0 else None,
        "motif_B_SG_hits": best_b_sg_hits,
        "motif_B_SG_by_group": best_b_sg_by_group,
        "motif_A_D_best_col_1idx": best_a_col + 1 if best_a_col >= 0 else None,
        "motif_A_D_hits": best_a_hits,
        "motif_A_D_pct": round(100.0 * best_a_hits / n_seq, 2),
        "motif_A_D_by_group": best_a_by_group,
        "top_motif_C_col_triples": dict(c_triples.most_common(10)),
    }


def alignment_diagnostics(aln_path: Path, taxon_meta: dict[str, dict[str, Any]]) -> dict[str, Any]:
    aln = AlignIO.read(aln_path, "fasta")
    names = [r.id for r in aln]
    n_seq = len(names)
    n_col = aln.get_alignment_length()
    arr = np.array([list(str(r.seq).upper()) for r in aln])

    taxon_group = {nm: taxon_meta[nm]["phylum"] for nm in names}
    taxon_sub = {nm: taxon_meta[nm]["subclade"] for nm in names}

    # Occupancy & amino-acid diversity per column
    aa_std = set("ACDEFGHIKLMNPQRSTVWY")
    occ = np.mean((arr != "-") & (arr != "X"), axis=0)
    gap_frac = 1.0 - occ
    n_distinct = np.zeros(n_col, dtype=int)
    entropies = np.zeros(n_col, dtype=float)
    for j in range(n_col):
        col = [c for c in arr[:, j] if c in aa_std]
        cnt = Counter(col)
        n_distinct[j] = len(cnt)
        if col:
            tot = float(len(col))
            entropies[j] = -sum((v / tot) * math.log2(v / tot) for v in cnt.values())
        else:
            entropies[j] = 0.0

    # Pairwise identity
    id_shared, id_total = pairwise_identity_matrix(arr)
    iu = np.triu_indices(n_seq, k=1)
    all_shared = id_shared[iu]
    all_total = id_total[iu]
    emp_rand = empirical_random_identity(arr)

    l1_idx = [i for i, nm in enumerate(names) if taxon_group[nm] == "Lineage_1"]
    l1_within = id_shared[np.ix_(l1_idx, l1_idx)]
    l1_within_u = l1_within[np.triu_indices(len(l1_idx), k=1)]

    groups_present = ["Lineage_1"] + [p for p in PHYLA if any(taxon_group[nm] == p for nm in names)]
    if any(taxon_group[nm] == "RT_Outgroup" for nm in names):
        groups_present.append("RT_Outgroup")

    l1_vs_group: dict[str, Any] = {}
    for grp in groups_present:
        if grp == "Lineage_1":
            continue
        g_idx = [i for i, nm in enumerate(names) if taxon_group[nm] == grp]
        sub = id_shared[np.ix_(l1_idx, g_idx)].ravel()
        sub_tot = id_total[np.ix_(l1_idx, g_idx)].ravel()
        l1_vs_group[grp] = {
            "shared_nongap": stats_summary(sub),
            "all_cols": stats_summary(sub_tot),
        }

    # Special subclades (Durnavirales, Cystoviridae, Leviviricetes)
    l1_vs_subclade: dict[str, Any] = {}
    for sc in ["Durnavirales", "NonDurna_Pisu", "Cystoviridae", "Euk_Duplo", "Leviviricetes", "Euk_Lenar"]:
        sc_idx = [i for i, nm in enumerate(names) if taxon_sub[nm] == sc]
        if sc_idx:
            sub = id_shared[np.ix_(l1_idx, sc_idx)].ravel()
            l1_vs_subclade[sc] = stats_summary(sub)

    within_phylum: dict[str, Any] = {}
    for grp in groups_present:
        g_idx = [i for i, nm in enumerate(names) if taxon_group[nm] == grp]
        if len(g_idx) >= 2:
            sub = id_shared[np.ix_(g_idx, g_idx)]
            within_phylum[grp] = stats_summary(sub[np.triu_indices(len(g_idx), k=1)])

    # Between-phylum (excluding L1) summary
    ref_idx_by_p = {p: [i for i, nm in enumerate(names) if taxon_group[nm] == p] for p in PHYLA}
    between_phyla_vals = []
    between_phyla_matrix: dict[str, dict[str, float]] = {p: {} for p in PHYLA}
    for i_p, p1 in enumerate(PHYLA):
        for j_p, p2 in enumerate(PHYLA):
            if j_p <= i_p:
                continue
            vals = id_shared[np.ix_(ref_idx_by_p[p1], ref_idx_by_p[p2])].ravel()
            between_phyla_vals.append(vals)
            between_phyla_matrix[p1][p2] = round(float(np.nanmean(vals)), 5)
            between_phyla_matrix[p2][p1] = round(float(np.nanmean(vals)), 5)
    between_phyla_all = np.concatenate(between_phyla_vals) if between_phyla_vals else np.array([])

    motif_info = check_motif_alignment(aln_path, taxon_group)

    return {
        "n_seq": n_seq,
        "n_col": n_col,
        "columns_with_ge1_gap": int(np.sum(gap_frac > 0)),
        "pct_columns_with_ge1_gap": round(100.0 * float(np.mean(gap_frac > 0)), 2),
        "mean_gap_frac_per_col": round(float(np.mean(gap_frac)), 4),
        "median_gap_frac_per_col": round(float(np.median(gap_frac)), 4),
        "columns_ge50_occ": int(np.sum(occ >= 0.50)),
        "pct_columns_ge50_occ": round(100.0 * float(np.mean(occ >= 0.50)), 2),
        "columns_ge70_occ": int(np.sum(occ >= 0.70)),
        "pct_columns_ge70_occ": round(100.0 * float(np.mean(occ >= 0.70)), 2),
        "columns_ge90_occ": int(np.sum(occ >= 0.90)),
        "pct_columns_ge90_occ": round(100.0 * float(np.mean(occ >= 0.90)), 2),
        "columns_100_occ_no_gaps": int(np.sum(occ == 1.0)),
        "pct_columns_100_occ": round(100.0 * float(np.mean(occ == 1.0)), 2),
        "columns_invariant_1aa": int(np.sum(n_distinct == 1)),
        "columns_ge15_aa": int(np.sum(n_distinct >= 15)),
        "pct_columns_ge15_aa": round(100.0 * float(np.mean(n_distinct >= 15)), 2),
        "columns_all_20_aa": int(np.sum(n_distinct == 20)),
        "pct_columns_all_20_aa": round(100.0 * float(np.mean(n_distinct == 20)), 2),
        "mean_shannon_entropy_bits": round(float(np.mean(entropies)), 4),
        "median_shannon_entropy_bits": round(float(np.median(entropies)), 4),
        "max_possible_entropy_bits": round(math.log2(20), 4),
        "empirical_random_id_sum_fi2": round(emp_rand, 5),
        "uniform_random_id": UNIFORM_RANDOM_ID,
        "holmes_duchene_2019_mean_id": HOLMES_DUCHENE_MEAN_ID,
        "pairwise_id_all_shared_nongap": stats_summary(all_shared),
        "pairwise_id_all_total_cols": stats_summary(all_total),
        "pct_pairs_le_5pct_uniform": round(100.0 * float(np.nanmean(all_shared <= UNIFORM_RANDOM_ID)), 2),
        "pct_pairs_le_7_7pct_hd2019": round(100.0 * float(np.nanmean(all_shared <= HOLMES_DUCHENE_MEAN_ID)), 2),
        "pct_pairs_le_empirical_rand": round(100.0 * float(np.nanmean(all_shared <= emp_rand)), 2),
        "pairwise_id_within_l1": stats_summary(l1_within_u),
        "pairwise_id_between_5phyla_refs": stats_summary(between_phyla_all),
        "between_phyla_mean_id_matrix": between_phyla_matrix,
        "pairwise_id_within_group": within_phylum,
        "pairwise_id_l1_vs_group": l1_vs_group,
        "pairwise_id_l1_vs_subclade": l1_vs_subclade,
        "motif_alignment": motif_info,
    }


def parse_iqtree_chi2(iqtree_path: Path, taxon_meta: dict[str, dict[str, Any]]) -> dict[str, Any]:
    log_path = iqtree_path.with_suffix(".log")
    src_path = log_path if log_path.exists() else iqtree_path.with_suffix(".stdout")
    lines = src_path.read_text().splitlines()
    rows: list[dict[str, Any]] = []
    in_table = False
    for line in lines:
        s = line.strip()
        if "Gap/Ambiguity" in s and "Composition" in s and "p-value" in s:
            in_table = True
            continue
        if in_table:
            if s.startswith("****  TOTAL") or s.startswith("WARNING:") or s.startswith("Checking for duplicate"):
                if rows:
                    break
                continue
            parts = line.split()
            if len(parts) >= 5 and parts[0].isdigit() and parts[3].lower() in ("passed", "failed"):
                nm = parts[1]
                gap_pct = float(parts[2].rstrip("%"))
                status = parts[3].lower()
                pval_pct = float(parts[4].rstrip("%"))
            else:
                continue
            rows.append({
                "taxon": nm,
                "group": taxon_meta.get(nm, {}).get("phylum", "Unknown"),
                "gap_pct": gap_pct,
                "status": status,
                "p_value": round(pval_pct / 100.0, 5),
                "failed_p_lt_005": status == "failed" or (pval_pct / 100.0) < 0.05,
            })

    if not rows:
        raise RuntimeError(f"Could not parse chi2 compositional test table in {src_path.name}")

    n_total = len(rows)
    n_fail = sum(1 for r in rows if r["failed_p_lt_005"])
    by_grp: dict[str, dict[str, Any]] = {}
    for g in sorted({r["group"] for r in rows}):
        sub = [r for r in rows if r["group"] == g]
        gf = sum(1 for r in sub if r["failed_p_lt_005"])
        by_grp[g] = {"n": len(sub), "failed": gf, "pct_failed": round(100.0 * gf / len(sub), 2)}
    l1_rows = [r for r in rows if r["group"] == "Lineage_1"]
    return {
        "n_taxa": n_total,
        "n_failed_p_lt_005": n_fail,
        "pct_failed_p_lt_005": round(100.0 * n_fail / n_total, 2),
        "by_group": by_grp,
        "l1_failed_count": sum(1 for r in l1_rows if r["failed_p_lt_005"]),
        "l1_total": len(l1_rows),
        "l1_taxa_results": sorted(l1_rows, key=lambda r: r["p_value"]),
    }


def parse_iqtree_model_stats(iqtree_path: Path) -> dict[str, Any]:
    info: dict[str, Any] = {}
    for line in iqtree_path.read_text().splitlines():
        s = line.strip()
        if s.startswith("Input data:"):
            info["input_data"] = s.split(":", 1)[1].strip()
        elif s.startswith("Best-fit model according to BIC:"):
            info["best_fit_model"] = s.split(":", 1)[1].strip()
        elif s.startswith("Log-likelihood of the tree:"):
            m = re.search(r"(-?\d+\.\d+)", s)
            info["log_likelihood"] = float(m.group(1)) if m else s.split(":", 1)[1].strip()
        elif s.startswith("Total tree length"):
            info["total_tree_length"] = float(s.split(":", 1)[1].strip())
        elif s.startswith("Sum of internal branch lengths:"):
            m = re.search(r"(\d+\.\d+)", s)
            if m:
                info["sum_internal_branch_lengths"] = float(m.group(1))
    return info


def run_iqtree_chi2_only(aln_path: Path, prefix: Path, threads: int = 4) -> Path:
    iq_file = Path(f"{prefix}.iqtree")
    if iq_file.exists() and iq_file.stat().st_size > 500:
        return iq_file
    run_cmd([
        "iqtree3", "-s", str(aln_path), "-m", "LG+G4",
        "-n", "0", "-pre", str(prefix), "-T", str(threads), "-redo",
    ], stdout_path=Path(f"{prefix}.stdout"), stderr_path=Path(f"{prefix}.stderr"))
    return iq_file


def run_iqtree_unconstrained(aln_path: Path, prefix: Path, threads: int = 4, model: str | None = None, bootstrap: bool = True) -> Path:
    iq_file = Path(f"{prefix}.iqtree")
    tf = Path(f"{prefix}.treefile")
    if iq_file.exists() and tf.exists() and tf.stat().st_size > 100:
        return iq_file
    cmd = ["iqtree3", "-s", str(aln_path), "-pre", str(prefix), "-T", str(threads), "-seed", "216", "-redo"]
    if model:
        cmd.extend(["-m", model])
    else:
        cmd.extend(["-m", "MFP", "-mset", "LG,WAG,VT,Q.pfam,JTT,Blosum62,rtREV"])
    if bootstrap:
        cmd.extend(["-alrt", "1000", "-B", "1000"])
    run_cmd(cmd, stdout_path=Path(f"{prefix}.stdout"), stderr_path=Path(f"{prefix}.stderr"))
    return iq_file


def pick_secondary_model(best_model: str) -> str:
    """Return a distinct substitution matrix keeping the same rate/frequency structure."""
    base = best_model.split("+", 1)[0]
    suffix = "+" + best_model.split("+", 1)[1] if "+" in best_model else "+F+R5"
    if base.upper() == "LG":
        return "Q.pfam" + suffix
    return "LG" + suffix


def tree_patristic_diagnostics(treefile: Path, aln_path: Path, taxon_meta: dict[str, dict[str, Any]]) -> dict[str, Any]:
    tree = Phylo.read(treefile, "newick")
    tips = tree.get_terminals()
    names = [t.name for t in tips]
    n = len(names)

    # Exact fast patristic distance matrix via tip-to-root paths / LCA
    # Using tree.distance on 117 tips is 6,786 pairs -> build via parent map for O(N^2) instant speed
    parent_of: dict[Any, Any] = {}
    depth_of: dict[Any, float] = {tree.root: 0.0}
    stack = [tree.root]
    while stack:
        node = stack.pop()
        for cl in node.clades:
            parent_of[cl] = node
            depth_of[cl] = depth_of[node] + float(cl.branch_length or 0.0)
            stack.append(cl)

    def ancestors_set(node):
        anc = {}
        cur = node
        while cur is not None:
            anc[cur] = True
            cur = parent_of.get(cur)
        return anc

    anc_maps = [ancestors_set(t) for t in tips]
    pat = np.zeros((n, n), dtype=float)
    for i in range(n):
        ti = tips[i]
        di = depth_of[ti]
        ai = anc_maps[i]
        for j in range(i + 1, n):
            tj = tips[j]
            cur = tj
            while cur not in ai:
                cur = parent_of[cur]
            d = di + depth_of[tj] - 2.0 * depth_of[cur]
            pat[i, j] = d
            pat[j, i] = d

    iu = np.triu_indices(n, k=1)
    all_pat = pat[iu]

    # Match p-distance from alignment in exact same tip order
    aln_map = {r.id: str(r.seq).upper() for r in SeqIO.parse(aln_path, "fasta")}
    arr = np.array([list(aln_map[nm]) for nm in names])
    id_shared, _ = pairwise_identity_matrix(arr)
    p_dist = 1.0 - id_shared
    all_p = p_dist[iu]
    mask = np.isfinite(all_p) & np.isfinite(all_pat)
    rho, rho_p = spearmanr(all_p[mask], all_pat[mask])
    # Ratio patristic / p_dist for pairs with p_dist > 0.2
    hi_mask = mask & (all_p > 0.2)
    ratios = all_pat[hi_mask] / all_p[hi_mask]

    # Clade monophyly check (exact ICTV phyla & subclades on unrooted tree: check bipartition!)
    def check_monophyly(label: str, member_pred) -> dict[str, Any]:
        grp = [t for t in tips if member_pred(t.name)]
        others = [t for t in tips if not member_pred(t.name)]
        if not grp:
            return {"label": label, "n_tips": 0}
        # On an unrooted tree, a clade is monophyletic iff there exists an edge splitting grp from others
        grp_set = {t.name for t in grp}
        found_node = None
        other_side = False
        best_mrca_size = n
        # Rooted check first
        mrca = tree.common_ancestor(grp)
        mrca_tips = {t.name for t in mrca.get_terminals()}
        if mrca_tips == grp_set:
            found_node = mrca
            other_side = False
        else:
            # Check complement (in case root landed inside grp!)
            comp_mrca = tree.common_ancestor(others)
            comp_tips = {t.name for t in comp_mrca.get_terminals()}
            if comp_tips == {t.name for t in others}:
                found_node = comp_mrca
                other_side = True
            else:
                # Find smallest internal bipartition containing grp
                for cl in tree.find_clades(order="level"):
                    st = {t.name for t in cl.get_terminals()}
                    if grp_set.issubset(st) and len(st) < best_mrca_size:
                        best_mrca_size = len(st)
                    comp = set(names) - st
                    if grp_set.issubset(comp) and len(comp) < best_mrca_size:
                        best_mrca_size = len(comp)

        mono = found_node is not None
        if mono:
            bl = float(found_node.branch_length or 0.0)
            sup = found_node.name if found_node.name else None
            # Check Poisson saturation on stem branch
            p_ge1 = 1.0 - math.exp(-bl)
            p_ge2 = 1.0 - (1.0 + bl) * math.exp(-bl)
            return {
                "label": label,
                "n_tips": len(grp),
                "monophyletic_unrooted": True,
                "root_inside_clade": other_side,
                "stem_branch_length": round(bl, 5),
                "stem_poisson_p_ge1_sub": round(p_ge1, 5),
                "stem_poisson_p_ge2_subs": round(p_ge2, 5),
                "support_shalrt_ufboot": sup,
            }
        return {
            "label": label,
            "n_tips": len(grp),
            "monophyletic_unrooted": False,
            "smallest_bipartition_size_containing_all": best_mrca_size,
        }

    monophyly = {
        "Lineage_1": check_monophyly("Lineage_1_SG025_all20", lambda nm: taxon_meta[nm]["phylum"] == "Lineage_1"),
        "Lineage_1_only_16": check_monophyly("Lineage_1_only_16", lambda nm: nm.startswith("L1_")),
        "L1a_only_14": check_monophyly("L1a_only_14", lambda nm: taxon_meta[nm]["subclade"] == "L1a"),
    }
    for p in PHYLA:
        monophyly[p] = check_monophyly(p, lambda nm, ph=p: taxon_meta[nm]["phylum"] == ph)
    for sc in ["Durnavirales", "Cystoviridae", "Leviviricetes"]:
        if any(taxon_meta[nm]["subclade"] == sc for nm in names):
            monophyly[sc] = check_monophyly(sc, lambda nm, s=sc: taxon_meta[nm]["subclade"] == s)
    if any(taxon_meta[nm]["phylum"] == "RT_Outgroup" for nm in names):
        monophyly["RT_Outgroup"] = check_monophyly("RT_Outgroup", lambda nm: taxon_meta[nm]["phylum"] == "RT_Outgroup")

    # L1 patristic distances to every phylum + subclades + RT_Outgroup
    l1_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["phylum"] == "Lineage_1"]
    l1_to_group: dict[str, Any] = {}
    target_groups = list(PHYLA)
    if any(taxon_meta[nm]["phylum"] == "RT_Outgroup" for nm in names):
        target_groups.append("RT_Outgroup")
    for g in target_groups:
        g_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["phylum"] == g]
        sub = pat[np.ix_(l1_idx, g_idx)]
        flat = sub.ravel()
        min_pos = np.unravel_index(int(np.argmin(sub)), sub.shape)
        l1_to_group[g] = {
            "nearest_distance": round(float(np.min(flat)), 5),
            "nearest_l1_tip": names[l1_idx[min_pos[0]]],
            "nearest_target_tip": names[g_idx[min_pos[1]]],
            "median_distance": round(float(np.median(flat)), 5),
            "mean_distance": round(float(np.mean(flat)), 5),
            "max_distance": round(float(np.max(flat)), 5),
            "ratio_nearest_to_wolf_5_0": round(float(np.min(flat)) / WOLF_RT_RDRP_CEILING, 4),
            "ratio_median_to_wolf_5_0": round(float(np.median(flat)) / WOLF_RT_RDRP_CEILING, 4),
            "pct_pairs_ge_wolf_5_0": round(100.0 * float(np.mean(flat >= WOLF_RT_RDRP_CEILING)), 2),
        }

    l1_to_subclade: dict[str, Any] = {}
    for sc in ["Durnavirales", "NonDurna_Pisu", "Cystoviridae", "Euk_Duplo", "Leviviricetes", "Euk_Lenar"]:
        sc_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["subclade"] == sc]
        if sc_idx:
            sub = pat[np.ix_(l1_idx, sc_idx)]
            flat = sub.ravel()
            min_pos = np.unravel_index(int(np.argmin(sub)), sub.shape)
            l1_to_subclade[sc] = {
                "nearest_distance": round(float(np.min(flat)), 5),
                "nearest_target_tip": names[sc_idx[min_pos[1]]],
                "median_distance": round(float(np.median(flat)), 5),
                "mean_distance": round(float(np.mean(flat)), 5),
            }

    # Global nearest non-L1 neighbors
    non_l1_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["phylum"] != "Lineage_1"]
    per_target_min = []
    for j in non_l1_idx:
        i_best = l1_idx[int(np.argmin(pat[l1_idx, j]))]
        per_target_min.append((float(pat[i_best, j]), names[j], taxon_meta[names[j]]["phylum"], names[i_best]))
    per_target_min.sort()

    # RT-to-RdRp empirical patristic distances (if RT outgroups present)
    rt_vs_rdrp = None
    rt_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["phylum"] == "RT_Outgroup"]
    if rt_idx:
        rdrp_idx = [i for i, nm in enumerate(names) if taxon_meta[nm]["phylum"] in PHYLA]
        rt_flat = pat[np.ix_(rt_idx, rdrp_idx)].ravel()
        rt_vs_rdrp = stats_summary(rt_flat)

    # Also compute terminal branch lengths and saturation
    term_bls = np.array([float(t.branch_length or 0.0) for t in tips])
    l1_term_bls = np.array([float(tips[i].branch_length or 0.0) for i in l1_idx])

    return {
        "n_tips": n,
        "all_pairs_patristic": stats_summary(all_pat),
        "pct_all_pairs_ge_2_0": round(100.0 * float(np.mean(all_pat >= 2.0)), 2),
        "pct_all_pairs_ge_3_0": round(100.0 * float(np.mean(all_pat >= 3.0)), 2),
        "pct_all_pairs_ge_5_0_wolf": round(100.0 * float(np.mean(all_pat >= WOLF_RT_RDRP_CEILING)), 2),
        "saturation_curve_patristic_vs_pdist": {
            "spearman_rho": round(float(rho), 4),
            "spearman_p": float(rho_p),
            "median_patristic_over_pdist": round(float(np.median(ratios)), 4),
            "q75_patristic_over_pdist": round(float(np.percentile(ratios, 75)), 4),
            "max_patristic_over_pdist": round(float(np.max(ratios)), 4),
            "mean_pdist": round(float(np.mean(all_p[mask])), 5),
            "mean_patristic": round(float(np.mean(all_pat[mask])), 5),
        },
        "terminal_branch_lengths_all": stats_summary(term_bls),
        "terminal_branch_lengths_l1": stats_summary(l1_term_bls),
        "monophyly": monophyly,
        "l1_to_phylum_patristic": l1_to_group,
        "l1_to_subclade_patristic": l1_to_subclade,
        "nearest_10_non_l1_neighbors": [
            {"distance": round(d, 5), "taxon": tx, "phylum": ph, "l1_tip": l1t}
            for d, tx, ph, l1t in per_target_min[:10]
        ],
        "empirical_rt_to_known_rdrp_patristic": rt_vs_rdrp,
    }


def fmt_clade(items: list[str]) -> str:
    return "(" + ",".join(items) + ")"


def build_constraints(names: list[str], taxon_meta: dict[str, dict[str, Any]], has_rt: bool = False) -> list[tuple[str, str, str | None]]:
    """Build (topology_id, description, newick_or_None) constraints.
    Every constraint includes ALL taxa in the alignment so IQ-TREE -g strictly
    enforces the sister bipartition without allowing omitted taxa inside."""
    l1 = [nm for nm in names if taxon_meta[nm]["phylum"] == "Lineage_1"]
    by_p = {p: [nm for nm in names if taxon_meta[nm]["phylum"] == p] for p in PHYLA}
    durna = [nm for nm in names if taxon_meta[nm]["subclade"] == "Durnavirales"]
    cysto = [nm for nm in names if taxon_meta[nm]["subclade"] == "Cystoviridae"]
    euk_duplo = [nm for nm in names if taxon_meta[nm]["subclade"] == "Euk_Duplo"]
    levi = [nm for nm in names if taxon_meta[nm]["subclade"] == "Leviviricetes"]
    euk_lenar = [nm for nm in names if taxon_meta[nm]["subclade"] == "Euk_Lenar"]
    rts = [nm for nm in names if taxon_meta[nm]["phylum"] == "RT_Outgroup"]

    def rest(excluded: set[str]) -> list[str]:
        return [nm for nm in names if nm not in excluded]

    cons: list[tuple[str, str, str | None]] = [
        ("T0_unconstrained", "Unconstrained ML tree", None),
        ("T1_sister_Durnavirales", "Monophyletic L1/SG025 sister to Durnavirales",
         f"(({fmt_clade(l1)},{fmt_clade(durna)}),{fmt_clade(rest(set(l1)|set(durna)))});"),
        ("T2_sister_Pisuviricota", "Monophyletic L1/SG025 sister to all Pisuviricota",
         f"(({fmt_clade(l1)},{fmt_clade(by_p['Pisuviricota'])}),{fmt_clade(rest(set(l1)|set(by_p['Pisuviricota'])))});"),
        ("T3_sister_Duplornaviricota", "Monophyletic L1/SG025 sister to Duplornaviricota",
         f"(({fmt_clade(l1)},{fmt_clade(by_p['Duplornaviricota'])}),{fmt_clade(rest(set(l1)|set(by_p['Duplornaviricota'])))});"),
        ("T4_sister_Lenarviricota", "Monophyletic L1/SG025 sister to Lenarviricota",
         f"(({fmt_clade(l1)},{fmt_clade(by_p['Lenarviricota'])}),{fmt_clade(rest(set(l1)|set(by_p['Lenarviricota'])))});"),
        ("T5_sister_Kitrinoviricota", "Monophyletic L1/SG025 sister to Kitrinoviricota",
         f"(({fmt_clade(l1)},{fmt_clade(by_p['Kitrinoviricota'])}),{fmt_clade(rest(set(l1)|set(by_p['Kitrinoviricota'])))});"),
        ("T6_sister_Negarnaviricota", "Monophyletic L1/SG025 sister to Negarnaviricota",
         f"(({fmt_clade(l1)},{fmt_clade(by_p['Negarnaviricota'])}),{fmt_clade(rest(set(l1)|set(by_p['Negarnaviricota'])))});"),
        ("T7_sister_Cystoviridae", "Monophyletic L1/SG025 sister to Cystoviridae (bacterial dsRNA phage control)",
         f"(({fmt_clade(l1)},{fmt_clade(cysto)}),{fmt_clade(rest(set(l1)|set(cysto)))});"),
    ]
    if has_rt:
        all_5p = [nm for nm in names if taxon_meta[nm]["phylum"] in PHYLA]
        cons.append((
            "T8_basal_to_Orthornavirae_RTroot",
            "Monophyletic L1/SG025 basal/sister to all 5 Orthornavirae phyla (RT-outgroup rooted)",
            f"({fmt_clade(rts)},({fmt_clade(l1)},{fmt_clade(all_5p)}));",
        ))
    else:
        # Strictly exclude bacterial phages (Leviviricetes + Cystoviridae) from eukaryotic clade
        prok_phages = levi + cysto
        all_euk_strict = by_p["Pisuviricota"] + by_p["Kitrinoviricota"] + euk_duplo + by_p["Negarnaviricota"] + euk_lenar
        cons.append((
            "T8_basal_euk_strict_excl_phages",
            "Monophyletic L1/SG025 basal to eukaryotic-dominated lineages (excluding confirmed bacterial phage clades Leviviricetes & Cystoviridae)",
            f"({fmt_clade(prok_phages)},({fmt_clade(l1)},{fmt_clade(all_euk_strict)}));",
        ))
    return cons


def parse_au_table(iqtree_path: Path, labels: list[tuple[str, str]]) -> list[dict[str, Any]]:
    lines = iqtree_path.read_text().splitlines()
    rows: list[dict[str, Any]] = []
    in_tbl = False
    for line in lines:
        s = line.strip()
        if s.startswith("Tree") and "logL" in s and "p-AU" in s:
            in_tbl = True
            continue
        if in_tbl:
            if s.startswith("---"):
                continue
            if not s or s.startswith("TIME") or s.startswith("Analysis") or s.startswith("Plus"):
                if rows:
                    break
                continue
            # Format: 1 -12345.67 0 0.99 + 0.99 + 0.99 + 0.99 + 0.99 + 0.99 + 0.99 +
            toks = s.split()
            if not toks[0].isdigit():
                continue
            idx = int(toks[0]) - 1
            logL = float(toks[1])
            deltaL = float(toks[2])
            bp_rell = float(toks[3])
            # Extract signed numeric fields (skip '+'/'-' significance flags)
            nums = []
            for t in toks[3:]:
                if t in ("+", "-"):
                    continue
                try:
                    nums.append(float(t))
                except ValueError:
                    break
            # Order in IQ-TREE 3 with -zb 10000 -au (without -zw): bp-RELL, p-KH, p-SH, c-ELW, p-AU (5 numbers)
            # (with -zw): bp-RELL, p-KH, p-SH, p-WKH, p-WSH, c-ELW, p-AU (7 numbers)
            if len(nums) >= 7:
                bp_rell, p_kh, p_sh, p_wkh, p_wsh, c_elw, p_au = nums[:7]
            elif len(nums) == 5:
                bp_rell, p_kh, p_sh, c_elw, p_au = nums
                p_wkh, p_wsh = None, None
            else:
                raise RuntimeError(f"Unexpected AU table columns in {iqtree_path.name}: {s}")
            tid, desc = labels[idx]
            rows.append({
                "tree_rank_idx": idx + 1,
                "topology_id": tid,
                "description": desc,
                "logL": round(logL, 4),
                "deltaL": round(deltaL, 4),
                "bp_RELL": round(bp_rell, 5),
                "p_KH": round(p_kh, 5),
                "p_SH": round(p_sh, 5),
                "p_WKH": round(p_wkh, 5) if p_wkh is not None else None,
                "p_WSH": round(p_wsh, 5) if p_wsh is not None else None,
                "c_ELW": round(c_elw, 5),
                "p_AU": round(p_au, 5),
                "rejected_au_p_lt_005": p_au < 0.05,
            })
    if len(rows) != len(labels):
        raise RuntimeError(f"Parsed {len(rows)} AU rows, expected {len(labels)} from {iqtree_path.name}")
    return rows


def run_au_suite(
    suite_name: str,
    aln_path: Path,
    model: str,
    constraints: list[tuple[str, str, str | None]],
    work_dir: Path,
    unconstrained_treefile: Path | None = None,
    threads: int = 2,
    jobs: int = 4,
    sitefreq_path: Path | None = None,
) -> dict[str, Any]:
    work_dir.mkdir(parents=True, exist_ok=True)
    to_run: list[tuple[str, Path, str | None]] = []
    labels: list[tuple[str, str]] = []
    for tid, desc, nwk in constraints:
        pref = work_dir / tid
        tf = Path(f"{pref}.treefile")
        if tid.startswith("T0") and unconstrained_treefile is not None and unconstrained_treefile.exists():
            if not tf.exists():
                shutil.copy2(unconstrained_treefile, tf)
        elif not tf.exists() or tf.stat().st_size < 50:
            to_run.append((tid, pref, nwk))
        labels.append((tid, desc))

    def _run_one(item: tuple[str, Path, str | None]) -> str:
        tid, pref, nwk = item
        cmd = [
            "iqtree3", "-s", str(aln_path), "-m", model,
            "-ninit", "10", "-ntop", "5", "-nstop", "20",
            "-pre", str(pref), "-T", str(threads), "-seed", "216", "-redo",
        ]
        if sitefreq_path is not None:
            cmd.extend(["-fs", str(sitefreq_path)])
        if nwk is not None:
            cpath = Path(f"{pref}.constraint.tre")
            cpath.write_text(nwk + "\n")
            cmd.extend(["-g", str(cpath)])
        run_cmd(cmd, stdout_path=Path(f"{pref}.stdout"), stderr_path=Path(f"{pref}.stderr"))
        return tid

    if to_run:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
            list(ex.map(_run_one, to_run))

    trees_out = [Path(f"{work_dir / tid}.treefile").read_text().strip() for tid, _ in labels]

    all_trees = work_dir / "all_trees.tre"
    all_trees.write_text("\n".join(trees_out) + "\n")
    au_pref = work_dir / "au_test"
    au_iq = Path(f"{au_pref}.iqtree")
    if not au_iq.exists() or au_iq.stat().st_size < 500:
        cmd_au = [
            "iqtree3", "-s", str(aln_path), "-m", model,
            "-z", str(all_trees), "-n", "0", "-zb", "10000", "-au",
            "-pre", str(au_pref), "-T", str(max(threads, 4)), "-seed", "216", "-redo",
        ]
        if sitefreq_path is not None:
            cmd_au.extend(["-fs", str(sitefreq_path)])
        run_cmd(cmd_au, stdout_path=Path(f"{au_pref}.stdout"), stderr_path=Path(f"{au_pref}.stderr"))

    rows = parse_au_table(au_iq, labels)
    not_rej = [r["topology_id"] for r in rows if not r["rejected_au_p_lt_005"]]
    cons_rows = [r for r in rows if not r["topology_id"].startswith("T0")]
    cons_not_rej = [r["topology_id"] for r in cons_rows if not r["rejected_au_p_lt_005"]]
    return {
        "suite": suite_name,
        "model": model if sitefreq_path is None else f"{model} (PMSF)",
        "alignment_sites": AlignIO.read(aln_path, "fasta").get_alignment_length(),
        "n_taxa": len(AlignIO.read(aln_path, "fasta")),
        "rell_replicates": 10000,
        "n_total_trees": len(rows),
        "n_constrained_trees": len(cons_rows),
        "n_not_rejected_p_ge_005": len(not_rej),
        "n_constrained_not_rejected_p_ge_005": len(cons_not_rej),
        "not_rejected_topologies": not_rej,
        "constrained_not_rejected_topologies": cons_not_rej,
        "constrained_p_au_min": round(min(r["p_AU"] for r in cons_rows), 5),
        "constrained_p_au_max": round(max(r["p_AU"] for r in cons_rows), 5),
        "rows": rows,
    }


def check_no_abs_home_paths(obj: Any, path_str: str = "$") -> None:
    if isinstance(obj, str):
        u_pat = "/" + "Users/"
        h_pat = "/" + "home/"
        if u_pat in obj or h_pat in obj:
            raise ValueError(f"Hardcoded absolute path leaked at {path_str}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_abs_home_paths(k, f"{path_str}.{k}")
            check_no_abs_home_paths(v, f"{path_str}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_no_abs_home_paths(v, f"{path_str}[{i}]")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["prep", "msa", "diag", "au", "all"], default="all")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--au-threads", type=int, default=2)
    parser.add_argument("--au-jobs", type=int, default=4)
    args = parser.parse_args()

    p5 = pillar_cache("p5")
    pfam_dir = p5 / "pfam"
    raw_seq_dir = p5 / "seqs"
    seq_dir = p5 / "seqs_v3"
    msa_dir = p5 / "msa_v3"
    tree_dir = p5 / "trees_v3"
    au_dir = p5 / "au_v3"
    for d in (pfam_dir, raw_seq_dir, seq_dir, msa_dir, tree_dir, au_dir):
        d.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # ---- Stage 1: PREP (Pfam HMMs + NCBI RefSeq fetch + tight RdRp core trimming) ----
    combined_hmm = ensure_pfam_hmms(pfam_dir)
    ref_raw = raw_seq_dir / "orthornavirae_100_raw.faa"
    ref_meta = raw_seq_dir / "orthornavirae_100_meta.json"
    rt_raw = raw_seq_dir / "rt_4_raw.faa"
    rt_meta = raw_seq_dir / "rt_4_meta.json"
    ref_trim = seq_dir / "orthornavirae_100_core_trimmed.faa"
    ref_trim_rep = seq_dir / "orthornavirae_100_core_trim_report.json"
    rt_trim = seq_dir / "rt_4_trimmed.faa"
    rt_trim_rep = seq_dir / "rt_4_trim_report.json"
    panel_5p_fa = seq_dir / "panel_5phylum_120_unaligned.faa"
    taxon_meta_path = seq_dir / "taxon_metadata_124.json"

    if args.stage in ("prep", "all"):
        print("[PREP] Ensuring 100 curated RefSeq RdRps and 4 RT outgroups from NCBI...")
        fetch_ncbi_proteins(CURATED_REFS, ref_raw, ref_meta)
        fetch_ncbi_proteins(RT_OUTGROUPS, rt_raw, rt_meta)
        print("[PREP] Trimming polyproteins and giant Negarnaviricota L proteins to RdRp palm cores...")
        rep_ref = merge_and_trim_domains(
            ref_raw, ref_meta, combined_hmm,
            seq_dir / "orthornavirae_100.domtbl", ref_trim, ref_trim_rep, is_rt=False,
        )
        rep_rt = merge_and_trim_domains(
            rt_raw, rt_meta, combined_hmm,
            seq_dir / "rt_4.domtbl", rt_trim, rt_trim_rep, is_rt=True,
        )
        focal_recs, focal_meta = load_focal_l1_sg025_unaligned()
        ref_recs = list(SeqIO.parse(ref_trim, "fasta"))
        rt_recs = list(SeqIO.parse(rt_trim, "fasta"))
        SeqIO.write(focal_recs + ref_recs, panel_5p_fa, "fasta")

        tmeta: dict[str, dict[str, Any]] = dict(focal_meta)
        for row in rep_ref + rep_rt:
            tmeta[row["short_id"]] = row
        taxon_meta_path.write_text(json.dumps(tmeta, indent=2))
        n_trim = sum(1 for r in rep_ref if r["trimmed"])
        n_neg_core = sum(1 for r in rep_ref if r.get("trim_strategy") == "neg_L_palm_core_motifC_anchored")
        n_no_triad = sum(1 for r in rep_ref if not r["catalytic_triads_found"])
        print(f"[PREP] Done: 20 focal (14 L1a + 2 L1b + 4 SG025 A-B-C) + {len(ref_recs)} refs ({n_trim} trimmed, {n_neg_core} Neg L-core) + {len(rt_recs)} RTs; missing_triad={n_no_triad}")
        if args.stage == "prep":
            return

    taxon_meta = json.loads(taxon_meta_path.read_text())

    # ---- Stage 2: MSA (Deterministic MAFFT G-INS-i --ep 0.123 primary + E-INS-i/auto + --add RT) ----
    aln_ginsi = msa_dir / "p5_120_ginsi_ep0123.faa"
    aln_einsi = msa_dir / "p5_120_einsi.faa"
    aln_auto = msa_dir / "p5_120_auto.faa"
    aln_rt_ginsi = msa_dir / "p5_124_rt_ginsi_add.faa"
    aln_trim50 = msa_dir / "p5_120_ginsi_trim50.faa"
    aln_trim70 = msa_dir / "p5_120_ginsi_trim70.faa"
    aln_rt_trim50 = msa_dir / "p5_124_rt_ginsi_trim50.faa"

    if args.stage in ("msa", "all"):
        print("[MSA] Running deterministic MAFFT G-INS-i (--globalpair --ep 0.123 --maxiterate 1000 --threadit 0) on 120-seq panel...")
        build_mafft_alignment(panel_5p_fa, aln_ginsi, mode="ginsi_ep0123", threads=args.threads)
        print("[MSA] Adding 4 RT outgroups onto 120-seq G-INS-i MSA (--add --threadit 0)...")
        build_mafft_alignment(rt_trim, aln_rt_ginsi, threads=args.threads, add_to_aln=aln_ginsi)
        print("[MSA] Running deterministic E-INS-i and --auto sensitivity MSAs on core-trimmed 120-seq panel...")
        build_mafft_alignment(panel_5p_fa, aln_einsi, mode="einsi", threads=args.threads)
        build_mafft_alignment(panel_5p_fa, aln_auto, mode="auto", threads=args.threads)

        c_raw, c_50 = trim_alignment_by_occupancy(aln_ginsi, aln_trim50, 0.50)
        _, c_70 = trim_alignment_by_occupancy(aln_ginsi, aln_trim70, 0.70)
        c_rt_raw, c_rt_50 = trim_alignment_by_occupancy(aln_rt_ginsi, aln_rt_trim50, 0.50)
        shutil.copy2(aln_trim50, DATA_DIR / "p5_5phylum_rdrp_alignment.faa")
        print(f"[MSA] 5-phylum G-INS-i: raw={c_raw} cols, trim50={c_50} cols, trim70={c_70} cols")
        print(f"[MSA] RT-outgroup G-INS-i (--add): raw={c_rt_raw} cols, trim50={c_rt_50} cols")

        # Hard assertion: 100% Motif A & C exact alignment, >=98% Motif B exact G (100% within +/-3 cols)
        tgrp = {nm: taxon_meta[nm]["phylum"] for nm in taxon_meta}
        for label, ap in [("raw_120", aln_ginsi), ("trim50_120", aln_trim50), ("trim70_120", aln_trim70), ("rt_trim50_124", aln_rt_trim50)]:
            mi = check_motif_alignment(ap, tgrp)
            print(
                f"[MOTIF] {label}: A={mi['motif_A_D_hits']}/{mi['n_seq']} ({mi['motif_A_D_pct']}%), "
                f"B_G={mi['motif_B_G_exact_hits']}/{mi['n_seq']} ({mi['motif_B_G_exact_pct']}%; w3={mi['motif_B_G_within_3cols_hits']}/{mi['n_seq']}), "
                f"C={mi['motif_C_exact_hits']}/{mi['n_seq']} ({mi['motif_C_exact_pct']}%)"
            )
            if (
                mi["motif_A_D_hits"] != mi["n_seq"]
                or mi["motif_C_exact_hits"] != mi["n_seq"]
                or mi["motif_B_G_exact_pct"] < 98.0
                or mi["motif_B_G_within_3cols_hits"] != mi["n_seq"]
            ):
                raise RuntimeError(f"Catalytic motif alignment assertion failed on {label}: {mi}")
        if args.stage == "msa":
            return

    # ---- Stage 3: DIAG (Holmes & Duchene diagnostics + chi2 + unconstrained ML + PMSF C20) ----
    diag_cache = p5 / "diag_summary_v3.json"
    pmsf_guide_pref = tree_dir / "pmsf_c20_guide"
    pmsf_sitefreq = Path(f"{pmsf_guide_pref}.sitefreq")

    if args.stage in ("diag", "all"):
        print("[DIAG] Computing Holmes & Duchene (2019) alignment diagnostics...")
        d_untrim = alignment_diagnostics(aln_ginsi, taxon_meta)
        d_trim50 = alignment_diagnostics(aln_trim50, taxon_meta)
        d_trim70 = alignment_diagnostics(aln_trim70, taxon_meta)
        d_einsi = alignment_diagnostics(aln_einsi, taxon_meta)
        d_auto = alignment_diagnostics(aln_auto, taxon_meta)
        d_rt_untrim = alignment_diagnostics(aln_rt_ginsi, taxon_meta)
        d_rt_trim50 = alignment_diagnostics(aln_rt_trim50, taxon_meta)

        print("[DIAG] Running IQ-TREE 3 chi2 test on untrimmed G-INS-i...")
        iq_untrim_chi2 = run_iqtree_chi2_only(aln_ginsi, tree_dir / "chi2_untrim", threads=args.threads)
        chi2_untrim = parse_iqtree_chi2(iq_untrim_chi2, taxon_meta)

        print("[DIAG] Running IQ-TREE 3 ModelFinder + ML tree on trim50...")
        iq_trim50 = run_iqtree_unconstrained(aln_trim50, tree_dir / "ml_trim50", threads=args.threads, bootstrap=True)
        m_trim50 = parse_iqtree_model_stats(iq_trim50)
        chi2_trim50 = parse_iqtree_chi2(iq_trim50, taxon_meta)
        pat_trim50 = tree_patristic_diagnostics(tree_dir / "ml_trim50.treefile", aln_trim50, taxon_meta)

        print("[DIAG] Running IQ-TREE 3 ModelFinder + ML tree on trim70...")
        iq_trim70 = run_iqtree_unconstrained(aln_trim70, tree_dir / "ml_trim70", threads=args.threads, bootstrap=True)
        m_trim70 = parse_iqtree_model_stats(iq_trim70)
        chi2_trim70 = parse_iqtree_chi2(iq_trim70, taxon_meta)
        pat_trim70 = tree_patristic_diagnostics(tree_dir / "ml_trim70.treefile", aln_trim70, taxon_meta)

        print("[DIAG] Running IQ-TREE 3 ModelFinder + ML tree on RT-outgroup trim50...")
        iq_rt_trim50 = run_iqtree_unconstrained(aln_rt_trim50, tree_dir / "ml_rt_trim50", threads=args.threads, bootstrap=True)
        m_rt_trim50 = parse_iqtree_model_stats(iq_rt_trim50)
        chi2_rt_trim50 = parse_iqtree_chi2(iq_rt_trim50, taxon_meta)
        pat_rt_trim50 = tree_patristic_diagnostics(tree_dir / "ml_rt_trim50.treefile", aln_rt_trim50, taxon_meta)

        # Site-heterogeneous profile-mixture sensitivity (LG+C20+F+G4 PMSF)
        print("[DIAG] Computing LG+C20+F+G4 PMSF site frequencies & unconstrained ML tree on trim50...")
        if not pmsf_sitefreq.exists() or pmsf_sitefreq.stat().st_size < 1000:
            run_cmd([
                "iqtree3", "-s", str(aln_trim50), "-m", "LG+C20+F+G4",
                "-ft", str(tree_dir / "ml_trim50.treefile"), "-n", "0",
                "-pre", str(pmsf_guide_pref), "-T", str(args.threads), "-seed", "216", "-redo",
            ], stdout_path=Path(f"{pmsf_guide_pref}.stdout"), stderr_path=Path(f"{pmsf_guide_pref}.stderr"))
        pmsf_ml_pref = tree_dir / "ml_trim50_pmsf_c20"
        pmsf_ml_iq = Path(f"{pmsf_ml_pref}.iqtree")
        if not pmsf_ml_iq.exists() or pmsf_ml_iq.stat().st_size < 500:
            run_cmd([
                "iqtree3", "-s", str(aln_trim50), "-m", "LG+C20+F+G4",
                "-fs", str(pmsf_sitefreq), "-alrt", "1000", "-B", "1000",
                "-pre", str(pmsf_ml_pref), "-T", str(args.threads), "-seed", "216", "-redo",
            ], stdout_path=Path(f"{pmsf_ml_pref}.stdout"), stderr_path=Path(f"{pmsf_ml_pref}.stderr"))
        m_pmsf = parse_iqtree_model_stats(pmsf_ml_iq)
        m_pmsf["best_fit_model"] = "LG+C20+F+G4 (PMSF)"
        pat_pmsf = tree_patristic_diagnostics(Path(f"{pmsf_ml_pref}.treefile"), aln_trim50, taxon_meta)

        diag_out = {
            "alignments": {
                "ginsi_untrimmed": d_untrim,
                "ginsi_trim50": d_trim50,
                "ginsi_trim70": d_trim70,
                "einsi_untrimmed_sensitivity": {
                    "n_col": d_einsi["n_col"],
                    "pct_columns_with_ge1_gap": d_einsi["pct_columns_with_ge1_gap"],
                    "columns_ge50_occ": d_einsi["columns_ge50_occ"],
                    "columns_ge70_occ": d_einsi["columns_ge70_occ"],
                    "pairwise_id_all_shared_nongap": d_einsi["pairwise_id_all_shared_nongap"],
                    "pairwise_id_l1_vs_group": {k: v["shared_nongap"] for k, v in d_einsi["pairwise_id_l1_vs_group"].items()},
                    "motif_alignment": d_einsi["motif_alignment"],
                },
                "auto_untrimmed_sensitivity": {
                    "n_col": d_auto["n_col"],
                    "pct_columns_with_ge1_gap": d_auto["pct_columns_with_ge1_gap"],
                    "columns_ge50_occ": d_auto["columns_ge50_occ"],
                    "columns_ge70_occ": d_auto["columns_ge70_occ"],
                    "pairwise_id_all_shared_nongap": d_auto["pairwise_id_all_shared_nongap"],
                    "pairwise_id_l1_vs_group": {k: v["shared_nongap"] for k, v in d_auto["pairwise_id_l1_vs_group"].items()},
                    "motif_alignment": d_auto["motif_alignment"],
                },
                "rt_ginsi_untrimmed": d_rt_untrim,
                "rt_ginsi_trim50": d_rt_trim50,
            },
            "compositional_chi2_iqtree3": {
                "ginsi_untrimmed": chi2_untrim,
                "ginsi_trim50": chi2_trim50,
                "ginsi_trim70": chi2_trim70,
                "rt_ginsi_trim50": chi2_rt_trim50,
            },
            "ml_trees": {
                "trim50": {"stats": m_trim50, "diagnostics": pat_trim50},
                "trim70": {"stats": m_trim70, "diagnostics": pat_trim70},
                "rt_trim50": {"stats": m_rt_trim50, "diagnostics": pat_rt_trim50},
                "trim50_pmsf_c20": {"stats": m_pmsf, "diagnostics": pat_pmsf},
            },
        }
        diag_cache.write_text(json.dumps(diag_out, indent=2))
        print(f"[DIAG] trim50 best-fit={m_trim50['best_fit_model']} chi2_fail={chi2_trim50['n_failed_p_lt_005']}/{chi2_trim50['n_taxa']} focal_fail={chi2_trim50['l1_failed_count']}/{chi2_trim50['l1_total']}")
        print(f"[DIAG] trim50 mean_id={d_trim50['pairwise_id_all_shared_nongap']['mean']:.4f} pct_ge5={pat_trim50['pct_all_pairs_ge_5_0_wolf']}%")
        print(f"[DIAG] trim50 phyla_mono={ {ph: pat_trim50['monophyly'][ph]['monophyletic_unrooted'] for ph in PHYLA} }")
        print(f"[DIAG] pmsf_c20 phyla_mono={ {ph: pat_pmsf['monophyly'][ph]['monophyletic_unrooted'] for ph in PHYLA} } pct_ge5={pat_pmsf['pct_all_pairs_ge_5_0_wolf']}%")
        if args.stage == "diag":
            return

    diag_out = json.loads(diag_cache.read_text())

    # ---- Stage 4: AU topology tests (4 core suites + 5th LG+C20+F+G4 PMSF profile-mixture suite) ----
    best_m50 = diag_out["ml_trees"]["trim50"]["stats"]["best_fit_model"]
    sec_m50 = pick_secondary_model(best_m50)
    best_m70 = diag_out["ml_trees"]["trim70"]["stats"]["best_fit_model"]
    best_mrt = diag_out["ml_trees"]["rt_trim50"]["stats"]["best_fit_model"]

    names_5p = [r.id for r in AlignIO.read(aln_trim50, "fasta")]
    names_rt = [r.id for r in AlignIO.read(aln_rt_trim50, "fasta")]

    cons_5p_free = build_constraints(names_5p, taxon_meta, has_rt=False)
    cons_rt_free = build_constraints(names_rt, taxon_meta, has_rt=True)

    suites_cfg = [
        ("trim50_free_bestfit", aln_trim50, best_m50, cons_5p_free, tree_dir / "ml_trim50.treefile", None),
        ("trim50_free_secondary", aln_trim50, sec_m50, cons_5p_free, None, None),
        ("trim70_free_bestfit", aln_trim70, best_m70, cons_5p_free, tree_dir / "ml_trim70.treefile", None),
        ("rt_trim50_free_bestfit", aln_rt_trim50, best_mrt, cons_rt_free, tree_dir / "ml_rt_trim50.treefile", None),
        ("trim50_pmsf_c20", aln_trim50, "LG+C20+F+G4", cons_5p_free, tree_dir / "ml_trim50_pmsf_c20.treefile", pmsf_sitefreq),
    ]

    au_results: dict[str, Any] = {}
    tsv_rows: list[dict[str, Any]] = []
    for sname, apath, mod, cons, t0_ref, sf in suites_cfg:
        print(f"[AU] Running suite {sname} ({mod}{' PMSF' if sf else ''}, {len(cons)} trees, jobs={args.au_jobs}xT{args.au_threads})...")
        res = run_au_suite(
            sname, apath, mod, cons, au_dir / sname,
            unconstrained_treefile=t0_ref, threads=args.au_threads, jobs=args.au_jobs, sitefreq_path=sf,
        )
        au_results[sname] = res
        print(f"     -> constrained not rejected: {res['n_constrained_not_rejected_p_ge_005']}/{res['n_constrained_trees']} (total {res['n_not_rejected_p_ge_005']}/{res['n_total_trees']}; constrained p-AU {res['constrained_p_au_min']:.3f}-{res['constrained_p_au_max']:.3f})")
        for r in res["rows"]:
            tsv_rows.append({
                "suite": sname,
                "model": res["model"],
                "alignment_sites": res["alignment_sites"],
                "n_taxa": res["n_taxa"],
                **r,
            })

    # Write tracked TSV
    tsv_path = DATA_DIR / "p5_au_topology_tests.tsv"
    cols = [
        "suite", "model", "alignment_sites", "n_taxa", "tree_rank_idx",
        "topology_id", "description", "logL", "deltaL",
        "bp_RELL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU",
        "rejected_au_p_lt_005",
    ]
    with tsv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    # Assemble final JSON audit output
    ref_rep = json.loads(ref_trim_rep.read_text())
    rt_rep = json.loads(rt_trim_rep.read_text())
    phylum_counts = dict(Counter(r["phylum"] for r in ref_rep))
    family_counts = dict(Counter(f"{r['phylum']}:{r['family']}" for r in ref_rep))

    d_t50 = diag_out["alignments"]["ginsi_trim50"]
    c_t50 = diag_out["compositional_chi2_iqtree3"]["ginsi_trim50"]
    p_t50 = diag_out["ml_trees"]["trim50"]["diagnostics"]
    p_pmsf = diag_out["ml_trees"]["trim50_pmsf_c20"]["diagnostics"]
    au_t50_b = au_results["trim50_free_bestfit"]
    au_t50_s = au_results["trim50_free_secondary"]
    au_t70_b = au_results["trim70_free_bestfit"]
    au_rt_b = au_results["rt_trim50_free_bestfit"]
    au_pmsf = au_results["trim50_pmsf_c20"]

    core4 = [au_t50_b, au_t50_s, au_t70_b, au_rt_b]
    all5 = core4 + [au_pmsf]

    final_json = {
        "conjecture": 216,
        "pillar": 5,
        "title": "Holmes & Duchene (2019) substitution-saturation and 5-phylum Orthornavirae constrained AU topology tests on full-length Lineage 1 / Supergroup025 A-B-C RdRps",
        "references": {
            "holmes_duchene_2019": "mBio 10(2):e00289-19 (RdRp cross-phylum mean pairwise identity ~7.7%, random ceiling ~5%)",
            "wolf_et_al_2019": "mBio 10(2):e00542-19 (median RT-to-RdRp saturation distance ~5.0 subs/site)",
            "monttinen_et_al_2026": "Mol Biol Evol 43(4):msag088 (Revealing deep evolutionary relationships between RNA viruses using predicted structural models of viral RNA polymerases)",
        },
        "panel_summary": {
            "n_focal_l1_sg025_rdrps": 20,
            "n_lineage_1_rdrps": 16,
            "n_lineage_1_l1a": 14,
            "n_lineage_1_l1b": 2,
            "n_sg025_abc_sisters": 4,
            "focal_sources": {
                "lineage_1_16": "data/p6_lineage1_complete_orfs.faa (all 16 non-redundant unspliced full-length L1_RDRP_FULL ORFs 499-563 aa: 14 L1a + 2 L1b; drops only 99.68%-identical duplicate SRR26215707_122929)",
                "sg025_abc_4": "data/custom_msas/l1_22760_rdrp_custom.a3m (4 full-length 523-559 aa A-B-C sisters: 2 Clstr006 + 1 Clstr099 + 1 Clstr522 to break L1 stem branch)",
            },
            "n_orthornavirae_refseq_rdrps": len(ref_rep),
            "n_main_panel_total": 20 + len(ref_rep),
            "n_rt_outgroups_sensitivity": len(rt_rep),
            "n_rt_panel_total": 20 + len(ref_rep) + len(rt_rep),
            "phylum_counts": phylum_counts,
            "family_counts": family_counts,
            "n_refseq_polyprotein_or_l_trimmed": sum(1 for r in ref_rep if r["trimmed"]),
            "n_negarnaviricota_L_palm_core_trimmed": sum(1 for r in ref_rep if r.get("trim_strategy") == "neg_L_palm_core_motifC_anchored"),
            "n_rt_trimmed": sum(1 for r in rt_rep if r["trimmed"]),
            "refseq_trimming_details": ref_rep,
            "rt_outgroup_details": rt_rep,
            "pfam_hmms_used": ALL_PFAMS,
            "mafft_primary_command": "mafft --globalpair --ep 0.123 --maxiterate 1000 --thread 8 --threadtb 8 --threadit 0 (deterministic G-INS-i; RT sensitivity added via --localpair --ep 0.123 --threadit 0 --add onto verified 120-taxon MSA)",
            "iqtree_au_constrained_search_flags": "All 5 AU suites (trim50_free_bestfit, trim50_free_secondary, trim70_free_bestfit, rt_trim50_free_bestfit, trim50_pmsf_c20): unconstrained T0 from full ModelFinder/PMSF ML search (except trim50_free_secondary T0 and all constrained T1-T8 searched uniformly with -ninit 10 -ntop 5 -nstop 20); all AU tests evaluated with iqtree3 -z all_trees.tre -n 0 -zb 10000 -au",
            "tracked_alignment": "data/p5_5phylum_rdrp_alignment.faa (deterministic G-INS-i --ep 0.123, >=50% column occupancy, 120/120 Motif A & C exact + 118/120 exact / 120/120 within +/-3 cols Motif B)",
            "tracked_au_table": "data/p5_au_topology_tests.tsv",
        },
        "alignment_diagnostics": diag_out["alignments"],
        "compositional_homogeneity_chi2": diag_out["compositional_chi2_iqtree3"],
        "ml_trees_and_saturation": diag_out["ml_trees"],
        "au_topology_tests": au_results,
        "modeling_caveats": {
            "profile_mixture_tested": "LG+C20+F+G4 PMSF profile-mixture sensitivity included directly alongside single-matrix Q.PFAM/LG models to test site-heterogeneous robustness.",
            "remaining_deep_phylo_caveats": "Even with 100% Motif A/B/C alignment, full-length L1a+L1b+SG025 A-B-C sampling, and LG+C20+F+G4 PMSF, a 120-taxon sequence panel omits denser intermediate metagenomic lineages (RVMT/LucaProt), amino-acid recoding (Dayhoff-6/SR4), and structure-guided 3Di+AA phylogenetics (Monttinen et al. 2026); results therefore demonstrate sequence-level unidentifiability at this RefSeq + SG025 scale rather than precluding future structure-guided placement.",
        },
        "pillar6_cross_reference": {
            "linear_vs_permuted_palm_note": "Per Pillar 6 (results/p6_rdrp_authenticity_audit.json), Lineage 1 carries a canonical linear A-B-C palm with a 17/17-invariant D-x4-E Motif A (DV[R/S/A]GME in L1a; DGSNWE in L1b), SGx3T Motif B, and [I/V/M]LGDD Motif C, and hits circularly permuted C-A-B marine FLDS dsRNA viruses (GBH21712.1 / GBH21828.1) whose AFDB palm model (AF-A0A2V0RJW6-F1) matches Birnaviridae IPNV VP1 X-ray structures in Foldseek pdb100 (3zed_A prob=0.990, TM=0.4217 <0.50 caveat). Because circularly permuted C-A-B polymerases break linear A-B-C column homology, Birnaviridae and GBH21712.1/GBH21828.1 are intentionally excluded from this linear 5-phylum Orthornavirae sequence MSA.",
        },
        "key_findings": {
            "motif_alignment_verified": {
                "ginsi_trim50": {
                    "motif_A_D": f"{d_t50['motif_alignment']['motif_A_D_hits']}/{d_t50['n_seq']}",
                    "motif_B_G_exact": f"{d_t50['motif_alignment']['motif_B_G_exact_hits']}/{d_t50['n_seq']}",
                    "motif_B_G_within_3cols": f"{d_t50['motif_alignment']['motif_B_G_within_3cols_hits']}/{d_t50['n_seq']}",
                    "motif_C_triad": f"{d_t50['motif_alignment']['motif_C_exact_hits']}/{d_t50['n_seq']}",
                },
                "rt_ginsi_trim50": {
                    "motif_A_D": f"{diag_out['alignments']['rt_ginsi_trim50']['motif_alignment']['motif_A_D_hits']}/{diag_out['alignments']['rt_ginsi_trim50']['n_seq']}",
                    "motif_B_G_exact": f"{diag_out['alignments']['rt_ginsi_trim50']['motif_alignment']['motif_B_G_exact_hits']}/{diag_out['alignments']['rt_ginsi_trim50']['n_seq']}",
                    "motif_B_G_within_3cols": f"{diag_out['alignments']['rt_ginsi_trim50']['motif_alignment']['motif_B_G_within_3cols_hits']}/{diag_out['alignments']['rt_ginsi_trim50']['n_seq']}",
                    "motif_C_triad": f"{diag_out['alignments']['rt_ginsi_trim50']['motif_alignment']['motif_C_exact_hits']}/{diag_out['alignments']['rt_ginsi_trim50']['n_seq']}",
                },
            },
            "trim50_mean_pairwise_id_all": d_t50["pairwise_id_all_shared_nongap"]["mean"],
            "trim50_median_pairwise_id_all": d_t50["pairwise_id_all_shared_nongap"]["median"],
            "trim50_pct_pairs_le_7_7pct_hd2019": d_t50["pct_pairs_le_7_7pct_hd2019"],
            "trim50_pct_pairs_le_5pct_random": d_t50["pct_pairs_le_5pct_uniform"],
            "trim50_chi2_pct_failed": c_t50["pct_failed_p_lt_005"],
            "trim50_l1_chi2_failed": f"{c_t50['l1_failed_count']}/{c_t50['l1_total']}",
            "trim50_pct_all_pairs_ge_5_0_wolf": p_t50["pct_all_pairs_ge_5_0_wolf"],
            "trim50_l1_monophyly": p_t50["monophyly"]["Lineage_1"],
            "trim50_l1_nearest_patristic_by_phylum": {
                ph: p_t50["l1_to_phylum_patristic"][ph]["nearest_distance"] for ph in PHYLA
            },
            "au_summary_core_4_suites": {
                "n_constrained_not_rejected": sum(s["n_constrained_not_rejected_p_ge_005"] for s in core4),
                "n_constrained_total": sum(s["n_constrained_trees"] for s in core4),
                "n_all_trees_not_rejected": sum(s["n_not_rejected_p_ge_005"] for s in core4),
                "n_all_trees_total": sum(s["n_total_trees"] for s in core4),
                "constrained_p_au_range": [
                    round(min(s["constrained_p_au_min"] for s in core4), 5),
                    round(max(s["constrained_p_au_max"] for s in core4), 5),
                ],
            },
            "au_summary_all_5_suites_incl_pmsf_c20": {
                "n_constrained_not_rejected": sum(s["n_constrained_not_rejected_p_ge_005"] for s in all5),
                "n_constrained_total": sum(s["n_constrained_trees"] for s in all5),
                "n_all_trees_not_rejected": sum(s["n_not_rejected_p_ge_005"] for s in all5),
                "n_all_trees_total": sum(s["n_total_trees"] for s in all5),
                "constrained_p_au_range": [
                    round(min(s["constrained_p_au_min"] for s in all5), 5),
                    round(max(s["constrained_p_au_max"] for s in all5), 5),
                ],
            },
            "trim50_free_bestfit_not_rejected": au_t50_b["not_rejected_topologies"],
            "trim50_free_secondary_not_rejected": au_t50_s["not_rejected_topologies"],
            "trim70_free_bestfit_not_rejected": au_t70_b["not_rejected_topologies"],
            "rt_trim50_free_bestfit_not_rejected": au_rt_b["not_rejected_topologies"],
            "trim50_pmsf_c20_not_rejected": au_pmsf["not_rejected_topologies"],
            "ictv_phyla_monophyletic_unconstrained_trim50": {
                ph: p_t50["monophyly"][ph]["monophyletic_unrooted"] for ph in PHYLA
            },
            "ictv_phyla_monophyletic_unconstrained_pmsf_c20": {
                ph: p_pmsf["monophyly"][ph]["monophyletic_unrooted"] for ph in PHYLA
            },
        },
    }

    check_no_abs_home_paths(final_json)
    out_json = RESULTS_DIR / "p5_orthornavirae_saturation_audit.json"
    out_json.write_text(json.dumps(final_json, indent=2, allow_nan=False) + "\n")
    print(f"[DONE] Wrote {out_json} and {tsv_path}")


if __name__ == "__main__":
    main()
