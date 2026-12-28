#!/usr/bin/env python3
"""Expansion Pillar 6: RdRp authenticity, specialized pHMMs, cellular exclusion,
and remote structural/profile homology audit for Conjecture #216 Lineage 1.

Uses pillar_cache("p6") via scripts/_paths.py (controlled by C216_CACHE).
Never persists downloaded Logan .zst files; streams target contigs directly.
Writes:
  - data/p6_lineage1_complete_orfs.faa
  - data/p6_rdrp_authenticity_summary.tsv
  - results/p6_rdrp_authenticity_audit.json
"""
from __future__ import annotations

import csv
import gzip
import json
import lzma
import math
import random
import re
import shutil
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from _paths import CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache

USER_AGENT = "c216-audit/1.0"
HTTP_DELAY_S = 0.45

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

LOGAN_TARGETS = {
    "SRR25689500": {"SRR25689500_22760"},
    "SRR31926116": {"SRR31926116_17168"},
    "SRR31926144": {"SRR31926144_523027"},
    "DRR851383": {"DRR851383_184289"},
    "SRR11829260": {
        "SRR11829260_46916", "SRR11829260_74734", "SRR11829260_29615",
        "SRR11829260_147036", "SRR11829260_84543", "SRR11829260_104685",
        "SRR11829260_250025", "SRR11829260_48333", "SRR11829260_23636",
    },
    "SRR26215706": {"SRR26215706_57778", "SRR26215706_105249"},
    "SRR26215707": {"SRR26215707_122929"},
    "SRR7286715": {"SRR7286715_77941", "SRR7286715_941"},
}

PFAM13_RDRP_IDS = [
    "PF00680", "PF00978", "PF00998", "PF02123", "PF07925", "PF04196",
    "PF04197", "PF05919", "PF00972", "PF00946", "PF08467", "PF00602", "PF12426",
]

FOLDSEEK_3DIAA_SPECS = [
    ("A0A2V0RJW6", ["afdb50", "bfvd_v3", "cath50", "pdb100"]),
    ("A0A2V0RH22", ["afdb50", "bfvd_v3", "pdb100"]),
    ("A0A7R8WLR7", ["afdb50", "bfvd_v3", "cath50", "pdb100"]),
    ("A0A811K8E7", ["bfvd_v3", "pdb100"]),
    ("A0A3G4VJU5", ["afdb50", "bfvd_v3", "pdb100"]),
]

# Verified upstream snapshots persisted for clean-checkout replay when optional
# upstream cache JSONs (prjdb5090_jam_verified.json, bdqa_rscu_comparison.json)
# are absent from $C216_CACHE/p6/. Loaded live from cache whenever present.
_VERIFIED_PRJDB5090_JAM_JSON = (
    r'{"DRR067250":{"n_contigs":406753,"rrna_ge120bp_ge80id":{"Bact_Ecoli_16S":3,"Euk_Scer_18S":2,"Bact_Roseobacter_16S":1,"Bact_Synechococcus_16S":1,"Euk_Ostreococcus_18S":1},"archaea_hits":[],"l1_detail":[{"contig":"DRR067250_69016","len_nt":2086,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":27.703,"alen":296,"ev":7.81e-15,"bdqa_match":""},{"contig":"DRR067250_290031","len_nt":1584,"top_l1_q":"L1_RDRP_FULL|SRR11829260_46916","pid":26.484,"alen":219,"ev":2.4e-08,"bdqa_match":"BDQA01000370.1\t94.619\t1561"},{"contig":"DRR067250_144052","len_nt":669,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":28.682,"alen":129,"ev":5.28e-08,"bdqa_match":"BDQA01000270.1\t98.600\t643"},{"contig":"DRR067250_371558","len_nt":1160,"top_l1_q":"L1_RDRP_FULL|SRR26215706_105249","pid":25.778,"alen":225,"ev":5.07e-07,"bdqa_match":""},{"contig":"DRR067250_287264","len_nt":1071,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":23.232,"alen":297,"ev":4.93e-06,"bdqa_match":"BDQA01000270.1\t83.398\t1030"}]},"DRR067251":{"n_contigs":169345,"rrna_ge120bp_ge80id":{"Bact_Ecoli_16S":14,"Euk_Chloroplast_16S_diatom":9,"Bact_Roseobacter_16S":8,"Euk_Scer_18S":6,"Bact_Synechococcus_16S":5,"Bact_SAR11_Pelagibacter_16S":5,"Euk_Ostreococcus_18S":4,"Bact_Flavobacteria_Polaribacter_16S":3,"Euk_Thalassiosira_18S":3,"Euk_Dino_Symbiodinium_18S":2,"Arch_Nitrosopumilus_16S":2,"Arch_MGII_Poseidoniales_16S":2},"archaea_hits":[{"contig":"DRR067251_103047","ref":"Arch_Nitrosopumilus_16S","pid":99.535,"alen":215,"evalue":1.77e-109,"qlen":236},{"contig":"DRR067251_121213","ref":"Arch_MGII_Poseidoniales_16S","pid":87.986,"alen":591,"evalue":0.0,"qlen":589},{"contig":"DRR067251_151946","ref":"Arch_Nitrosopumilus_16S","pid":99.432,"alen":176,"evalue":1.93e-88,"qlen":177},{"contig":"DRR067251_159087","ref":"Arch_MGII_Poseidoniales_16S","pid":88.938,"alen":226,"evalue":2.33e-82,"qlen":224}],"l1_detail":[]},"DRR067252":{"n_contigs":670748,"rrna_ge120bp_ge80id":{"Euk_Thalassiosira_18S":11,"Euk_Scer_18S":8,"Bact_Synechococcus_16S":8,"Euk_Ostreococcus_18S":7,"Euk_Chloroplast_16S_diatom":7,"Euk_Dino_Symbiodinium_18S":6,"Bact_Roseobacter_16S":6,"Arch_Nitrosopumilus_16S":5,"Bact_SAR11_Pelagibacter_16S":4,"Bact_Ecoli_16S":4,"Arch_MGII_Poseidoniales_16S":3,"Bact_Flavobacteria_Polaribacter_16S":2,"Arch_Bathyarchaeota_16S":1},"archaea_hits":[{"contig":"DRR067252_96284","ref":"Arch_Nitrosopumilus_16S","pid":98.298,"alen":235,"evalue":1.55e-116,"qlen":235},{"contig":"DRR067252_109066","ref":"Arch_Bathyarchaeota_16S","pid":81.773,"alen":203,"evalue":5.73e-54,"qlen":319},{"contig":"DRR067252_119097","ref":"Arch_MGII_Poseidoniales_16S","pid":93.818,"alen":275,"evalue":3.32e-120,"qlen":314},{"contig":"DRR067252_182009","ref":"Arch_MGII_Poseidoniales_16S","pid":90.043,"alen":231,"evalue":2.57e-88,"qlen":231},{"contig":"DRR067252_183007","ref":"Arch_Nitrosopumilus_16S","pid":99.13,"alen":345,"evalue":5.51e-177,"qlen":511},{"contig":"DRR067252_209791","ref":"Arch_MGII_Poseidoniales_16S","pid":83.412,"alen":211,"evalue":3.77e-60,"qlen":202},{"contig":"DRR067252_360367","ref":"Arch_Nitrosopumilus_16S","pid":97.596,"alen":208,"evalue":2.62e-100,"qlen":208},{"contig":"DRR067252_397960","ref":"Arch_Nitrosopumilus_16S","pid":100.0,"alen":325,"evalue":1.12e-170,"qlen":325},{"contig":"DRR067252_401130","ref":"Arch_Nitrosopumilus_16S","pid":99.448,"alen":362,"evalue":0.0,"qlen":362}],"l1_detail":[{"contig":"DRR067252_115277","len_nt":1117,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":25.132,"alen":378,"ev":8.01e-21,"bdqa_match":""},{"contig":"DRR067252_96808","len_nt":4123,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":24.94,"alen":417,"ev":2.44e-15,"bdqa_match":"BDQA01000270.1\t96.580\t4093"},{"contig":"DRR067252_87776","len_nt":1075,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":29.675,"alen":246,"ev":1.6e-13,"bdqa_match":""},{"contig":"DRR067252_288577","len_nt":769,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":27.869,"alen":183,"ev":8.23e-10,"bdqa_match":""},{"contig":"DRR067252_120749","len_nt":1141,"top_l1_q":"L1_RDRP_FULL|SRR26215706_105249","pid":25.778,"alen":225,"ev":1.29e-06,"bdqa_match":""},{"contig":"DRR067252_364359","len_nt":220,"top_l1_q":"L1_RDRP_FULL|SRR11829260_104685","pid":33.784,"alen":74,"ev":1.71e-06,"bdqa_match":""}]},"DRR067253":{"n_contigs":42747,"rrna_ge120bp_ge80id":{"Bact_Synechococcus_16S":16,"Euk_Thalassiosira_18S":13,"Bact_Flavobacteria_Polaribacter_16S":13,"Euk_Dino_Symbiodinium_18S":12,"Bact_Ecoli_16S":11,"Arch_MGII_Poseidoniales_16S":10,"Bact_Roseobacter_16S":9,"Euk_Scer_18S":8,"Euk_Ostreococcus_18S":8,"Bact_SAR11_Pelagibacter_16S":7,"Euk_Chloroplast_16S_diatom":6,"Arch_Nitrosopumilus_16S":5},"archaea_hits":[{"contig":"DRR067253_229","ref":"Arch_Nitrosopumilus_16S","pid":97.934,"alen":484,"evalue":0.0,"qlen":484},{"contig":"DRR067253_585","ref":"Arch_Nitrosopumilus_16S","pid":100.0,"alen":142,"evalue":1.03e-71,"qlen":142},{"contig":"DRR067253_1569","ref":"Arch_MGII_Poseidoniales_16S","pid":84.211,"alen":152,"evalue":3.22e-42,"qlen":209},{"contig":"DRR067253_2193","ref":"Arch_Nitrosopumilus_16S","pid":98.869,"alen":442,"evalue":0.0,"qlen":441},{"contig":"DRR067253_3967","ref":"Arch_Nitrosopumilus_16S","pid":100.0,"alen":199,"evalue":1.68e-102,"qlen":199},{"contig":"DRR067253_4686","ref":"Arch_MGII_Poseidoniales_16S","pid":87.838,"alen":148,"evalue":1.58e-50,"qlen":148},{"contig":"DRR067253_5093","ref":"Arch_MGII_Poseidoniales_16S","pid":92.8,"alen":125,"evalue":4.61e-50,"qlen":125},{"contig":"DRR067253_5179","ref":"Arch_MGII_Poseidoniales_16S","pid":87.243,"alen":243,"evalue":2.01e-83,"qlen":235},{"contig":"DRR067253_6210","ref":"Arch_MGII_Poseidoniales_16S","pid":88.249,"alen":417,"evalue":1.78e-150,"qlen":418},{"contig":"DRR067253_7004","ref":"Arch_Nitrosopumilus_16S","pid":99.415,"alen":171,"evalue":1.1e-85,"qlen":193},{"contig":"DRR067253_10747","ref":"Arch_MGII_Poseidoniales_16S","pid":94.203,"alen":207,"evalue":1.92e-89,"qlen":211},{"contig":"DRR067253_10803","ref":"Arch_MGII_Poseidoniales_16S","pid":92.568,"alen":148,"evalue":9.34e-60,"qlen":148}],"l1_detail":[]},"DRR067254":{"n_contigs":3067,"rrna_ge120bp_ge80id":{"Euk_Scer_18S":8,"Euk_Thalassiosira_18S":8,"Euk_Ostreococcus_18S":2,"Euk_Dino_Symbiodinium_18S":1,"Arch_Nitrosopumilus_16S":1},"archaea_hits":[{"contig":"DRR067254_1196","ref":"Arch_Nitrosopumilus_16S","pid":98.12,"alen":266,"evalue":1.11e-131,"qlen":266}],"l1_detail":[]}}'
)
_VERIFIED_BDQA_RSCU_JSON = (
    r'{"reference_codon_profiles":{"Arch_Nitrosopumilus_GCF_000018465":{"n_cds":500,"n_codons":133126,"gc":0.337,"gc3":0.2073,"cpg_oe":0.3613,"upa_oe":0.6275,"enc":38.4827},"Arch_Prometheo_MKD1_GCF_008000775":{"n_cds":500,"n_codons":165542,"gc":0.3241,"gc3":0.233,"cpg_oe":0.8215,"upa_oe":0.7281,"enc":44.7994},"Bact_SAR11_Pelagibacter_GCF_000012345":{"n_cds":500,"n_codons":158321,"gc":0.2971,"gc3":0.1747,"cpg_oe":0.395,"upa_oe":0.7649,"enc":36.9104},"Bact_Ecoli_K12_GCF_000005845":{"n_cds":500,"n_codons":156564,"gc":0.5299,"gc3":0.5824,"cpg_oe":1.1695,"upa_oe":0.7341,"enc":47.6652},"Bact_Synechococcus_WH8102_GCF_000195975":{"n_cds":500,"n_codons":147905,"gc":0.5958,"gc3":0.6842,"cpg_oe":0.8727,"upa_oe":0.4126,"enc":47.6724},"Euk_Ostreococcus_tauri_GCF_000214015":{"n_cds":500,"n_codons":226273,"gc":0.5889,"gc3":0.7033,"cpg_oe":1.5077,"upa_oe":0.5064,"enc":47.3275},"Euk_Thalassiosira_pseudo_GCF_000149405":{"n_cds":500,"n_codons":245918,"gc":0.4794,"gc3":0.4756,"cpg_oe":0.842,"upa_oe":0.5547,"enc":56.7874},"Vir_IPNV_Birnaviridae":{"n_cds":3,"n_codons":1965,"gc":0.5422,"gc3":0.6372,"cpg_oe":0.6579,"upa_oe":0.6181,"enc":47.6261}},"query_codon_profiles":{"BDQA01000270_Jam_full_11":{"n_cds":2,"n_codons":1221,"gc":0.5061,"gc3":0.5635,"cpg_oe":1.0077,"upa_oe":0.8606,"enc":56.1704},"BDQA01000370_Jam_full_201":{"n_cds":1,"n_codons":499,"gc":0.4787,"gc3":0.511,"cpg_oe":0.9734,"upa_oe":0.7342,"enc":55.9138},"L1a_SRR25689500_22760":{"n_cds":2,"n_codons":1099,"gc":0.414,"gc3":0.384,"cpg_oe":0.9428,"upa_oe":0.9395,"enc":53.076},"L1a_SRR11829260_46916":{"n_cds":2,"n_codons":1117,"gc":0.3348,"gc3":0.2059,"cpg_oe":0.4924,"upa_oe":0.9194,"enc":38.2929},"L1b_SRR11829260_104685":{"n_cds":2,"n_codons":1056,"gc":0.4473,"gc3":0.4299,"cpg_oe":0.9345,"upa_oe":1.0546,"enc":54.4993},"L1b_DRR851383_184289":{"n_cds":2,"n_codons":1058,"gc":0.368,"gc3":0.2732,"cpg_oe":0.6841,"upa_oe":0.9529,"enc":43.2494}},"correlations_raw_and_gc3_partial":{"BDQA01000270_Jam_full_11":[{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":0.371,"partial_rscu_gc3_r":0.2987,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":-0.1266,"partial_rscu_gc3_r":0.1273,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.0414,"partial_rscu_gc3_r":0.1268,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":0.2297,"partial_rscu_gc3_r":0.0729,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":0.1146,"partial_rscu_gc3_r":0.044,"ref_gc":0.53,"ref_gc3":0.582},{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":-0.1681,"partial_rscu_gc3_r":0.0414,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":0.1247,"partial_rscu_gc3_r":-0.0521,"ref_gc":0.596,"ref_gc3":0.684},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":-0.3123,"partial_rscu_gc3_r":-0.1936,"ref_gc":0.324,"ref_gc3":0.233}],"BDQA01000370_Jam_full_201":[{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":0.0989,"partial_rscu_gc3_r":0.2402,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.2472,"partial_rscu_gc3_r":0.2298,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":0.1867,"partial_rscu_gc3_r":0.1818,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":0.1492,"partial_rscu_gc3_r":0.1174,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":0.057,"partial_rscu_gc3_r":0.1115,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":-0.0827,"partial_rscu_gc3_r":-0.0572,"ref_gc":0.53,"ref_gc3":0.582},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":0.0343,"partial_rscu_gc3_r":-0.1032,"ref_gc":0.324,"ref_gc3":0.233},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":-0.1524,"partial_rscu_gc3_r":-0.1184,"ref_gc":0.596,"ref_gc3":0.684}],"L1a_SRR25689500_22760":[{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":0.7261,"partial_rscu_gc3_r":0.4699,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":0.7036,"partial_rscu_gc3_r":0.4087,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":0.7111,"partial_rscu_gc3_r":0.3927,"ref_gc":0.324,"ref_gc3":0.233},{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":-0.2404,"partial_rscu_gc3_r":0.0659,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.2195,"partial_rscu_gc3_r":0.0358,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":-0.4819,"partial_rscu_gc3_r":-0.039,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":-0.3652,"partial_rscu_gc3_r":-0.2418,"ref_gc":0.53,"ref_gc3":0.582},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":-0.646,"partial_rscu_gc3_r":-0.3924,"ref_gc":0.596,"ref_gc3":0.684}],"L1a_SRR11829260_46916":[{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":0.9066,"partial_rscu_gc3_r":0.7603,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":0.9049,"partial_rscu_gc3_r":0.6984,"ref_gc":0.324,"ref_gc3":0.233},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":0.8403,"partial_rscu_gc3_r":0.5562,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.3043,"partial_rscu_gc3_r":0.1124,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":-0.6054,"partial_rscu_gc3_r":-0.0766,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":-0.3985,"partial_rscu_gc3_r":-0.0814,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":-0.6291,"partial_rscu_gc3_r":-0.2423,"ref_gc":0.596,"ref_gc3":0.684},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":-0.3977,"partial_rscu_gc3_r":-0.2867,"ref_gc":0.53,"ref_gc3":0.582}],"L1b_SRR11829260_104685":[{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":0.1171,"partial_rscu_gc3_r":0.4143,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":0.5113,"partial_rscu_gc3_r":0.2491,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":0.4821,"partial_rscu_gc3_r":0.2079,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.1715,"partial_rscu_gc3_r":0.0348,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":0.4135,"partial_rscu_gc3_r":-0.0044,"ref_gc":0.324,"ref_gc3":0.233},{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":-0.4661,"partial_rscu_gc3_r":-0.2059,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":-0.3543,"partial_rscu_gc3_r":-0.2561,"ref_gc":0.53,"ref_gc3":0.582},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":-0.5558,"partial_rscu_gc3_r":-0.3702,"ref_gc":0.596,"ref_gc3":0.684}],"L1b_DRR851383_184289":[{"ref":"Bact_SAR11_Pelagibacter_GCF_000012345","raw_rscu_r":0.8616,"partial_rscu_gc3_r":0.6712,"ref_gc":0.297,"ref_gc3":0.175},{"ref":"Arch_Nitrosopumilus_GCF_000018465","raw_rscu_r":0.8494,"partial_rscu_gc3_r":0.6251,"ref_gc":0.337,"ref_gc3":0.207},{"ref":"Arch_Prometheo_MKD1_GCF_008000775","raw_rscu_r":0.8216,"partial_rscu_gc3_r":0.5053,"ref_gc":0.324,"ref_gc3":0.233},{"ref":"Vir_IPNV_Birnaviridae","raw_rscu_r":-0.109,"partial_rscu_gc3_r":0.3827,"ref_gc":0.542,"ref_gc3":0.637},{"ref":"Euk_Thalassiosira_pseudo_GCF_000149405","raw_rscu_r":0.3359,"partial_rscu_gc3_r":0.1758,"ref_gc":0.479,"ref_gc3":0.476},{"ref":"Euk_Ostreococcus_tauri_GCF_000214015","raw_rscu_r":-0.5451,"partial_rscu_gc3_r":-0.0138,"ref_gc":0.589,"ref_gc3":0.703},{"ref":"Bact_Synechococcus_WH8102_GCF_000195975","raw_rscu_r":-0.5972,"partial_rscu_gc3_r":-0.2188,"ref_gc":0.596,"ref_gc3":0.684},{"ref":"Bact_Ecoli_K12_GCF_000005845","raw_rscu_r":-0.4011,"partial_rscu_gc3_r":-0.2882,"ref_gc":0.53,"ref_gc3":0.582}]},"ipnv_n_cds_caveat":"Vir_IPNV_Birnaviridae has only n=3 CDS (NC_001915.1 + NC_001916.1), so IPNV RSCU correlations are exploratory."}'
)

L1B_IDS = {"SRR11829260_104685", "DRR851383_184289"}

POS_CTRL_KEYS = [
    "Partitiviridae_NP_620659", "Partitiviridae_YP_009553311",
    "Picobirnaviridae_YP_009553306", "Amalgaviridae_YP_010790416",
    "Curvulaviridae_XHA28141", "Totiviridae_YP_013029273",
    "Reovirales_YP_013607744", "Chrysoviridae_YP_010839423",
    "Cystoviridae_YP_009618381", "Leviviricetes_YP_013613608",
    "Narnaviridae_YP_009553325", "Mitoviridae_YP_010800717",
    "Picornavirales_out_NP_740547", "Sobelivirales_out_YP_013610230",
    "Potyviridae_out_YP_010809067", "Birnaviridae_out_YP_010839746",
    "Hypoviridae_out_YP_010800337", "Botourmiaviridae_YP_010805673",
    "Bolduc2012_putArch|JQ756122", "Bolduc2012_putArch|JQ756123",
    "L2cand_AB_SRR26215707_345397", "L2cand_AB_SRR7286715_95695",
]

CELL_CTRL_ACCS = [
    ("CTRL_CELL_Ecoli_RpoC_DPBB", "P0A8T7"),
    ("CTRL_CELL_Scer_Rpb1_DPBB", "P04050"),
    ("CTRL_CELL_Athal_RDR1_cRdRp", "Q9LQV2"),
    ("CTRL_CELL_Athal_RDR6_cRdRp", "Q9SG02"),
    ("CTRL_CELL_Mjann_Rpo1N_DPBB", "Q58445"),
    ("CTRL_CELL_Scer_PolDelta", "P15436"),
    ("CTRL_CELL_Ecoli_PolA", "P00582"),
    ("CTRL_CELL_HIV1_RT_GagPol", "P04585"),
]

CANON_REF_MOTIFS = {
    "Picornavirales_out_NP_740547": ("KDELR", "DYSGYD", "GMPSG", "YGDD", "A-B-C"),
    "Potyviridae_out_YP_010809067": ("KTRSF", "DADGSQ", "GNNSG", "NGDD", "A-B-C"),
    "Partitiviridae_NP_620659": ("KVRPV", "DWSGYD", "AGVPS", "MGDD", "A-B-C"),
    "Picobirnaviridae_YP_009553306": ("KQRVV", "DFTKFD", "GMGSG", "LGDD", "A-B-C"),
    "Totiviridae_YP_013029273": ("KQRAI", "DFDDFN", "LLSGW", "NGDD", "A-B-C"),
    "Reovirales_YP_013607744": ("QTRGI", "DVSQWD", "VASGE", "DGDD", "A-B-C"),
    "Chrysoviridae_YP_010839423": ("KSRAL", "DYANFN", "LLSGW", "GGDD", "A-B-C"),
    "Cystoviridae_YP_009618381": ("LRTAM", "DVSDHD", "GLPSG", "KSDD", "A-B-C"),
    "Leviviricetes_YP_013613608": ("KGRLI", "DLKSAS", "TTQGS", "FGDD", "A-B-C"),
    "Narnaviridae_YP_009553325": ("KVRWI", "DYSSAT", "GVFMG", "PGDD", "A-B-C"),
    "Sobelivirales_out_YP_013610230": ("RLISS", "DISGFD", "MKSGS", "MGDD", "A-B-C"),
    "Birnaviridae_out_YP_010839746": ("KTRNI", "DLTKGE", "GQGSG", "ADN", "C-A-B"),
    "Bolduc2012_putArch|JQ756122": ("KARLV", "DDVSNW", "IGSGE", "TGDD", "A-B-C"),
}

EBI_QUERY_SPECS = [
    ("L1_RDRP_FULL|SRR31926116_17168", ["uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_RDRP_FULL|SRR25689500_22760", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_RDRP_FULL|SRR11829260_104685", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_RDRP_FULL|DRR851383_184289", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_ORF1|SRR25689500_22760", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_ORF1|SRR11829260_46916", ["refprot", "pdb"]),
    ("L1_ORF1|SRR11829260_104685", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_ORF1|DRR851383_184289", ["refprot", "uniprot", "mgnify30_c5_fl", "pdb"]),
    ("L1_EXTRA_ORF|DRR851383_184289", ["refprot", "swissprot"]),
]


def find_bin(name: str) -> str:
    hit = shutil.which(name)
    if hit:
        return hit
    conda_cand = Path.home() / "miniforge3" / "envs" / "conjectures" / "bin" / name
    if conda_cand.exists():
        return str(conda_cand)
    raise FileNotFoundError(f"Required binary not found on PATH: {name}")


def http_get_bytes(url: str, timeout: int = 120) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def http_get_json(url: str, timeout: int = 30) -> dict | list:
    return json.loads(http_get_bytes(url, timeout=timeout).decode("utf-8"))


def download_if_missing(url: str, dest: Path, timeout: int = 180) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as w:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            w.write(chunk)
    tmp.replace(dest)
    time.sleep(0.25)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def translate(nt: str) -> str:
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def gc_pct(nt: str) -> float:
    nt = nt.upper()
    return round((nt.count("G") + nt.count("C")) / len(nt) * 100.0, 2) if nt else 0.0


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w") as w:
        for hdr, seq in records:
            w.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                w.write(seq[i:i + 80] + "\n")


def s2s_orfs(nt: str, min_aa: int = 65) -> list[tuple[int, int, str, bool, bool]]:
    orfs = []
    for frame in range(3):
        aa = translate(nt[frame:])
        start = 0
        for i, ch in enumerate(aa + "*"):
            if ch == "*":
                seg = aa[start:i]
                if len(seg) >= min_aa:
                    orfs.append((frame + start * 3, frame + i * 3, seg, start == 0, i == len(aa)))
                start = i + 1
    return sorted(orfs, key=lambda x: x[0])


def recover_logan_contigs(cache: Path) -> dict[str, str]:
    out_fa = cache / "l1_recovered_contigs.fna"
    all_wanted = {cid for want in LOGAN_TARGETS.values() for cid in want}
    existing = read_fasta(out_fa) if (out_fa.exists() and out_fa.stat().st_size > 0) else {}
    if all_wanted.issubset(existing.keys()):
        return {cid: existing[cid] for cid in sorted(all_wanted)}

    found: dict[str, tuple[str, str]] = {cid: (f">{cid}", seq) for cid, seq in existing.items()}
    for run, want in LOGAN_TARGETS.items():
        missing = {cid for cid in want if cid not in found}
        if not missing:
            continue
        local_zst = CACHE_ROOT / "shared" / "logan_rna" / f"{run}.contigs.fa.zst"
        p1 = None
        if local_zst.exists() and local_zst.stat().st_size > 0:
            p2 = subprocess.Popen(
                ["zstd", "-dc", str(local_zst)], stdout=subprocess.PIPE, text=True, errors="replace"
            )
        else:
            url = f"https://logan-pub.s3.amazonaws.com/c/{run}/{run}.contigs.fa.zst"
            p1 = subprocess.Popen(["curl", "-fsSL", url], stdout=subprocess.PIPE)
            p2 = subprocess.Popen(
                ["zstd", "-dc"], stdin=p1.stdout, stdout=subprocess.PIPE, text=True, errors="replace"
            )
            assert p1.stdout is not None
            p1.stdout.close()
        assert p2.stdout is not None
        keep = None
        keep_hdr = ""
        buf: list[str] = []
        got = 0
        for line in p2.stdout:
            if line.startswith(">"):
                if keep is not None:
                    found[keep] = (keep_hdr, "".join(buf))
                    got += 1
                    if got == len(missing):
                        keep = None
                        break
                tok = line[1:].split()[0]
                if tok in missing:
                    keep = tok
                    keep_hdr = line.strip()
                    buf = []
                else:
                    keep = None
            elif keep is not None:
                buf.append(line.strip())
        if keep is not None and keep not in found:
            found[keep] = (keep_hdr, "".join(buf))
        p2.terminate()
        if p1 is not None:
            p1.terminate()
        p2.wait()
        if p1 is not None:
            p1.wait()
    with open(out_fa, "w") as w:
        for cid, (hdr, seq) in sorted(found.items()):
            w.write(f"{hdr}\n{seq}\n")
    missing_after = sorted(all_wanted - set(found.keys()))
    if missing_after:
        raise RuntimeError(f"Failed to recover Logan target contigs: {missing_after}")
    return {cid: found[cid][1] for cid in sorted(all_wanted)}


def ensure_hmms(cache: Path) -> dict[str, Path]:
    hmms = cache / "hmms"
    pa_dir = hmms / "palm_annot"
    rs_dir = hmms / "rdrp_scan"
    ol_path = hmms / "olendraite" / "olendraite_77.hmm"
    neo_path = hmms / "neordrp2" / "NeoRdRp.2.1.hmm.xz"

    for fn in ("palm", "rdrp_plus", "rdrp_minus", "motifs"):
        download_if_missing(
            f"https://raw.githubusercontent.com/rcedgar/palm_annot/master/hmmdbs/{fn}",
            pa_dir / fn,
        )
    for ext in ("h3f", "h3i", "h3m", "h3p"):
        fn = f"RdRp_HMM_profile_CLUSTALO.db.{ext}"
        download_if_missing(
            f"https://raw.githubusercontent.com/JustineCharon/RdRp-scan/main/Profile_db_and_alignments/{fn}",
            rs_dir / fn,
        )
    if not ol_path.exists() or ol_path.stat().st_size == 0:
        ol_path.parent.mkdir(parents=True, exist_ok=True)
        items = http_get_json("https://api.github.com/repos/ingridole/ViralRdRp_pHMMs/contents/pHMMs")
        tmp = ol_path.with_suffix(".hmm.part")
        with open(tmp, "wb") as w:
            for it in sorted(items, key=lambda x: x["name"]):
                if it["name"].endswith(".hmm"):
                    w.write(http_get_bytes(it["download_url"], timeout=45))
                    time.sleep(0.1)
        tmp.replace(ol_path)
    download_if_missing(
        "https://zenodo.org/api/records/10851672/files/NeoRdRp.2.1.hmm.xz/content",
        neo_path,
        timeout=300,
    )
    pfam13_path = hmms / "pfam13_rdrp.hmm"
    if not pfam13_path.exists() or count_hmms(pfam13_path) < len(PFAM13_RDRP_IDS):
        pfam13_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = pfam13_path.with_suffix(".hmm.part")
        with open(tmp, "wb") as w:
            for pid in PFAM13_RDRP_IDS:
                raw = None
                for base in (
                    "https://www.ebi.ac.uk/interpro/api/entry/pfam",
                    "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam",
                ):
                    for attempt in range(3):
                        try:
                            raw = http_get_bytes(f"{base}/{pid}?annotation=hmm", timeout=45)
                            break
                        except urllib.error.HTTPError:
                            time.sleep(0.5 * (attempt + 1))
                    if raw is not None:
                        break
                if raw is None:
                    raise RuntimeError(f"Failed to download Pfam HMM {pid}")
                if raw[:2] == b"\x1f\x8b":
                    raw = gzip.decompress(raw)
                w.write(raw)
                time.sleep(0.25)
        tmp.replace(pfam13_path)
    return {
        "palm": pa_dir / "palm",
        "rdrp_plus": pa_dir / "rdrp_plus",
        "rdrp_minus": pa_dir / "rdrp_minus",
        "motifs": pa_dir / "motifs",
        "olendraite77": ol_path,
        "rdrp_scan": rs_dir / "RdRp_HMM_profile_CLUSTALO.db",
        "neordrp2_xz": neo_path,
        "pfam13_rdrp": pfam13_path,
    }


def count_hmms(path: Path) -> int:
    n = 0
    opener = lzma.open if path.suffix == ".xz" else open
    with opener(path, "rb") as f:
        for line in f:
            if line.startswith(b"HMMER3/"):
                n += 1
    return n


def ensure_cellular_controls(cache: Path) -> dict[str, str]:
    cell_fa = cache / "cellular_controls.faa"
    if cell_fa.exists() and cell_fa.stat().st_size > 0:
        return read_fasta(cell_fa)
    recs = []
    for lbl, acc in CELL_CTRL_ACCS:
        txt = http_get_bytes(
            f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30
        ).decode("utf-8")
        seq = "".join(ln.strip() for ln in txt.splitlines() if not ln.startswith(">"))
        recs.append((f"{lbl}|{acc} len={len(seq)}", seq))
        time.sleep(HTTP_DELAY_S)
    write_fasta(cell_fa, recs)
    return read_fasta(cell_fa)


def ensure_genbank_records(cache: Path) -> dict[str, dict]:
    out = {}
    for acc in ("BDQA01000270.1", "BDQA01000370.1"):
        gb_p = cache / f"{acc}.gb"
        if not gb_p.exists() or gb_p.stat().st_size == 0:
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=nuccore&id={acc}&rettype=gb&retmode=text"
            )
            gb_p.write_text(http_get_bytes(url, timeout=30).decode("utf-8", errors="replace"))
            time.sleep(HTTP_DELAY_S)
        txt = gb_p.read_text()
        origin = txt.split("ORIGIN", 1)[1]
        nt = re.sub(r"[^acgtnACGTN]", "", origin).upper()
        prots = {}
        for pid, tr in re.findall(r'/protein_id="([^"]+)".*?/translation="([^"]+)"', txt, re.S):
            prots[pid] = re.sub(r"\s+", "", tr)
        orfs = []
        for s, e, seg, p5, p3 in s2s_orfs(nt, min_aa=65):
            kr = (seg.count("K") + seg.count("R")) / len(seg) * 100.0
            orfs.append({"nt_start": s + 1, "nt_end": e, "len_aa": len(seg), "kr_pct": round(kr, 1), "seq_head": seg[:24]})
        out[acc] = {"len_nt": len(nt), "gc_pct": gc_pct(nt), "proteins": prots, "orfs_ge65aa": orfs}
    return out


def parse_domtbl(path: Path, is_hmmscan: bool = False) -> dict[str, dict]:
    """Return best hit per query sequence, selecting the best-scoring domain on equal seq_evalue."""
    best: dict[str, tuple[tuple[float, float, float, float], dict]] = {}
    if not path.exists():
        return {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.split()
            if len(cols) < 22:
                continue
            if is_hmmscan:
                qname, hname = cols[3], cols[0]
            else:
                qname, hname = cols[0], cols[3]
            seq_e = float(cols[6])
            seq_score = float(cols[7])
            c_eval = float(cols[11])
            i_eval = float(cols[12])
            dom_score = float(cols[13])
            ali_from, ali_to = int(cols[17]), int(cols[18])
            cand_key = (seq_e, i_eval, c_eval, -dom_score)
            if qname not in best or cand_key < best[qname][0]:
                best[qname] = (
                    cand_key,
                    {
                        "hmm": hname,
                        "seq_evalue": seq_e,
                        "seq_score": seq_score,
                        "c_evalue": c_eval,
                        "i_evalue": i_eval,
                        "dom_score": dom_score,
                        "ali_from": ali_from,
                        "ali_to": ali_to,
                    },
                )
    return {q: rec for q, (_, rec) in best.items()}


def run_hmm_suite(cache: Path, hmm_paths: dict[str, Path], query_fa: Path) -> dict[str, dict[str, dict]]:
    hmmsearch = find_bin("hmmsearch")
    hmmscan = find_bin("hmmscan")
    out_dir = cache / "hmm_out"
    out_dir.mkdir(exist_ok=True)
    q_mtime = query_fa.stat().st_mtime
    specs = [
        ("palm", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "palm.domtbl"), str(hmm_paths["palm"]), str(query_fa)]),
        ("rdrp_plus", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "rdrp_plus.domtbl"), str(hmm_paths["rdrp_plus"]), str(query_fa)]),
        ("rdrp_minus", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "rdrp_minus.domtbl"), str(hmm_paths["rdrp_minus"]), str(query_fa)]),
        ("motifs", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "motifs.domtbl"), str(hmm_paths["motifs"]), str(query_fa)]),
        ("olendraite77", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "olendraite77.domtbl"), str(hmm_paths["olendraite77"]), str(query_fa)]),
        ("rdrp_scan", True, [hmmscan, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "rdrp_scan.domtbl"), str(hmm_paths["rdrp_scan"]), str(query_fa)]),
        ("pfam13_rdrp", False, [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(out_dir / "pfam13_rdrp.domtbl"), str(hmm_paths["pfam13_rdrp"]), str(query_fa)]),
    ]
    parsed: dict[str, dict[str, dict]] = {}
    for name, is_scan, cmd in specs:
        dom_p = out_dir / f"{name}.domtbl"
        if not dom_p.exists() or dom_p.stat().st_size == 0 or dom_p.stat().st_mtime < q_mtime:
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        parsed[name] = parse_domtbl(dom_p, is_hmmscan=is_scan)

    neo_dom = out_dir / "neordrp2.domtbl"
    if not neo_dom.exists() or neo_dom.stat().st_size == 0 or neo_dom.stat().st_mtime < q_mtime:
        proc = subprocess.Popen(
            [hmmsearch, "--cpu", "4", "-E", "10", "--domE", "10", "--domtblout", str(neo_dom), "-", str(query_fa)],
            stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
        )
        assert proc.stdin is not None
        with lzma.open(hmm_paths["neordrp2_xz"], "rb") as src:
            while True:
                chunk = src.read(1 << 20)
                if not chunk:
                    break
                try:
                    proc.stdin.write(chunk)
                except BrokenPipeError:
                    break
        proc.stdin.close()
        proc.wait()
        if proc.returncode != 0:
            raise RuntimeError(f"NeoRdRp2 hmmsearch failed rc={proc.returncode}")
    parsed["neordrp2"] = parse_domtbl(neo_dom, is_hmmscan=False)
    return parsed


def check_ordered_bc_alignment(
    hmm_path: Path,
    seqs_subset: dict[str, str],
    cache: Path,
    is_scan: bool = False,
    z_size: int | None = None,
) -> list[dict]:
    """Verify whether E<=1e-2 HMM hits align canonical Motif B (SGx3T) and Motif C (GDD) colinearly."""
    tool = find_bin("hmmscan" if is_scan else "hmmsearch")
    sub_fa = cache / "tmp_bc_check.faa"
    write_fasta(sub_fa, list(seqs_subset.items()))
    cmd = [tool, "--cpu", "2", "-E", "1e-2", "--domE", "5e-2"]
    if not is_scan and z_size is not None:
        cmd += ["-Z", str(z_size)]
    cmd += [str(hmm_path), str(sub_fa)]
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    hits: list[dict] = []
    cur_hdr = ""
    cur_hit = ""
    q_aln = ""

    def flush() -> None:
        nonlocal cur_hit, q_aln
        if cur_hit and q_aln:
            sg_m = re.search(r"SG[A-Z]{2,3}[TN][A-Z]{0,2}[ST]|SG[A-Z]{3}T", q_aln)
            gdd_i = q_aln.find("GDD")
            has_sg = bool(sg_m)
            has_gdd = gdd_i >= 0
            ordered = bool(sg_m and gdd_i >= 0 and sg_m.start() < gdd_i)
            hits.append({
                "query": cur_hdr,
                "target": cur_hit,
                "has_SGx3T_motif_B": has_sg,
                "has_GDD_motif_C": has_gdd,
                "ordered_B_before_C": ordered,
            })
        cur_hit = ""
        q_aln = ""

    for line in p.stdout.splitlines():
        if line.startswith("Query:"):
            flush()
            cur_hdr = line.split()[1]
        elif line.startswith(">>"):
            flush()
            cur_hit = line.split()[1]
        elif line.startswith("//") or line.startswith("Internal pipeline"):
            flush()
        elif cur_hit:
            s = line.strip()
            prefix = cur_hdr if is_scan else cur_hit
            if s.startswith(prefix):
                parts = s.split()
                if len(parts) >= 4:
                    q_aln += parts[2].upper().replace("-", "")
    flush()
    return hits


def detect_l1_palm_motifs(seq: str, is_l1b: bool = False) -> dict:
    """Anchor on Motif C (GDD) first, then find Motif B (SGx3T) and Motif A (D-x4-E) upstream."""
    c_all = list(re.finditer(r"[ILVMS][A-Z]GDD", seq))
    c_match = None
    b_match = None
    for cm in c_all:
        b_lo = max(0, cm.start() - 45)
        b_hi = max(0, cm.start() - 18)
        b_win = seq[b_lo:b_hi]
        bm = re.search(r"SG[A-Z]{3}T", b_win) or (re.search(r"SG[A-Z]{2}NT", b_win) if is_l1b else None)
        if bm:
            c_match = (cm.start(), cm.group())
            b_match = (b_lo + bm.start(), seq[b_lo + bm.start(): b_lo + bm.start() + 10])
            break
    a_match = None
    if b_match:
        a_lo = max(0, b_match[0] - 55)
        a_hi = max(0, b_match[0] - 15)
        am_list = list(re.finditer(r"D[A-Z]{4}E", seq[a_lo:a_hi]))
        if am_list:
            am = am_list[-1]
            a_match = (a_lo + am.start(), am.group())
    f_match = None
    if a_match:
        f_lo = max(0, a_match[0] - 95)
        f_hi = max(0, a_match[0] - 40)
        fm = re.search(r"R[QTA][IRVG]", seq[f_lo:f_hi]) or re.search(r"[KR][A-Z][KR]", seq[f_lo:f_hi])
        if fm:
            f_match = (f_lo + fm.start(), fm.group())
    gdw_match = None
    if b_match:
        g_lo = max(0, b_match[0] - 155)
        g_hi = max(0, b_match[0] - 95)
        gm = re.search(r"G[DEN][WYF]", seq[g_lo:g_hi])
        if gm:
            gdw_match = (g_lo + gm.start(), gm.group())
    f_pos = f_match[0] + 1 if f_match else None
    a_pos = a_match[0] + 1 if a_match else None
    b_pos = b_match[0] + 1 if b_match else None
    c_pos = (c_match[0] + 3) if c_match else None  # G of GDD
    return {
        "palm_order": "A-B-C" if (a_pos and b_pos and c_pos and a_pos < b_pos < c_pos) else "partial",
        "motif_F": f_match[1] if f_match else "",
        "pos_F": f_pos,
        "motif_A": a_match[1] if a_match else "",
        "pos_A": a_pos,
        "motif_B": b_match[1] if b_match else "",
        "pos_B": b_pos,
        "motif_C": c_match[1] if c_match else "",
        "pos_C": c_pos,
        "d_FA": (a_pos - f_pos) if (f_pos and a_pos) else None,
        "d_AB": (b_pos - a_pos) if (a_pos and b_pos) else None,
        "d_BC": (c_pos - b_pos) if (b_pos and c_pos) else None,
        "d_AC": (c_pos - a_pos) if (a_pos and c_pos) else None,
        "upstream_GDW_motif": gdw_match[1] if gdw_match else "",
        "upstream_GDW_to_B": (b_match[0] - gdw_match[0]) if (gdw_match and b_match) else None,
    }


def detect_permuted_cab_motifs(seq: str) -> dict:
    cm = re.search(r"[ILVMC][A-Z]GDD", seq)
    am = re.search(r"D[A-Z]{4}E", seq[cm.end():cm.end() + 40]) if cm else None
    a_abs = cm.end() + am.start() if (cm and am) else None
    bm = re.search(r"SG[A-Z]{3}T", seq[a_abs:a_abs + 60]) if a_abs is not None else None
    b_abs = a_abs + bm.start() if (a_abs is not None and bm) else None
    fm = re.search(r"RTR[A-Z]{2}", seq[max(0, cm.start() - 90):cm.start() - 35]) if cm else None
    f_abs = (max(0, cm.start() - 90) + fm.start()) if (cm and fm) else None
    c_pos = (cm.start() + 3) if cm else None
    return {
        "palm_order": "C-A-B" if (c_pos and a_abs and b_abs and c_pos < a_abs < b_abs) else "partial",
        "motif_F": fm.group() if fm else "",
        "pos_F": (f_abs + 1) if f_abs is not None else None,
        "motif_A": am.group() if am else "",
        "pos_A": (a_abs + 1) if a_abs is not None else None,
        "motif_B": seq[b_abs:b_abs + 10] if b_abs is not None else "",
        "pos_B": (b_abs + 1) if b_abs is not None else None,
        "motif_C": cm.group() if cm else "",
        "pos_C": c_pos,
        "d_FC": (c_pos - (f_abs + 1)) if (c_pos and f_abs is not None) else None,
        "d_CA": ((a_abs + 1) - c_pos) if (c_pos and a_abs is not None) else None,
        "d_AB": ((b_abs + 1) - (a_abs + 1)) if (b_abs is not None and a_abs is not None) else None,
        "d_FA": None,
        "d_BC": None,
        "d_AC": None,
    }


def detect_ref_motifs(key: str, seq: str) -> dict:
    if key not in CANON_REF_MOTIFS:
        return {"palm_order": "ref_unparsed", "motif_F": "", "pos_F": None, "motif_A": "", "pos_A": None, "motif_B": "", "pos_B": None, "motif_C": "", "pos_C": None, "d_FA": None, "d_AB": None, "d_BC": None, "d_AC": None}
    mf, ma, mb, mc, order = CANON_REF_MOTIFS[key]
    pf = seq.find(mf)
    pa = seq.find(ma)
    pb_raw = seq.find(mb)
    pb = (pb_raw + mb.find("S")) if pb_raw >= 0 else -1
    pc_raw = seq.find(mc)
    if mc == "ADN":
        pc = pc_raw
    elif mc == "KSDD":
        pc = pc_raw + 1
    else:
        pc = pc_raw + mc.find("GDD") if "GDD" in mc else pc_raw
    f_pos = pf + 1 if pf >= 0 else None
    a_pos = pa + 1 if pa >= 0 else None
    b_pos = pb + 1 if pb >= 0 else None
    c_pos = pc + 1 if pc_raw >= 0 else None
    return {
        "palm_order": order,
        "motif_F": mf if pf >= 0 else "",
        "pos_F": f_pos,
        "motif_A": ma if pa >= 0 else "",
        "pos_A": a_pos,
        "motif_B": mb if pb_raw >= 0 else "",
        "pos_B": b_pos,
        "motif_C": mc if pc_raw >= 0 else "",
        "pos_C": c_pos,
        "d_FA": (a_pos - f_pos) if (f_pos and a_pos and order == "A-B-C") else None,
        "d_AB": (b_pos - a_pos) if (a_pos and b_pos and b_pos > a_pos) else None,
        "d_BC": (c_pos - b_pos) if (b_pos and c_pos and order == "A-B-C") else None,
        "d_AC": (c_pos - a_pos) if (a_pos and c_pos and order == "A-B-C") else None,
    }


def load_or_run_ebi_phmmer(cache: Path, all_seqs: dict[str, str]) -> list[dict]:
    out_p = cache / "ebi_phmmer_results.json"
    if out_p.exists() and out_p.stat().st_size > 0:
        return json.loads(out_p.read_text())
    jobs = []
    for qk, dbs in EBI_QUERY_SPECS:
        seq = all_seqs[qk]
        for db in dbs:
            payload = json.dumps({"database": db, "input": f">{qk}\n{seq}", "input_type": "sequence"}).encode()
            req = urllib.request.Request(
                "https://www.ebi.ac.uk/Tools/hmmer/api/v1/search/phmmer",
                data=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": USER_AGENT},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=30) as r:
                jid = json.loads(r.read().decode())["id"]
            jobs.append((qk, db, jid))
            time.sleep(HTTP_DELAY_S)
    results = []
    for qk, db, jid in jobs:
        for _ in range(15):
            req = urllib.request.Request(
                f"https://www.ebi.ac.uk/Tools/hmmer/api/v1/result/{jid}",
                headers={"Accept": "application/json", "User-Agent": USER_AGENT},
            )
            try:
                with urllib.request.urlopen(req, timeout=30) as r:
                    d = json.loads(r.read().decode())
                    res = d.get("result")
                    if res is not None:
                        hits = res.get("hits", [])
                        top = []
                        for h in hits[:5]:
                            meta = h.get("metadata", {})
                            top.append({
                                "acc": meta.get("accession") or h.get("name") or "",
                                "evalue": h.get("evalue"),
                                "score": h.get("score"),
                                "kingdom": meta.get("kingdom") or h.get("kingdom") or "",
                                "species": meta.get("species") or h.get("species") or "",
                                "desc": meta.get("description") or h.get("desc") or "",
                            })
                        results.append({
                            "query": qk,
                            "db": db,
                            "job_id": jid,
                            "nseqs": res.get("stats", {}).get("nseqs", 0),
                            "nhits": len(hits),
                            "top": top,
                        })
                        break
            except urllib.error.HTTPError as e:
                if e.code not in (202, 404):
                    break
            time.sleep(3.0)
        time.sleep(HTTP_DELAY_S)
    out_p.write_text(json.dumps(results, indent=2))
    return results


def parse_pdb_plddt(pdb_path: Path, start: int = 1, end: int = 99999) -> dict:
    bvals = []
    seen = set()
    seq = []
    with open(pdb_path) as f:
        for ln in f:
            if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
                rs = int(ln[22:26].strip())
                if rs in seen or not (start <= rs <= end):
                    continue
                seen.add(rs)
                seq.append(AA3.get(ln[17:20].strip(), "X"))
                bvals.append(float(ln[60:66]))
    n = len(bvals)
    return {
        "n_res": n,
        "mean_plddt": round(sum(bvals) / n, 2) if n else 0.0,
        "pct_lt50": round(sum(1 for b in bvals if b < 50.0) / n * 100.0, 1) if n else 0.0,
        "pct_lt70": round(sum(1 for b in bvals if b < 70.0) / n * 100.0, 1) if n else 0.0,
        "pct_ge80": round(sum(1 for b in bvals if b >= 80.0) / n * 100.0, 1) if n else 0.0,
        "seq": "".join(seq),
    }


def ensure_afdb_pdb(cache: Path, acc: str) -> Path:
    af_dir = cache / "afdb"
    af_dir.mkdir(exist_ok=True)
    pdb_p = af_dir / f"{acc}.pdb"
    if not pdb_p.exists() or pdb_p.stat().st_size == 0:
        af = http_get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
        download_if_missing(af[0]["pdbUrl"], pdb_p, timeout=60)
        time.sleep(HTTP_DELAY_S)
    return pdb_p


def run_foldseek_api(pdb_path: Path, mode: str, dbs: list[str], out_json: Path) -> dict:
    if out_json.exists() and out_json.stat().st_size > 0:
        return json.loads(out_json.read_text())
    import requests
    with open(pdb_path, "rb") as f:
        r = requests.post(
            "https://search.foldseek.com/api/ticket",
            files={"q": (pdb_path.name, f)},
            data={"mode": mode, "database[]": dbs},
            timeout=60,
        )
    r.raise_for_status()
    tid = r.json().get("id") or r.json().get("ticket")
    for _ in range(60):
        time.sleep(3.0)
        sr = requests.get(f"https://search.foldseek.com/api/ticket/{tid}", timeout=30).json()
        if sr.get("status") == "COMPLETE":
            res = requests.get(f"https://search.foldseek.com/api/result/{tid}/0", timeout=60).json()
            out_json.write_text(json.dumps(res))
            return res
        if sr.get("status") == "ERROR":
            raise RuntimeError(f"Foldseek error for {pdb_path.name}")
    raise TimeoutError(f"Foldseek timeout for {pdb_path.name}")


def summarize_foldseek_raw(res: dict, n_top: int = 5) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for blk in res.get("results", []):
        dbn = blk.get("db", "unknown")
        alns = blk.get("alignments", [[]])
        top = alns[0] if alns else []
        out[dbn] = [
            {
                "target": str(h.get("target", "")),
                "evalue_or_tm": h.get("eval"),
                "prob": h.get("prob"),
                "score": h.get("score"),
                "seq_id_pct": h.get("seqId"),
                "aln_len": h.get("alnLength"),
                "q_range": f"{h.get('qStartPos')}-{h.get('qEndPos')}",
                "t_range": f"{h.get('dbStartPos')}-{h.get('dbEndPos')}",
                "tax": h.get("taxName"),
            }
            for h in top[:n_top]
        ]
    return out


def ensure_foldseek_3diaa_afdb(cache: Path, pdb_map: dict[str, Path], n_top: int = 8) -> dict[str, dict[str, list[dict]]]:
    """Load or execute live Foldseek 3diaa searches for the 5 AFDB structures."""
    out_p = cache / "foldseek_afdb_hits.json"
    if out_p.exists() and out_p.stat().st_size > 0:
        return json.loads(out_p.read_text())
    combined: dict[str, dict[str, list[dict]]] = {}
    for acc, dbs in FOLDSEEK_3DIAA_SPECS:
        raw = run_foldseek_api(pdb_map[acc], "3diaa", dbs, cache / f"foldseek_3diaa_{acc}.json")
        db_hits: dict[str, list[dict]] = {}
        for blk in raw.get("results", []):
            dbn = blk.get("db", "unknown")
            alns = blk.get("alignments", [[]])
            top = alns[0] if alns else []
            db_hits[dbn] = [
                {
                    "target": str(h.get("target", "")),
                    "prob": h.get("prob"),
                    "evalue": h.get("eval"),
                    "score": h.get("score"),
                    "seqId": h.get("seqId"),
                    "alnLength": h.get("alnLength"),
                    "qStartPos": h.get("qStartPos"),
                    "qEndPos": h.get("qEndPos"),
                    "tStartPos": h.get("dbStartPos"),
                    "tEndPos": h.get("dbEndPos"),
                    "tLen": h.get("dbLen"),
                    "qTmScore": h.get("qTmScore"),
                    "tTmScore": h.get("tTmScore"),
                    "taxName": h.get("taxName"),
                    "description": str(h.get("target", "")),
                }
                for h in top[:n_top]
            ]
        combined[acc] = db_hits
    out_p.write_text(json.dumps(combined, indent=2))
    return combined


def sanitize_json(obj):
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_json(x) for x in obj]
    return obj


def fmt_e(val: float | None) -> str:
    if val is None:
        return ""
    return f"{val:.2e}"


def build_prjdb5090_followup(cache: Path) -> dict:
    """Summarize PRJDB5090 habitat/filtration, Jam 16S/18S rRNA Asgard check, and BDQA01 RBS/RSCU."""
    def _gb_nt(acc: str) -> str:
        txt = (cache / f"{acc}.gb").read_text()
        return re.sub(r"[^acgtnACGTN]", "", txt.split("ORIGIN", 1)[1]).upper()

    def _orf_rbs(nt: str, label: str, s1: int, e1: int) -> dict:
        s0 = s1 - 1
        up = nt[max(0, s0 - 20):max(0, s0 - 3)]
        m3 = nt[s0 - 3] if s0 >= 3 else ""
        p4 = nt[s0 + 3] if s0 + 3 < len(nt) else ""
        return {
            "orf": label,
            "coords_1based": f"{s1}..{e1}",
            "len_aa_incl_stop": (e1 - s1 + 1) // 3,
            "start_codon": nt[s0:s0 + 3],
            "stop_codon": nt[e1 - 3:e1],
            "up_minus20_to_minus4": up,
            "has_GGTGA": "GGTGA" in up,
            "has_AGGAG": "AGGAG" in up,
            "has_GGAG_or_GAGGA": ("GGAG" in up) or ("GAGGA" in up),
            "kozak_minus3": m3,
            "kozak_plus4": p4,
            "kozak_optimal_AG_G": (m3 in "AG") and (p4 == "G"),
        }

    nt270 = _gb_nt("BDQA01000270.1")
    nt370 = _gb_nt("BDQA01000370.1")
    n_ggtga_270_plus = nt270.count("GGTGA")
    n_ggtga_370_plus = nt370.count("GGTGA")
    bdqa_rbs = {
        "BDQA01000270.1_Jam_full_11": {
            "len_nt": len(nt270),
            "gc_pct": gc_pct(nt270),
            "overlapping_stop_start_couplings": [
                {"junction": "ORF1(TAA 2280..2282)->ORF3(ATG 2282..2284)", "motif": nt270[2279:2284], "overlap_nt": 1},
                {"junction": "ORF3(TGA 2501..2503)->RdRp(ATG 2503..2505)", "motif": nt270[2500:2505], "overlap_nt": 1},
            ],
            "orfs": [
                _orf_rbs(nt270, "ORF1", 129, 2282),
                _orf_rbs(nt270, "ORF2_s2s_no_inframe_ATG", 2053, 2301),
                _orf_rbs(nt270, "ORF3_ATG", 2282, 2503),
                _orf_rbs(nt270, "RdRp", 2503, 4017),
            ],
            "orf3_aggag_context_note": (
                f"AGGAG/GGAGG upstream of ORF3@2282 (spacer 9 nt) lies inside ORF1 C-terminus encoding TSGRRED*; "
                f"0 GGTGA upstream [-20,-4] of any ORF start codon on BDQA01000270.1 or BDQA01000370.1 "
                f"({n_ggtga_270_plus} and {n_ggtga_370_plus} internal + strand GGTGA occurrences, respectively, none upstream of start codons)."
            ),
        },
        "BDQA01000370.1_Jam_full_201": {
            "len_nt": len(nt370),
            "gc_pct": gc_pct(nt370),
            "orfs": [
                _orf_rbs(nt370, "RdRp", 23, 1522),
            ],
        },
    }

    jam_p = cache / "prjdb5090_jam_verified.json"
    if jam_p.exists() and jam_p.stat().st_size > 0:
        jam_data = json.loads(jam_p.read_text())
        jam_source = "cache:prjdb5090_jam_verified.json"
    else:
        jam_data = json.loads(_VERIFIED_PRJDB5090_JAM_JSON)
        jam_source = "embedded_verified_snapshot:PRJDB5090_Jam_5runs_1292660_contigs"

    rscu_p = cache / "bdqa_rscu_comparison.json"
    if rscu_p.exists() and rscu_p.stat().st_size > 0:
        rscu_raw = json.loads(rscu_p.read_text())
        rscu_compact = {
            "reference_codon_profiles": {
                k: {kk: round(vv, 4) if isinstance(vv, float) else vv for kk, vv in v.items() if kk != "rscu59"}
                for k, v in rscu_raw.get("refs", {}).items()
            },
            "query_codon_profiles": {
                k: {kk: round(vv, 4) if isinstance(vv, float) else vv for kk, vv in v.items() if kk != "rscu59"}
                for k, v in rscu_raw.get("queries", {}).items()
            },
            "correlations_raw_and_gc3_partial": rscu_raw.get("correlations", {}),
            "ipnv_n_cds_caveat": "Vir_IPNV_Birnaviridae has only n=3 CDS (NC_001915.1 + NC_001916.1), so IPNV RSCU correlations are exploratory.",
            "upstream_cache_source": "cache:bdqa_rscu_comparison.json",
        }
    else:
        rscu_compact = json.loads(_VERIFIED_BDQA_RSCU_JSON)
        rscu_compact["upstream_cache_source"] = "embedded_verified_snapshot:8_NCBI_refs_vs_BDQA_and_L1_RSCU"

    mgii_parts, mgi_parts = [], []
    mgii_tot = mgi_tot = 0
    for run in ("DRR067253", "DRR067252", "DRR067251", "DRR067254", "DRR067250"):
        rr = jam_data.get(run, {}).get("rrna_ge120bp_ge80id", {})
        c2 = int(rr.get("Arch_MGII_Poseidoniales_16S", 0))
        c1 = int(rr.get("Arch_Nitrosopumilus_16S", 0))
        if c2:
            mgii_parts.append(f"{run}: {c2}")
            mgii_tot += c2
        if c1:
            mgi_parts.append(f"{run}: {c1}")
            mgi_tot += c1
    pelagic_arch_str = (
        f"Marine Group II Poseidoniales (total {mgii_tot}; {', '.join(mgii_parts)}) "
        f"and Marine Group I Nitrosopumilus (total {mgi_tot}; {', '.join(mgi_parts)})"
    )

    return {
        "bioproject_metadata": {
            "bioproject": "PRJDB5090 (NCBI numeric UID 474845)",
            "assembly_biosample": "SAMD00078346 (Jam_RNA_virus; derived_from SAMD00057756 + SAMD00057757)",
            "station_jam_coords_date": "Pacific Ocean coastal surface water, 35.199 N 139.392 E, depth 0 m, 2015-12-21",
            "other_stations": "St73 (47.0122 N 160.0192 E), St79 (46.9718 N 166.7472 E), St97 (46.9859 N 179.4263 W), St122 (47.0035 N 151.4048 W); all depth 0 m pelagic surface seawater",
            "filtration_and_library": "2 L surface seawater passed through 0.2 um filter into filter-trapped cellular fraction (Jam_Cell, SAMD00057757: DRR067252 dsRNA FLDS, DRR067253/254 rRNA-depleted ssRNA-Seq cDNA) and purified extracellular virus-particle filtrate (Jam_Flowthrough, SAMD00057756: DRR067250 dsRNA FLDS, DRR067251 ssRNA-Seq cDNA)",
            "logan_s3_availability": "25/25 PRJDB5090 DRR runs (DRR067250..DRR067274) return HTTP 200 on Logan S3 (0.14-22.75 MB each)",
        },
        "jam_rrna_and_fraction_audit": {
            "upstream_cache_source": jam_source,
            "total_jam_contigs_scanned": sum(v.get("n_contigs", 0) for v in jam_data.values()),
            "thresholds": "blastn E<=1e-10, alen>=120 bp, pident>=80% against 16-ref Bacteria/Archaea(MGI,MGII,Asgard MK-D1,Heimdall,Bathy,Sulfolobus)/Euk 18S+chloroplast panel",
            "asgard_16s_hits_all_5_jam_runs": 0,
            "pelagic_surface_archaea_detected": pelagic_arch_str,
            "dominant_taxa_note": "Oxygenated 0 m surface seawater dominated by cyanobacteria/marine bacteria, marine picoeukaryotes (diatoms/dinoflagellates/prasinophytes), and pelagic MGII/MGI archaea; 0 Asgardarchaeota (MK-D1/Heimdall) 16S rRNA contigs detected (1 weak 203-bp 81.8% Bathyarchaeota-closest hit in DRR067252).",
            "extracellular_and_pelagic_recovery": "BDQA01000270.1 appears in BOTH purified <0.2 um extracellular virion FLDS (DRR067250: 98.6%/643bp & 83.4%/1030bp) AND >0.2 um intracellular FLDS (DRR067252: 96.6%/4093bp) plus pelagic St73 intracellular FLDS (DRR067257: 1 BDQA01000270.1 contig), whereas BDQA01000370.1 is recovered only in the purified <0.2 um extracellular virion filtrate (DRR067250: 94.6%/1561bp). Seven non-BDQA01 Jam contig hits (DRR067250: 2; DRR067252: 5; DRR067250_371558 and DRR067252_120749 both hit SRR26215706_105249 at 25.78%/225 aa) match L1 RdRps without matching BDQA01000270/370 (e.g., DRR067250_69016 [2,086 nt, GC 54.6%, extracellular] C-A-B ILGDD->DGVNWE->SGVWDT; DRR067252_87776 [1,075 nt, GC 50.0%] C-A-B ILGDD->DGANWE->SGVWDT; DRR067252_115277 [1,117 nt, GC 48.2%] C-A-B CLGDD->SGVWDT, E=8.0e-21).",
            "per_run_jam": jam_data,
        },
        "bdqa_translation_signals": bdqa_rbs,
        "bdqa_vs_l1_rscu_and_composition": rscu_compact,
    }


def main() -> None:
    cache = pillar_cache("p6")
    hmm_paths = ensure_hmms(cache)
    contigs = recover_logan_contigs(cache)
    cell_ctrls = ensure_cellular_controls(cache)
    gb_refs = ensure_genbank_records(cache)
    p2_aln = {k: v.replace("-", "") for k, v in read_fasta(DATA_DIR / "p2_rdrp_alignment.faa").items()}

    cat_rows = {}
    with open(DATA_DIR / "p2_viral_rdrp_catalog.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cat_rows[r["contig_id"]] = r

    # 1. Extract full-length Lineage 1 ORFs & write tracked data/p6_lineage1_complete_orfs.faa
    all_query_recs: list[tuple[str, str]] = []
    tracked_orf_recs: list[tuple[str, str]] = []
    l1_rdrp_full: dict[str, str] = {}
    l1_orf1_full: dict[str, str] = {}
    l1_extra_orf: dict[str, str] = {}
    l1_linkers: dict[str, list[dict]] = {}
    genome_arch: list[dict] = []

    for cid in sorted(contigs):
        r = cat_rows[cid]
        ori = r["orig_orient"]
        fwd = contigs[cid] if ori == "+" else revcomp(contigs[cid])
        orfs = s2s_orfs(fwd, min_aa=65)
        subclade = "L1b" if cid in L1B_IDS else "L1a"
        rec_entry = {
            "contig_id": cid,
            "run": r["run"],
            "subclade": subclade,
            "contig_type": r["contig_type"],
            "len_nt": len(fwd),
            "gc_pct": gc_pct(fwd),
            "orig_orient": ori,
            "orf1_aa": None,
            "rdrp_aa": None,
            "linker_count": 0,
            "extra_orf_aa": None,
        }
        l1_linkers[cid] = []
        for s, e, seg, p5, p3 in orfs:
            kr = round((seg.count("K") + seg.count("R")) / len(seg) * 100.0, 1)
            if "GDD" in seg and len(seg) >= 450:
                key = f"L1_RDRP_FULL|{cid}"
                l1_rdrp_full[cid] = seg
                hdr = f"{key} subclade={subclade} len={len(seg)} nt={s+1}..{e} partial5={p5} partial3={p3} gc={gc_pct(fwd[s:e])}"
                all_query_recs.append((f"{key} len={len(seg)}", seg))
                tracked_orf_recs.append((hdr, seg))
                rec_entry["rdrp_aa"] = len(seg)
            elif len(seg) >= 500 or (cid == "SRR31926116_17168" and len(seg) == 284) or (cid == "SRR31926144_523027" and len(seg) == 390):
                key = f"L1_ORF1|{cid}"
                l1_orf1_full[cid] = seg
                hdr = f"{key} subclade={subclade} len={len(seg)} nt={s+1}..{e} partial5={p5} partial3={p3} kr_pct={kr}"
                all_query_recs.append((f"{key} len={len(seg)}", seg))
                tracked_orf_recs.append((hdr, seg))
                rec_entry["orf1_aa"] = len(seg)
            elif cid == "DRR851383_184289" and "GPSGSG" in seg:
                key = f"L1_EXTRA_ORF|{cid}"
                l1_extra_orf[cid] = seg
                wm = re.search(r"GPSGSG[A-Z]{3}", seg)
                walker_a_motif = wm.group() if wm else "GPSGSGKSS"
                hdr = f"{key} subclade={subclade} len={len(seg)} nt={s+1}..{e} partial3={p3} gc={gc_pct(fwd[s:e])} motif={walker_a_motif}"
                all_query_recs.append((f"{key} len={len(seg)}", seg))
                tracked_orf_recs.append((hdr, seg))
                rec_entry["extra_orf_aa"] = len(seg)
            elif 65 <= len(seg) <= 135 and kr >= 18.0:
                key = f"L1_LINKER|{cid}_{s}"
                l1_linkers[cid].append({"nt_start": s + 1, "nt_end": e, "len_aa": len(seg), "kr_pct": kr})
                all_query_recs.append((f"{key} len={len(seg)}", seg))
                tracked_orf_recs.append((f"{key} subclade={subclade} len={len(seg)} nt={s+1}..{e} kr_pct={kr}", seg))
                rec_entry["linker_count"] += 1
        genome_arch.append(rec_entry)

    # Verify all 17 Lineage 1 RdRps are full-length from Logan contigs (no trimmed MSA fallback)
    if len(l1_rdrp_full) != 17 or any(len(s) < 450 for s in l1_rdrp_full.values()):
        raise RuntimeError(f"Expected 17 full-length L1 RdRps (>=450 aa), got {len(l1_rdrp_full)}")

    write_fasta(DATA_DIR / "p6_lineage1_complete_orfs.faa", tracked_orf_recs)

    # Positive controls (5-phylum Orthornavirae + Birnaviridae + Bolduc2012 + L2cand_AB)
    pos_map: dict[str, str] = {}
    for k in POS_CTRL_KEYS:
        if k in p2_aln:
            key = f"POS_CTRL|{k}"
            pos_map[key] = p2_aln[k]
            all_query_recs.append((f"{key} len={len(p2_aln[k])}", p2_aln[k]))

    # Deterministic shuffled & reversed L1 negative controls
    rng = random.Random(216)
    shuf_map: dict[str, str] = {}
    rev_map: dict[str, str] = {}
    for cid in sorted(l1_rdrp_full):
        arr = list(l1_rdrp_full[cid])
        rng.shuffle(arr)
        sk = f"NEG_SHUF|{cid}"
        rk = f"NEG_REV|{cid}"
        shuf_map[sk] = "".join(arr)
        rev_map[rk] = l1_rdrp_full[cid][::-1]
        all_query_recs.append((sk, shuf_map[sk]))
        all_query_recs.append((rk, rev_map[rk]))

    for ck, seq in sorted(cell_ctrls.items()):
        all_query_recs.append((f"{ck} len={len(seq)}", seq))

    query_fa = cache / "p6_queries_all.faa"
    write_fasta(query_fa, all_query_recs)
    all_seqs = read_fasta(query_fa)

    # 2. Run all specialized viral RdRp pHMM databases (+ 13 Riboviria RdRp Pfam HMMs)
    hmm_counts = {
        "palm_annot_palm": count_hmms(hmm_paths["palm"]),
        "palm_annot_rdrp_plus": count_hmms(hmm_paths["rdrp_plus"]),
        "palm_annot_rdrp_minus": count_hmms(hmm_paths["rdrp_minus"]),
        "palm_annot_motifs": count_hmms(hmm_paths["motifs"]),
        "olendraite_77": count_hmms(hmm_paths["olendraite77"]),
        "rdrp_scan": 68,
        "pfam13_rdrp": count_hmms(hmm_paths["pfam13_rdrp"]),
        "neordrp2": count_hmms(hmm_paths["neordrp2_xz"]),
    }
    hmm_res = run_hmm_suite(cache, hmm_paths, query_fa)

    # Verify ordered Motif B + Motif C alignment across all 17 full-length L1 RdRps + 34 decoys at full -Z
    bc_subset = {
        k: v for k, v in sorted(all_seqs.items())
        if k.startswith(("L1_RDRP_", "NEG_REV|", "NEG_SHUF|"))
    }
    z_total = len(all_seqs)
    bc_check_motifs = check_ordered_bc_alignment(hmm_paths["motifs"], bc_subset, cache, is_scan=False, z_size=z_total)
    bc_check_scan = check_ordered_bc_alignment(hmm_paths["rdrp_scan"], bc_subset, cache, is_scan=True)
    bc_check_olen = check_ordered_bc_alignment(hmm_paths["olendraite77"], bc_subset, cache, is_scan=False, z_size=z_total)

    # 3. Pairwise L1a <-> L1b homology + L1 17-seq HMM vs Urayama 2018 FLDS marine dsRNA twins + ORF1 HMMs
    blastp = find_bin("blastp")
    makeblastdb = find_bin("makeblastdb")
    mafft = find_bin("mafft")
    hmmbuild = find_bin("hmmbuild")
    hmmsearch = find_bin("hmmsearch")

    l1_17_fa = cache / "l1_17_full.faa"
    l1_17_recs = [(f"L1_RDRP_FULL|{cid}", l1_rdrp_full[cid]) for cid in sorted(l1_rdrp_full)]
    write_fasta(l1_17_fa, l1_17_recs)
    l1_17_mtime = l1_17_fa.stat().st_mtime
    l1_17_aln = cache / "l1_17_full.aln.faa"
    if not l1_17_aln.exists() or l1_17_aln.stat().st_mtime < l1_17_mtime:
        p = subprocess.run([mafft, "--quiet", "--localpair", "--maxiterate", "1000", str(l1_17_fa)], capture_output=True, text=True, check=True)
        l1_17_aln.write_text(p.stdout)
    l1_17_hmm = cache / "l1_17_rdrp.hmm"
    if not l1_17_hmm.exists() or l1_17_hmm.stat().st_mtime < l1_17_aln.stat().st_mtime:
        subprocess.run([hmmbuild, str(l1_17_hmm), str(l1_17_aln)], check=True, stdout=subprocess.DEVNULL)

    gbh21712 = gb_refs["BDQA01000270.1"]["proteins"]["GBH21712.1"]
    gbh21711 = gb_refs["BDQA01000270.1"]["proteins"]["GBH21711.1"]
    gbh21828 = gb_refs["BDQA01000370.1"]["proteins"]["GBH21828.1"]
    viral_twins_fa = cache / "viral_homologs_2.faa"
    write_fasta(viral_twins_fa, [("GBH21712.1", gbh21712), ("GBH21828.1", gbh21828)])

    # Check L1 17-seq HMM vs GBH21712/21828 + pos controls + cell controls
    rdrp_hmm_tgt = cache / "rdrp_hmm_tgt.faa"
    rdrp_hmm_tgt.write_text(viral_twins_fa.read_text() + query_fa.read_text())
    l1_hmm_dom = cache / "hmm_out" / "l1_17_vs_all.domtbl"
    subprocess.run([hmmsearch, "--cpu", "2", "-E", "1", "--domtblout", str(l1_hmm_dom), str(l1_17_hmm), str(rdrp_hmm_tgt)], check=True, stdout=subprocess.DEVNULL)
    l1_hmm_hits = parse_domtbl(l1_hmm_dom)

    # Check specialized HMMs on GBH21712.1 & GBH21828.1 (expected 0 due to C-A-B permutation)
    twins_hmm_hits = {}
    for dbn, is_scan, hp in [("motifs", False, hmm_paths["motifs"]), ("rdrp_scan", True, hmm_paths["rdrp_scan"]), ("olendraite77", False, hmm_paths["olendraite77"])]:
        dp = cache / "hmm_out" / f"twins_{dbn}.domtbl"
        tool = find_bin("hmmscan" if is_scan else "hmmsearch")
        subprocess.run([tool, "--cpu", "2", "-E", "1", "--domtblout", str(dp), str(hp), str(viral_twins_fa)], check=True, stdout=subprocess.DEVNULL)
        twins_hmm_hits[dbn] = parse_domtbl(dp, is_hmmscan=is_scan)

    # Local BLASTP of all 17 L1 RdRps vs GBH21712.1 & GBH21828.1
    bp_twins = subprocess.run(
        [blastp, "-query", str(l1_17_fa), "-subject", str(viral_twins_fa), "-evalue", "1e-2", "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"],
        capture_output=True, text=True, check=True,
    )
    l1_vs_gbh: dict[str, dict] = {}
    for ln in bp_twins.stdout.splitlines():
        q, s, pid, alen, qs, qe, ss, se, ev, bs = ln.split("\t")
        cid = q.split("|", 1)[1]
        cur_best = l1_vs_gbh.get(cid)
        if cur_best is None or float(ev) < cur_best["evalue"]:
            l1_vs_gbh[cid] = {
                "target": s,
                "pident": float(pid),
                "aln_len": int(alen),
                "q_range": f"{qs}-{qe}",
                "t_range": f"{ss}-{se}",
                "evalue": float(ev),
                "bitscore": float(bs),
            }

    # L1a <-> L1b pairwise BLASTP (RdRp and ORF1)
    l1_rdrp_db = cache / "db_RdRp"
    subprocess.run([makeblastdb, "-in", str(l1_17_fa), "-dbtype", "prot", "-out", str(l1_rdrp_db)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    bp_l1 = subprocess.run(
        [blastp, "-query", str(l1_17_fa), "-db", str(l1_rdrp_db), "-evalue", "1e-2", "-outfmt", "6 qseqid sseqid pident length evalue bitscore"],
        capture_output=True, text=True, check=True,
    )
    l1b_bridge_pairs = []
    for ln in bp_l1.stdout.splitlines():
        q, s, pid, alen, ev, bs = ln.split("\t")
        qc, sc = q.split("|")[1], s.split("|")[1]
        if qc == sc:
            continue
        if qc in L1B_IDS and sc in {"DRR851383_184289", "SRR11829260_104685", "SRR31926116_17168", "SRR25689500_22760", "SRR26215706_57778", "SRR11829260_46916"}:
            l1b_bridge_pairs.append({"query": qc, "target": sc, "pident": float(pid), "aln_len": int(alen), "evalue": float(ev), "bitscore": float(bs)})

    # L1 ORF1 C-terminal C2H2 / CxxC-x12-H zinc-finger-like scan + L1a+L1b ORF1 HMM vs GBH21711.1
    orf1_zn_report = []
    for cid, seq in sorted(l1_orf1_full.items()):
        c2h2_strict = re.findall(r"C[A-Z]{2,4}C[A-Z]{10,14}H[A-Z]{2,5}[HC]", seq)
        cxxc_h_like = re.findall(r"C[A-Z]{2,4}C[A-Z]{10,14}H[A-Z]{0,12}[HC]?", seq)
        orf1_zn_report.append({
            "contig_id": cid,
            "subclade": "L1b" if cid in L1B_IDS else "L1a",
            "len_aa": len(seq),
            "complete_orf1": cid not in {"SRR31926116_17168", "SRR31926144_523027"},
            "c2h2_strict": c2h2_strict,
            "cxxc_x12_h_like": cxxc_h_like,
        })

    l1_all_orf1_fa = cache / "l1all_orf1.faa"
    write_fasta(l1_all_orf1_fa, [(cid, s) for cid, s in sorted(l1_orf1_full.items()) if cid not in {"SRR31926116_17168", "SRR31926144_523027"}])
    l1_all_orf1_aln = cache / "l1all_orf1.aln.faa"
    if not l1_all_orf1_aln.exists():
        p = subprocess.run([mafft, "--quiet", "--auto", str(l1_all_orf1_fa)], capture_output=True, text=True, check=True)
        l1_all_orf1_aln.write_text(p.stdout)
    l1_all_orf1_hmm = cache / "l1all_orf1.hmm"
    if not l1_all_orf1_hmm.exists():
        subprocess.run([hmmbuild, str(l1_all_orf1_hmm), str(l1_all_orf1_aln)], check=True, stdout=subprocess.DEVNULL)
    orf1_tgt = cache / "orf1_hom_tgt.faa"
    write_fasta(orf1_tgt, [("GBH21711.1", gbh21711)] + [(k, v) for k, v in cell_ctrls.items()])
    orf1_dom = cache / "hmm_out" / "l1all_orf1_vs_gbh21711.domtbl"
    subprocess.run([hmmsearch, "--cpu", "2", "-E", "10", "--domtblout", str(orf1_dom), str(l1_all_orf1_hmm), str(orf1_tgt)], check=True, stdout=subprocess.DEVNULL)
    orf1_vs_gbh = parse_domtbl(orf1_dom)

    # 4. EBI HMMER v1 cellular exclusion & metagenomic search + AFDB/Foldseek 3D bridge
    ebi_results = load_or_run_ebi_phmmer(cache, all_seqs)
    af_rjw6_pdb = ensure_afdb_pdb(cache, "A0A2V0RJW6")
    af_rh22_pdb = ensure_afdb_pdb(cache, "A0A2V0RH22")
    af_vju5_pdb = ensure_afdb_pdb(cache, "A0A3G4VJU5")
    af_wlr7_pdb = ensure_afdb_pdb(cache, "A0A7R8WLR7")
    af_k8e7_pdb = ensure_afdb_pdb(cache, "A0A811K8E7")

    plddt_qc = {
        "A0A2V0RJW6_GBH21712": {
            "full_1_504": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 1, 504).items() if k != "seq"},
            "nterm_1_160": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 1, 160).items() if k != "seq"},
            "fingers_161_242": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 161, 242).items() if k != "seq"},
            "palm_CAB_243_402": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 243, 402).items() if k != "seq"},
            "core_161_402": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 161, 402).items() if k != "seq"},
            "cterm_403_504": {k: v for k, v in parse_pdb_plddt(af_rjw6_pdb, 403, 504).items() if k != "seq"},
        },
        "A0A2V0RH22_GBH21828": {
            "full_1_499": {k: v for k, v in parse_pdb_plddt(af_rh22_pdb, 1, 499).items() if k != "seq"},
            "palm_CAB_241_400": {k: v for k, v in parse_pdb_plddt(af_rh22_pdb, 241, 400).items() if k != "seq"},
        },
        "A0A3G4VJU5_Vibrio_repeat_ctrl": {k: v for k, v in parse_pdb_plddt(af_vju5_pdb).items() if k != "seq"},
        "A0A7R8WLR7_Cyprideis_ANK_ctrl": {k: v for k, v in parse_pdb_plddt(af_wlr7_pdb).items() if k != "seq"},
        "A0A811K8E7_Bursaphelenchus_PR5_ctrl": {k: v for k, v in parse_pdb_plddt(af_k8e7_pdb).items() if k != "seq"},
    }

    fs_afdb = ensure_foldseek_3diaa_afdb(
        cache,
        {
            "A0A2V0RJW6": af_rjw6_pdb,
            "A0A2V0RH22": af_rh22_pdb,
            "A0A3G4VJU5": af_vju5_pdb,
            "A0A7R8WLR7": af_wlr7_pdb,
            "A0A811K8E7": af_k8e7_pdb,
        },
    )
    fs_tm_full = run_foldseek_api(af_rjw6_pdb, "tmalign", ["pdb100"], cache / "foldseek_rjw6_tmalign_pdb100.json")
    core_pdb = cache / "afdb" / "A0A2V0RJW6_core_161_402.pdb"
    if not core_pdb.exists():
        with open(af_rjw6_pdb) as inp, open(core_pdb, "w") as out:
            for ln in inp:
                if ln.startswith("ATOM"):
                    rs = int(ln[22:26].strip())
                    if 161 <= rs <= 402:
                        out.write(ln)
                elif ln.startswith("END"):
                    out.write(ln)
    fs_tm_core = run_foldseek_api(core_pdb, "tmalign", ["pdb100"], cache / "foldseek_rjw6_core_tmalign.json")

    # DRR851383_184289 uniform GC% / overlap check for EXTRA_ORF (P-loop NTPase)
    drr_fwd = revcomp(contigs["DRR851383_184289"])
    drr_extra_seq = l1_extra_orf.get("DRR851383_184289", "")
    drr_wm = re.search(r"GPSGSG[A-Z]{3}", drr_extra_seq)
    drr_walker_a = drr_wm.group() if drr_wm else "GPSGSGKSS"
    drr_gc_audit = {
        "len_nt": len(drr_fwd),
        "orf1_121_1731_gc_pct": gc_pct(drr_fwd[120:1731]),
        "rdrp_1740_3302_gc_pct": gc_pct(drr_fwd[1739:3302]),
        "extra_ploop_3292_3978_gc_pct": gc_pct(drr_fwd[3291:3978]),
        "rdrp_extra_overlap_nt": 3302 - 3291,
        "extra_motif": f"{drr_walker_a} (Walker A P-loop NTPase)",
    }

    # 5. Build comprehensive summary TSV across all queries + GBH21712/21828
    ebi_best: dict[str, dict] = {}
    for entry in ebi_results:
        q = entry["query"]
        if entry["top"]:
            t0 = entry["top"][0]
            prev = ebi_best.get(q)
            if prev is None or (t0["evalue"] is not None and t0["evalue"] < prev["evalue"]):
                ebi_best[q] = {"db": entry["db"], **t0}

    tsv_fields = [
        "seq_id", "group", "subclade", "len_aa", "palm_order",
        "motif_F", "motif_A", "motif_B", "motif_C", "d_FA", "d_AB", "d_BC", "d_AC",
        "palm_annot_palm_hit", "palm_annot_palm_E",
        "palm_annot_motifs_hit", "palm_annot_motifs_E", "palm_annot_motifs_cE",
        "rdrp_scan_hit", "rdrp_scan_E", "rdrp_scan_cE",
        "olendraite77_hit", "olendraite77_E", "olendraite77_cE",
        "neordrp2_hit", "neordrp2_E_raw", "neordrp2_E_bonf",
        "l1_17_hmm_E", "blastp_vs_GBH21712_21828_E", "blastp_vs_GBH_alen",
        "ebi_top_db", "ebi_top_acc", "ebi_top_E", "ebi_top_tax",
    ]
    tsv_rows = []
    n_neo = hmm_counts["neordrp2"]

    def make_row(qid: str, grp: str, sub: str, seq: str, motif_info: dict, gbh_key: str | None = None, is_twin: bool = False) -> dict:
        def hget(dbn):
            return twins_hmm_hits.get(dbn, {}).get(qid) if is_twin else hmm_res.get(dbn, {}).get(qid)
        hp = hget("palm")
        hm = hget("motifs")
        hr = hget("rdrp_scan")
        ho = hget("olendraite77")
        hn = hget("neordrp2")
        hl1 = l1_hmm_hits.get(qid)
        gbh = l1_vs_gbh.get(gbh_key) if gbh_key else None
        eb = ebi_best.get(qid)
        return {
            "seq_id": qid,
            "group": grp,
            "subclade": sub,
            "len_aa": len(seq),
            "palm_order": motif_info["palm_order"],
            "motif_F": motif_info["motif_F"],
            "motif_A": motif_info["motif_A"],
            "motif_B": motif_info["motif_B"],
            "motif_C": motif_info["motif_C"],
            "d_FA": "" if motif_info["d_FA"] is None else motif_info["d_FA"],
            "d_AB": "" if motif_info["d_AB"] is None else motif_info["d_AB"],
            "d_BC": "" if motif_info["d_BC"] is None else motif_info["d_BC"],
            "d_AC": "" if motif_info["d_AC"] is None else motif_info["d_AC"],
            "palm_annot_palm_hit": hp["hmm"] if (hp and hp["seq_evalue"] <= 1e-2) else "none",
            "palm_annot_palm_E": fmt_e(hp["seq_evalue"]) if (hp and hp["seq_evalue"] <= 1e-2) else "",
            "palm_annot_motifs_hit": hm["hmm"] if (hm and hm["seq_evalue"] <= 1e-2) else "none",
            "palm_annot_motifs_E": fmt_e(hm["seq_evalue"]) if (hm and hm["seq_evalue"] <= 1e-2) else "",
            "palm_annot_motifs_cE": fmt_e(hm["c_evalue"]) if (hm and hm["seq_evalue"] <= 1e-2) else "",
            "rdrp_scan_hit": hr["hmm"] if (hr and hr["seq_evalue"] <= 1e-2) else "none",
            "rdrp_scan_E": fmt_e(hr["seq_evalue"]) if (hr and hr["seq_evalue"] <= 1e-2) else "",
            "rdrp_scan_cE": fmt_e(hr["c_evalue"]) if (hr and hr["seq_evalue"] <= 1e-2) else "",
            "olendraite77_hit": ho["hmm"] if (ho and ho["seq_evalue"] <= 1e-2) else "none",
            "olendraite77_E": fmt_e(ho["seq_evalue"]) if (ho and ho["seq_evalue"] <= 1e-2) else "",
            "olendraite77_cE": fmt_e(ho["c_evalue"]) if (ho and ho["seq_evalue"] <= 1e-2) else "",
            "neordrp2_hit": hn["hmm"] if (hn and hn["seq_evalue"] <= 1e-2) else "none",
            "neordrp2_E_raw": fmt_e(hn["seq_evalue"]) if (hn and hn["seq_evalue"] <= 1e-2) else "",
            "neordrp2_E_bonf": fmt_e(hn["seq_evalue"] * n_neo) if (hn and hn["seq_evalue"] <= 1e-2) else "",
            "l1_17_hmm_E": fmt_e(hl1["seq_evalue"]) if hl1 else "",
            "blastp_vs_GBH21712_21828_E": fmt_e(gbh["evalue"]) if gbh else "",
            "blastp_vs_GBH_alen": gbh["aln_len"] if gbh else "",
            "ebi_top_db": eb["db"] if eb else "",
            "ebi_top_acc": eb["acc"] if eb else "",
            "ebi_top_E": fmt_e(eb["evalue"]) if eb else "",
            "ebi_top_tax": eb["species"] if eb else "",
        }

    empty_m = {"palm_order": "non_RdRp", "motif_F": "", "motif_A": "", "motif_B": "", "motif_C": "", "d_FA": None, "d_AB": None, "d_BC": None, "d_AC": None}
    l1_motif_summary = []
    for qid in sorted(all_seqs):
        seq = all_seqs[qid]
        if qid.startswith("L1_RDRP_"):
            cid = qid.split("|", 1)[1]
            sub = "L1b" if cid in L1B_IDS else "L1a"
            mi = detect_l1_palm_motifs(seq, is_l1b=(cid in L1B_IDS))
            l1_motif_summary.append({"contig_id": cid, "subclade": sub, **mi})
            tsv_rows.append(make_row(qid, "L1_RdRp", sub, seq, mi, gbh_key=cid))
        elif qid.startswith("L1_ORF1|"):
            cid = qid.split("|", 1)[1]
            tsv_rows.append(make_row(qid, "L1_ORF1", "L1b" if cid in L1B_IDS else "L1a", seq, empty_m))
        elif qid.startswith("L1_EXTRA_ORF|"):
            tsv_rows.append(make_row(qid, "L1_EXTRA_ORF", "L1b", seq, empty_m))
        elif qid.startswith("POS_CTRL|"):
            rk = qid.split("|", 1)[1]
            tsv_rows.append(make_row(qid, "POS_CTRL", rk.split("_")[0], seq, detect_ref_motifs(rk, seq)))
        elif qid.startswith("NEG_SHUF|"):
            tsv_rows.append(make_row(qid, "NEG_SHUF", "shuffled", seq, empty_m))
        elif qid.startswith("NEG_REV|"):
            tsv_rows.append(make_row(qid, "NEG_REV", "reversed", seq, empty_m))
        elif qid.startswith("CTRL_CELL_"):
            tsv_rows.append(make_row(qid, "CTRL_CELL", qid.split("|")[0], seq, empty_m))

    for acc, seq in [("GBH21712.1", gbh21712), ("GBH21828.1", gbh21828)]:
        tsv_rows.append(make_row(acc, "URAYAMA2018_TWIN", "FLDS_CAB", seq, detect_permuted_cab_motifs(seq), is_twin=True))

    tsv_path = DATA_DIR / "p6_rdrp_authenticity_summary.tsv"
    with open(tsv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tsv_fields, delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    # 6. Compute HMM hit matrix (E <= 1e-2) across all groups
    def count_hits(dbn: str, prefix: str, e_cut: float = 1e-2, bonf_n: int = 1) -> int:
        return sum(1 for q, v in hmm_res[dbn].items() if q.startswith(prefix) and v["seq_evalue"] * bonf_n <= e_cut)

    hmm_matrix = {}
    for dbn in ("palm", "rdrp_plus", "rdrp_minus", "motifs", "olendraite77", "rdrp_scan", "pfam13_rdrp", "neordrp2"):
        hmm_matrix[dbn] = {
            "n_models": hmm_counts["palm_annot_" + dbn if dbn in ("palm", "rdrp_plus", "rdrp_minus", "motifs") else ("olendraite_77" if dbn == "olendraite77" else dbn)],
            "L1_RdRp_17": count_hits(dbn, "L1_RDRP_"),
            "L1_ORF1_12": count_hits(dbn, "L1_ORF1|"),
            "L1_EXTRA_ORF_1": count_hits(dbn, "L1_EXTRA_ORF|"),
            "POS_CTRL_22": count_hits(dbn, "POS_CTRL|"),
            "NEG_SHUF_17": count_hits(dbn, "NEG_SHUF|"),
            "NEG_REV_17": count_hits(dbn, "NEG_REV|"),
            "CTRL_CELL_8": count_hits(dbn, "CTRL_CELL_"),
        }
        if dbn == "neordrp2":
            hmm_matrix[dbn]["bonferroni_Eeff_le_1e2_L1_RdRp_17"] = count_hits(dbn, "L1_RDRP_", 1e-2, n_neo)
            hmm_matrix[dbn]["bonferroni_Eeff_le_1e2_NEG_SHUF_17"] = count_hits(dbn, "NEG_SHUF|", 1e-2, n_neo)
            hmm_matrix[dbn]["bonferroni_Eeff_le_1e2_NEG_REV_17"] = count_hits(dbn, "NEG_REV|", 1e-2, n_neo)
            hmm_matrix[dbn]["bonferroni_Eeff_le_1e2_CTRL_CELL_8"] = count_hits(dbn, "CTRL_CELL_", 1e-2, n_neo)

    # 7. Canonical 5-phylum spacing summary
    canon_spacings = [
        {"taxon": k, **detect_ref_motifs(k, p2_aln[k])}
        for k in CANON_REF_MOTIFS if k in p2_aln
    ]
    twins_spacings = [
        {"taxon": "GBH21712.1_BDQA01000270", **detect_permuted_cab_motifs(gbh21712)},
        {"taxon": "GBH21828.1_BDQA01000370", **detect_permuted_cab_motifs(gbh21828)},
    ]

    # 8. Assemble strict RFC 8259 JSON report
    report = {
        "conjecture": 216,
        "pillar": 6,
        "title": "RdRp authenticity, specialized viral RdRp pHMMs, cellular/non-viral exclusion, and remote structural homology (Edgar 2023 / Karapliafis 2026 / Monttinen 2026)",
        "recovered_lineage1_genomes": {
            "complete_4orf_genomes_n": sum(1 for g in genome_arch if g["contig_type"] == "complete4ORF"),
            "l1a_core_rdrps_n": sum(1 for c in l1_rdrp_full if c not in L1B_IDS),
            "l1b_sister_rdrps_n": sum(1 for c in l1_rdrp_full if c in L1B_IDS),
            "total_l1_rdrps_n": len(l1_rdrp_full),
            "complete_orf1_n": sum(1 for x in orf1_zn_report if x["complete_orf1"]),
            "partial_orf1_n": sum(1 for x in orf1_zn_report if not x["complete_orf1"]),
            "orf1_c2h2_strict_count": sum(1 for x in orf1_zn_report if x["complete_orf1"] and x["c2h2_strict"]),
            "orf1_cxxc_x12_h_like_count": sum(1 for x in orf1_zn_report if x["complete_orf1"] and x["cxxc_x12_h_like"]),
            "orf1_c2h2_zn_fingers": [x for x in orf1_zn_report if x["cxxc_x12_h_like"]],
            "l1_genomes": genome_arch,
            "l1b_to_l1a_pairwise_blastp": l1b_bridge_pairs,
            "drr851383_184289_extra_ploop_orf": drr_gc_audit,
        },
        "specialized_rdrp_phmms": {
            "databases_tested": [
                "Edgar palm_annot (palm 81, rdrp_plus 43, rdrp_minus 2, motifs 36 HMMs)",
                "RdRp-scan (68 CLUSTALO HMMs)",
                "Olendraite et al. 2023 (77 curated family-level eukaryotic RNA virus RdRp HMMs)",
                "Pfam 13 Riboviria RdRp HMMs (PF00680, PF00978, PF00998, PF02123, PF07925, PF04196, PF04197, PF05919, PF00972, PF00946, PF08467, PF00602, PF12426)",
                "NeoRdRp2 v2.1 (19,394 HMMs; raw per-model E-values flagged as anti-conservative without multiple-testing correction; 1/17 shuffled decoys beats every L1 RdRp even after Bonferroni correction)",
            ],
            "hit_matrix_seq_e_le_1e2": hmm_matrix,
            "ordered_motif_BC_verification": {
                "palm_annot_motifs": bc_check_motifs,
                "rdrp_scan": bc_check_scan,
                "olendraite77": bc_check_olen,
                "neg_rev_false_positive_note": "On the true 17 full-length Lineage 1 RdRps (499-563 aa), 0/17 NEG_REV and 0/17 NEG_SHUF decoys hit any calibrated viral RdRp HMM (palm_annot, RdRp-scan, Olendraite77, Pfam13), and 8/8 calibrated L1 hits (7 on L1b SRR11829260_104685, 1 on L1b DRR851383_184289; 0/15 full-length L1a) align canonical Motif B (SGx3T) before Motif C (GDD). A prior Olendraite77 Spinareovirinae_1.aln hit on NEG_REV|SRR7286715_77941 and palm_annot PH30/PH12 hits on L1a SRR7286715_77941/941 were artifacts of gap-stripped trimmed p2_rdrp_alignment.faa fragments (388/384 aa) and vanish completely on the true 499-aa full-length sequences.",
            },
            "l1_17_rdrp_hmm_vs_twins_and_controls": {
                "GBH21828.1": l1_hmm_hits.get("GBH21828.1"),
                "GBH21712.1": l1_hmm_hits.get("GBH21712.1"),
                "pos_ctrl_hits_e_le_1": sum(1 for q in l1_hmm_hits if q.startswith("POS_CTRL|")),
                "cell_ctrl_hits_e_le_1": sum(1 for q in l1_hmm_hits if q.startswith("CTRL_CELL_")),
            },
            "l1all_orf1_hmm_vs_GBH21711_and_controls": {
                "GBH21711.1": orf1_vs_gbh.get("GBH21711.1"),
                "cell_ctrl_hits_e_le_10": sum(1 for q in orf1_vs_gbh if q.startswith("CTRL_CELL_")),
            },
        },
        "palmprint_motif_geometry": {
            "key_revision_vs_p2": "Full-length 17-seq MSA (15 L1a incl. full-length 499-aa SRR7286715_77941 and SRR7286715_941, plus 2 L1b) anchored against GBH21712.1/GBH21828.1 and IPNV Birnaviridae VP1 crystal structure 3zed_A reveals that bona fide Lineage 1 Motif A is a 17/17 (100%) invariant D-x4-E motif (DV[R/S/A]GME in L1a; DGSNWE in L1b) located 28-38 aa upstream of Motif B across all 17 full-length proteins (L1a 37-38 aa, d_BC=32 aa; L1b 28 aa, d_BC=34-35 aa) — NOT the upstream GDW/GEW/GDF site (~100-153 aa before B) noted in trimmed Pillar 2 alignments. The D-x4-E Motif A explains why all 13 standard Pfam Dx4[D/N/S] HMMs returned 0/17 hits.",
            "l1a_d_AB_range": sorted({m["d_AB"] for m in l1_motif_summary if m["subclade"] == "L1a" and m["d_AB"] is not None}),
            "l1b_d_AB_range": sorted({m["d_AB"] for m in l1_motif_summary if m["subclade"] == "L1b" and m["d_AB"] is not None}),
            "l1a_d_BC_range": sorted({m["d_BC"] for m in l1_motif_summary if m["subclade"] == "L1a" and m["d_BC"] is not None}),
            "l1b_d_BC_range": sorted({m["d_BC"] for m in l1_motif_summary if m["subclade"] == "L1b" and m["d_BC"] is not None}),
            "l1_motifs": l1_motif_summary,
            "urayama2018_permuted_twins_motifs": twins_spacings,
            "canonical_5phylum_and_birna_spacings": canon_spacings,
        },
        "cellular_exclusion_and_viral_homologs": {
            "ebi_hmmer_v1_searches_completed": len(ebi_results),
            "ebi_hmmer_v1_results": ebi_results,
            "l1_vs_GBH21712_21828_blastp_n_hits": len(l1_vs_gbh),
            "l1_vs_GBH21712_21828_blastp": l1_vs_gbh,
            "urayama2018_flds_dsrna_twins": {
                "citation": "Urayama et al. (2018) Molecular Ecology Resources; BioProject PRJDB5090 (Pacific Ocean coastal marine microbial FLDS purified dsRNA sequencing)",
                "BDQA01000270_1_Jam_full_11": {
                    "len_nt": gb_refs["BDQA01000270.1"]["len_nt"],
                    "gc_pct": gb_refs["BDQA01000270.1"]["gc_pct"],
                    "orfs_ge65aa_4orf_match": [
                        o for o in gb_refs["BDQA01000270.1"]["orfs_ge65aa"]
                        if o["len_aa"] >= 500 or o["kr_pct"] >= 18.0
                    ],
                    "ncbi_cdd_annotation": "CDD:469580 cl00015 (nucleotidyl transferase superfamily, residues 163..>222)",
                    "palm_order": "C-A-B (circularly permuted: CLGDD -> DGVNWE -> SGVFDT)",
                },
                "BDQA01000370_1_Jam_full_201": {
                    "len_nt": gb_refs["BDQA01000370.1"]["len_nt"],
                    "gc_pct": gb_refs["BDQA01000370.1"]["gc_pct"],
                    "palm_order": "C-A-B (circularly permuted: MLGDD -> DGVNWE -> SGVYDT)",
                },
            },
            "repeat_inflation_and_artifact_decomposition": {
                "A0A3G4VJU5_Vibrio_mediterranei_vs_104685": "Disordered tandem-repeat false positive (AFDB mean pLDDT 38.11, 80.5% <50; 0 BFVD hits; 7 identical 25-aa repeats matching only N-term residues 2-26 of SRR11829260_104685).",
                "A0A811K8E7_Bursaphelenchus_okinawaensis_vs_104685": "Spurious single-patch beta-sheet/C-rich mimicry against Thaumatin/PR-5 (Foldseek pdb100 3x3s_A E=2.07e-7, prob=1.0; matches two tandem copies over only 62 aa of 104685, 0/16 other L1 RdRps hit).",
                "A0A7R8WLR7_Cyprideis_torosa_vs_184289_ORF1": "Tandem ankyrin-repeat array (Foldseek pdb100 4rlv_A AnkB E=5.60e-45, prob=1.0; 14 repeat alignments at 21-26% id over only N-term residues 6-126 of DRR851383_184289 ORF1).",
                "A0A2K5KEH9_Colobus_angolensis_vs_46916_ORF1": "4,912-aa tandem-repeat PDZ protein; phmmer summed weak repeat scores (single-segment local BLASTP E=0.004-0.043).",
                "A0A7R8UH44_Hermetia_illucens_vs_46916_ORF1": "Array of C2H2 zinc fingers matching C-terminal CxxC-x12-H motifs in 3/10 complete L1 ORF1s: 1 strict canonical C2H2 (SRR25689500_22760: CPFCGKENIDSRGYKNHVDAC) and 2 C2H2-like (SRR11829260_46916: CIPCQRLFATRAAYMSHLSRSRVH [H-x6-H]; SRR11829260_74734: CPICDKTFSRMQDLKAHFTKEAKAGDSAH [H-x11-H]).",
                "A0AA36JSV9_Effrenium_voratum_vs_184289_EXTRA_ORF": "2,432-aa 11-repeat poly-guanylate-kinase; phmmer summed 11 copies to E=5.7e-34 while single-copy BLASTP hits only Walker A P-loop residues 9-66 (E=9.2e-5; Swiss-Prot top hit RsgA GTPase E=3.1e-3). Uniform contig GC% (ORF1 37.31%, RdRp 36.28%, EXTRA 37.12%) and 11-nt RdRp-stop overlap indicate a genuine viral P-loop NTPase accessory ORF (or unverified 3'-end extension absent from L1a and 104685).",
                "mgnify30_hits": "MGYP007677450631 hits both L1b (104685, E=8.9e-13; 184289, E=8.7e-5) and core L1a (25689500_22760, E=5.7e-4); MGYP007640506802 hits both L1b members (184289, E=1.8e-5; 104685, E=5.7e-4), indicating additional uncharacterized metagenomic relatives in MGnify30 (2026_07).",
            },
        },
        "structural_homology_and_foldseek": {
            "de_novo_folding_endpoint_status": {
                "api.esmatlas.com": "HTTP 410 Gone (retired)",
                "forge.evolutionaryscale.ai": "HTTP 410 Gone (retired)",
                "router.huggingface.co_esmfold_v1": "HTTP 401 Unauthorized (token required)",
                "api-inference.huggingface.co": "DNS failure",
                "api.colabfold.com": "connection timeout",
                "app.tamarind.bio": "HTTP 404 Not Found",
                "ncbi_cdd_bwrpsb_cgi": "reCAPTCHA-gated (skipped per policy)",
                "ebi_iprscan5": "HTTP 400 temporary IP rate-limit block after 29 completed (31 submitted) EBI HMMER v1 phmmer jobs",
                "ncbi_blast_nr": "queued with RTOE=21,867 s (Status=WAITING across all checks; superseded by 29 completed of 31 submitted EBI HMMER v1 searches)",
                "local_folding_hardware": "8 GB RAM Apple Silicon cannot run ESMFold/Boltz-2 locally",
            },
            "twostep_structural_bridge": "Because direct de novo folding of L1 proteins was unavailable, Foldseek was executed on precomputed AlphaFoldDB models of L1's closest sequence/HMM relatives (GBH21712.1 = AF-A0A2V0RJW6-F1 and GBH21828.1 = AF-A0A2V0RH22-F1), plus cellular hit controls (A0A3G4VJU5, A0A7R8WLR7, A0A811K8E7).",
            "afdb_plddt_qc_monttinen_2026": plddt_qc,
            "foldseek_3diaa_afdb_hits": fs_afdb,
            "foldseek_tmalign_rjw6_full_pdb100": summarize_foldseek_raw(fs_tm_full, n_top=5),
            "foldseek_tmalign_rjw6_core_161_402_pdb100": summarize_foldseek_raw(fs_tm_core, n_top=8),
            "orf1_structural_conclusion": "Core L1 ORF1 (523-642 aa) remains largely sequence-orphan (0 hits in refprot/uniprot/mgnify30/pdb at E<=1e-2 for SRR25689500_22760; 0 hits vs GBH21711.1 via 10-seq HMM), apart from C-terminal CxxC-x12-H zinc-finger-like motifs in 3/10 complete genomes (1 strict canonical C2H2 + 2 C2H2-like) and ankyrin-like repeat signal at residues 6-126 of DRR851383_184289. Without de novo 3D structure prediction for L1 ORF1 itself, a divergent T=2 dsRNA capsid fold cannot be ruled out.",
        },
        "synthesis_and_caveats": {
            "rdrp_authenticity_verdict": "CONFIRMED bona fide viral right-hand RRM RdRp (Taraviricota-style cellular false positive excluded).",
            "phylum_affinity_and_permutation": "Lineage 1 (canonical A-B-C, 17/17 D-x4-E Motif A) bridges via L1b (2/17 full-length RdRps hit calibrated pHMMs: 0/15 L1a, 2/2 L1b SRR11829260_104685 and DRR851383_184289; 8/8 genuine ordered B->C hits: 7 on 104685, 1 on 184289) to three calibrated viral RdRp pHMM DBs (palm_annot PH5/PH2/PH16/PH30, RdRp-scan Kitrinoviricota/Pisuviricota, Olendraite77 Picornaviridae/Caliciviridae) and across all 17/17 full-length members to a circularly permuted C-A-B sister clade of FLDS-purified marine microbial dsRNA viruses (Urayama et al. 2018, BDQA01000270.1/370.1), whose high-pLDDT palm domain (mean pLDDT 82.01, <50 0.6%) hits IPNV Birnaviridae VP1 RdRp X-ray crystal structures (3zed_A prob=0.990, 2yi8_E prob=0.988; core tmalign TM=0.4217 across top 8/8 Birnaviridae hits). Exact ICTV phylum placement remains open between Birnaviridae/Permutotetraviridae-like and Pisuviricota/Kitrinoviricota relatives.",
            "host_interpretation_caveat": "Urayama et al. (2018) PRJDB5090 sampled oxygenated 0 m surface seawater (BDQA01000270.1 in both <0.2 um extracellular virion filtrate and >0.2 um cellular fractions; BDQA01000370.1 in <0.2 um filtrate only) dominated by marine bacteria, picoeukaryotes, and pelagic MGII/MGI archaea with 0 detectable Asgardarchaeota 16S rRNA contigs across 1,292,660 Jam contigs, and canonical Birnaviridae infect eukaryotes; thus RdRp homology confirms viral dsRNA identity (not host assignment, which still depends on Pillars 1, 3, and 4).",
            "tm_score_caveat": "Whole-core TM-score against IPNV Birnaviridae 3zed_A (TM=0.4217) sits below the 0.50 same-fold cutoff due to divergence and the C-A-B loop arrangement; structural assignment rests on convergent 3diaa (prob=0.990), top 8/8 tmalign hits, bfvd_v3 viral RdRps (prob=0.984), and residue-level Motif F/C/A/B superposition.",
            "pdb_circular_permutation_bias_caveat": "Birnaviridae VP1 RdRps (e.g., IPNV 3zed_A, 2yi8_E; IBDV 2qj1_A) are virtually the only circularly permuted C-A-B RdRp crystal structures in PDB100. Because sequential Foldseek 3diaa and tmalign align residue order linearly, AF-A0A2V0RJW6-F1 (C-A-B) is structurally biased toward Birnaviridae VP1 over canonical A-B-C RdRp crystals; the 0.4217 (<0.50) core TM-score and this PDB representation bias preclude assigning Lineage 1 specifically to Birnaviridae based on Foldseek alone.",
        },
        "prjdb5090_habitat_and_bdqa_translation_followup": build_prjdb5090_followup(cache),
        "outputs": {
            "complete_orfs_faa": "data/p6_lineage1_complete_orfs.faa",
            "authenticity_summary_tsv": "data/p6_rdrp_authenticity_summary.tsv",
            "audit_json": "results/p6_rdrp_authenticity_audit.json",
        },
    }

    out_json = RESULTS_DIR / "p6_rdrp_authenticity_audit.json"
    out_json.write_text(json.dumps(sanitize_json(report), indent=2, allow_nan=False) + "\n")
    print(f"Wrote {DATA_DIR / 'p6_lineage1_complete_orfs.faa'} ({len(tracked_orf_recs)} ORFs)")
    print(f"Wrote {tsv_path} ({len(tsv_rows)} rows)")
    print(f"Wrote {out_json} (strict JSON, allow_nan=False)")


if __name__ == "__main__":
    main()
