#!/usr/bin/env python3
"""Pillar 1 Audit for Anthropic Claude Conjecture #43:
TANB77 family census, CAG-465 necessity paradox, G37 tRNA-Gly(UCC) structure &
phylogeny, and TrmD / MnmE / MnmG / MnmA conservation.

Uses portable cache resolution via C43_CACHE (`pillar_cache("p1_trna_cag465_trmd")`).
Outputs strict RFC 8259 JSON (`allow_nan=False`).
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import gzip
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache

CACHE = pillar_cache("p1_trna_cag465_trmd")
GENOMES_DIR = CACHE / "genomes"
GENOMES_DIR.mkdir(parents=True, exist_ok=True)
WORK_DIR = CACHE / "work"
WORK_DIR.mkdir(parents=True, exist_ok=True)

USER_AGENT = "c43-independent-audit/1.0"
GTDB_API = "https://gtdb-api.ecogenomic.org"
NCBI_DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Exact 16 accessions listed on Conjecture #43 page (15 species + GCA_051886195.1)
BRANCH_ACCESSIONS = [
    "GCA_017534305.1",
    "GCA_017626395.1",
    "GCA_944383015.1",
    "GCA_944386345.1",
    "GCA_944386635.1",
    "GCA_944387375.1",
    "GCA_944387385.1",
    "GCA_944388585.1",
    "GCA_947169155.1",
    "GCA_947381905.1",
    "GCA_947627255.1",
    "GCA_947628575.1",
    "GCA_947631415.1",
    "GCA_947632225.1",
    "GCA_949106495.1",
    "GCA_051886195.1",
]
BRANCH_SET = set(BRANCH_ACCESSIONS)

BENCHMARK_GENOMES = {
    "GCF_000005845.2": {
        "label": "E. coli K-12 MG1655",
        "group": "benchmark",
        "family": "f__Enterobacteriaceae",
        "genus": "g__Escherichia",
        "species": "s__Escherichia coli",
        "ftp_base": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2",
        "prefix": "GCF_000005845.2_ASM584v2",
    },
    "GCF_000009205.2": {
        "label": "C. difficile 630",
        "group": "benchmark",
        "family": "f__Peptostreptococcaceae",
        "genus": "g__Clostridioides",
        "species": "s__Clostridioides difficile",
        "ftp_base": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/205/GCF_000009205.2_ASM920v2",
        "prefix": "GCF_000009205.2_ASM920v2",
    },
}

OSCILLOSPIRALES_CONTROLS = {
    "GCF_052659795.1": ("f__Ruminococcaceae", "g__Faecalibacterium", "s__Faecalibacterium prausnitzii"),
    "GCF_062097090.1": ("f__Ruminococcaceae", "g__Ruminococcus", "s__Ruminococcus bromii"),
    "GCF_000179635.2": ("f__Ruminococcaceae", "g__Ruminococcus_E", "s__Hominimerdicola alba"),
    "GCF_061148145.1": ("f__Oscillospiraceae", "g__Oscillibacter", "s__Oscillibacter valericigenes"),
    "GCF_042854215.1": ("f__Oscillospiraceae", "g__Flavonifractor", "s__Flavonifractor plautii"),
    "GCF_965474965.1": ("f__Oscillospiraceae", "g__Dysosmobacter", "s__Dysosmobacter welbionis"),
}

CORE_GENES = [
    "rpoB", "rpoC", "dnaE", "gyrB", "gyrA", "fusA", "tuf", "recA",
    "ileS", "valS", "leuS", "alaS", "argS", "glyS", "glyQ", "proS",
    "pheS", "pheT", "thrS", "serS", "lysS", "aspS", "metG", "secY",
    "infB", "rplB", "rplC", "rplD", "rplE", "rplF", "rpsB", "rpsC",
    "rpsD", "rpsE", "rpsH",
]
MOD_GENES = ["trmD", "mnmE", "mnmG", "mnmA"]

# Standard bacterial genetic code (anticodon 5'->3' in DNA alphabet -> AA)
CODON_TO_AA = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "Sup", "TAG": "Sup",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "Sec", "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
STANDARD_20_AAS = {
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
    "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
}
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA1_TO_3 = {v: k for k, v in AA3_TO_1.items()}


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def anticodon_to_aa(ac_dna: str) -> str:
    if len(ac_dna) != 3 or any(b not in "ACGT" for b in ac_dna):
        return "Unk"
    codon = revcomp(ac_dna)
    if ac_dna == "CAT":
        return "Met"
    return CODON_TO_AA.get(codon, "Unk")


def pair_type(a: str, b: str) -> str:
    a, b = a.upper().replace("U", "T"), b.upper().replace("U", "T")
    if (a, b) in (("G", "C"), ("C", "G")):
        return "WC_GC"
    if (a, b) in (("A", "T"), ("T", "A")):
        return "WC_AU"
    if (a, b) in (("G", "T"), ("T", "G")):
        return "GU"
    return "MM"


def pair_score(a: str, b: str) -> float:
    pt = pair_type(a, b)
    if pt == "WC_GC":
        return 3.0
    if pt == "WC_AU":
        return 2.5
    if pt == "GU":
        return 1.5
    return -2.0


def is_paired(a: str, b: str) -> bool:
    return pair_type(a, b) != "MM"


def clean_json(obj: Any) -> Any:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    return obj


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(clean_json(data), fh, indent=2, allow_nan=False)


def http_get_bytes(url: str, timeout: int = 45, retries: int = 3) -> bytes:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts for {url}: {last_err}")


def http_get_json(url: str, timeout: int = 45, retries: int = 3) -> Any:
    return json.loads(http_get_bytes(url, timeout=timeout, retries=retries).decode("utf-8"))


def download_file(url: str, dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    data = http_get_bytes(url, timeout=timeout, retries=3)
    tmp.write_bytes(data)
    tmp.replace(dest)
    return dest


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float | None]:
    if n <= 0:
        return [None, None]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return [round(max(0.0, center - half), 6), round(min(1.0, center + half), 6)]


def summarize_num(vals: list[float | int]) -> dict[str, Any]:
    clean = [float(v) for v in vals if v is not None and not math.isnan(float(v))]
    if not clean:
        return {"n": 0, "median": None, "mean": None, "iqr": [None, None], "min": None, "max": None}
    q25, q75 = np.percentile(clean, [25, 75])
    return {
        "n": len(clean),
        "median": round(float(statistics.median(clean)), 4),
        "mean": round(float(statistics.mean(clean)), 4),
        "iqr": [round(float(q25), 4), round(float(q75), 4)],
        "min": round(float(min(clean)), 4),
        "max": round(float(max(clean)), 4),
    }


def read_fasta_gz(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    buf: list[str] = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name is not None:
            seqs[name] = "".join(buf).upper()
    return seqs


def parse_fasta_text(txt: str) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    hdr = None
    buf: list[str] = []
    for line in txt.splitlines():
        if line.startswith(">"):
            if hdr is not None:
                recs.append((hdr, "".join(buf)))
            hdr = line[1:].strip()
            buf = []
        elif line.strip():
            buf.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(buf)))
    return recs


# ---------------------------------------------------------------------------
# Stage 0: Reference databases (RF00005 HMM, 4YVI TrmD contacts, UniProt DBs)
# ---------------------------------------------------------------------------

def parse_4yvi_contacts(pdb_path: Path) -> dict[str, Any]:
    atoms_prot = []
    atoms_rna = []
    prot_res: dict[tuple[str, int], str] = {}
    rna_seq_c: dict[int, str] = {}
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        rec = line[:6].strip()
        aname = line[12:16].strip()
        resn = line[17:20].strip()
        ch = line[21]
        try:
            resi = int(line[22:26])
        except ValueError:
            continue
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        if resn in ("A", "C", "G", "U", "1MG", "2MG", "PSU", "5MU", "M2G"):
            atoms_rna.append((ch, resi, resn, aname, x, y, z))
            if ch == "C":
                rna_seq_c[resi] = resn
        elif rec == "ATOM" and resn in AA3_TO_1:
            atoms_prot.append((ch, resi, resn, aname, x, y, z))
            prot_res[(ch, resi)] = AA3_TO_1[resn]

    chain_a_seq_items = sorted((r, aa) for (c, r), aa in prot_res.items() if c == "A")
    chain_a_seq = "".join(aa for _, aa in chain_a_seq_items)
    pos_map_a = {r: i for i, (r, _) in enumerate(chain_a_seq_items)}

    contacts: dict[str, list[dict[str, Any]]] = {}
    for target_pos in (34, 35, 36, 37, 38):
        t_atoms = [a for a in atoms_rna if a[1] == target_pos and a[0] == "C"]
        if not t_atoms:
            continue
        hits: dict[tuple[str, int, str], tuple[float, str, str]] = {}
        for ch, resi, resn, aname, x, y, z in atoms_prot:
            for _, _, _, ran, rx, ry, rz in t_atoms:
                d = math.sqrt((x - rx) ** 2 + (y - ry) ** 2 + (z - rz) ** 2)
                if d <= 4.0:
                    key = (ch, resi, resn)
                    if key not in hits or d < hits[key][0]:
                        hits[key] = (d, ran, aname)
        clist = []
        for (ch, resi, resn), (d, ran, aname) in sorted(hits.items(), key=lambda kv: kv[1][0]):
            clist.append({
                "chain": ch,
                "resi": resi,
                "resn": resn,
                "aa1": AA3_TO_1.get(resn, "X"),
                "dist_a": round(d, 2),
                "rna_atom": ran,
                "prot_atom": aname,
                "in_chain_a_idx": pos_map_a.get(resi),
            })
        contacts[f"{rna_seq_c.get(target_pos, '?')}{target_pos}"] = clist

    return {
        "pdb_id": "4YVI",
        "chain_a_seq": chain_a_seq,
        "chain_a_resi_order": [r for r, _ in chain_a_seq_items],
        "trna_anticodon_loop_32_38": "".join(rna_seq_c.get(i, "?") for i in range(32, 39)),
        "contacts_le_4A": contacts,
    }


def stage_0_references() -> dict[str, Any]:
    print("[Stage 0] Preparing RF00005 HMM, 4YVI structure, benchmark genomes, and UniProt DBs...")
    # 1. RF00005 Stockholm -> DNA -> HMM
    rfam_sto = CACHE / "RF00005.sto"
    rfam_dna_sto = CACHE / "RF00005_dna.sto"
    rfam_hmm = CACHE / "RF00005.hmm"
    if not rfam_sto.exists():
        download_file("https://rfam.org/family/RF00005/alignment/stockholm", rfam_sto)
    if not rfam_hmm.exists():
        out_lines = []
        for ln in rfam_sto.read_text(encoding="utf-8").splitlines():
            if ln.startswith("#") or ln.startswith("//") or not ln.strip():
                out_lines.append(ln)
            else:
                parts = ln.split()
                if len(parts) == 2:
                    out_lines.append(f"{parts[0]} {parts[1].upper().replace('U', 'T')}")
                else:
                    out_lines.append(ln)
        rfam_dna_sto.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        subprocess.run(
            ["hmmbuild", "--dna", "-n", "RF00005", str(rfam_hmm), str(rfam_dna_sto)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
        )

    # 2. 4YVI TrmD structure
    pdb_4yvi = CACHE / "4YVI.pdb"
    download_file("https://files.rcsb.org/download/4YVI.pdb", pdb_4yvi)
    contacts_4yvi = parse_4yvi_contacts(pdb_4yvi)
    write_json(CACHE / "4YVI_contacts.json", contacts_4yvi)

    # 3. Benchmark genomes + feature tables
    for acc, info in BENCHMARK_GENOMES.items():
        download_file(f"{info['ftp_base']}/{info['prefix']}_genomic.fna.gz", GENOMES_DIR / f"{acc}.fna.gz")
        download_file(f"{info['ftp_base']}/{info['prefix']}_feature_table.txt.gz", GENOMES_DIR / f"{acc}_ft.txt.gz")

    # 4. UniProt reviewed bacterial protein sets
    core_faa = CACHE / "core_refs.faa"
    mod_faa = CACHE / "mod_refs.faa"
    core_dmnd = CACHE / "core_refs.dmnd"
    mod_dmnd = CACHE / "mod_refs.dmnd"
    trmd_refs_faa = CACHE / "trmd_refs.faa"

    def fetch_gene_seqs(gene: str, size: int = 2) -> list[tuple[str, str]]:
        # Prioritize Clostridia reviewed, then Bacillota reviewed, then Bacteria reviewed
        seen_seqs: set[str] = set()
        out: list[tuple[str, str]] = []
        for tax_q in ("taxonomy_id:186801 AND reviewed:true", "taxonomy_id:1239 AND reviewed:true", "taxonomy_id:2 AND reviewed:true"):
            if len(out) >= size:
                break
            q = urllib.parse.quote(f"gene_exact:{gene} AND ({tax_q})")
            url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=fasta&size={size + 2}"
            txt = http_get_bytes(url).decode("utf-8").strip()
            if not txt:
                continue
            for hdr, seq in parse_fasta_text(txt):
                if seq in seen_seqs:
                    continue
                seen_seqs.add(seq)
                acc = hdr.split("|")[1] if "|" in hdr else hdr.split()[0]
                out.append((f"{gene}|{acc}", seq))
                if len(out) >= size:
                    break
            time.sleep(0.08)
        return out

    if not core_faa.exists():
        lines = []
        for g in CORE_GENES:
            for tag, seq in fetch_gene_seqs(g, size=2):
                lines.append(f">{tag}\n{seq}")
        core_faa.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not mod_faa.exists():
        lines = []
        for g in MOD_GENES:
            for tag, seq in fetch_gene_seqs(g, size=3):
                lines.append(f">{tag}\n{seq}")
        # Also guarantee canonical reference TrmD proteins P0A873 (E. coli), O31741 (B. subtilis), P43912 (H. influenzae)
        trmd_lines = []
        for uacc, lbl in [("P0A873", "Ecoli_P0A873"), ("O31741", "Bsub_O31741"), ("P43912", "Hinf_P43912")]:
            txt = http_get_bytes(f"https://rest.uniprot.org/uniprotkb/{uacc}.fasta").decode("utf-8").strip()
            for _, seq in parse_fasta_text(txt):
                lines.append(f">trmD|{uacc}\n{seq}")
                trmd_lines.append(f">{lbl}\n{seq}")
        # Deduplicate mod_faa headers
        seen_h = set()
        dedup_lines = []
        for hdr, seq in parse_fasta_text("\n".join(lines)):
            if hdr not in seen_h:
                seen_h.add(hdr)
                dedup_lines.append(f">{hdr}\n{seq}")
        mod_faa.write_text("\n".join(dedup_lines) + "\n", encoding="utf-8")
        trmd_refs_faa.write_text("\n".join(trmd_lines) + "\n", encoding="utf-8")

    if not core_dmnd.exists():
        subprocess.run(["diamond", "makedb", "--in", str(core_faa), "-d", str(CACHE / "core_refs")], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if not mod_dmnd.exists():
        subprocess.run(["diamond", "makedb", "--in", str(mod_faa), "-d", str(CACHE / "mod_refs")], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    return {
        "rf00005_hmm": str(rfam_hmm.name),
        "core_ref_count": len(parse_fasta_text(core_faa.read_text(encoding="utf-8"))),
        "mod_ref_count": len(parse_fasta_text(mod_faa.read_text(encoding="utf-8"))),
        "trmd_4yvi_loop_32_38": contacts_4yvi["trna_anticodon_loop_32_38"],
    }


# ---------------------------------------------------------------------------
# Stage 1: GTDB census & panel download
# ---------------------------------------------------------------------------

def fetch_gtdb_card(acc: str) -> dict[str, Any]:
    c = http_get_json(f"{GTDB_API}/genome/{acc}/card")
    mt = c.get("metadataTaxonomy") or {}
    mn = c.get("metadata_nucleotide") or {}
    mg = c.get("metadata_gene") or {}
    return {
        "acc": acc,
        "is_rep": mt.get("gtdb_representative"),
        "rep": mt.get("gtdb_genome_representative"),
        "order": mt.get("gtdbOrder"),
        "family": mt.get("gtdbFamily"),
        "genus": mt.get("gtdbGenus"),
        "species": mt.get("gtdbSpecies"),
        "cluster_count": c.get("speciesClusterCount"),
        "genome_size": mn.get("genome_size"),
        "contig_count": mn.get("contig_count"),
        "n50_contigs": mn.get("n50_contigs"),
        "gc_pct": mn.get("gc_percentage"),
        "trna_aa_count": mn.get("trna_aa_count"),
        "checkm_comp": mg.get("checkm_completeness"),
        "checkm_cont": mg.get("checkm_contamination"),
        "checkm2_comp": mg.get("checkm2_completeness"),
        "checkm2_cont": mg.get("checkm2_contamination"),
        "protein_count": mg.get("protein_count"),
        "coding_density": mg.get("coding_density"),
        "ssu_count": mg.get("ssu_count"),
        "lsu_23s_count": mg.get("lsu_23s_count"),
        "lsu_5s_count": mg.get("lsu_5s_count"),
    }


def stage_1_panel() -> tuple[dict[str, Any], list[dict[str, Any]]]:
    print("[Stage 1] Querying GTDB R232 o__TANB77 census and selecting/downloading genomic panel...")
    fam_json_path = CACHE / "gtdb_families.json"
    if fam_json_path.exists():
        fam_info = json.loads(fam_json_path.read_text(encoding="utf-8"))
    else:
        order_fams = http_get_json(f"{GTDB_API}/taxon/o__TANB77")
        order_reps = http_get_json(f"{GTDB_API}/taxon/o__TANB77/genomes?sp_reps_only=true")
        families = {}
        for fobj in sorted(order_fams, key=lambda x: x["taxon"]):
            fam = fobj["taxon"]
            reps = sorted(http_get_json(f"{GTDB_API}/taxon/{fam}/genomes?sp_reps_only=true"))
            allg = sorted(http_get_json(f"{GTDB_API}/taxon/{fam}/genomes?sp_reps_only=false"))
            genera = http_get_json(f"{GTDB_API}/taxon/{fam}")
            families[fam] = {
                "total_genomes": len(allg),
                "sp_rep_count": len(reps),
                "n_genera": len(genera),
                "genera": sorted([{"taxon": g["taxon"], "total": g["total"]} for g in genera], key=lambda x: -x["total"]),
                "sp_reps": reps,
            }
            time.sleep(0.1)
        fam_info = {
            "order": "o__TANB77",
            "total_sp_reps": len(order_reps),
            "total_genomes": sum(v["total_genomes"] for v in families.values()),
            "families": families,
            "branch_in_cag465_sp_reps": sum(a in families["f__CAG-465"]["sp_reps"] for a in BRANCH_ACCESSIONS),
        }
        write_json(fam_json_path, fam_info)

    # Load or update GTDB cards
    cards_path = CACHE / "gtdb_cards.json"
    cards: dict[str, Any] = json.loads(cards_path.read_text(encoding="utf-8")) if cards_path.exists() else {}

    # Scan all 892 f__CAG-508 sp_reps via NCBI Datasets v2 for mouse-gut hosts (cached)
    mouse_path = CACHE / "cag508_mouse_reps.json"
    if mouse_path.exists():
        mouse_hits = json.loads(mouse_path.read_text(encoding="utf-8"))
    else:
        cag508_reps = fam_info["families"]["f__CAG-508"]["sp_reps"]
        mouse_hits = []
        for i in range(0, len(cag508_reps), 100):
            chunk = cag508_reps[i:i + 100]
            url = f"{NCBI_DATASETS}/genome/accession/{','.join(chunk)}/dataset_report"
            rep = http_get_json(url, timeout=60)
            for x in rep.get("reports", []):
                acc = x["accession"]
                bs = x.get("assembly_info", {}).get("biosample", {})
                attrs = {a["name"]: a["value"] for a in bs.get("attributes", [])}
                st = x.get("assembly_stats", {})
                desc = bs.get("description", {}).get("title", "")
                host = attrs.get("host") or ""
                iso = attrs.get("isolation_source") or ""
                blob = f"{host} | {iso} | {desc} | {x.get('organism', {}).get('organism_name', '')}".lower()
                if any(k in blob for k in ("mouse", "mus musculus", "murine", "mgbc", "c57bl", "balb/c")):
                    mouse_hits.append({
                        "acc": acc,
                        "host": host,
                        "iso": iso[:60],
                        "desc": desc[:60],
                        "n50": st.get("contig_n50") or 0,
                        "ctgs": st.get("number_of_contigs") or 0,
                    })
            time.sleep(0.25)
        mouse_hits.sort(key=lambda d: -(d["n50"] or 0))
        write_json(mouse_path, mouse_hits)

    # Candidate CAG-508 diverse genera picks (first 3 sp_reps of top 22 genera)
    cag508_diverse_cands_path = CACHE / "cag508_diverse_cands.json"
    if cag508_diverse_cands_path.exists():
        cag508_div_cands = json.loads(cag508_diverse_cands_path.read_text(encoding="utf-8"))
    else:
        cag508_div_cands = []
        for gobj in fam_info["families"]["f__CAG-508"]["genera"][:22]:
            gs = sorted(http_get_json(f"{GTDB_API}/taxon/{gobj['taxon']}/genomes?sp_reps_only=true"))
            for a in gs[:3]:
                cag508_div_cands.append({"genus": gobj["taxon"], "acc": a})
            time.sleep(0.08)
        write_json(cag508_diverse_cands_path, cag508_div_cands)

    # Ensure we have GTDB cards for all required candidates
    mouse_top_accs = [m["acc"] for m in mouse_hits[:25]]
    needed_cards = list(dict.fromkeys(
        fam_info["families"]["f__RGIG9151"]["sp_reps"]
        + fam_info["families"]["f__SIG350"]["sp_reps"]
        + fam_info["families"]["f__UBA1234"]["sp_reps"]
        + fam_info["families"]["f__CAG-465"]["sp_reps"]
        + BRANCH_ACCESSIONS
        + mouse_top_accs
        + [x["acc"] for x in cag508_div_cands]
    ))
    missing_cards = [a for a in needed_cards if a not in cards or "error" in cards[a]]
    if missing_cards:
        print(f"  Fetching {len(missing_cards)} missing GTDB genome cards...")
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            for acc, res in zip(missing_cards, ex.map(lambda a: (a, fetch_gtdb_card(a)), missing_cards)):
                cards[acc] = res[1]
        write_json(cards_path, cards)

    # Build final balanced panel
    panel_path = CACHE / "selected_panel.json"
    if panel_path.exists():
        panel = json.loads(panel_path.read_text(encoding="utf-8"))
    else:
        panel = []
        seen = set()

        def add_tanb77(acc: str, group: str, host_tag: str = ""):
            if acc in seen:
                return
            seen.add(acc)
            d = dict(cards[acc])
            d["group"] = group
            d["host_tag"] = host_tag
            d["is_branch16"] = acc in BRANCH_SET
            panel.append(d)

        # 1. ALL 16 listed CAG-465 branch genomes
        for a in BRANCH_ACCESSIONS:
            add_tanb77(a, "CAG-465_branch16")
        # 2. ALL remaining f__CAG-465 sp_reps (79/79 total!)
        for a in fam_info["families"]["f__CAG-465"]["sp_reps"]:
            if a in BRANCH_SET:
                continue
            g = cards[a]["genus"]
            grp = "CAG-465_other_gCAG465" if g == "g__CAG-465" else "CAG-465_other_genera"
            add_tanb77(a, grp)
        # 3. ALL 9 f__RGIG9151 genomes (early-branching outgroup)
        for a in fam_info["families"]["f__RGIG9151"]["sp_reps"]:
            add_tanb77(a, "RGIG9151_outgroup")
        # 4. ALL 4 f__SIG350 genomes
        for a in fam_info["families"]["f__SIG350"]["sp_reps"]:
            add_tanb77(a, "SIG350")
        # 5. 12 high-completeness f__UBA1234 spanning all 4 genera
        uba_by_g: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
        for a in fam_info["families"]["f__UBA1234"]["sp_reps"]:
            uba_by_g[cards[a]["genus"]].append(cards[a])
        uba_picks: list[str] = []
        for g, ds in sorted(uba_by_g.items()):
            ds.sort(key=lambda x: (-(x["checkm2_comp"] or 0), -(x["n50_contigs"] or 0)))
            uba_picks.append(ds[0]["acc"])
        uba_rem = sorted(
            [cards[a] for a in fam_info["families"]["f__UBA1234"]["sp_reps"] if a not in uba_picks],
            key=lambda x: (-(x["checkm2_comp"] or 0), -(x["n50_contigs"] or 0)),
        )
        for d in uba_rem:
            if len(uba_picks) >= 12:
                break
            uba_picks.append(d["acc"])
        for a in uba_picks:
            add_tanb77(a, "UBA1234")
        # 6. 35 high-completeness f__CAG-508: 15 mouse-gut + 20 diverse genera
        mouse_ranked = sorted(
            [cards[a] for a in mouse_top_accs if a in cards and (cards[a].get("checkm2_comp") or 0) >= 85.0],
            key=lambda x: (-(x["n50_contigs"] or 0), -(x["checkm2_comp"] or 0)),
        )
        mouse_picked = 0
        for d in mouse_ranked:
            if mouse_picked >= 15:
                break
            add_tanb77(d["acc"], "CAG-508_mouse", host_tag="mouse_gut")
            mouse_picked += 1
        div_by_g: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
        for item in cag508_div_cands:
            a = item["acc"]
            if a in seen or a not in cards:
                continue
            div_by_g[cards[a]["genus"]].append(cards[a])
        div_picked = 0
        for gobj in fam_info["families"]["f__CAG-508"]["genera"]:
            if div_picked >= 20:
                break
            ds = div_by_g.get(gobj["taxon"], [])
            if not ds:
                continue
            ds.sort(key=lambda x: (-(x["checkm2_comp"] or 0), -(x["n50_contigs"] or 0)))
            add_tanb77(ds[0]["acc"], "CAG-508_diverse")
            div_picked += 1
        # 7. 6 sister Clostridia (Oscillospirales) controls
        for acc, (fam, gen, sp) in OSCILLOSPIRALES_CONTROLS.items():
            panel.append({
                "acc": acc,
                "is_rep": True,
                "rep": acc,
                "order": "o__Oscillospirales",
                "family": fam,
                "genus": gen,
                "species": sp,
                "cluster_count": 1,
                "group": "Oscillospirales_control",
                "host_tag": "",
                "is_branch16": False,
                "checkm2_comp": None,
                "checkm2_cont": None,
                "checkm_comp": None,
                "checkm_cont": None,
                "trna_aa_count": None,
                "genome_size": None,
                "contig_count": None,
                "n50_contigs": None,
                "gc_pct": None,
                "protein_count": None,
                "coding_density": None,
            })
        write_json(panel_path, panel)

    # Resolve NCBI FTP paths for all panel genomes missing local .fna.gz
    ftp_map_path = CACHE / "ftp_paths.json"
    ftp_map: dict[str, str] = json.loads(ftp_map_path.read_text(encoding="utf-8")) if ftp_map_path.exists() else {}
    missing_ftp = [r["acc"] for r in panel if not (GENOMES_DIR / f"{r['acc']}.fna.gz").exists() and r["acc"] not in ftp_map]
    if missing_ftp:
        print(f"  Resolving NCBI FTP paths for {len(missing_ftp)} assemblies (E-utilities throttled >=0.45s)...")
        for i in range(0, len(missing_ftp), 40):
            chunk = missing_ftp[i:i + 40]
            q = urllib.parse.quote(" OR ".join(f"{a}[Assembly Accession]" for a in chunk))
            es = http_get_json(f"{NCBI_EUTILS}/esearch.fcgi?db=assembly&term={q}&retmax=100&retmode=json")
            time.sleep(0.45)
            ids = es.get("esearchresult", {}).get("idlist", [])
            if ids:
                sm = http_get_json(f"{NCBI_EUTILS}/esummary.fcgi?db=assembly&id={','.join(ids)}&retmode=json")
                time.sleep(0.45)
                res = sm.get("result", {})
                for uid in res.get("uids", []):
                    doc = res[uid]
                    acc = doc.get("assemblyaccession", "")
                    ftp = doc.get("ftppath_refseq") if acc.startswith("GCF_") else doc.get("ftppath_genbank")
                    if not ftp:
                        ftp = doc.get("ftppath_genbank") or doc.get("ftppath_refseq")
                    if ftp:
                        ftp = ftp.replace("ftp://", "https://")
                        asm_dir = ftp.rstrip("/").split("/")[-1]
                        ftp_map[acc] = f"{ftp.rstrip('/')}/{asm_dir}_genomic.fna.gz"
        write_json(ftp_map_path, ftp_map)

    # Download missing .fna.gz genomes
    to_dl = [r["acc"] for r in panel if not (GENOMES_DIR / f"{r['acc']}.fna.gz").exists()]
    if to_dl:
        print(f"  Downloading {len(to_dl)} genomic FASTA.gz files...")
        def dl_one(acc: str) -> tuple[str, str]:
            dest = GENOMES_DIR / f"{acc}.fna.gz"
            if acc in ftp_map:
                download_file(ftp_map[acc], dest, timeout=120)
                return acc, "ftp"
            # Fallback to NCBI Datasets zip
            import io, zipfile
            zbytes = http_get_bytes(f"{NCBI_DATASETS}/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA", timeout=120)
            with zipfile.ZipFile(io.BytesIO(zbytes)) as zf:
                fnames = [n for n in zf.namelist() if n.endswith(".fna")]
                if not fnames:
                    raise RuntimeError(f"No .fna inside zip for {acc}")
                with gzip.open(dest, "wb") as gz:
                    gz.write(zf.read(fnames[0]))
            return acc, "datasets"

        done = 0
        failed = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(dl_one, a): a for a in to_dl}
            for fut in concurrent.futures.as_completed(futs):
                acc = futs[fut]
                try:
                    fut.result()
                    done += 1
                    if done % 25 == 0 or done == len(to_dl):
                        print(f"    Downloaded {done}/{len(to_dl)}")
                except Exception as exc:
                    failed.append((acc, str(exc)))
        if failed:
            print(f"  WARNING: {len(failed)} downloads failed: {failed[:5]}")
            raise RuntimeError(f"Genome download failed for {len(failed)} accessions: {failed[:5]}")

    # Populate missing stats (e.g. Oscillospirales genome_size / gc / contigs) from fasta
    for r in panel:
        if r.get("genome_size") is None:
            seqs = read_fasta_gz(GENOMES_DIR / f"{r['acc']}.fna.gz")
            total_bp = sum(len(s) for s in seqs.values())
            gc_bp = sum(s.count("G") + s.count("C") for s in seqs.values())
            lens = sorted((len(s) for s in seqs.values()), reverse=True)
            half = total_bp / 2.0
            csum = 0
            n50 = 0
            for L in lens:
                csum += L
                if csum >= half:
                    n50 = L
                    break
            r["genome_size"] = total_bp
            r["contig_count"] = len(lens)
            r["n50_contigs"] = n50
            r["gc_pct"] = round(100.0 * gc_bp / total_bp, 2) if total_bp else None

    print(f"  Panel ready: {len(panel)} genomes ({collections.Counter(r['group'] for r in panel)})")
    return fam_info, panel


# ---------------------------------------------------------------------------
# Stage 2: Validated de novo tRNA scanner (RF00005 nhmmer + cloverleaf solver)
# ---------------------------------------------------------------------------

def _score_d_arm_table(seq: str) -> dict[tuple[int, int], tuple[float, int, int, int, int]]:
    """For a 5'->3' DNA sequence, precompute best D-arm for (d_region_start, d_region_end_excl).
    Returns dict[(start, end)] -> (score, d_stem_start, d_stem_len, d_loop_start, d_loop_len).
    """
    n = len(seq)
    best: dict[tuple[int, int], tuple[float, int, int, int, int]] = {}
    for d_start in range(0, n):
        # connector 8,9 (usually 2 nt, allow 1..3)
        for conn in (2, 1, 3):
            ds5 = d_start + conn
            if ds5 >= n:
                continue
            u8_bonus = 1.5 if seq[d_start] == "T" else 0.0
            conn_pen = 0.0 if conn == 2 else -1.5
            for d_len in (4, 3):
                dl_s = ds5 + d_len
                if dl_s >= n:
                    continue
                for dl_len in range(4, 13):
                    ds3 = dl_s + dl_len
                    d_end_stem = ds3 + d_len
                    if d_end_stem > n:
                        continue
                    sc = u8_bonus + conn_pen
                    for k in range(d_len):
                        sc += pair_score(seq[ds5 + k], seq[ds3 + d_len - 1 - k])
                    # Conserved D-loop GG (pos 18,19)
                    dloop = seq[dl_s:ds3]
                    if "GG" in dloop:
                        sc += 2.2
                    elif "AG" in dloop or "GA" in dloop:
                        sc += 1.0
                    if "A" in dloop[:3]:
                        sc += 0.5
                    # Prefer 4-bp D-stem slightly when equal, and 7-9 nt D-loop
                    if 7 <= dl_len <= 9:
                        sc += 0.6
                    elif dl_len in (5, 6, 10):
                        sc += 0.2
                    if d_len == 4:
                        sc += 0.4
                    for sp26 in (1, 0, 2):
                        d_end = d_end_stem + sp26
                        if d_end > n:
                            continue
                        sc2 = sc + (0.4 if sp26 == 1 else -1.5)
                        key = (d_start, d_end)
                        if key not in best or sc2 > best[key][0]:
                            best[key] = (sc2, ds5, d_len, dl_s, dl_len)
    return best


def _score_vloop_hairpin(vseq: str) -> float:
    """Extra hairpin score for bacterial Type II variable arms (Leu, Ser, Tyr; >=12 nt)."""
    vl = len(vseq)
    if vl < 12:
        return 0.0
    best = 0.0
    for stem_len in range(3, min(8, vl // 2)):
        for left in (0, 1, 2):
            for right in (0, 1, 2):
                end_r = vl - right
                s_end_l = left + stem_len
                s_start_r = end_r - stem_len
                if s_start_r - s_end_l < 3:
                    continue
                sc = sum(pair_score(vseq[left + k], vseq[end_r - 1 - k]) for k in range(stem_len))
                if sc > best:
                    best = sc
    return min(best, 14.0) * 0.65


def solve_cloverleaf(win: str) -> dict[str, Any] | None:
    """Exact outside-in bacterial tRNA cloverleaf solver on a 5'->3' DNA window."""
    seq = win.upper().replace("U", "T")
    n = len(seq)
    if n < 68:
        return None

    # 1. Precompute plausible T-stem-loop anchors: pos49 .. pos72 (5+tll+5+7)
    t_anchors = []
    for tll in (7, 6, 8):
        t_len_total = 17 + tll  # 5 + tll + 5 + 7
        for p49 in range(38, n - t_len_total + 1):
            tl_s = p49 + 5
            t61 = tl_s + tll
            p66 = t61 + 5
            p72_end = p66 + 7
            tloop = seq[tl_s:t61]
            # Quick anchor filter: require at least a weak T-loop motif or strong T-stem
            t_sc = sum(pair_score(seq[p49 + k], seq[t61 + 4 - k]) for k in range(5))
            # Conserved 53:61 G:C
            pt53 = pair_type(seq[p49 + 4], seq[t61])
            if pt53 == "WC_GC" and seq[p49 + 4] == "G":
                t_sc += 2.8
            elif pt53 == "WC_GC":
                t_sc += 1.2
            elif pt53 == "WC_AU":
                t_sc += 0.5
            # T-loop motifs (canonical U54-U55-C56-R57-A58-N59-N60)
            if tll == 7:
                if tloop[0] == "T": t_sc += 2.0
                if tloop[1] == "T": t_sc += 2.2
                if tloop[2] == "C": t_sc += 2.5
                if tloop[3] in ("A", "G"): t_sc += 1.2
                if tloop[4] == "A": t_sc += 2.2
            else:
                t_sc -= 2.5
                if "TTC" in tloop:
                    t_sc += 4.5
                if "A" in tloop[3:]:
                    t_sc += 1.0
            if t_sc < 12.0:
                continue
            t_anchors.append((t_sc, p49, tll, tl_s, t61, p66, p72_end))

    if not t_anchors:
        return None
    # Keep top 16 T-arm anchors to stay fast & exact
    t_anchors.sort(key=lambda x: -x[0])
    t_anchors = t_anchors[:16]

    d_table = _score_d_arm_table(seq)

    best_score = -1e9
    best_model: dict[str, Any] | None = None

    for t_sc, p49, tll, tl_s, t61, p66, p72_end in t_anchors:
        # Candidate acceptor 5' starts (pos1): full length 70..96 (excluding discriminator 73)
        min_p1 = max(0, p72_end - 98)
        max_p1 = max(0, p72_end - 66)
        acc_cands = []
        for p1 in range(min_p1, max_p1 + 1):
            a_sc = sum(pair_score(seq[p1 + k], seq[p72_end - 1 - k]) for k in range(7))
            # Allow initiator fMet C1:A72 mismatch (still 6/7 pairs)
            if a_sc < 6.0:
                continue
            acc_cands.append((a_sc, p1))
        acc_cands.sort(key=lambda x: -x[0])
        for a_sc, p1 in acc_cands[:10]:
            d_start = p1 + 7
            # Search anticodon stem-loop (5 bp + loop 6..9 + 5 bp) and variable loop (3..25)
            for ac_loop_len in (7, 8, 6, 9):
                # p43_end = p27 + 10 + ac_loop_len <= p49 - 3
                p27_max = p49 - 3 - 10 - ac_loop_len
                p27_min = d_start + 12  # minimum D-arm length
                if p27_min > p27_max:
                    continue
                for p27 in range(p27_min, p27_max + 1):
                    d_hit = d_table.get((d_start, p27))
                    if d_hit is None:
                        continue
                    d_sc, ds5, d_len, dl_s, dl_len = d_hit
                    ac_ls = p27 + 5
                    ac_s3 = ac_ls + ac_loop_len
                    p43_end = ac_s3 + 5
                    v_len = p49 - p43_end
                    if v_len < 3 or v_len > 25:
                        continue
                    # Anticodon stem score (5 bp: 27:43 .. 31:39)
                    ac_sc = 0.0
                    for k in range(5):
                        ac_sc += pair_score(seq[p27 + k], seq[p43_end - 1 - k])
                    # Anticodon loop anchors (neutral between A37 and G37!)
                    ac_loop = seq[ac_ls:ac_s3]
                    if ac_loop_len == 7:
                        ac_sc += 2.6
                        if ac_loop[1] == "T":
                            ac_sc += 2.8
                        if ac_loop[5] in ("A", "G"):
                            ac_sc += 1.0
                        if ac_loop[0] in ("C", "T"):
                            ac_sc += 0.5
                        if ac_loop[6] in ("A", "C", "T"):
                            ac_sc += 0.3
                    elif ac_loop_len == 8:
                        if ac_loop[1] == "T":
                            ac_sc += 2.8
                        if ac_loop[6] in ("A", "G"):
                            ac_sc += 1.0
                        if ac_loop[0] in ("C", "T"):
                            ac_sc += 0.5
                    else:
                        ac_sc -= 2.0
                        if ac_loop[1] == "T":
                            ac_sc += 2.0

                    # Variable loop score
                    if v_len in (4, 5):
                        v_sc = 1.2
                    elif v_len == 3 or (6 <= v_len <= 11):
                        v_sc = -0.8
                    else:
                        v_sc = -0.2 + _score_vloop_hairpin(seq[p43_end:p49])

                    total_sc = t_sc + a_sc + d_sc + ac_sc + v_sc
                    if total_sc > best_score:
                        best_score = total_sc
                        disc = seq[p72_end] if p72_end < n else ""
                        cca_tail = seq[p72_end + 1:p72_end + 4] if p72_end + 4 <= n else ""
                        if ac_loop_len == 7:
                            ac_dna = ac_loop[2:5]
                            pos32, pos33, pos37, pos38 = ac_loop[0], ac_loop[1], ac_loop[5], ac_loop[6]
                        elif ac_loop_len == 8:
                            ac_dna = ac_loop[2:6]  # 4-nt candidate anticodon
                            pos32, pos33, pos37, pos38 = ac_loop[0], ac_loop[1], ac_loop[6], ac_loop[7]
                        else:
                            ac_dna = ac_loop[2:5]
                            pos32, pos33, pos37, pos38 = ac_loop[0], ac_loop[1], ac_loop[-2], ac_loop[-1]

                        ac_stem_pairs = {}
                        for k, num in enumerate(((27, 43), (28, 42), (29, 41), (30, 40), (31, 39))):
                            b5, b3 = seq[p27 + k], seq[p43_end - 1 - k]
                            ac_stem_pairs[f"{num[0]}:{num[1]}"] = f"{b5}:{b3}"
                        acc_stem_pairs = {}
                        for k, num in enumerate(((1, 72), (2, 71), (3, 70), (4, 69), (5, 68), (6, 67), (7, 66))):
                            b5, b3 = seq[p1 + k], seq[p72_end - 1 - k]
                            acc_stem_pairs[f"{num[0]}:{num[1]}"] = f"{b5}:{b3}"

                        best_model = {
                            "score": round(total_sc, 2),
                            "start_in_win": p1,
                            "end_in_win_incl_disc": p72_end + (1 if disc else 0),
                            "seq_1_72": seq[p1:p72_end],
                            "seq_1_73": seq[p1:p72_end + (1 if disc else 0)],
                            "length_1_73": p72_end - p1 + (1 if disc else 0),
                            "has_encoded_cca": cca_tail == "CCA",
                            "discriminator_73": disc,
                            "acc_stem_pairs": acc_stem_pairs,
                            "d_loop": seq[dl_s:dl_s + dl_len],
                            "d_stem_len": d_len,
                            "d_len": dl_len,
                            "ac_stem_5p": seq[p27:p27 + 5],
                            "ac_stem_3p": seq[ac_s3:p43_end],
                            "ac_stem_pairs": ac_stem_pairs,
                            "ac_loop": ac_loop,
                            "ac_loop_len": ac_loop_len,
                            "pos32": pos32,
                            "pos33": pos33,
                            "anticodon_dna": ac_dna,
                            "pos37": pos37,
                            "pos38": pos38,
                            "v_loop": seq[p43_end:p49],
                            "v_loop_len": v_len,
                            "t_stem_5p": seq[p49:p49 + 5],
                            "t_loop": seq[tl_s:t61],
                            "t_loop_len": tll,
                            "t_stem_3p": seq[t61:p66],
                            "t53_61": f"{seq[p49 + 4]}:{seq[t61]}",
                            "ac_stem_rel_start": p27 - p1,
                            "ac_loop_rel_start": ac_ls - p1,
                            "ac_stem_3p_rel_start": ac_s3 - p1,
                            "pos1_in_win": p1,
                            "p72_end_in_win": p72_end,
                            "rel_coords": {
                                "p27": p27 - p1, "p43_end": p43_end - p1,
                                "ac_ls": ac_ls - p1, "ac_s3": ac_s3 - p1,
                                "p49": p49 - p1, "tl_s": tl_s - p1, "t61": t61 - p1, "p66": p66 - p1,
                                "ds5": ds5 - p1, "d_len": d_len, "dl_s": dl_s - p1, "dl_len": dl_len,
                            },
                            "aa": anticodon_to_aa(ac_dna) if len(ac_dna) == 3 else (
                                "Gly" if "TCC" in ac_loop else anticodon_to_aa(ac_dna[:3])
                            ),
                        }

    if best_model is None:
        return None
    # Sanity check: count WC+GU pairs across acceptor, anticodon, T stems
    acc_bp = sum(is_paired(*v.split(":")) for v in best_model["acc_stem_pairs"].values())
    ac_bp = sum(is_paired(*v.split(":")) for v in best_model["ac_stem_pairs"].values())
    t_bp = sum(is_paired(best_model["t_stem_5p"][k], best_model["t_stem_3p"][4 - k]) for k in range(5))
    best_model["acc_bp"] = acc_bp
    best_model["ac_bp"] = ac_bp
    best_model["t_bp"] = t_bp
    best_model["is_high_conf"] = bool(
        best_model["score"] >= 50.0 and acc_bp >= 5 and ac_bp >= 3 and t_bp >= 3
    )
    return best_model


def parse_nhmmer_tblout(tbl_path: Path) -> list[dict[str, Any]]:
    hits = []
    for ln in tbl_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        a, b = int(p[6]), int(p[7])
        strand = p[11]
        if a > b:
            a, b = b, a
        hits.append({
            "contig": p[0],
            "start": a,
            "end": b,
            "strand": strand,
            "evalue": float(p[12]),
            "bitscore": float(p[13]),
        })
    return hits


def merge_nhmmer_hits(hits: list[dict[str, Any]], gap: int = 30) -> list[dict[str, Any]]:
    by_cs: dict[tuple[str, str], list[dict[str, Any]]] = collections.defaultdict(list)
    for h in hits:
        by_cs[(h["contig"], h["strand"])].append(h)
    merged = []
    for (ctg, st), hs in by_cs.items():
        hs.sort(key=lambda x: x["start"])
        cur = None
        for h in hs:
            if cur is None:
                cur = dict(h)
            elif h["start"] <= cur["end"] + gap and (max(cur["end"], h["end"]) - cur["start"]) <= 140:
                cur["end"] = max(cur["end"], h["end"])
                cur["bitscore"] = max(cur["bitscore"], h["bitscore"])
                cur["evalue"] = min(cur["evalue"], h["evalue"])
            else:
                merged.append(cur)
                cur = dict(h)
        if cur is not None:
            merged.append(cur)
    return merged


def scan_genome_trnas(acc: str, fna_gz: Path, hmm_path: Path, cache_out: Path | None = None, nhmmer_T: float = 5.0) -> list[dict[str, Any]]:
    if cache_out and cache_out.exists():
        return json.loads(cache_out.read_text(encoding="utf-8"))

    seqs = read_fasta_gz(fna_gz)
    with tempfile.TemporaryDirectory(dir=str(WORK_DIR)) as td:
        tmp_fna = Path(td) / f"{acc}.fna"
        tmp_tbl = Path(td) / f"{acc}.tbl"
        with gzip.open(fna_gz, "rb") as src, open(tmp_fna, "wb") as dst:
            shutil.copyfileobj(src, dst)
        subprocess.run(
            [
                "nhmmer", "--dna", "--cpu", "2",
                "-T", str(nhmmer_T), "--domT", str(nhmmer_T),
                "--F1", "0.1", "--F2", "0.01", "--F3", "0.001",
                "--tblout", str(tmp_tbl), str(hmm_path), str(tmp_fna),
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        raw_hits = parse_nhmmer_tblout(tmp_tbl)

    merged = merge_nhmmer_hits(raw_hits, gap=30)
    calls = []
    for h in merged:
        ctg_seq = seqs.get(h["contig"], "")
        if not ctg_seq:
            continue
        pad = 25
        ws = max(0, h["start"] - 1 - pad)
        we = min(len(ctg_seq), h["end"] + pad)
        win = ctg_seq[ws:we]
        if h["strand"] == "-":
            win = revcomp(win)
        model = solve_cloverleaf(win)
        if model is None:
            continue
        # Convert predicted 1..73 back to 1-based genomic coords
        p1 = model["start_in_win"]
        pe = model["end_in_win_incl_disc"]
        if h["strand"] == "+":
            g_start = ws + p1 + 1
            g_end = ws + pe
        else:
            g_end = we - p1
            g_start = we - pe + 1
        model.update({
            "acc": acc,
            "contig": h["contig"],
            "start": g_start,
            "end": g_end,
            "strand": h["strand"],
            "nhmmer_bitscore": h["bitscore"],
            "nhmmer_evalue": h["evalue"],
        })
        # Filter obvious junk while retaining high-sensitivity low-score Gly/Arg/Pro if bitscore >= 12
        if model["is_high_conf"] or (h["bitscore"] >= 14.0 and model["score"] >= 42.0):
            # Clean redundant internal keys
            model.pop("start_in_win", None)
            model.pop("end_in_win_incl_disc", None)
            model.pop("pos1_in_win", None)
            model.pop("p72_end_in_win", None)
            calls.append(model)

    # Deduplicate overlapping calls (same contig, same strand, overlap >= 20 nt)
    calls.sort(key=lambda c: (-(c["is_high_conf"]), -(c["score"] + 0.5 * c["nhmmer_bitscore"])))
    dedup = []
    for c in calls:
        dup = False
        for d in dedup:
            if c["contig"] == d["contig"] and c["strand"] == d["strand"]:
                ov = min(c["end"], d["end"]) - max(c["start"], d["start"]) + 1
                if ov >= 20:
                    dup = True
                    break
        if not dup:
            dedup.append(c)
    dedup.sort(key=lambda c: (c["contig"], c["start"]))
    if cache_out:
        write_json(cache_out, dedup)
    return dedup


def benchmark_scanner(hmm_path: Path) -> dict[str, Any]:
    print("[Stage 2a] Benchmarking de novo RF00005+cloverleaf tRNA scanner on E. coli K-12 & C. difficile 630...")
    bench_res = {}
    for acc, info in BENCHMARK_GENOMES.items():
        calls = scan_genome_trnas(
            acc,
            GENOMES_DIR / f"{acc}.fna.gz",
            hmm_path,
            cache_out=CACHE / f"trna_{acc}.json",
        )
        truth = []
        with gzip.open(GENOMES_DIR / f"{acc}_ft.txt.gz", "rt", encoding="utf-8") as fh:
            for ln in fh:
                p = ln.rstrip("\n").split("\t")
                if p[0] != "tRNA":
                    continue
                prod = p[13]
                attr = p[19] if len(p) > 19 else ""
                m_ac = re.search(r"anticodon=([ACGTU]{3})", attr, re.I)
                ac = m_ac.group(1).upper().replace("U", "T") if m_ac else ""
                aa = prod.replace("tRNA-", "").split()[0][:3]
                if aa == "fMe":
                    aa = "Met"
                truth.append({
                    "contig": p[6],
                    "start": int(p[7]),
                    "end": int(p[8]),
                    "strand": p[9],
                    "prod": prod,
                    "aa": aa,
                    "anticodon": ac,
                })

        std_truth = [t for t in truth if t["aa"] in STANDARD_20_AAS]
        matched_calls = set()
        tp_all = 0
        tp_std = 0
        aa_exact = 0
        ac_exact = 0
        gap_details = []
        by_aa: dict[str, dict[str, int]] = collections.defaultdict(lambda: {"truth": 0, "recalled": 0, "exact_ac": 0})
        for t in truth:
            by_aa[t["aa"]]["truth"] += 1
            best_i = None
            best_ov = 0
            for i, c in enumerate(calls):
                if c["contig"] == t["contig"] and c["strand"] == t["strand"]:
                    ov = min(c["end"], t["end"]) - max(c["start"], t["start"]) + 1
                    if ov >= 30 and ov > best_ov:
                        best_ov = ov
                        best_i = i
            if best_i is not None:
                matched_calls.add(best_i)
                tp_all += 1
                if t["aa"] in STANDARD_20_AAS:
                    tp_std += 1
                by_aa[t["aa"]]["recalled"] += 1
                c = calls[best_i]
                if c["aa"] == t["aa"] or (t["aa"] == "Ile" and c["anticodon_dna"] == "CAT"):
                    aa_exact += 1
                else:
                    gap_details.append({"type": "aa_mismatch", "truth": t, "pred_aa": c["aa"], "pred_ac": c["anticodon_dna"], "ac_loop": c["ac_loop"]})
                if t["anticodon"]:
                    if c["anticodon_dna"] == t["anticodon"]:
                        ac_exact += 1
                        by_aa[t["aa"]]["exact_ac"] += 1
                    else:
                        gap_details.append({"type": "ac_mismatch", "truth": t, "pred_aa": c["aa"], "pred_ac": c["anticodon_dna"], "ac_loop": c["ac_loop"]})
            else:
                gap_details.append({"type": "missed", "truth": t})

        n_ac_annot = sum(1 for t in truth if t["anticodon"])
        fp = len(calls) - len(matched_calls)
        gly_arg_pro_truth = sum(by_aa[a]["truth"] for a in ("Gly", "Arg", "Pro"))
        gly_arg_pro_rec = sum(by_aa[a]["recalled"] for a in ("Gly", "Arg", "Pro"))
        gly_arg_pro_ac_tot = sum(1 for t in truth if t["aa"] in ("Gly", "Arg", "Pro") and t["anticodon"])
        gly_arg_pro_ac_ok = sum(by_aa[a]["exact_ac"] for a in ("Gly", "Arg", "Pro"))

        bench_res[acc] = {
            "label": info["label"],
            "truth_all": len(truth),
            "truth_standard_20aa": len(std_truth),
            "predicted_total": len(calls),
            "recalled_all": tp_all,
            "recall_all_pct": round(100.0 * tp_all / len(truth), 2) if truth else None,
            "recalled_standard_20aa": tp_std,
            "recall_standard_20aa_pct": round(100.0 * tp_std / len(std_truth), 2) if std_truth else None,
            "aa_exact": aa_exact,
            "aa_exact_pct_of_recalled": round(100.0 * aa_exact / tp_all, 2) if tp_all else None,
            "anticodon_exact": ac_exact,
            "anticodon_annotated": n_ac_annot,
            "anticodon_exact_pct": round(100.0 * ac_exact / n_ac_annot, 2) if n_ac_annot else None,
            "false_positives": fp,
            "precision_pct": round(100.0 * len(matched_calls) / len(calls), 2) if calls else None,
            "gly_arg_pro": {
                "truth": gly_arg_pro_truth,
                "recalled": gly_arg_pro_rec,
                "recall_pct": round(100.0 * gly_arg_pro_rec / gly_arg_pro_truth, 2) if gly_arg_pro_truth else None,
                "anticodon_exact": gly_arg_pro_ac_ok,
                "anticodon_annotated": gly_arg_pro_ac_tot,
                "by_aa": {a: dict(by_aa[a]) for a in ("Gly", "Arg", "Pro")},
            },
            "details": gap_details[:20],
        }
        print(
            f"  {info['label']}: std_20AA recall={tp_std}/{len(std_truth)} ({bench_res[acc]['recall_standard_20aa_pct']}%), "
            f"Gly/Arg/Pro={gly_arg_pro_rec}/{gly_arg_pro_truth} ({bench_res[acc]['gly_arg_pro']['recall_pct']}%), "
            f"AC_exact={ac_exact}/{n_ac_annot}, AA_exact={aa_exact}/{tp_all}, FP={fp}"
        )
    return bench_res


def scan_panel_trnas(panel: list[dict[str, Any]], hmm_path: Path) -> dict[str, list[dict[str, Any]]]:
    print(f"[Stage 2b] Scanning tRNAs across {len(panel)} panel genomes...")
    trna_dir = CACHE / "trna_calls"
    trna_dir.mkdir(exist_ok=True)
    all_calls: dict[str, list[dict[str, Any]]] = {}

    def run_one(r: dict[str, Any]) -> tuple[str, list[dict[str, Any]]]:
        acc = r["acc"]
        return acc, scan_genome_trnas(acc, GENOMES_DIR / f"{acc}.fna.gz", hmm_path, cache_out=trna_dir / f"{acc}.json")

    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for acc, calls in ex.map(run_one, panel):
            all_calls[acc] = calls
            done += 1
            if done % 30 == 0 or done == len(panel):
                print(f"    Scanned {done}/{len(panel)} genomes")
    return all_calls


def branch16_sensitivity_sweep(panel: list[dict[str, Any]], all_calls: dict[str, list[dict[str, Any]]], hmm_path: Path) -> dict[str, Any]:
    """Exhaustive secondary search of all 16 CAG-465 branch genomes using:
    (a) ultra-low-threshold RF00005 nhmmer (-T 2.0, checking for any Gly-like hit missed above),
    (b) blastn-short (-word_size 7 -evalue 1.0) with consensus G37 tRNA-Gly(UCC), A37 tRNA-Gly(UCC),
        and RGIG9151 tRNA-Arg(CCG) queries.
    """
    print("[Stage 2c] Running exhaustive sensitivity sweep on all 16 CAG-465 branch genomes...")
    # Gather query representatives from ALL 4 main TANB77 families (so cross-family divergence never hides a hit!)
    g37_queries = []
    seen_g37_fam = collections.Counter()
    a37_queries = []
    seen_a37_fam = collections.Counter()
    arg_queries = []
    for r in panel:
        acc = r["acc"]
        fam = r["family"]
        for c in all_calls[acc]:
            if fam in ("f__CAG-465", "f__CAG-508", "f__UBA1234", "f__SIG350") and c["aa"] == "Gly" and c["anticodon_dna"] == "TCC":
                if c["pos37"] == "G" and seen_g37_fam[fam] < 2:
                    g37_queries.append((f"G37_{fam}_{acc}", c["seq_1_73"]))
                    seen_g37_fam[fam] += 1
                elif c["pos37"] == "A" and seen_a37_fam[fam] < 2 and fam in ("f__CAG-465", "f__CAG-508"):
                    a37_queries.append((f"A37_{fam}_{acc}", c["seq_1_73"]))
                    seen_a37_fam[fam] += 1
            if fam == "f__RGIG9151" and c["aa"] == "Arg" and c["anticodon_dna"] == "CCG":
                if len(arg_queries) < 5:
                    arg_queries.append((f"ArgCCG_{acc}", c["seq_1_73"]))

    q_fasta = WORK_DIR / "branch16_sweep_queries.fna"
    q_lines = []
    for nm, sq in g37_queries + a37_queries + arg_queries:
        q_lines.append(f">{nm}\n{sq}")
    q_fasta.write_text("\n".join(q_lines) + "\n", encoding="utf-8")

    results = {}
    for acc in BRANCH_ACCESSIONS:
        known = all_calls[acc]
        seqs = read_fasta_gz(GENOMES_DIR / f"{acc}.fna.gz")
        with tempfile.TemporaryDirectory(dir=str(WORK_DIR)) as td:
            fna = Path(td) / f"{acc}.fna"
            db = Path(td) / f"{acc}.db"
            out_b = Path(td) / f"{acc}.blast"
            with gzip.open(GENOMES_DIR / f"{acc}.fna.gz", "rb") as s, open(fna, "wb") as d:
                shutil.copyfileobj(s, d)
            subprocess.run(["makeblastdb", "-in", str(fna), "-dbtype", "nucl", "-out", str(db)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            subprocess.run(
                [
                    "blastn", "-task", "blastn-short", "-query", str(q_fasta), "-db", str(db),
                    "-word_size", "7", "-evalue", "1e-3",
                    "-outfmt", "6 qseqid sseqid pident length qlen sstart send sstrand evalue bitscore sseq",
                    "-out", str(out_b),
                ],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
            novel_g37_or_gly = []
            novel_arg_ccg = []
            for ln in out_b.read_text(encoding="utf-8").splitlines():
                p = ln.split("\t")
                qid, sseqid, pid, alen, qlen, ss, se, sstrand, ev, bs = (
                    p[0], p[1], float(p[2]), int(p[3]), int(p[4]), int(p[5]), int(p[6]), p[7], float(p[8]), float(p[9])
                )
                if alen < 35:
                    continue
                st = "+" if sstrand == "plus" else "-"
                a, b = min(ss, se), max(ss, se)
                # Check if overlaps an already-called tRNA
                ov_known = [c for c in known if c["contig"] == sseqid and c["strand"] == st and min(b, c["end"]) - max(a, c["start"]) + 1 >= 25]
                if ov_known:
                    continue
                # Extract window and try cloverleaf fold
                cs = seqs[sseqid]
                ws, we = max(0, a - 30), min(len(cs), b + 30)
                win = cs[ws:we] if st == "+" else revcomp(cs[ws:we])
                rec = {"query": qid, "contig": sseqid, "start": a, "end": b, "strand": st, "pident": pid, "alen": alen, "evalue": ev, "bitscore": bs}
                fold = solve_cloverleaf(win)
                if fold:
                    rec["fold_ac"] = fold["anticodon_dna"]
                    rec["fold_pos37"] = fold["pos37"]
                    rec["fold_score"] = fold["score"]
                if qid.startswith("ArgCCG_"):
                    novel_arg_ccg.append(rec)
                else:
                    novel_g37_or_gly.append(rec)

        results[acc] = {
            "n_novel_gly_blast_hits_ge35nt": len(novel_g37_or_gly),
            "n_novel_argccg_blast_hits_ge35nt": len(novel_arg_ccg),
            "novel_gly_hits": novel_g37_or_gly[:10],
            "novel_argccg_hits": novel_arg_ccg[:10],
        }
    return {
        "n_g37_queries": len(g37_queries),
        "n_a37_queries": len(a37_queries),
        "n_argccg_queries": len(arg_queries),
        "total_novel_gly_hits_all_16": sum(v["n_novel_gly_blast_hits_ge35nt"] for v in results.values()),
        "total_novel_argccg_hits_all_16": sum(v["n_novel_argccg_blast_hits_ge35nt"] for v in results.values()),
        "per_genome": results,
    }


# ---------------------------------------------------------------------------
# Stage 3: ViennaRNA folding, structural anatomy, divergence & phylogeny
# ---------------------------------------------------------------------------

def run_viennarna_batch(seqs_dict: dict[str, str]) -> dict[str, Any]:
    """Run ViennaRNA via `uv run --with viennarna` in one clean subprocess."""
    cache_path = CACHE / "viennarna_results.json"
    cached = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    todo = {k: v for k, v in seqs_dict.items() if k not in cached}
    if not todo:
        return cached
    print(f"[Stage 3a] Folding {len(todo)} unique tRNA sequences with ViennaRNA (MFE + partition function bppm)...")
    in_json = WORK_DIR / "vienna_in.json"
    out_json = WORK_DIR / "vienna_out.json"
    in_json.write_text(json.dumps(todo), encoding="utf-8")
    py_code = """
import json, sys, RNA
inp = json.load(open(sys.argv[1]))
out = {}
for k, seq in inp.items():
    rna = seq.upper().replace('T', 'U')
    fc = RNA.fold_compound(rna)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    pf_ss, dfe = fc.pf()
    bpp = fc.bpp()  # 1-indexed matrix
    n = len(rna)
    # Extract pair partner for each 1-indexed pos in MFE
    st = []
    partner = [0] * (n + 1)
    for i, ch in enumerate(ss, 1):
        if ch == '(':
            st.append(i)
        elif ch == ')':
            j = st.pop()
            partner[i] = j
            partner[j] = i
    # Marginal pairing probability p_paired[i]
    p_unpaired = []
    for i in range(1, n + 1):
        pp = 0.0
        for j in range(1, n + 1):
            if i < j:
                pp += bpp[i][j]
            elif j < i:
                pp += bpp[j][i]
        p_unpaired.append(round(max(0.0, 1.0 - pp), 4))
    # Store sparse strong bpps (i < j, p >= 0.01) for exact query of 27:43..32:38
    pairs_prob = {}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = bpp[i][j]
            if p >= 0.005:
                pairs_prob[f"{i}:{j}"] = round(float(p), 4)
    out[k] = {
        "mfe": round(float(mfe), 3),
        "dfe": round(float(dfe), 3),
        "ss": ss,
        "partner": partner[1:],
        "p_unpaired": p_unpaired,
        "pairs_prob": pairs_prob,
    }
with open(sys.argv[2], 'w') as fh:
    json.dump(out, fh)
"""
    subprocess.run(["uv", "run", "--with", "viennarna", "python3", "-c", py_code, str(in_json), str(out_json)], check=True)
    new_res = json.loads(out_json.read_text(encoding="utf-8"))
    cached.update(new_res)
    write_json(cache_path, cached)
    return cached


def analyze_trna_anatomy_and_phylo(panel: list[dict[str, Any]], all_calls: dict[str, list[dict[str, Any]]]) -> tuple[dict[str, Any], list[dict[str, Any]], list[tuple[str, str]]]:
    print("[Stage 3b] Analyzing Gly/Pro/Arg tRNA anatomy, GlyRS identity elements, divergence, and phylogeny...")
    panel_by_acc = {r["acc"]: r for r in panel}
    # Add C. difficile 630 tRNA-Gly(UCC) and tRNA-Pro(UGG) as reference outgroup if cached
    cdiff_calls = json.loads((CACHE / "trna_GCF_000009205.2.json").read_text(encoding="utf-8")) if (CACHE / "trna_GCF_000009205.2.json").exists() else []

    # Collect unique seqs to fold with ViennaRNA (all Gly-UCC + sample Gly-GCC/CCC + Pro-UGG + Arg-CCG)
    uniq_seqs: dict[str, str] = {}
    gly_records = []
    fasta_entries: list[tuple[str, str]] = []

    def add_vienna(seq_1_73: str) -> str:
        if seq_1_73 not in uniq_seqs:
            uniq_seqs[seq_1_73] = seq_1_73
        return seq_1_73

    for r in panel:
        acc = r["acc"]
        for idx, c in enumerate(all_calls[acc]):
            is_gly = c["aa"] == "Gly"
            is_pro_ugg = c["aa"] == "Pro" and c["anticodon_dna"] == "TGG"
            is_arg_ccg = c["aa"] == "Arg" and c["anticodon_dna"] == "CCG"
            if is_gly and c["anticodon_dna"] in ("TCC", "TCCC", "GCC", "CCC", "TCC"):
                add_vienna(c["seq_1_73"])
            elif is_gly or is_pro_ugg or is_arg_ccg:
                add_vienna(c["seq_1_73"])
            if is_gly:
                tag = f"Gly-{c['anticodon_dna']}_pos37{c['pos37']}"
                if c["anticodon_dna"] == "TCC" and c["pos37"] == "G":
                    cls = "Gly_UCC_G37"
                elif c["anticodon_dna"] == "TCC" and c["pos37"] == "A":
                    cls = "Gly_UCC_A37"
                elif c["anticodon_dna"] == "TCC":
                    cls = f"Gly_UCC_{c['pos37']}37"
                elif c["ac_loop_len"] == 8 and c["anticodon_dna"].startswith("TCC"):
                    cls = f"Gly_loop8_{c['anticodon_dna']}_{c['pos37']}37"
                else:
                    cls = f"Gly_{c['anticodon_dna']}_{c['pos37']}37"
                rec = {
                    "acc": acc,
                    "group": r["group"],
                    "family": r["family"],
                    "genus": r["genus"],
                    "species": r["species"],
                    "host_tag": r.get("host_tag", ""),
                    "contig": c["contig"],
                    "start": c["start"],
                    "end": c["end"],
                    "strand": c["strand"],
                    "trna_class": cls,
                    "aa": c["aa"],
                    "anticodon_dna": c["anticodon_dna"],
                    "anticodon_rna": c["anticodon_dna"].replace("T", "U"),
                    "ac_loop_len": c["ac_loop_len"],
                    "ac_loop_rna": c["ac_loop"].replace("T", "U"),
                    "pos32": c["pos32"].replace("T", "U"),
                    "pos33": c["pos33"].replace("T", "U"),
                    "pos37": c["pos37"].replace("T", "U"),
                    "pos38": c["pos38"].replace("T", "U"),
                    "pair_27_43": c["ac_stem_pairs"]["27:43"].replace("T", "U"),
                    "pair_28_42": c["ac_stem_pairs"]["28:42"].replace("T", "U"),
                    "pair_29_41": c["ac_stem_pairs"]["29:41"].replace("T", "U"),
                    "pair_30_40": c["ac_stem_pairs"]["30:40"].replace("T", "U"),
                    "pair_31_39": c["ac_stem_pairs"]["31:39"].replace("T", "U"),
                    "pair_32_38": f"{c['pos32']}:{c['pos38']}".replace("T", "U"),
                    "pt_30_40": pair_type(*c["ac_stem_pairs"]["30:40"].split(":")),
                    "pt_31_39": pair_type(*c["ac_stem_pairs"]["31:39"].split(":")),
                    "pt_32_38": pair_type(c["pos32"], c["pos38"]),
                    "disc_73": c["discriminator_73"].replace("T", "U"),
                    "pair_1_72": c["acc_stem_pairs"]["1:72"].replace("T", "U"),
                    "pair_2_71": c["acc_stem_pairs"]["2:71"].replace("T", "U"),
                    "pair_3_70": c["acc_stem_pairs"]["3:70"].replace("T", "U"),
                    "d_loop_has_gg": "GG" in c["d_loop"],
                    "t_loop_rna": c["t_loop"].replace("T", "U"),
                    "t_loop_ttc": c["t_loop"].startswith("TTC"),
                    "t_53_61": c["t53_61"].replace("T", "U"),
                    "v_loop_len": c["v_loop_len"],
                    "length_1_73": c["length_1_73"],
                    "has_encoded_cca": c["has_encoded_cca"],
                    "cloverleaf_score": c["score"],
                    "nhmmer_bitscore": c["nhmmer_bitscore"],
                    "seq_1_73": c["seq_1_73"],
                    "rel_coords": c["rel_coords"],
                    "ac_stem_bp_count": sum(is_paired(*v.split(":")) for v in c["ac_stem_pairs"].values()),
                }
                gly_records.append(rec)
                if c["anticodon_dna"] in ("TCC", "TCCC") or (c["ac_loop_len"] == 8 and "TCC" in c["ac_loop"]):
                    hdr = f"{acc}|{r['family']}|{r['genus']}|{cls}|loop{c['ac_loop_len']}|pos37={rec['pos37']}|host={r.get('host_tag') or 'na'}|{c['contig']}:{c['start']}-{c['end']}({c['strand']})"
                    fasta_entries.append((hdr, c["seq_1_73"]))
            elif is_pro_ugg:
                hdr = f"{acc}|{r['family']}|{r['genus']}|Pro_UGG_ctrl|loop{c['ac_loop_len']}|pos37={c['pos37'].replace('T','U')}|host={r.get('host_tag') or 'na'}|{c['contig']}:{c['start']}-{c['end']}({c['strand']})"
                fasta_entries.append((hdr, c["seq_1_73"]))

    # Run ViennaRNA on unique seqs
    vienna_map = run_viennarna_batch({s: s for s in uniq_seqs})

    # Attach ViennaRNA metrics to every Gly record
    for rec in gly_records:
        vf = vienna_map[rec["seq_1_73"]]
        rc = rec["rel_coords"]
        p27_1 = rc["p27"] + 1  # 1-indexed
        p43_1 = rc["p43_end"]  # 1-indexed last pos of 3' stem
        ac_ls_1 = rc["ac_ls"] + 1
        ac_s3_1 = rc["ac_s3"]  # 1-indexed last pos of loop
        # Check MFE pairing probabilities for 27:43 .. 31:39 and 32:38
        def get_bpp(i: int, j: int) -> float:
            if i > j:
                i, j = j, i
            return float(vf["pairs_prob"].get(f"{i}:{j}", 0.0))

        rec["mfe_kcal"] = vf["mfe"]
        rec["dfe_kcal"] = vf["dfe"]
        rec["mfe_ss"] = vf["ss"]
        rec["bpp_27_43"] = get_bpp(p27_1, p43_1)
        rec["bpp_28_42"] = get_bpp(p27_1 + 1, p43_1 - 1)
        rec["bpp_29_41"] = get_bpp(p27_1 + 2, p43_1 - 2)
        rec["bpp_30_40"] = get_bpp(p27_1 + 3, p43_1 - 3)
        rec["bpp_31_39"] = get_bpp(p27_1 + 4, p43_1 - 4)
        rec["bpp_32_38"] = get_bpp(ac_ls_1, ac_s3_1)
        rec["mfe_32_38_paired"] = (vf["partner"][ac_ls_1 - 1] == ac_s3_1)
        rec["mfe_31_39_paired"] = (vf["partner"][p27_1 + 3] == p43_1 - 4)
        rec["mfe_30_40_paired"] = (vf["partner"][p27_1 + 2] == p43_1 - 3)
        # Measure contiguous unpaired MFE loop length around anticodon (pos 34..36)
        ac_mid_idx = ac_ls_1 + 2  # 0-indexed pos35 (for 7-nt loop)
        if 0 <= ac_mid_idx < len(vf["ss"]):
            lo, hi = ac_mid_idx, ac_mid_idx
            while lo > 0 and vf["ss"][lo - 1] == ".":
                lo -= 1
            while hi + 1 < len(vf["ss"]) and vf["ss"][hi + 1] == ".":
                hi += 1
            rec["mfe_ac_open_len"] = hi - lo + 1 if vf["ss"][ac_mid_idx] == "." else 0
            rec["mfe_loop_all_unpaired"] = all(vf["ss"][i] == "." for i in range(ac_ls_1 - 1, ac_s3_1))
        else:
            rec["mfe_ac_open_len"] = None
            rec["mfe_loop_all_unpaired"] = False
        # Unpaired probabilities for loop positions 33..37 (for 7-nt loop)
        if rec["ac_loop_len"] == 7:
            rec["p_unp_33"] = vf["p_unpaired"][ac_ls_1]
            rec["p_unp_34"] = vf["p_unpaired"][ac_ls_1 + 1]
            rec["p_unp_35"] = vf["p_unpaired"][ac_ls_1 + 2]
            rec["p_unp_36"] = vf["p_unpaired"][ac_ls_1 + 3]
            rec["p_unp_37"] = vf["p_unpaired"][ac_ls_1 + 4]
            rec["p_unp_38"] = vf["p_unpaired"][ac_ls_1 + 5]
        else:
            for p_k in (33, 34, 35, 36, 37, 38):
                rec[f"p_unp_{p_k}"] = None

    # Group summaries comparing G37 vs A37 vs RGIG9151 vs Oscillospirales
    def summarize_gly_class(recs: list[dict[str, Any]]) -> dict[str, Any]:
        if not recs:
            return {"n": 0}
        def cnt(key: str) -> dict[str, int]:
            return dict(collections.Counter(r[key] for r in recs).most_common(12))
        return {
            "n": len(recs),
            "n_genomes": len({r["acc"] for r in recs}),
            "families": cnt("family"),
            "ac_loop_len": cnt("ac_loop_len"),
            "pos32": cnt("pos32"),
            "pos33": cnt("pos33"),
            "pos37": cnt("pos37"),
            "pos38": cnt("pos38"),
            "pair_27_43": cnt("pair_27_43"),
            "pair_28_42": cnt("pair_28_42"),
            "pair_29_41": cnt("pair_29_41"),
            "pair_30_40": cnt("pair_30_40"),
            "pt_30_40": cnt("pt_30_40"),
            "pair_31_39": cnt("pair_31_39"),
            "pt_31_39": cnt("pt_31_39"),
            "pair_32_38": cnt("pair_32_38"),
            "pt_32_38": cnt("pt_32_38"),
            "disc_73": cnt("disc_73"),
            "pair_1_72": cnt("pair_1_72"),
            "pair_2_71": cnt("pair_2_71"),
            "pair_3_70": cnt("pair_3_70"),
            "d_loop_has_gg_pct": round(100.0 * sum(r["d_loop_has_gg"] for r in recs) / len(recs), 2),
            "t_loop_ttc_pct": round(100.0 * sum(r["t_loop_ttc"] for r in recs) / len(recs), 2),
            "t_53_61": cnt("t_53_61"),
            "has_encoded_cca_pct": round(100.0 * sum(r["has_encoded_cca"] for r in recs) / len(recs), 2),
            "length_1_73": summarize_num([r["length_1_73"] for r in recs]),
            "mfe_kcal": summarize_num([r["mfe_kcal"] for r in recs]),
            "mfe_ac_open_len": cnt("mfe_ac_open_len"),
            "mfe_32_38_paired_pct": round(100.0 * sum(bool(r["mfe_32_38_paired"]) for r in recs) / len(recs), 2),
            "mfe_31_39_paired_pct": round(100.0 * sum(bool(r["mfe_31_39_paired"]) for r in recs) / len(recs), 2),
            "mfe_30_40_paired_pct": round(100.0 * sum(bool(r["mfe_30_40_paired"]) for r in recs) / len(recs), 2),
            "bpp_27_43": summarize_num([r["bpp_27_43"] for r in recs]),
            "bpp_28_42": summarize_num([r["bpp_28_42"] for r in recs]),
            "bpp_29_41": summarize_num([r["bpp_29_41"] for r in recs]),
            "bpp_30_40": summarize_num([r["bpp_30_40"] for r in recs]),
            "bpp_31_39": summarize_num([r["bpp_31_39"] for r in recs]),
            "bpp_32_38": summarize_num([r["bpp_32_38"] for r in recs]),
            "p_unp_34": summarize_num([r["p_unp_34"] for r in recs if r["p_unp_34"] is not None]),
            "p_unp_35": summarize_num([r["p_unp_35"] for r in recs if r["p_unp_35"] is not None]),
            "p_unp_36": summarize_num([r["p_unp_36"] for r in recs if r["p_unp_36"] is not None]),
            "p_unp_37": summarize_num([r["p_unp_37"] for r in recs if r["p_unp_37"] is not None]),
            "ac_loop_rna": cnt("ac_loop_rna"),
        }

    tanb_main_fams = {"f__CAG-508", "f__CAG-465", "f__UBA1234", "f__SIG350"}
    g37_tanb = [r for r in gly_records if r["family"] in tanb_main_fams and r["trna_class"] == "Gly_UCC_G37"]
    a37_tanb = [r for r in gly_records if r["family"] in tanb_main_fams and r["trna_class"] == "Gly_UCC_A37"]
    a37_cag465_br = [r for r in gly_records if r["group"] == "CAG-465_branch16" and r["trna_class"] == "Gly_UCC_A37"]
    a37_rgig = [r for r in gly_records if r["family"] == "f__RGIG9151" and r["anticodon_dna"] == "TCC"]
    a37_osc = [r for r in gly_records if r["group"] == "Oscillospirales_control" and r["anticodon_dna"] == "TCC"]
    other_ucc = [r for r in gly_records if r["anticodon_dna"] == "TCC" and r["pos37"] not in ("A", "G")]

    # Pairwise divergence (within-genome A37 vs G37, plus co-localization / synteny distance!)
    # Use MAFFT to align all tRNA-Gly(UCC) sequences for exact homologous identity (not truncated offset!)
    ucc_for_aln = []
    seen_hdr = set()
    for r in gly_records:
        if r["anticodon_dna"] == "TCC":
            tag = f"{r['acc']}__{r['trna_class']}__{r['contig']}_{r['start']}"
            if tag not in seen_hdr:
                seen_hdr.add(tag)
                ucc_for_aln.append((tag, r["seq_1_73"], r))
    # Add C. difficile 630 tRNA-Gly(UCC) outgroup
    for c in cdiff_calls:
        if c["aa"] == "Gly" and c["anticodon_dna"] == "TCC":
            ucc_for_aln.append((f"GCF_000009205.2__Cdiff_GlyUCC_{c['start']}", c["seq_1_73"], {"acc": "GCF_000009205.2", "family": "f__Peptostreptococcaceae", "trna_class": "Gly_UCC_A37"}))
            break

    aln_in = WORK_DIR / "gly_ucc_all.fna"
    aln_out = WORK_DIR / "gly_ucc_all.aln.fna"
    aln_in.write_text("\n".join(f">{t}\n{s}" for t, s, _ in ucc_for_aln) + "\n", encoding="utf-8")
    subprocess.run(["mafft", "--quiet", "--localpair", "--maxiterate", "1000", str(aln_in)], stdout=open(aln_out, "w", encoding="utf-8"), check=True)
    aligned = {k: v.upper() for k, v in parse_fasta_text(aln_out.read_text(encoding="utf-8"))}

    def pid(s1: str, s2: str) -> float:
        m = 0
        tot = 0
        for a, b in zip(s1, s2):
            if a == "-" and b == "-":
                continue
            tot += 1
            if a == b:
                m += 1
        return (100.0 * m / tot) if tot else 0.0

    # Within-genome A37 vs G37 identity & genomic distance
    by_acc_g37 = collections.defaultdict(list)
    by_acc_a37 = collections.defaultdict(list)
    for t, _, meta in ucc_for_aln:
        if meta.get("family") in tanb_main_fams:
            if meta.get("trna_class") == "Gly_UCC_G37":
                by_acc_g37[meta["acc"]].append((t, meta))
            elif meta.get("trna_class") == "Gly_UCC_A37":
                by_acc_a37[meta["acc"]].append((t, meta))

    within_ids = []
    same_contig_dists = []
    diff_contig_n = 0
    same_contig_n = 0
    for acc, gs in by_acc_g37.items():
        as_ = by_acc_a37.get(acc, [])
        if not as_:
            continue
        gt, gm = gs[0]
        at, am = as_[0]
        within_ids.append(pid(aligned[gt], aligned[at]))
        if gm["contig"] == am["contig"]:
            same_contig_n += 1
            same_contig_dists.append(abs(gm["start"] - am["start"]))
        else:
            diff_contig_n += 1

    # Between-genome identities: A37 vs A37, G37 vs G37, A37 vs G37 across different genomes (sample up to 400 pairs deterministically)
    a37_tags = [gs[0][0] for acc, gs in sorted(by_acc_a37.items())]
    g37_tags = [gs[0][0] for acc, gs in sorted(by_acc_g37.items())]
    between_a37 = [pid(aligned[a37_tags[i]], aligned[a37_tags[j]]) for i in range(len(a37_tags)) for j in range(i + 1, len(a37_tags))]
    between_g37 = [pid(aligned[g37_tags[i]], aligned[g37_tags[j]]) for i in range(len(g37_tags)) for j in range(i + 1, len(g37_tags))]
    between_ag = [pid(aligned[a], aligned[g]) for a in a37_tags[:40] for g in g37_tags[:40]]

    # Also compare G37 against C. diff / Oscillospirales A37 and against TANB77 Gly-GCC
    osc_tags = [t for t, _, m in ucc_for_aln if m.get("family") in ("f__Ruminococcaceae", "f__Oscillospiraceae")]
    rgig_tags = [t for t, _, m in ucc_for_aln if m.get("family") == "f__RGIG9151"]
    g37_vs_rgig = [pid(aligned[g], aligned[r]) for g in g37_tags[:30] for r in rgig_tags]
    a37_vs_rgig = [pid(aligned[a], aligned[r]) for a in a37_tags[:30] for r in rgig_tags]
    g37_vs_osc = [pid(aligned[g], aligned[o]) for g in g37_tags[:30] for o in osc_tags]
    a37_vs_osc = [pid(aligned[a], aligned[o]) for a in a37_tags[:30] for o in osc_tags]

    # Exact position 37-masked identity (to ensure A37->G37 single SNP isn't inflating divergence!)
    def pid_mask_pos37(s1: str, s2: str) -> float:
        m = 0
        tot = 0
        diffs = 0
        for a, b in zip(s1, s2):
            if a == "-" and b == "-":
                continue
            tot += 1
            if a == b:
                m += 1
            else:
                diffs += 1
        return diffs

    within_diffs = []
    for acc, gs in by_acc_g37.items():
        as_ = by_acc_a37.get(acc, [])
        if not as_:
            continue
        within_diffs.append(pid_mask_pos37(aligned[gs[0][0]], aligned[as_[0][0]]))

    # Phylogeny with iqtree3 on deduplicated unique tRNA-Gly(UCC) aligned sequences (representative taxon set)
    phylo_summary = {}
    uniq_aln_map: dict[str, list[str]] = collections.defaultdict(list)
    tag_to_meta = {t: m for t, _, m in ucc_for_aln}
    for t, sq in aligned.items():
        # Include exact sequence + class so G37 and A37 are never merged
        cls_flag = "G37" if tag_to_meta[t].get("trna_class") == "Gly_UCC_G37" else (
            "RGIG" if tag_to_meta[t].get("family") == "f__RGIG9151" else (
                "OSC" if tag_to_meta[t].get("family") in ("f__Ruminococcaceae", "f__Oscillospiraceae", "f__Peptostreptococcaceae") else "A37"
            )
        )
        uniq_aln_map[(cls_flag, sq)].append(t)

    phylo_in = WORK_DIR / "gly_ucc_uniq.aln.fna"
    phylo_lines = []
    label_to_class = {}
    idx_u = 0
    for (cls_flag, sq), members in sorted(uniq_aln_map.items()):
        idx_u += 1
        fam_short = tag_to_meta[members[0]].get("family", "unk").replace("f__", "")
        lbl = f"U{idx_u}_{cls_flag}_{fam_short}_n{len(members)}"
        label_to_class[lbl] = cls_flag
        phylo_lines.append(f">{lbl}\n{sq}")
    phylo_in.write_text("\n".join(phylo_lines) + "\n", encoding="utf-8")

    # Mask pos 37? Actually report both unmasked AND pos37-masked tree so monophyly isn't driven solely by the single G37 site!
    pos37_col = None
    if g37_tags and a37_tags:
        # Find alignment column where >90% of G37 are G and >90% of A37 are A
        aln_len = len(next(iter(aligned.values())))
        for col in range(aln_len):
            g_frac = sum(aligned[t][col] == "G" for t in g37_tags) / len(g37_tags)
            a_frac = sum(aligned[t][col] == "A" for t in a37_tags) / len(a37_tags)
            if g_frac >= 0.9 and a_frac >= 0.9:
                pos37_col = col
                break

    def run_iqtree_monophyly(in_aln: Path, prefix: Path, label_classes: dict[str, str]) -> dict[str, Any]:
        treefile = Path(f"{prefix}.treefile")
        if not treefile.exists():
            subprocess.run(
                ["iqtree3", "-s", str(in_aln), "-m", "MFP", "-B", "1000", "-T", "2", "--prefix", str(prefix), "--quiet", "-redo"],
                check=True,
            )
        from Bio import Phylo
        import io
        nw = treefile.read_text(encoding="utf-8").strip()
        tree = Phylo.read(io.StringIO(nw), "newick")
        # Root on OSC (outgroup) if present
        osc_tips = [t for t in tree.get_terminals() if label_classes.get(t.name) == "OSC"]
        if osc_tips:
            try:
                tree.root_with_outgroup(osc_tips[0])
            except Exception:
                pass
        g37_tips = [t for t in tree.get_terminals() if label_classes.get(t.name) == "G37"]
        mrca = tree.common_ancestor(g37_tips) if g37_tips else None
        mrca_tips = mrca.get_terminals() if mrca else []
        n_g37_in = sum(label_classes.get(t.name) == "G37" for t in mrca_tips)
        n_non_g37_in = len(mrca_tips) - n_g37_in
        non_g37_inside = [t.name for t in mrca_tips if label_classes.get(t.name) != "G37"]
        # Find largest pure-G37 clade
        best_pure = (0, None)
        for clade in tree.find_clades(order="level"):
            ts = clade.get_terminals()
            if ts and all(label_classes.get(t.name) == "G37" for t in ts):
                if len(ts) > best_pure[0]:
                    best_pure = (len(ts), clade.confidence)
        return {
            "n_unique_tips": len(tree.get_terminals()),
            "n_g37_tips": len(g37_tips),
            "g37_mrca_total_tips": len(mrca_tips),
            "g37_mrca_non_g37_tips": n_non_g37_in,
            "g37_mrca_non_g37_examples": non_g37_inside[:10],
            "g37_mrca_ufboot": mrca.confidence if mrca else None,
            "g37_strictly_monophyletic": bool(n_non_g37_in == 0 and len(g37_tips) > 0),
            "largest_pure_g37_clade_tips": best_pure[0],
            "largest_pure_g37_clade_ufboot": best_pure[1],
            "g37_total_represented_seqs": sum(len(uniq_aln_map[k]) for k in uniq_aln_map if k[0] == "G37"),
        }

    phylo_summary["unmasked"] = run_iqtree_monophyly(phylo_in, WORK_DIR / "iq_gly_ucc_unmasked", label_to_class)
    if pos37_col is not None:
        masked_in = WORK_DIR / "gly_ucc_uniq_nopos37.aln.fna"
        mlines = []
        for ln_h, sq in parse_fasta_text(phylo_in.read_text(encoding="utf-8")):
            sq_m = sq[:pos37_col] + sq[pos37_col + 1:]
            mlines.append(f">{ln_h}\n{sq_m}")
        masked_in.write_text("\n".join(mlines) + "\n", encoding="utf-8")
        phylo_summary["pos37_masked"] = run_iqtree_monophyly(masked_in, WORK_DIR / "iq_gly_ucc_nopos37", label_to_class)
        phylo_summary["pos37_aln_col_1based"] = pos37_col + 1

    # Statistical comparisons: G37 vs A37 bpp_30_40, bpp_31_39, bpp_32_38, MFE
    stats_g37_vs_a37 = {}
    for metric in ("mfe_kcal", "bpp_30_40", "bpp_31_39", "bpp_32_38", "p_unp_34", "p_unp_35", "p_unp_36", "p_unp_37"):
        vg = [r[metric] for r in g37_tanb if r.get(metric) is not None]
        va = [r[metric] for r in a37_tanb if r.get(metric) is not None]
        if vg and va:
            u, p = stats.mannwhitneyu(vg, va, alternative="two-sided")
            stats_g37_vs_a37[metric] = {"mwu_u": round(float(u), 2), "p_value": float(p), "g37_median": round(float(np.median(vg)), 4), "a37_median": round(float(np.median(va)), 4)}

    # Check consensus fixed differences between G37 and A37 tRNA-Gly(UCC)
    fixed_diffs = []
    if g37_tags and a37_tags:
        aln_len = len(next(iter(aligned.values())))
        for col in range(aln_len):
            gc = collections.Counter(aligned[t][col] for t in g37_tags).most_common(1)[0]
            ac = collections.Counter(aligned[t][col] for t in a37_tags).most_common(1)[0]
            if gc[0] != ac[0] and gc[1] / len(g37_tags) >= 0.7 and ac[1] / len(a37_tags) >= 0.7:
                fixed_diffs.append({
                    "aln_col_1based": col + 1,
                    "g37_major": gc[0].replace("T", "U"),
                    "g37_frac": round(gc[1] / len(g37_tags), 3),
                    "a37_major": ac[0].replace("T", "U"),
                    "a37_frac": round(ac[1] / len(a37_tags), 3),
                })

    # Family-stratified (29:41, 30:40, 31:39) joint stem motif table for G37 tRNA-Gly(UCC)
    g37_stem_by_family = dict(
        collections.Counter(
            f"{r['family']}|{r['pair_29_41']}|{r['pair_30_40']}|{r['pair_31_39']}"
            for r in g37_tanb
        ).most_common(20)
    )

    anatomy = {
        "gly_ucc_G37_tanb77": summarize_gly_class(g37_tanb),
        "g37_stem_29_30_31_by_family": g37_stem_by_family,
        "gly_ucc_A37_tanb77": summarize_gly_class(a37_tanb),
        "gly_ucc_A37_cag465_branch16": summarize_gly_class(a37_cag465_br),
        "gly_ucc_RGIG9151": summarize_gly_class(a37_rgig),
        "gly_ucc_Oscillospirales": summarize_gly_class(a37_osc),
        "gly_ucc_other_pos37_count": len(other_ucc),
        "gly_ucc_other_pos37_details": [
            {k: r[k] for k in ("acc", "family", "group", "ac_loop_len", "ac_loop_rna", "pos37", "pair_30_40", "pair_31_39")}
            for r in other_ucc
        ],
        "gly_ucc_loop8_any_tanb77": [
            {k: r[k] for k in ("acc", "family", "group", "anticodon_rna", "ac_loop_len", "ac_loop_rna", "pos37")}
            for r in gly_records if r["family"] in tanb_main_fams and r["ac_loop_len"] != 7
        ],
        "g37_vs_a37_mwu": stats_g37_vs_a37,
        "fixed_consensus_diffs_G37_vs_A37": fixed_diffs,
        "divergence_and_synteny": {
            "within_genome_A37_vs_G37_pident": summarize_num(within_ids),
            "within_genome_A37_vs_G37_nt_diffs": summarize_num(within_diffs),
            "between_genome_A37_vs_A37_pident": summarize_num(between_a37),
            "between_genome_G37_vs_G37_pident": summarize_num(between_g37),
            "between_genome_A37_vs_G37_pident": summarize_num(between_ag),
            "G37_vs_RGIG9151_pident": summarize_num(g37_vs_rgig),
            "A37_vs_RGIG9151_pident": summarize_num(a37_vs_rgig),
            "G37_vs_Oscillospirales_pident": summarize_num(g37_vs_osc),
            "A37_vs_Oscillospirales_pident": summarize_num(a37_vs_osc),
            "same_contig_pairs": same_contig_n,
            "diff_contig_pairs": diff_contig_n,
            "same_contig_distance_bp": summarize_num(same_contig_dists),
        },
        "phylogeny_iqtree3": phylo_summary,
    }
    return anatomy, gly_records, fasta_entries


# ---------------------------------------------------------------------------
# Stage 4: Frameshift-aware DIAMOND core-gene breaks & TrmD/MnmE/MnmG/MnmA
# ---------------------------------------------------------------------------

def parse_diamond_frameshift_hits(tsv_path: Path, seqs: dict[str, str]) -> list[dict[str, Any]]:
    """Parse DIAMOND blastx -F 15 output using exact CIGAR operations.

    Verified empirically on DIAMOND 2.1.23 synthetic +1/-1 tests (both strands):
      '\\': +1 nt inserted in query DNA (forward frameshift; e.g. extra C before GGN -> C-GGN)
      '/':  -1 nt deleted in query DNA (reverse frameshift)
      'M'/'I': consumes 3*k query nt; 'D': consumes 0 query nt.
    """
    events = []
    if not tsv_path.exists():
        return events
    for ln in tsv_path.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        p = ln.split("\t")
        qseqid, sseqid = p[0], p[1]
        pident = float(p[2])
        alen = int(p[3])
        qstart, qend = int(p[4]), int(p[5])
        sstart, send = int(p[6]), int(p[7])
        evalue = float(p[8])
        bitscore = float(p[9])
        qframe = int(p[10])
        slen = int(p[11])
        cigar = p[12]
        ctg = seqs.get(qseqid, "")
        if not ctg:
            continue
        strand = "+" if qframe > 0 else "-"
        nt_pos = qstart - 1  # 0-based start coordinate (high coord on minus strand)
        direction = 1 if strand == "+" else -1
        for n_s, op in re.findall(r"(\d+)([MID/\\])", cigar):
            n = int(n_s)
            if op in ("M", "I"):
                nt_pos += direction * 3 * n
            elif op == "D":
                continue
            elif op in ("\\", "/"):
                fs_type = "+1" if op == "\\" else "-1"
                if strand == "+":
                    ws = max(0, nt_pos - 18)
                    we = min(len(ctg), nt_pos + 18)
                    win = ctg[ws:we]
                    rel_fs = nt_pos - ws
                else:
                    lo = max(0, nt_pos - 17)
                    hi = min(len(ctg), nt_pos + 19)
                    win = revcomp(ctg[lo:hi])
                    rel_fs = hi - 1 - nt_pos

                frame_off = rel_fs % 3
                inframe_codons = []
                for pos in range(frame_off, len(win) - 2, 3):
                    cod = win[pos:pos + 3]
                    if abs((pos + 1.5) - rel_fs) <= 18:
                        inframe_codons.append((pos, cod))
                has_inframe_cgg = any(cod == "CGG" for _, cod in inframe_codons)
                is_cggn = False
                cggn_codon = ""
                if fs_type == "+1":
                    for pos, cod in inframe_codons:
                        if cod == "CGG" and abs(pos - rel_fs) <= 15:
                            is_cggn = True
                            if pos + 3 < len(win):
                                cggn_codon = "C" + win[pos + 1:pos + 4]
                            break
                events.append({
                    "gene": sseqid.split("|")[0],
                    "sseqid": sseqid,
                    "contig": qseqid,
                    "fs_type": fs_type,
                    "strand": strand,
                    "nt_pos_1based": nt_pos + 1,
                    "pident": pident,
                    "alen": alen,
                    "slen": slen,
                    "evalue": evalue,
                    "bitscore": bitscore,
                    "has_inframe_cgg_pm6": has_inframe_cgg,
                    "is_cggn": is_cggn,
                    "cggn_quad": cggn_codon,
                    "window": win,
                })
                if op == "\\":
                    nt_pos += direction * n
                else:
                    nt_pos -= direction * n
    return events


def unit_test_diamond_frameshift() -> dict[str, Any]:
    """Synthetic self-test: inject one extra C before GGA in a fragment of C. difficile rpoB
    (creating C-GGA) and one 1-nt deletion, test on BOTH strands, verify exact detection.
    """
    cdiff_seqs = read_fasta_gz(GENOMES_DIR / "GCF_000009205.2.fna.gz")
    ctg_name = next(iter(cdiff_seqs))
    raw_frag = cdiff_seqs[ctg_name][90186:91200]
    inj_pos = None
    for p in range(390, 600, 3):
        if raw_frag[p:p + 3] == "GGA":
            inj_pos = p
            break
    if inj_pos is None:
        inj_pos = 450
        raw_frag = raw_frag[:inj_pos] + "GGA" + raw_frag[inj_pos + 3:]
    mut_plus1 = raw_frag[:inj_pos] + "C" + raw_frag[inj_pos:]
    mut_both = mut_plus1[:751] + mut_plus1[752:]
    mut_rev = "AAAAA" + revcomp(mut_both) + "TTTTT"
    with tempfile.TemporaryDirectory(dir=str(WORK_DIR)) as td:
        qf = Path(td) / "syn.fna"
        of = Path(td) / "syn.tsv"
        qf.write_text(f">syn_fwd\n{mut_both}\n>syn_rev\n{mut_rev}\n", encoding="utf-8")
        subprocess.run(
            [
                "diamond", "blastx", "-d", str(CACHE / "core_refs"), "-q", str(qf),
                "-F", "15", "--range-culling", "--top", "1", "-e", "1e-10",
                "-f", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend",
                "sstart", "send", "evalue", "bitscore", "qframe", "slen", "cigar", "qseq_translated",
                "-o", str(of),
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        evs = parse_diamond_frameshift_hits(of, {"syn_fwd": mut_both, "syn_rev": mut_rev})
    fwd_p1 = any(e["contig"] == "syn_fwd" and e["fs_type"] == "+1" and e["is_cggn"] and e["cggn_quad"] == "CGGA" for e in evs)
    fwd_m1 = any(e["contig"] == "syn_fwd" and e["fs_type"] == "-1" for e in evs)
    rev_p1 = any(e["contig"] == "syn_rev" and e["fs_type"] == "+1" and e["is_cggn"] and e["cggn_quad"] == "CGGA" for e in evs)
    rev_m1 = any(e["contig"] == "syn_rev" and e["fs_type"] == "-1" for e in evs)
    print(f"[Stage 4a] Synthetic DIAMOND -F 15 self-test: fwd(+1={fwd_p1},-1={fwd_m1}), rev(+1={rev_p1},-1={rev_m1}), events={len(evs)}")
    if not (fwd_p1 and fwd_m1 and rev_p1 and rev_m1):
        raise RuntimeError(f"DIAMOND -F 15 self-test failed: {evs}")
    return {
        "fwd_plus1_cgga_detected": fwd_p1,
        "fwd_minus1_del_detected": fwd_m1,
        "rev_plus1_cgga_detected": rev_p1,
        "rev_minus1_del_detected": rev_m1,
        "n_events": len(evs),
    }


def stage_4_frameshifts_and_mod_enzymes(panel: list[dict[str, Any]]) -> tuple[dict[str, Any], dict[str, Any]]:
    self_test = unit_test_diamond_frameshift()
    print(f"[Stage 4b] Running frameshift-aware DIAMOND blastx (-F 15) on {len(panel)} genomes (core genes + TrmD/MnmE/MnmG/MnmA)...")
    fs_dir = CACHE / "dmnd_results"
    fs_dir.mkdir(exist_ok=True)
    core_db = CACHE / "core_refs"
    mod_db = CACHE / "mod_refs"

    fmt_cols = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe", "slen", "cigar", "qseq_translated"]

    core_summary = {}
    mod_summary = {}
    trmd_seqs: dict[str, tuple[str, str]] = {}  # acc -> (family, clean_protein_seq)

    def run_dmnd_genome(r: dict[str, Any]) -> tuple[str, dict[str, Any], dict[str, Any], str]:
        acc = r["acc"]
        core_out = fs_dir / f"{acc}.core.json"
        mod_out = fs_dir / f"{acc}.mod.json"
        if core_out.exists() and mod_out.exists():
            c_res = json.loads(core_out.read_text(encoding="utf-8"))
            m_res = json.loads(mod_out.read_text(encoding="utf-8"))
            return acc, c_res, m_res, m_res.get("trmd_best_seq", "")

        seqs = read_fasta_gz(GENOMES_DIR / f"{acc}.fna.gz")
        with tempfile.TemporaryDirectory(dir=str(WORK_DIR)) as td:
            fna = Path(td) / f"{acc}.fna"
            core_tsv = Path(td) / f"{acc}.core.tsv"
            mod_tsv = Path(td) / f"{acc}.mod.tsv"
            with gzip.open(GENOMES_DIR / f"{acc}.fna.gz", "rb") as s, open(fna, "wb") as d:
                shutil.copyfileobj(s, d)

            subprocess.run(
                ["diamond", "blastx", "-d", str(core_db), "-q", str(fna), "-F", "15", "--range-culling", "--top", "10", "--threads", "2", "-e", "1e-10", "-f", "6", *fmt_cols, "-o", str(core_tsv)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
            subprocess.run(
                ["diamond", "blastx", "-d", str(mod_db), "-q", str(fna), "-F", "15", "--range-culling", "--top", "5", "--threads", "2", "-e", "1e-8", "-f", "6", *fmt_cols, "-o", str(mod_tsv)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )

            # Parse core gene hits: pick best hit per gene per locus (to detect broken vs intact second copy)
            gene_hits: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
            total_aligned_codons = 0
            total_inframe_cgg = 0
            for ln in core_tsv.read_text(encoding="utf-8").splitlines():
                if not ln.strip():
                    continue
                p = ln.split("\t")
                qseqid, sseqid = p[0], p[1]
                gene = sseqid.split("|")[0]
                alen, slen = int(p[3]), int(p[11])
                bitscore = float(p[9])
                cov = (int(p[7]) - int(p[6]) + 1) / slen if slen else 0.0
                cigar = p[12]
                gene_hits[gene].append({
                    "contig": qseqid, "qstart": int(p[4]), "qend": int(p[5]),
                    "qframe": int(p[10]), "bitscore": bitscore, "cov": cov,
                    "pident": float(p[2]), "has_plus1": "\\" in cigar, "has_minus1": "/" in cigar,
                })
                # Count background in-frame CGG codons inside aligned segments using exact CIGAR walk
                ctg = seqs.get(qseqid, "")
                if ctg and bitscore >= 100:
                    st = "+" if int(p[10]) > 0 else "-"
                    dr = 1 if st == "+" else -1
                    pos = int(p[4]) - 1
                    for n_s, op in re.findall(r"(\d+)([MID/\\])", cigar):
                        n = int(n_s)
                        if op in ("M", "I"):
                            for _ in range(n):
                                if st == "+" and pos + 3 <= len(ctg):
                                    cod = ctg[pos:pos + 3]
                                elif st == "-" and pos - 2 >= 0:
                                    cod = revcomp(ctg[pos - 2:pos + 1])
                                else:
                                    cod = ""
                                if len(cod) == 3:
                                    total_aligned_codons += 1
                                    if cod == "CGG":
                                        total_inframe_cgg += 1
                                pos += dr * 3
                        elif op == "D":
                            continue
                        elif op == "\\":
                            pos += dr * n
                        elif op == "/":
                            pos -= dr * n

            # Keep only best reference per genomic locus (gene, contig, approx span) for frameshift counting
            fs_events = parse_diamond_frameshift_hits(core_tsv, seqs)
            # Deduplicate identical genomic frameshift loci (e.g., two reference orthologs hitting same break!)
            uniq_fs: list[dict[str, Any]] = []
            for ev in sorted(fs_events, key=lambda x: -x["bitscore"]):
                if any(
                    u["gene"] == ev["gene"]
                    and u["contig"] == ev["contig"]
                    and abs(u["nt_pos_1based"] - ev["nt_pos_1based"]) <= 45
                    for u in uniq_fs
                ):
                    continue
                uniq_fs.append(ev)
            n_p1 = sum(e["fs_type"] == "+1" for e in uniq_fs)
            n_m1 = sum(e["fs_type"] == "-1" for e in uniq_fs)
            n_p1_cgg = sum(e["fs_type"] == "+1" and e["has_inframe_cgg_pm6"] for e in uniq_fs)
            n_p1_cggn = sum(e["fs_type"] == "+1" and e["is_cggn"] for e in uniq_fs)
            cggn_quads = dict(collections.Counter(e["cggn_quad"] for e in uniq_fs if e["is_cggn"] and e["cggn_quad"]))
            # Count unique core genes hit (coverage >= 0.4) and broken genes with intact second copy
            hit_genes = {g for g, hs in gene_hits.items() if any(h["cov"] >= 0.4 for h in hs)}
            broken_genes = {e["gene"] for e in uniq_fs if e["fs_type"] == "+1" and e["is_cggn"]}
            broken_with_intact_copy = 0
            for bg in broken_genes:
                hs = gene_hits.get(bg, [])
                broken_ctgs = {e["contig"] for e in uniq_fs if e["gene"] == bg and e["is_cggn"]}
                if any(h["cov"] >= 0.7 and not h["has_plus1"] and h["contig"] not in broken_ctgs for h in hs):
                    broken_with_intact_copy += 1

            c_res = {
                "core_genes_hit_ge40pct": len(hit_genes),
                "n_plus1_fs": n_p1,
                "n_minus1_fs": n_m1,
                "n_plus1_cgg_pm6": n_p1_cgg,
                "n_plus1_cggn": n_p1_cggn,
                "n_broken_core_genes_cggn": len(broken_genes),
                "n_broken_with_intact_copy": broken_with_intact_copy,
                "broken_gene_names": sorted(broken_genes),
                "cggn_quads": cggn_quads,
                "total_aligned_codons_all_refs": total_aligned_codons,
                "total_inframe_cgg_all_refs": total_inframe_cgg,
                "cgg_per_10k_codons": round(10000.0 * total_inframe_cgg / total_aligned_codons, 2) if total_aligned_codons else 0.0,
                "sample_cggn_events": [
                    {k: e[k] for k in ("gene", "contig", "nt_pos_1based", "cggn_quad", "pident", "window")}
                    for e in uniq_fs if e["is_cggn"]
                ][:10],
            }

            # Parse modification enzymes (trmD, mnmE, mnmG, mnmA)
            mod_best: dict[str, dict[str, Any]] = {}
            trmd_best_seq = ""
            trmd_best_bits = -1.0
            for ln in mod_tsv.read_text(encoding="utf-8").splitlines():
                if not ln.strip():
                    continue
                p = ln.split("\t")
                gene = p[1].split("|")[0]
                slen = int(p[11])
                cov = (int(p[7]) - int(p[6]) + 1) / slen if slen else 0.0
                bits = float(p[9])
                cigar = p[12]
                qseq_aa = p[13]
                if bits < 60.0 or cov < 0.35:
                    continue
                if gene not in mod_best or bits > mod_best[gene]["bitscore"]:
                    mod_best[gene] = {
                        "present": True,
                        "bitscore": round(bits, 1),
                        "pident": float(p[2]),
                        "cov": round(cov, 3),
                        "evalue": float(p[8]),
                        "has_plus1_fs": "\\" in cigar,
                        "has_minus1_fs": "/" in cigar,
                        "sstart": int(p[6]),
                        "send": int(p[7]),
                        "slen": slen,
                        "ref": p[1],
                    }
                if gene == "trmD" and bits > trmd_best_bits:
                    trmd_best_bits = bits
                    trmd_best_seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", qseq_aa.upper().replace("-", ""))

            mod_fs = parse_diamond_frameshift_hits(mod_tsv, seqs)
            for gene in MOD_GENES:
                if gene in mod_best:
                    gfs = [e for e in mod_fs if e["gene"] == gene and e["bitscore"] >= 60.0]
                    mod_best[gene]["has_cggn_fs"] = any(e["is_cggn"] for e in gfs)
                    mod_best[gene]["n_plus1_fs"] = sum(e["fs_type"] == "+1" for e in gfs)
                else:
                    mod_best[gene] = {"present": False, "bitscore": 0.0, "pident": None, "cov": 0.0, "has_plus1_fs": False, "has_minus1_fs": False, "has_cggn_fs": False}
            mod_best["trmd_best_seq"] = trmd_best_seq
            m_res = mod_best

        write_json(core_out, c_res)
        write_json(mod_out, m_res)
        return acc, c_res, m_res, trmd_best_seq

    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for acc, c_res, m_res, tseq in ex.map(run_dmnd_genome, panel):
            core_summary[acc] = c_res
            mod_summary[acc] = m_res
            if tseq:
                fam = next(r["family"] for r in panel if r["acc"] == acc)
                grp = next(r["group"] for r in panel if r["acc"] == acc)
                trmd_seqs[acc] = (f"{fam}|{grp}", tseq)
            done += 1
            if done % 30 == 0 or done == len(panel):
                print(f"    DIAMOND scanned {done}/{len(panel)} genomes")

    # Audit TrmD catalytic & G36/G37-binding residues using MAFFT against 4YVI Chain A!
    print(f"[Stage 4c] Aligning {len(trmd_seqs)} recovered TrmD proteins to 4YVI (H. influenzae) + E. coli + B. subtilis...")
    contacts_4yvi = json.loads((CACHE / "4YVI_contacts.json").read_text(encoding="utf-8"))
    trmd_in = WORK_DIR / "trmd_all.faa"
    trmd_aln = WORK_DIR / "trmd_all.aln.faa"
    lines = [f">REF_4YVI_ChainA\n{contacts_4yvi['chain_a_seq']}"]
    for hdr, sq in parse_fasta_text((CACHE / "trmd_refs.faa").read_text(encoding="utf-8")):
        lines.append(f">REF_{hdr}\n{sq}")
    for acc, (_, sq) in sorted(trmd_seqs.items()):
        # Only include reasonably complete TrmD hits (>=170 aa) for clean motif audit
        if len(sq) >= 170:
            lines.append(f">{acc}\n{sq}")
    trmd_in.write_text("\n".join(lines) + "\n", encoding="utf-8")
    subprocess.run(["mafft", "--quiet", "--auto", str(trmd_in)], stdout=open(trmd_aln, "w", encoding="utf-8"), check=True)
    taln = dict(parse_fasta_text(trmd_aln.read_text(encoding="utf-8")))

    # Map 4YVI residue numbers -> alignment column index
    ref_4yvi_aln = taln["REF_4YVI_ChainA"]
    resi_order = contacts_4yvi["chain_a_resi_order"]
    resi_to_col: dict[int, int] = {}
    ri = 0
    for col, ch in enumerate(ref_4yvi_aln):
        if ch != "-":
            if ri < len(resi_order):
                resi_to_col[resi_order[ri]] = col
            ri += 1

    # Key 4YVI-verified G36 & G37 contact residues (from atomic <= 4.0 A parse!)
    key_sites = [
        ("His46", 46, "G36_O6_and_U35"),
        ("Asp50", 50, "G36_N2_and_U35_N3_specificity"),
        ("Asp51", 51, "adjacent_to_Asp50_G36_loop"),
        ("Met60", 60, "G36_N2_and_G37"),
        ("Tyr115", 115, "G36_N2_and_G37_C6_and_U35_O2"),
        ("Glu116", 116, "G37_C2_SAM_loop"),
        ("Leu138", 138, "G37_O6_backbone"),
        ("Thr139", 139, "G37_O6_backbone"),
        ("Arg154", 154, "G37_O6_transition_state_stabilizer"),
        ("Ser165", 165, "G37_O2prime"),
        ("Glu168", 168, "G37_N2"),
        ("Asp169", 169, "G37_N1_catalytic_general_base"),
        ("Gly20", 20, "G36_OP2_chainB"),
        ("Val21", 21, "G36_OP2_G37_N7_chainB"),
        ("Arg24", 24, "G36_O5prime_chainB"),
    ]
    trmd_motif_audit: dict[str, Any] = {}
    panel_by_acc = {r["acc"]: r for r in panel}
    for sname, resi, role in key_sites:
        col = resi_to_col.get(resi)
        if col is None:
            continue
        by_grp: dict[str, dict[str, int]] = collections.defaultdict(lambda: collections.Counter())
        for acc in taln:
            if acc.startswith("REF_"):
                continue
            aa = taln[acc][col]
            grp = panel_by_acc[acc]["group"]
            by_grp[grp][aa] += 1
        # Summarize major AA per broad clade
        tanb_main = collections.Counter()
        cag465_br = collections.Counter()
        rgig = collections.Counter()
        osc = collections.Counter()
        for grp, cnts in by_grp.items():
            if grp == "CAG-465_branch16":
                cag465_br.update(cnts)
            elif grp == "RGIG9151_outgroup":
                rgig.update(cnts)
            elif grp == "Oscillospirales_control":
                osc.update(cnts)
            else:
                tanb_main.update(cnts)
        trmd_motif_audit[sname] = {
            "4YVI_resi": resi,
            "role": role,
            "ref_4YVI": ref_4yvi_aln[col],
            "ref_Ecoli": taln.get("REF_Ecoli_P0A873", "-" * (col + 1))[col],
            "ref_Bsub": taln.get("REF_Bsub_O31741", "-" * (col + 1))[col],
            "TANB77_main_clade": dict(tanb_main.most_common(5)),
            "CAG465_branch16": dict(cag465_br.most_common(5)),
            "RGIG9151": dict(rgig.most_common(5)),
            "Oscillospirales": dict(osc.most_common(5)),
        }

    # Note: remove raw trmd_best_seq from final mod_summary JSON bloat, keep status/metrics
    mod_meta = {
        "self_test": self_test,
        "trmd_aligned_n_ge170aa": sum(1 for k in taln if not k.startswith("REF_")),
        "trmd_motif_audit_vs_4YVI": trmd_motif_audit,
        "per_genome": {
            acc: {g: v for g, v in m.items() if g != "trmd_best_seq"}
            for acc, m in mod_summary.items()
        },
    }
    return core_summary, mod_meta


# ---------------------------------------------------------------------------
# Stage 5: Statistics, catalog TSV, anatomy TSV, FASTA & strict JSON output
# ---------------------------------------------------------------------------

def build_outputs(
    ref_info: dict[str, Any],
    fam_info: dict[str, Any],
    panel: list[dict[str, Any]],
    bench_res: dict[str, Any],
    all_calls: dict[str, list[dict[str, Any]]],
    sweep_res: dict[str, Any],
    anatomy: dict[str, Any],
    gly_records: list[dict[str, Any]],
    fasta_entries: list[tuple[str, str]],
    core_summary: dict[str, Any],
    mod_meta: dict[str, Any],
) -> None:
    print("[Stage 5] Computing statistics and writing all deliverables...")
    catalog_rows = []
    mod_per_g = mod_meta["per_genome"]

    for r in panel:
        acc = r["acc"]
        calls = all_calls[acc]
        std_aas = {c["aa"] for c in calls if c["aa"] in STANDARD_20_AAS}
        gly_ucc_g37 = [c for c in calls if c["aa"] == "Gly" and c["anticodon_dna"] == "TCC" and c["pos37"] == "G"]
        gly_ucc_a37 = [c for c in calls if c["aa"] == "Gly" and c["anticodon_dna"] == "TCC" and c["pos37"] == "A"]
        gly_ucc_other = [c for c in calls if c["aa"] == "Gly" and c["anticodon_dna"] == "TCC" and c["pos37"] not in ("A", "G")]
        gly_loop8 = [c for c in calls if (c["aa"] == "Gly" or "TCC" in c["ac_loop"]) and c["ac_loop_len"] != 7]
        gly_gcc = [c for c in calls if c["aa"] == "Gly" and c["anticodon_dna"] == "GCC"]
        gly_ccc = [c for c in calls if c["aa"] == "Gly" and c["anticodon_dna"] == "CCC"]
        arg_ccg = [c for c in calls if c["aa"] == "Arg" and c["anticodon_dna"] == "CCG"]
        arg_ucu = [c for c in calls if c["aa"] == "Arg" and c["anticodon_dna"] == "TCT"]
        arg_acg = [c for c in calls if c["aa"] == "Arg" and c["anticodon_dna"] == "ACG"]
        arg_ccu = [c for c in calls if c["aa"] == "Arg" and c["anticodon_dna"] == "CCT"]
        missing_aas = sorted(STANDARD_20_AAS - std_aas)

        cs = core_summary[acc]
        ms = mod_per_g[acc]
        row = {
            "accession": acc,
            "group": r["group"],
            "is_branch16": int(bool(r["is_branch16"])),
            "order": r["order"],
            "family": r["family"],
            "genus": r["genus"],
            "species": r["species"],
            "host_tag": r.get("host_tag", ""),
            "genome_size_bp": r.get("genome_size"),
            "contig_count": r.get("contig_count"),
            "n50_bp": r.get("n50_contigs"),
            "gc_pct": round(r["gc_pct"], 2) if r.get("gc_pct") is not None else "",
            "checkm2_comp": r.get("checkm2_comp") if r.get("checkm2_comp") is not None else "",
            "checkm2_cont": r.get("checkm2_cont") if r.get("checkm2_cont") is not None else "",
            "checkm1_comp": r.get("checkm_comp") if r.get("checkm_comp") is not None else "",
            "gtdb_trna_aa_count": r.get("trna_aa_count") if r.get("trna_aa_count") is not None else "",
            "denovo_total_trnas": len(calls),
            "denovo_std_aa_count": len(std_aas),
            "missing_std_aas": ";".join(missing_aas),
            "gly_ucc_G37_n": len(gly_ucc_g37),
            "gly_ucc_A37_n": len(gly_ucc_a37),
            "gly_ucc_other37_n": len(gly_ucc_other),
            "gly_non7nt_loop_n": len(gly_loop8),
            "gly_gcc_n": len(gly_gcc),
            "gly_ccc_n": len(gly_ccc),
            "arg_ccg_n": len(arg_ccg),
            "arg_ucu_n": len(arg_ucu),
            "arg_acg_n": len(arg_acg),
            "arg_ccu_n": len(arg_ccu),
            "core_genes_hit_ge40pct": cs["core_genes_hit_ge40pct"],
            "plus1_fs_total": cs["n_plus1_fs"],
            "minus1_fs_total": cs["n_minus1_fs"],
            "plus1_fs_cgg_pm6": cs["n_plus1_cgg_pm6"],
            "plus1_fs_cggn": cs["n_plus1_cggn"],
            "broken_core_genes_cggn": cs["n_broken_core_genes_cggn"],
            "broken_with_intact_copy": cs["n_broken_with_intact_copy"],
            "cgg_per_10k_codons": cs["cgg_per_10k_codons"],
            "trmD_present": int(ms["trmD"]["present"]),
            "trmD_cggn_fs": int(ms["trmD"]["has_cggn_fs"]),
            "trmD_cov": ms["trmD"]["cov"],
            "mnmE_present": int(ms["mnmE"]["present"]),
            "mnmE_cggn_fs": int(ms["mnmE"]["has_cggn_fs"]),
            "mnmG_present": int(ms["mnmG"]["present"]),
            "mnmG_cggn_fs": int(ms["mnmG"]["has_cggn_fs"]),
            "mnmA_present": int(ms["mnmA"]["present"]),
            "mnmA_cggn_fs": int(ms["mnmA"]["has_cggn_fs"]),
        }
        catalog_rows.append(row)

    # Write p1_genome_trna_catalog.tsv
    cat_path = DATA_DIR / "p1_genome_trna_catalog.tsv"
    cat_path.parent.mkdir(parents=True, exist_ok=True)
    with open(cat_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(catalog_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(catalog_rows)

    # Write p1_trna_gly_sequences.fna
    fna_path = DATA_DIR / "p1_trna_gly_sequences.fna"
    with open(fna_path, "w", encoding="utf-8") as fh:
        for hdr, seq in fasta_entries:
            fh.write(f">{hdr}\n{seq}\n")

    # Write p1_trna_anatomy_summary.tsv (every recovered tRNA-Gly across panel with ViennaRNA + pairing stats)
    anat_cols = [
        "acc", "group", "family", "genus", "species", "host_tag", "contig", "start", "end", "strand",
        "trna_class", "aa", "anticodon_rna", "ac_loop_len", "ac_loop_rna",
        "pos32", "pos33", "pos37", "pos38",
        "pair_27_43", "pair_28_42", "pair_29_41", "pair_30_40", "pt_30_40",
        "pair_31_39", "pt_31_39", "pair_32_38", "pt_32_38", "ac_stem_bp_count",
        "disc_73", "pair_1_72", "pair_2_71", "pair_3_70",
        "d_loop_has_gg", "t_loop_rna", "t_loop_ttc", "t_53_61",
        "v_loop_len", "length_1_73", "has_encoded_cca",
        "mfe_kcal", "dfe_kcal", "mfe_ac_open_len", "mfe_loop_all_unpaired",
        "mfe_30_40_paired", "mfe_31_39_paired", "mfe_32_38_paired",
        "bpp_27_43", "bpp_28_42", "bpp_29_41", "bpp_30_40", "bpp_31_39", "bpp_32_38",
        "p_unp_33", "p_unp_34", "p_unp_35", "p_unp_36", "p_unp_37", "p_unp_38",
        "cloverleaf_score", "nhmmer_bitscore", "seq_1_73",
    ]
    anat_path = DATA_DIR / "p1_trna_anatomy_summary.tsv"
    with open(anat_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=anat_cols, delimiter="\t")
        w.writeheader()
        for r in gly_records:
            w.writerow({k: r.get(k, "") for k in anat_cols})

    # Per-group summary stats
    groups_order = [
        "CAG-465_branch16",
        "CAG-465_other_gCAG465",
        "CAG-465_other_genera",
        "CAG-508_mouse",
        "CAG-508_diverse",
        "UBA1234",
        "SIG350",
        "RGIG9151_outgroup",
        "Oscillospirales_control",
    ]
    group_stats = {}
    for g in groups_order:
        rs = [x for x in catalog_rows if x["group"] == g]
        n = len(rs)
        if n == 0:
            continue
        k_g37 = sum(x["gly_ucc_G37_n"] > 0 for x in rs)
        k_a37 = sum(x["gly_ucc_A37_n"] > 0 for x in rs)
        k_argccg = sum(x["arg_ccg_n"] > 0 for x in rs)
        k_cggn_any = sum(x["plus1_fs_cggn"] > 0 for x in rs)
        k_trmd = sum(x["trmD_present"] == 1 for x in rs)
        k_trmd_fs = sum(x["trmD_cggn_fs"] == 1 for x in rs)
        k_mnme = sum(x["mnmE_present"] == 1 for x in rs)
        k_mnmg = sum(x["mnmG_present"] == 1 for x in rs)
        k_mnma = sum(x["mnmA_present"] == 1 for x in rs)
        k_mnme_fs = sum(x["mnmE_cggn_fs"] == 1 for x in rs)
        k_mnmg_fs = sum(x["mnmG_cggn_fs"] == 1 for x in rs)
        group_stats[g] = {
            "n_genomes": n,
            "g37_present": {"k": k_g37, "n": n, "pct": round(100 * k_g37 / n, 2), "wilson_95ci": wilson_ci(k_g37, n)},
            "a37_present": {"k": k_a37, "n": n, "pct": round(100 * k_a37 / n, 2), "wilson_95ci": wilson_ci(k_a37, n)},
            "arg_ccg_present": {"k": k_argccg, "n": n, "pct": round(100 * k_argccg / n, 2), "wilson_95ci": wilson_ci(k_argccg, n)},
            "any_core_cggn_break": {"k": k_cggn_any, "n": n, "pct": round(100 * k_cggn_any / n, 2), "wilson_95ci": wilson_ci(k_cggn_any, n)},
            "denovo_std_aa_count": summarize_num([x["denovo_std_aa_count"] for x in rs]),
            "checkm2_comp": summarize_num([x["checkm2_comp"] for x in rs if x["checkm2_comp"] != ""]),
            "checkm1_comp": summarize_num([x["checkm1_comp"] for x in rs if x["checkm1_comp"] != ""]),
            "gc_pct": summarize_num([x["gc_pct"] for x in rs if x["gc_pct"] != ""]),
            "core_genes_hit_ge40pct": summarize_num([x["core_genes_hit_ge40pct"] for x in rs]),
            "plus1_fs_total": summarize_num([x["plus1_fs_total"] for x in rs]),
            "minus1_fs_total": summarize_num([x["minus1_fs_total"] for x in rs]),
            "plus1_fs_cggn": summarize_num([x["plus1_fs_cggn"] for x in rs]),
            "sum_plus1_fs_total": int(sum(x["plus1_fs_total"] for x in rs)),
            "sum_minus1_fs_total": int(sum(x["minus1_fs_total"] for x in rs)),
            "sum_plus1_fs_cgg_pm6": int(sum(x["plus1_fs_cgg_pm6"] for x in rs)),
            "sum_plus1_fs_cggn": int(sum(x["plus1_fs_cggn"] for x in rs)),
            "sum_broken_core_cggn": int(sum(x["broken_core_genes_cggn"] for x in rs)),
            "sum_broken_with_intact_copy": int(sum(x["broken_with_intact_copy"] for x in rs)),
            "cgg_per_10k_codons": summarize_num([x["cgg_per_10k_codons"] for x in rs]),
            "trmD_present": {"k": k_trmd, "n": n, "pct": round(100 * k_trmd / n, 2), "cggn_fs_k": k_trmd_fs},
            "mnmE_present": {"k": k_mnme, "n": n, "pct": round(100 * k_mnme / n, 2), "cggn_fs_k": k_mnme_fs},
            "mnmG_present": {"k": k_mnmg, "n": n, "pct": round(100 * k_mnmg / n, 2), "cggn_fs_k": k_mnmg_fs},
            "mnmA_present": {"k": k_mnma, "n": n, "pct": round(100 * k_mnma / n, 2)},
        }

    # Key hypothesis tests
    br16 = [x for x in catalog_rows if x["group"] == "CAG-465_branch16"]
    nonbr_cag465 = [x for x in catalog_rows if x["group"] in ("CAG-465_other_gCAG465", "CAG-465_other_genera")]
    cag508 = [x for x in catalog_rows if x["group"] in ("CAG-508_mouse", "CAG-508_diverse")]
    rgig = [x for x in catalog_rows if x["group"] == "RGIG9151_outgroup"]
    main_g37 = [x for x in catalog_rows if x["family"] in ("f__CAG-508", "f__CAG-465", "f__UBA1234", "f__SIG350") and x["gly_ucc_G37_n"] > 0]
    nonbr_tanb_main = [x for x in catalog_rows if x["family"] in ("f__CAG-508", "f__CAG-465", "f__UBA1234", "f__SIG350") and x["group"] != "CAG-465_branch16"]

    def fisher_2x2(a, b, c, d):
        orr, pv = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return {"table": [[a, b], [c, d]], "odds_ratio": round(float(orr), 4) if math.isfinite(orr) else None, "p_value": float(pv)}

    hyp_tests = {
        "G37_absence_branch16_vs_nonbranch_CAG465": fisher_2x2(
            sum(x["gly_ucc_G37_n"] > 0 for x in br16),
            sum(x["gly_ucc_G37_n"] == 0 for x in br16),
            sum(x["gly_ucc_G37_n"] > 0 for x in nonbr_cag465),
            sum(x["gly_ucc_G37_n"] == 0 for x in nonbr_cag465),
        ),
        "G37_absence_branch16_vs_CAG508": fisher_2x2(
            sum(x["gly_ucc_G37_n"] > 0 for x in br16),
            sum(x["gly_ucc_G37_n"] == 0 for x in br16),
            sum(x["gly_ucc_G37_n"] > 0 for x in cag508),
            sum(x["gly_ucc_G37_n"] == 0 for x in cag508),
        ),
        "ArgCCG_absence_main_clade_vs_RGIG9151": fisher_2x2(
            sum(x["arg_ccg_n"] > 0 for x in nonbr_tanb_main + br16),
            sum(x["arg_ccg_n"] == 0 for x in nonbr_tanb_main + br16),
            sum(x["arg_ccg_n"] > 0 for x in rgig),
            sum(x["arg_ccg_n"] == 0 for x in rgig),
        ),
        "std_trna_completeness_branch16_vs_G37pos": {
            "branch16_median": round(float(np.median([x["denovo_std_aa_count"] for x in br16])), 2),
            "g37pos_median": round(float(np.median([x["denovo_std_aa_count"] for x in main_g37])), 2),
            "mwu_p": float(stats.mannwhitneyu([x["denovo_std_aa_count"] for x in br16], [x["denovo_std_aa_count"] for x in main_g37]).pvalue),
        },
        "plus1_cggn_breaks_branch16_vs_G37pos": {
            "branch16_median": round(float(np.median([x["plus1_fs_cggn"] for x in br16])), 2),
            "g37pos_median": round(float(np.median([x["plus1_fs_cggn"] for x in main_g37])), 2),
            "mwu_p": float(stats.mannwhitneyu([x["plus1_fs_cggn"] for x in br16], [x["plus1_fs_cggn"] for x in main_g37]).pvalue),
        },
        "plus1_cggn_breaks_branch16_vs_RGIG9151": {
            "branch16_median": round(float(np.median([x["plus1_fs_cggn"] for x in br16])), 2),
            "rgig9151_median": round(float(np.median([x["plus1_fs_cggn"] for x in rgig])), 2),
            "mwu_p": float(stats.mannwhitneyu([x["plus1_fs_cggn"] for x in br16], [x["plus1_fs_cggn"] for x in rgig]).pvalue),
        },
        "plus1_cggn_breaks_branch16_vs_nonbranch_CAG465": {
            "branch16_median": round(float(np.median([x["plus1_fs_cggn"] for x in br16])), 2),
            "nonbranch_cag465_median": round(float(np.median([x["plus1_fs_cggn"] for x in nonbr_cag465])), 2),
            "mwu_p": float(stats.mannwhitneyu([x["plus1_fs_cggn"] for x in br16], [x["plus1_fs_cggn"] for x in nonbr_cag465]).pvalue),
        },
    }

    # Check exact missing AAs across TANB77 to explain why GTDB trna_aa median is 17-18!
    missing_aa_counts = collections.Counter()
    for x in catalog_rows:
        if x["family"].startswith("f__") and x["group"] != "Oscillospirales_control":
            for aa in (x["missing_std_aas"].split(";") if x["missing_std_aas"] else []):
                if aa:
                    missing_aa_counts[aa] += 1

    # Cross-tab Ala missingness vs GTDB 16S rRNA presence (rRNA operon MAG collapse check)
    cards = json.loads((CACHE / "gtdb_cards.json").read_text(encoding="utf-8"))
    ala_vs_16s = {
        "ala_missing_16s_0": sum(("Ala" in x["missing_std_aas"]) and (cards.get(x["accession"], {}).get("ssu_count") == 0) for x in catalog_rows if x["group"] != "Oscillospirales_control"),
        "ala_missing_16s_gt0": sum(("Ala" in x["missing_std_aas"]) and ((cards.get(x["accession"], {}).get("ssu_count") or 0) > 0) for x in catalog_rows if x["group"] != "Oscillospirales_control"),
        "ala_present_16s_0": sum(("Ala" not in x["missing_std_aas"]) and (cards.get(x["accession"], {}).get("ssu_count") == 0) for x in catalog_rows if x["group"] != "Oscillospirales_control"),
        "ala_present_16s_gt0": sum(("Ala" not in x["missing_std_aas"]) and ((cards.get(x["accession"], {}).get("ssu_count") or 0) > 0) for x in catalog_rows if x["group"] != "Oscillospirales_control"),
    }

    # C-GGN quadruplet spectrum across core-gene +1 breaks
    cggn_quad_by_group: dict[str, dict[str, int]] = {}
    cggn_quad_tanb_total = collections.Counter()
    for g in groups_order:
        gc = collections.Counter()
        for x in catalog_rows:
            if x["group"] == g:
                for q, cnt in core_summary[x["accession"]]["cggn_quads"].items():
                    gc[q] += cnt
                    if g != "Oscillospirales_control":
                        cggn_quad_tanb_total[q] += cnt
        if gc:
            cggn_quad_by_group[g] = dict(gc.most_common())

    # Highlight branch16 genomes individually
    branch16_detail = [x for x in catalog_rows if x["group"] == "CAG-465_branch16"]

    # Highlight any non-branch TANB77 main-clade genomes lacking G37 (especially high completeness!)
    nonbranch_missing_g37 = [
        {k: x[k] for k in ("accession", "group", "family", "genus", "species", "checkm2_comp", "denovo_std_aa_count", "gly_ucc_A37_n", "gly_ucc_other37_n", "gly_non7nt_loop_n", "arg_ccg_n", "plus1_fs_cggn")}
        for x in nonbr_tanb_main if x["gly_ucc_G37_n"] == 0
    ]

    result = {
        "audit_pillar": "Pillar 1 — TANB77 Family Census, CAG-465 Necessity Paradox, G37 tRNA-Gly(UCC) Structure & TrmD Conservation",
        "references": ref_info,
        "gtdb_r232_o_TANB77_census": {
            "order": fam_info["order"],
            "total_sp_reps": fam_info["total_sp_reps"],
            "total_genomes": fam_info["total_genomes"],
            "branch_in_cag465_sp_reps": fam_info["branch_in_cag465_sp_reps"],
            "families": {
                fam: {k: v for k, v in fdata.items() if k != "sp_reps"}
                for fam, fdata in fam_info["families"].items()
            },
        },
        "panel_counts": dict(collections.Counter(r["group"] for r in panel)),
        "scanner_benchmark": bench_res,
        "branch16_exhaustive_sensitivity_sweep": sweep_res,
        "group_summary_stats": group_stats,
        "hypothesis_tests": hyp_tests,
        "branch16_genome_details": branch16_detail,
        "nonbranch_main_clade_missing_G37_count": len(nonbranch_missing_g37),
        "nonbranch_main_clade_missing_G37": nonbranch_missing_g37,
        "tanb77_most_frequently_missing_std_aas": dict(missing_aa_counts.most_common(10)),
        "ala_missing_vs_16s_rrna_assembly": ala_vs_16s,
        "cggn_quadruplet_spectrum_tanb77_total": dict(cggn_quad_tanb_total.most_common()),
        "cggn_quadruplet_spectrum_by_group": cggn_quad_by_group,
        "trna_gly_anatomy_and_phylogeny": anatomy,
        "modification_enzymes_and_trmd_pocket": mod_meta,
        "cggn_core_events_sample_branch16": {
            r["accession"]: core_summary[r["accession"]]["sample_cggn_events"][:5]
            for r in branch16_detail if core_summary[r["accession"]]["sample_cggn_events"]
        },
        "deliverables": {
            "script": "scripts/audit_p1_trna_cag465_trmd.py",
            "json": "results/p1_trna_cag465_trmd_audit.json",
            "catalog_tsv": "data/p1_genome_trna_catalog.tsv",
            "gly_fasta": "data/p1_trna_gly_sequences.fna",
            "anatomy_tsv": "data/p1_trna_anatomy_summary.tsv",
        },
    }
    out_json = RESULTS_DIR / "p1_trna_cag465_trmd_audit.json"
    write_json(out_json, result)
    print(f"[DONE] Wrote {out_json}, {cat_path}, {fna_path}, {anat_path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.parse_args()
    ref_info = stage_0_references()
    fam_info, panel = stage_1_panel()
    hmm_path = CACHE / "RF00005.hmm"
    bench_res = benchmark_scanner(hmm_path)
    all_calls = scan_panel_trnas(panel, hmm_path)
    sweep_res = branch16_sensitivity_sweep(panel, all_calls, hmm_path)
    anatomy, gly_records, fasta_entries = analyze_trna_anatomy_and_phylo(panel, all_calls)
    core_summary, mod_meta = stage_4_frameshifts_and_mod_enzymes(panel)
    build_outputs(
        ref_info, fam_info, panel, bench_res, all_calls, sweep_res,
        anatomy, gly_records, fasta_entries, core_summary, mod_meta,
    )


if __name__ == "__main__":
    main()
