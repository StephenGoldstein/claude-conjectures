#!/usr/bin/env python3
"""Pillar 3 audit (full-proteome v2) for Anthropic Claude Conjecture #43.

Independent, codon-blind frameshift discovery across the FULL standard-code proteomes
of Bacillus subtilis 168 (GCF_000009045.1) and Clostridioides difficile 630
(GCF_000009205.2) (7,296 reference proteins; zero TANB77 or Oscillospirales sequences)
run against a stratified GTDB r232 cohort of 80 genomes:
  - 48 main-clade TANB77 candidates across f__CAG-508 (22), non-branch f__CAG-465 (18),
    f__UBA1234 (6), and f__SIG350 (2) — tRNA-verified via cloverleaf + BLASTN
  - ALL 16 listed CAG-465 G37- branch genomes (GCA_017534305.1 .. GCA_051886195.1)
  - ALL 9 early-branching f__RGIG9151 outgroup genomes (tRNA-Arg(CCG)+)
  - 7 sister Clostridia (o__Oscillospirales) control genomes

Mechanistic discrimination between four-base decoding (G37-tRNA-Gly(UCC)) and
+1 ribosomal frameshifting:
  - Codon-blind phase specificity (raw DIAMOND, BLOSUM62-optimal, and +-6-codon window)
  - Exact reference ortholog AA lookup (from reference FASTA, zero CIGAR placeholder bug)
  - Purifying selection (p3 vs p1, p2) upstream vs +1 vs 0 frame downstream of shared sites
  - Test A: 4th base (CGGA/CGGG/CGGT/CGGC vs unbroken GGN) in G37+ vs CAG-465 (G37-)
  - Test B: -1 P-site codon slippage (xxC, xCC, CCC, single-C non-CC, P-site re-pairing
    scores under both minimal U34 and expanded G34 bacterial anticodon pools),
    controlling for -1 AA, genome, GC, AND phylogenetic pseudoreplication (site-level!)
  - Test B2: Within-G37+ compensatory trade-off test (CGGA vs P-site slippage)
  - Test C: Non-break in-frame CGG usage & orphan-codon completeness
  - Test D: Follow-up #1 (T-GGN / UGGA, A-GGN, G-GGN) + UGG usage & tRNA-Trp(CCA)

Outputs:
  - results/p3_frameshift_mechanism_audit.json (strict RFC 8259 JSON)
  - data/p3_cggn_breaks_catalog.tsv
  - data/p3_psite_and_4thbase_stats.tsv
"""
from __future__ import annotations

import concurrent.futures
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
import warnings
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import substitution_matrices
from Bio.Data import CodonTable
from Bio.Seq import Seq
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore", category=RuntimeWarning)

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

CACHE_DIR = pillar_cache("p3_frameshift_mechanism")
GENOME_DIR = CACHE_DIR / "genomes"
REF_DIR = CACHE_DIR / "references"
DIAMOND_FULL_DIR = CACHE_DIR / "diamond_full"
TRNA_DIR = CACHE_DIR / "trnas"
for _d in (GENOME_DIR, REF_DIR, DIAMOND_FULL_DIR, TRNA_DIR, DATA_DIR, RESULTS_DIR):
    _d.mkdir(parents=True, exist_ok=True)

SEED = 20261226
BRANCH16 = [
    "GCA_017534305.1", "GCA_017626395.1", "GCA_944383015.1", "GCA_944386345.1",
    "GCA_944386635.1", "GCA_944387375.1", "GCA_944387385.1", "GCA_944388585.1",
    "GCA_947169155.1", "GCA_947381905.1", "GCA_947627255.1", "GCA_947628575.1",
    "GCA_947631415.1", "GCA_947632225.1", "GCA_949106495.1", "GCA_051886195.1",
]
BRANCH16_SET = set(BRANCH16)
REF_SPECIES = [
    ("Bsub168", "GCF_000009045.1"),
    ("Cdiff630", "GCF_000009205.2"),
]

TABLE11 = CodonTable.unambiguous_dna_by_id[11]
CODON_TO_AA = dict(TABLE11.forward_table)
STOP_CODONS = set(TABLE11.stop_codons)
BLOSUM62 = substitution_matrices.load("BLOSUM62")
B62_ALPHABET = set(BLOSUM62.alphabet)


def blosum_score(a: str, b: str) -> float:
    if a == "*" or b == "*":
        return -8.0 if a != b else 0.0
    if a not in B62_ALPHABET or b not in B62_ALPHABET:
        return -2.0
    return float(BLOSUM62[a, b])


# Standard low-GC Firmicute bacterial tRNA anticodon pool (5'->3': pos34=ac[0], pos35=ac[1], pos36=ac[2])
BACT_ANTICODONS_SINGLE = {
    "GGA": ["UCC"], "GGG": ["UCC"], "GGU": ["UCC"], "GGC": ["UCC"],
    "GCA": ["UGC"], "GCG": ["UGC"], "GCU": ["UGC"], "GCC": ["UGC"],
    "ACA": ["UGU"], "ACG": ["UGU"], "ACU": ["UGU"], "ACC": ["UGU"],
    "CCA": ["UGG"], "CCG": ["UGG"], "CCU": ["UGG"], "CCC": ["UGG"],
    "GUA": ["UAC"], "GUG": ["UAC"], "GUU": ["UAC"], "GUC": ["UAC"],
    "CUA": ["UAG"], "CUG": ["UAG"], "CUU": ["UAG"], "CUC": ["UAG"],
    "UCA": ["UGA"], "UCG": ["UGA"], "UCU": ["UGA"], "UCC": ["UGA"],
    "CGA": ["ICG"], "CGG": ["ICG"], "CGU": ["ICG"], "CGC": ["ICG"],
    "UUU": ["GAA"], "UUC": ["GAA"],
    "UAU": ["GUA"], "UAC": ["GUA"],
    "UGU": ["GCA"], "UGC": ["GCA"],
    "CAU": ["GUG"], "CAC": ["GUG"],
    "AAU": ["GUU"], "AAC": ["GUU"],
    "GAU": ["GUC"], "GAC": ["GUC"],
    "AGU": ["GCU"], "AGC": ["GCU"],
    "UUA": ["UAA"], "UUG": ["UAA"],
    "CAA": ["UUG"], "CAG": ["UUG"],
    "AAA": ["UUU"], "AAG": ["UUU"],
    "GAA": ["UUC"], "GAG": ["UUC"],
    "AGA": ["UCU"], "AGG": ["UCU"],
    "AUU": ["GAU"], "AUC": ["GAU"], "AUA": ["CAU"],
    "AUG": ["CAU"],
    "UGG": ["CCA"],
}
BACT_ANTICODONS_WITH_G34 = {k: list(v) for k, v in BACT_ANTICODONS_SINGLE.items()}
for _bp, _ac in [
    ("GG", "GCC"), ("GC", "GGC"), ("AC", "GGU"), ("CC", "GGG"),
    ("GU", "GAC"), ("CU", "GAG"), ("UC", "GGA"),
]:
    for _b3 in ("U", "C"):
        BACT_ANTICODONS_WITH_G34[_bp + _b3].append(_ac)


def _pair_score(ac_base: str, m_base: str, is_wobble: bool = False) -> float:
    if (ac_base, m_base) in (("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")):
        return 2.0
    if ac_base == "I" and m_base in ("U", "C", "A"):
        return 1.5 if m_base != "A" else 1.0
    if (ac_base, m_base) in (("G", "U"), ("U", "G")):
        return 1.0
    if is_wobble and ac_base == "U" and m_base in ("C", "U"):
        return 0.5
    return 0.0


def compute_psite_repairing_table(anticodon_map: dict[str, list[str]]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for dna_codon, aa in CODON_TO_AA.items():
        rna = dna_codon.replace("T", "U")
        b2, b3 = rna[1], rna[2]
        best = None
        for ac in anticodon_map[rna]:
            a1, a2, a3 = ac[0], ac[1], ac[2]
            p1 = _pair_score(a3, b2, False)
            p2 = _pair_score(a2, b3, False)
            p3 = _pair_score(a1, "C", True)
            rec = {
                "anticodon": ac, "p1_a3_b2": p1, "p2_a2_b3": p2, "p3_a1_C": p3,
                "total_score": p1 + p2 + p3,
                "pos12_ok": bool(p1 >= 1.0 and p2 >= 1.0),
                "pos23_ok": bool(p2 >= 1.0 and p3 >= 1.0),
                "pos23_wc": bool(p2 == 2.0 and p3 >= 1.5),
                "all3_ok": bool(p1 >= 1.0 and p2 >= 1.0 and p3 >= 1.0),
                "aa": aa,
            }
            if best is None or rec["total_score"] > best["total_score"]:
                best = rec
        assert best is not None
        out[dna_codon] = best
    return out


PSITE_SINGLE = compute_psite_repairing_table(BACT_ANTICODONS_SINGLE)
PSITE_G34 = compute_psite_repairing_table(BACT_ANTICODONS_WITH_G34)
# Also indicator for codons decoded by G34 tRNA (2-fold Y boxes: F, Y, C, H, N, D, S_AGY, plus Ile AUU/AUC)
G34_DECODED_CODONS = {c for c, acs in BACT_ANTICODONS_SINGLE.items() if acs[0][0] == "G"}

# ---- Rate-limited HTTP ----
_NCBI_LOCK = threading.Lock()
_LAST_NCBI = 0.0
NCBI_MIN_INTERVAL = 0.45


def http_get_bytes(url: str, ncbi_throttle: bool = False, retries: int = 4, timeout: int = 60) -> bytes:
    global _LAST_NCBI
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            if ncbi_throttle:
                with _NCBI_LOCK:
                    dt = time.monotonic() - _LAST_NCBI
                    if dt < NCBI_MIN_INTERVAL:
                        time.sleep(NCBI_MIN_INTERVAL - dt)
                    _LAST_NCBI = time.monotonic()
            req = urllib.request.Request(url, headers={"User-Agent": "c43-audit-p3/2.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed GET {url}: {last_err}")


def http_get_json(url: str, ncbi_throttle: bool = False) -> Any:
    return json.loads(http_get_bytes(url, ncbi_throttle=ncbi_throttle).decode("utf-8"))


def get_gtdb_card(acc: str) -> dict[str, Any]:
    card_cache = CACHE_DIR / "gtdb_cards"
    card_cache.mkdir(exist_ok=True)
    fp = card_cache / f"{acc}.json"
    if fp.exists():
        return json.loads(fp.read_text())
    d = http_get_json(f"https://gtdb-api.ecogenomic.org/genome/{acc}/card")
    t, n, g = d.get("metadataTaxonomy", {}), d.get("metadata_nucleotide", {}), d.get("metadata_gene", {})
    rec = {
        "acc": acc, "family": t.get("gtdbFamily"), "genus": t.get("gtdbGenus"),
        "species": t.get("gtdbSpecies"), "order": t.get("gtdbOrder"),
        "comp": g.get("checkm_completeness"), "contam": g.get("checkm_contamination"),
        "trna_aa": n.get("trna_aa_count"), "contigs": n.get("contig_count"),
        "n50": n.get("n50_contigs"), "gc": n.get("gc_percentage"),
        "genome_size": n.get("genome_size"),
        "ncbi_asm_name": d.get("metadata_ncbi", {}).get("ncbi_assembly_name"),
    }
    fp.write_text(json.dumps(rec, indent=2))
    return rec


def build_ncbi_ftp_base(acc: str, asm_name: str | None = None) -> str:
    if not asm_name:
        rep = http_get_json(
            f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/dataset_report",
            ncbi_throttle=True,
        )
        asm_name = rep["reports"][0]["assembly_info"]["assembly_name"]
    safe_name = asm_name.replace(" ", "_")
    prefix, num_ver = acc.split("_", 1)
    num = num_ver.split(".", 1)[0]
    folder = f"{acc}_{safe_name}"
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/{num[0:3]}/{num[3:6]}/{num[6:9]}/{folder}/{folder}"


def download_file_if_missing(url: str, dest: Path, ncbi_throttle: bool = True) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    data = http_get_bytes(url, ncbi_throttle=ncbi_throttle, timeout=90)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(dest)
    return dest


def download_genome_fna(acc: str, asm_name: str | None = None) -> Path:
    dest = GENOME_DIR / f"{acc}.fna.gz"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    try:
        base = build_ncbi_ftp_base(acc, asm_name)
        return download_file_if_missing(f"{base}_genomic.fna.gz", dest, ncbi_throttle=True)
    except Exception:
        s = http_get_json(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term={acc}[Assembly+Accession]&retmode=json",
            ncbi_throttle=True,
        )
        ids = s.get("esearchresult", {}).get("idlist", [])
        if not ids:
            raise RuntimeError(f"NCBI assembly search returned no IDs for {acc}")
        es = http_get_json(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={ids[0]}&retmode=json",
            ncbi_throttle=True,
        )
        rec = es.get("result", {}).get(ids[0], {})
        ftp_path = rec.get("ftppath_genbank") or rec.get("ftppath_refseq")
        if not ftp_path:
            raise RuntimeError(f"No FTP path in esummary for {acc}")
        https_dir = ftp_path.replace("ftp://", "https://", 1).rstrip("/")
        folder = https_dir.rsplit("/", 1)[-1]
        return download_file_if_missing(f"{https_dir}/{folder}_genomic.fna.gz", dest, ncbi_throttle=True)


# ---- Step 1: Cohort ----
def select_cohort() -> list[dict[str, Any]]:
    manifest_fp = CACHE_DIR / "cohort_manifest.json"
    if manifest_fp.exists():
        data = json.loads(manifest_fp.read_text())
        print(f"[cohort] Loaded cached manifest with {len(data)} genomes")
        return data
    rng = random.Random(SEED)
    rgig = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__RGIG9151/genomes?sp_reps_only=true")
    c465 = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__CAG-465/genomes?sp_reps_only=true")
    c508 = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__CAG-508/genomes?sp_reps_only=true")
    tanb = http_get_json("https://gtdb-api.ecogenomic.org/taxon/o__TANB77/genomes?sp_reps_only=true")
    osc = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__Oscillospiraceae/genomes?sp_reps_only=true")
    rum = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__Ruminococcaceae/genomes?sp_reps_only=true")
    acu = http_get_json("https://gtdb-api.ecogenomic.org/taxon/f__Acutalibacteraceae/genomes?sp_reps_only=true")
    other_tanb = sorted(set(tanb) - set(rgig) - set(c465) - set(c508))
    c465_other = sorted(set(c465) - BRANCH16_SET)
    c508_pool = rng.sample(sorted(c508), 100)
    osc_pool = rng.sample(sorted(osc), 20) + rng.sample(sorted(rum), 20) + rng.sample(sorted(acu), 20)
    all_to_fetch = sorted(set(BRANCH16 + rgig + other_tanb + c465_other + c508_pool + osc_pool))
    cards_map: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for rec in ex.map(get_gtdb_card, all_to_fetch):
            cards_map[rec["acc"]] = rec
    cohort: list[dict[str, Any]] = []
    seen: set[str] = set()

    def add(acc: str, dg: str) -> None:
        if acc in seen:
            return
        seen.add(acc)
        r = dict(cards_map[acc]); r["design_group"] = dg; cohort.append(r)

    for acc in BRANCH16: add(acc, "CAG465_branch_listed")
    for acc in sorted(rgig): add(acc, "RGIG9151")
    c465_r = sorted(
        [cards_map[a] for a in c465_other if (cards_map[a]["comp"] or 0) >= 70.0 and (cards_map[a]["contam"] or 99) <= 4.0],
        key=lambda r: (-(r["trna_aa"] or 0), -(r["comp"] or 0), r["contigs"] or 9999),
    )
    for r in c465_r[:18]: add(r["acc"], "TANB77_CAG465_other")
    c508_r = sorted(
        [cards_map[a] for a in c508_pool if (cards_map[a]["comp"] or 0) >= 74.0 and (cards_map[a]["contam"] or 99) <= 4.0],
        key=lambda r: (-(r["trna_aa"] or 0), -(r["comp"] or 0), r["contigs"] or 9999),
    )
    pg: set[str] = set(); sel508: list[dict[str, Any]] = []
    for r in c508_r:
        if r["genus"] not in pg: sel508.append(r); pg.add(r["genus"])
        if len(sel508) == 22: break
    for r in c508_r:
        if len(sel508) >= 22: break
        if r["acc"] not in {x["acc"] for x in sel508}: sel508.append(r)
    for r in sel508: add(r["acc"], "TANB77_CAG508")
    uba_r = sorted(
        [cards_map[a] for a in other_tanb if cards_map[a]["family"] == "f__UBA1234" and (cards_map[a]["comp"] or 0) >= 74.0 and (cards_map[a]["contam"] or 99) <= 4.5],
        key=lambda r: (-(r["trna_aa"] or 0), -(r["comp"] or 0), r["contigs"] or 9999),
    )
    ug: set[str] = set(); us: list[dict[str, Any]] = []
    for r in uba_r:
        if r["genus"] not in ug: us.append(r); ug.add(r["genus"])
    for r in uba_r:
        if len(us) >= 6: break
        if r["acc"] not in {x["acc"] for x in us}: us.append(r)
    for r in us[:6]: add(r["acc"], "TANB77_UBA1234")
    sig_r = sorted([cards_map[a] for a in other_tanb if cards_map[a]["family"] == "f__SIG350"], key=lambda r: (-(r["trna_aa"] or 0), -(r["comp"] or 0)))
    sg: set[str] = set()
    for r in sig_r:
        if r["genus"] not in sg: add(r["acc"], "TANB77_SIG350"); sg.add(r["genus"])
    for fam, k in [("f__Oscillospiraceae", 3), ("f__Ruminococcaceae", 3), ("f__Acutalibacteraceae", 2)]:
        pf = sorted(
            [cards_map[a] for a in osc_pool if cards_map[a]["family"] == fam and (cards_map[a]["comp"] or 0) >= 90.0 and (cards_map[a]["contam"] or 99) <= 3.0 and (cards_map[a]["trna_aa"] or 0) >= 18],
            key=lambda r: (r["gc"] or 99.0, r["contigs"] or 9999),
        )
        for r in pf[:k]: add(r["acc"], "Oscillospirales_ctrl")
    manifest_fp.write_text(json.dumps(cohort, indent=2))
    return cohort


# ---- Step 2: Full-proteome zero-circularity reference DB ----
def build_full_reference_db() -> tuple[Path, Path, dict[str, str], dict[str, str]]:
    full_faa = REF_DIR / "full_refs.faa"
    full_dmnd = DIAMOND_FULL_DIR / "full_refs.dmnd"
    gene_map_fp = REF_DIR / "full_refs_gene_map.json"

    # Ensure source protein/gff/fna files exist
    for label, acc in REF_SPECIES:
        base = build_ncbi_ftp_base(acc, None)
        download_file_if_missing(f"{base}_protein.faa.gz", REF_DIR / f"{acc}_protein.faa.gz")
        download_file_if_missing(f"{base}_genomic.gff.gz", REF_DIR / f"{acc}_genomic.gff.gz")
        if label == "Bsub168":
            download_file_if_missing(f"{base}_genomic.fna.gz", REF_DIR / f"{acc}_genomic.fna.gz")

    if not gene_map_fp.exists():
        gmap: dict[str, str] = {}
        for label, acc in REF_SPECIES:
            with gzip.open(REF_DIR / f"{acc}_genomic.gff.gz", "rt") as fh:
                for line in fh:
                    if line.startswith("#"): continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9 or parts[2] != "CDS": continue
                    attrs = dict(kv.split("=", 1) for kv in parts[8].split(";") if "=" in kv)
                    pid, gene = attrs.get("protein_id"), attrs.get("gene")
                    if pid and gene:
                        gmap[f"{label}|{pid}"] = gene
        gene_map_fp.write_text(json.dumps(gmap))
    gene_map = json.loads(gene_map_fp.read_text())

    if not full_faa.exists():
        n = 0
        with open(full_faa, "w") as out:
            for label, acc in REF_SPECIES:
                with gzip.open(REF_DIR / f"{acc}_protein.faa.gz", "rt") as fh:
                    for rec in SeqIO.parse(fh, "fasta"):
                        s = str(rec.seq).rstrip("*")
                        if len(s) >= 80:
                            out.write(f">{label}|{rec.id}\n{s}\n")
                            n += 1
        print(f"[refs] Wrote {n} full-proteome reference proteins")

    if not full_dmnd.exists():
        subprocess.run(["diamond", "makedb", "--in", str(full_faa), "-d", str(full_dmnd.with_suffix("")), "--quiet"], check=True)
        print("[refs] Built full-proteome DIAMOND DB")

    ref_seqs: dict[str, str] = {}
    for rec in SeqIO.parse(full_faa, "fasta"):
        ref_seqs[rec.id] = str(rec.seq).upper()
    return full_faa, full_dmnd, ref_seqs, gene_map


# ---- Step 3: tRNA scanner (cached) + BLASTN cross-check for G37 vs A37 ----
def _wc_gu(a: str, b: str) -> int:
    if (a, b) in (("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")): return 2
    if (a, b) in (("G", "T"), ("T", "G")): return 1
    return 0


def _stem_score(s5: str, s3: str) -> tuple[int, int]:
    ok = wc = 0
    for x, y in zip(s5, s3[::-1]):
        sc = _wc_gu(x, y)
        if sc >= 1: ok += 1
        if sc == 2: wc += 1
    return ok, wc


def scan_trnas_in_seq(seq: str, strand: str, contig: str) -> list[dict[str, Any]]:
    n = len(seq)
    hits: list[dict[str, Any]] = []
    idx = 0
    while idx < n - 17:
        pos_t33 = seq.find("T", idx)
        if pos_t33 == -1 or pos_t33 > n - 40: break
        idx = pos_t33 + 1
        i27 = pos_t33 - 6
        if i27 < 25: continue
        ac_ok, ac_wc = _stem_score(seq[i27:i27+5], seq[i27+12:i27+17])
        if ac_ok < 4 or ac_wc < 3: continue
        pos32, anticodon, pos37, pos38 = seq[i27+5], seq[i27+7:i27+10], seq[i27+10], seq[i27+11]
        if pos32 not in ("C", "T", "A") or pos37 not in ("A", "G"): continue
        best_t = None
        for vlen in range(3, 25):
            t5 = i27 + 17 + vlen
            if t5 + 24 > n: break
            tl = seq[t5+5:t5+12]
            if tl[1:3] != "TC" or tl[4] != "A" or tl[0] not in ("T", "G") or tl[3] not in ("A", "G"): continue
            t_ok, t_wc = _stem_score(seq[t5:t5+5], seq[t5+12:t5+17])
            if t_ok < 4 or t_wc < 3: continue
            acc3 = seq[t5+17:t5+24]
            for acc_gap in range(18, 30):
                a5 = i27 - acc_gap - 7
                if a5 < 0: continue
                a_ok, a_wc = _stem_score(seq[a5:a5+7], acc3)
                if a_ok < 6 or a_wc < 5: continue
                dr = seq[a5+9:i27-1]
                if len(dr) < 12 or "GG" not in dr[4:-3]: continue
                d_best = max(_stem_score(dr[:dl], dr[-dl:])[0] for dl in (4, 3))
                if d_best < 3: continue
                sc = a_ok*2 + a_wc + ac_ok*2 + ac_wc + t_ok*2 + t_wc + d_best + (2 if seq[t5+4]=="G" and seq[t5+12]=="C" else 0) + (1 if tl[0]=="T" else 0) + (1 if pos32 in ("C","T") else 0) + (1 if 4<=vlen<=6 else (0.5 if vlen<=18 else 0))
                if best_t is None or sc > best_t[0]:
                    best_t = (sc, a5, t5+24, tl)
        if best_t is not None and best_t[0] >= 44.0:
            sc, st, en, tl = best_t
            hits.append({
                "contig": contig, "strand": strand, "start": st, "end": en, "len": en-st,
                "anticodon": anticodon, "aa_from_ac": CODON_TO_AA.get(str(Seq(anticodon).reverse_complement()), "?"),
                "pos32": pos32, "pos33": "T", "pos37": pos37, "pos38": pos38,
                "ac_loop": seq[i27+5:i27+12], "tloop": tl, "score": round(sc, 2), "seq": seq[st:en],
            })
    hits.sort(key=lambda h: -h["score"])
    kept: list[dict[str, Any]] = []
    for h in hits:
        if any(not (h["end"] <= k["start"] or h["start"] >= k["end"]) for k in kept): continue
        kept.append(h)
    return kept


def load_or_scan_trnas(acc: str, fna_gz: Path) -> list[dict[str, Any]]:
    fp = TRNA_DIR / f"{acc}.json"
    if fp.exists():
        return json.loads(fp.read_text())
    hits: list[dict[str, Any]] = []
    with gzip.open(fna_gz, "rt") as fh:
        for rec in SeqIO.parse(fh, "fasta"):
            s = str(rec.seq).upper()
            hits.extend(scan_trnas_in_seq(s, "+", rec.id))
            hits.extend(scan_trnas_in_seq(str(Seq(s).reverse_complement()), "-", rec.id))
    fp.write_text(json.dumps(hits))
    return hits


def blastn_verify_trna_gly(acc: str, fna_gz: Path, q_fa: Path) -> dict[str, Any]:
    """BLASTN short check for G37 and A37 tRNA-Gly(UCC) hits across divergent genomes."""
    with tempfile.TemporaryDirectory() as td:
        sf = Path(td) / "s.fa"
        with gzip.open(fna_gz, "rt") as fin, open(sf, "w") as fout:
            fout.write(fin.read())
        out = subprocess.check_output(
            ["blastn", "-task", "blastn-short", "-query", str(q_fa), "-subject", str(sf),
             "-outfmt", "6 qseqid pident length qstart qend sseq sseqid sstart send", "-evalue", "1e-5"],
            text=True,
        )
    # Deduplicate by contig+approx pos (keep highest length*pident)
    best_loci: dict[tuple[str, int], tuple[float, str, str, int, float]] = {}
    for ln in out.strip().splitlines():
        p = ln.split("\t")
        qid, pid, aln_len, sseq, sctg, s1, s2 = p[0], float(p[1]), int(p[2]), p[5].upper().replace("-", ""), p[6], int(p[7]), int(p[8])
        if aln_len < 45 or pid < 78.0:
            continue
        idx = sseq.find("TCC")
        if idx < 2 or idx + 5 > len(sseq):
            continue
        loop = sseq[idx - 2 : idx + 5]  # 7-nt anticodon loop
        pos37 = loop[5]
        # Canonical Gly-UCC loop has U33 (T), UCC, R37, and usually A38/G38
        if loop[1] != "T" or pos37 not in ("A", "G"):
            continue
        bin_pos = min(s1, s2) // 100
        key = (sctg, bin_pos)
        sc = aln_len * pid
        if key not in best_loci or sc > best_loci[key][0]:
            best_loci[key] = (sc, pos37, loop, aln_len, pid)
    n_g37 = sum(1 for v in best_loci.values() if v[1] == "G")
    n_a37 = sum(1 for v in best_loci.values() if v[1] == "A")
    loops = sorted({f"{v[1]}:{v[2]}({v[3]}nt,{v[4]:.1f}%)" for v in best_loci.values()})
    return {"blastn_g37": n_g37, "blastn_a37": n_a37, "blastn_loops": loops}


# ---- Step 4: Full-proteome DIAMOND frameshift blastx ----
CIGAR_RE = re.compile(r"(\d+)([MID\\/])")


def run_diamond_full(acc: str, fna_gz: Path, ref_db: Path) -> Path:
    out_tsv = DIAMOND_FULL_DIR / f"{acc}.tsv"
    done = DIAMOND_FULL_DIR / f"{acc}.done"
    if out_tsv.exists() and done.exists():
        return out_tsv
    subprocess.run(
        [
            "diamond", "blastx", "-d", str(ref_db.with_suffix("")), "-q", str(fna_gz),
            "-o", str(out_tsv), "--frameshift", "15", "--range-culling", "--strand", "both",
            "--more-sensitive", "--evalue", "1e-10", "--max-target-seqs", "3",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend",
            "sstart", "send", "qframe", "btop", "cigar", "qseq_translated", "sseq",
            "bitscore", "evalue", "--threads", "4", "--quiet",
        ],
        check=True,
    )
    done.write_text("ok\n")
    return out_tsv


def translate_dna(dna: str) -> str:
    return "".join(
        "*" if dna[i:i+3] in STOP_CODONS else CODON_TO_AA.get(dna[i:i+3], "X")
        for i in range(0, len(dna) - 2, 3)
    )


def find_equiv_deletion_window(dna_full: str, p_in_full: int) -> tuple[int, int]:
    """Codon-blind equivalence window [L, R] yielding identical restored translation."""
    n = len(dna_full)
    w_start = p_in_full - 12
    while w_start < 0:
        w_start += 3
    w_end = min(n, p_in_full + 15)
    rem = (w_end - w_start - 1) % 3
    if rem:
        w_end -= rem
    if w_end - w_start < 10:
        return p_in_full, p_in_full
    ref_prot = translate_dna(dna_full[w_start:p_in_full] + dna_full[p_in_full + 1 : w_end])
    left = p_in_full
    while left - 1 >= w_start and translate_dna(dna_full[w_start:left-1] + dna_full[left:w_end]) == ref_prot:
        left -= 1
    right = p_in_full
    while right + 1 < w_end and translate_dna(dna_full[w_start:right+1] + dna_full[right+2:w_end]) == ref_prot:
        right += 1
    return left, right


def blosum_reanchor_plus1(
    ext_nt: str,
    p_ext_raw: int,
    ref_seq: str,
    ref_aa0: int,
) -> tuple[int, float, float, int]:
    """100% codon-blind BLOSUM62 + stop-penalty re-anchoring of a +1 frameshift within ±6 codons.

    Compares every candidate single-base skip position p in [p_ext_raw - 18, p_ext_raw + 18]
    by translating the restored coding window [w_start .. w_end] and scoring residue-by-residue
    against ref_seq[ref_aa0 - 6 .. ref_aa0 + 6] (zero base or codon preference!).
    Ties (identical protein translation) are 3'-normalized to the rightmost equivalent base.
    Returns (p_opt_3prime, best_score, raw_score, delta_aa_shift).
    """
    n_k = 6  # codons before and after raw break
    w_start = p_ext_raw - 3 * n_k
    w_end = p_ext_raw + 3 * n_k + 1  # deleting 1 nt leaves 6*n_k = 36 nt = 12 codons!
    r_start = ref_aa0 - n_k
    r_end = ref_aa0 + n_k
    if w_start < 0 or w_end > len(ext_nt) or r_start < 0 or r_end > len(ref_seq):
        return p_ext_raw, 0.0, 0.0, 0
    ref_win = ref_seq[r_start:r_end]

    def _score_p(p: int) -> float:
        restored = ext_nt[w_start:p] + ext_nt[p + 1 : w_end]
        prot = translate_dna(restored)
        if len(prot) != len(ref_win):
            return -9999.0
        sc = 0.0
        for qa, ra in zip(prot, ref_win):
            sc += blosum_score(qa, ra)
        return sc

    raw_sc = _score_p(p_ext_raw)
    best_sc = raw_sc
    best_p = p_ext_raw
    # Iterate left to right using >= so exact translation ties 3'-normalize cleanly!
    for p in range(w_start, w_end):
        sc = _score_p(p)
        if sc >= best_sc:
            best_sc = sc
            best_p = p
    # Also ensure best_p sits at the exact rightmost position of its identical-translation window
    eq_l, eq_r = find_equiv_deletion_window(ext_nt, best_p)
    # Only move within [w_start, w_end) and verify same score
    if eq_r < w_end and abs(_score_p(eq_r) - best_sc) < 1e-9:
        best_p = eq_r
    # Incoming codon start for best_p relative to p_ext_raw
    c_start = best_p - ((best_p - p_ext_raw) % 3)
    delta_aa = (c_start - p_ext_raw) // 3
    return best_p, best_sc, raw_sc, delta_aa


def c_run_length_before(dna: str, pos: int) -> int:
    c = 0; i = pos - 1
    while i >= 0 and dna[i] == "C":
        c += 1; i -= 1
    return c


def phase_c_before_gg(ext_nt: str, p_del: int, p_ext_raw: int) -> str:
    if p_del < 0 or p_del + 3 > len(ext_nt):
        return "other"
    if ext_nt[p_del] == "C" and ext_nt[p_del + 1 : p_del + 3] == "GG":
        restored_cframe = p_ext_raw % 3 if p_del >= p_ext_raw else (p_ext_raw - 1) % 3
        ph = (p_del - restored_cframe) % 3
        if ph == 0: return "phase0_C-GGN"
        if ph == 1: return "phase1_XC-GG"
        return "phase2_XXC-G"
    return "other"


def load_contigs(fna_gz: Path) -> dict[str, str]:
    with gzip.open(fna_gz, "rt") as fh:
        return {r.id: str(r.seq).upper() for r in SeqIO.parse(fh, "fasta")}


def parse_genome_full(
    genome_meta: dict[str, Any],
    fna_gz: Path,
    tsv_path: Path,
    ref_seqs: dict[str, str],
    gene_map: dict[str, str],
) -> dict[str, Any]:
    acc = genome_meta["acc"]
    contigs = load_contigs(fna_gz)

    raw_hsps: list[dict[str, Any]] = []
    if tsv_path.exists() and tsv_path.stat().st_size > 0:
        with open(tsv_path) as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 15: continue
                pident, length = float(cols[2]), int(cols[3])
                evalue = float(cols[14])
                if pident < 25.0 or length < 40 or evalue > 1e-10: continue
                qstart, qend = int(cols[4]), int(cols[5])
                raw_hsps.append({
                    "contig": cols[0], "sseqid": cols[1],
                    "gene": gene_map.get(cols[1], cols[1].split("|")[-1]),
                    "pident": pident, "length": length,
                    "qstart": qstart, "qend": qend,
                    "g_lo": min(qstart, qend) - 1, "g_hi": max(qstart, qend),
                    "sstart": int(cols[6]), "send": int(cols[7]),
                    "qframe": int(cols[8]), "cigar": cols[10],
                    "bitscore": float(cols[13]), "evalue": evalue,
                })
    raw_hsps.sort(key=lambda h: -h["bitscore"])
    kept_hsps: list[dict[str, Any]] = []
    by_contig: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for h in raw_hsps:
        if any(min(h["g_hi"], hi) - max(h["g_lo"], lo) > 15 for lo, hi in by_contig[h["contig"]]):
            continue
        kept_hsps.append(h)
        by_contig[h["contig"]].append((h["g_lo"], h["g_hi"]))

    breaks: list[dict[str, Any]] = []
    unbroken_ggn: list[dict[str, Any]] = []
    codon_counts: Counter[str] = Counter()
    cggn_flanks: list[dict[str, Any]] = []
    total_aa_aligned = 0
    total_raw_p1 = total_raw_m1 = cigar_fail = 0
    rng = random.Random(hash((SEED, acc)) & 0xFFFFFFFF)
    rand_win_total = rand_win_cgg = 0

    for h in kept_hsps:
        ctg_seq = contigs[h["contig"]]
        ctg_len = len(ctg_seq)
        g_lo, g_hi, qframe = h["g_lo"], h["g_hi"], h["qframe"]
        if qframe > 0:
            aligned_nt = ctg_seq[g_lo:g_hi]
            pad_l, pad_r = min(g_lo, 120), min(ctg_len - g_hi, 120)
            ext_nt = ctg_seq[g_lo - pad_l : g_hi + pad_r]
        else:
            aligned_nt = str(Seq(ctg_seq[g_lo:g_hi]).reverse_complement())
            pad_l, pad_r = min(ctg_len - g_hi, 120), min(g_lo, 120)
            ext_nt = str(Seq(ctg_seq[g_lo - pad_r : g_hi + pad_l]).reverse_complement())
        ext_offset = pad_l

        ops = [(int(n), op) for n, op in CIGAR_RE.findall(h["cigar"])]
        nt_i = 0
        aa_i = h["sstart"] - 1
        codon_positions: list[int] = []
        fs_ops: list[tuple[str, int, int, int]] = []
        for n, op in ops:
            if op == "M":
                for k in range(n): codon_positions.append(nt_i + 3 * k)
                nt_i += 3 * n; aa_i += n
            elif op == "I":
                for k in range(n): codon_positions.append(nt_i + 3 * k)
                nt_i += 3 * n
            elif op == "D":
                aa_i += n
            elif op == "\\":
                fs_ops.append((op, n, nt_i, aa_i)); nt_i += n
            elif op == "/":
                fs_ops.append((op, n, nt_i, aa_i)); nt_i -= n
        if nt_i != len(aligned_nt) or aa_i != h["send"]:
            cigar_fail += 1; continue
        total_aa_aligned += len(codon_positions)
        fs_nt_list = [f[2] for f in fs_ops]

        clean_pos: list[int] = []
        for nt_pos in codon_positions:
            if nt_pos < 9 or nt_pos + 3 > len(aligned_nt) - 9: continue
            if any(abs(nt_pos - fp) <= 18 for fp in fs_nt_list): continue
            cod = aligned_nt[nt_pos : nt_pos + 3]
            if len(cod) == 3 and set(cod).issubset("ACGT"):
                codon_counts[cod] += 1
                clean_pos.append(nt_pos)

        for nt_pos in clean_pos:
            cod = aligned_nt[nt_pos : nt_pos + 3]
            if cod.startswith("GG") and nt_pos >= 3:
                m1 = aligned_nt[nt_pos - 3 : nt_pos]
                if m1 in CODON_TO_AA:
                    ps1, psg = PSITE_SINGLE[m1], PSITE_G34[m1]
                    unbroken_ggn.append({
                        "acc": acc, "sseqid": h["sseqid"], "gene": h["gene"],
                        "fourth_base": cod[2], "minus1_codon": m1,
                        "minus1_aa": CODON_TO_AA[m1], "minus1_b2": m1[1], "minus1_b3": m1[2],
                        "c_run_before_G": c_run_length_before(ext_nt, ext_offset + nt_pos),
                        "is_g34_decoded": int(m1 in G34_DECODED_CODONS),
                        "psite_single_score": ps1["total_score"],
                        "psite_single_pos12_ok": int(ps1["pos12_ok"]),
                        "psite_single_pos23_ok": int(ps1["pos23_ok"]),
                        "psite_g34_score": psg["total_score"],
                        "psite_g34_pos12_ok": int(psg["pos12_ok"]),
                        "psite_g34_pos23_ok": int(psg["pos23_ok"]),
                    })

        # Random ±6 codon window CGG control (2 samples per HSP to keep runtime tight)
        if len(clean_pos) >= 15:
            for _ in range(min(4, max(1, len(clean_pos) // 60))):
                ri = rng.randint(6, len(clean_pos) - 7)
                cp = clean_pos[ri]
                if cp - 18 >= 0 and cp + 21 <= len(aligned_nt):
                    rand_win_total += 1
                    if any(aligned_nt[cp + 3 * k : cp + 3 * (k + 1)] == "CGG" for k in range(-6, 7)):
                        rand_win_cgg += 1

        ref_seq = ref_seqs[h["sseqid"]]
        for op, n_fs, raw_nt_i, ref_aa0 in fs_ops:
            if op == "\\" and n_fs == 1: total_raw_p1 += 1
            elif op == "/" and n_fs == 1: total_raw_m1 += 1
            else: continue
            dist_hsp_l = raw_nt_i; dist_hsp_r = len(aligned_nt) - raw_nt_i
            dist_ctg_l = ext_offset + raw_nt_i; dist_ctg_r = len(ext_nt) - dist_ctg_l
            if dist_hsp_l < 24 or dist_hsp_r < 24 or dist_ctg_l < 30 or dist_ctg_r < 30:
                continue
            if op == "/":
                breaks.append({
                    "acc": acc, "contig": h["contig"], "strand": "+" if qframe > 0 else "-",
                    "sseqid": h["sseqid"], "gene": h["gene"], "ref_aa_pos": ref_aa0 + 1,
                    "fs_type": "-1", "pident": round(h["pident"], 2), "hsp_len_aa": h["length"],
                    "motif_class": "MINUS1",
                })
                continue

            p_ext_raw = ext_offset + raw_nt_i
            if not set(ext_nt[p_ext_raw - 21 : p_ext_raw + 22]).issubset("ACGT"):
                continue

            # View 1: untouched raw DIAMOND phase
            phase_raw = phase_c_before_gg(ext_nt, p_ext_raw, p_ext_raw)
            # View 2: 100% codon-blind BLOSUM62 + stop-aware re-anchoring within ±6 codons
            p_opt, sc_opt, sc_raw, delta_aa = blosum_reanchor_plus1(ext_nt, p_ext_raw, ref_seq, ref_aa0)
            phase_b62 = phase_c_before_gg(ext_nt, p_opt, p_ext_raw)
            c_start_opt = p_opt - ((p_opt - p_ext_raw) % 3)

            # View 3: sensitivity check — unique in-frame CGG or TGG in ±6 codons (exact Anthropic window!)
            cgg_hits = [k for k in range(-6, 7) if ext_nt[p_ext_raw + 3 * k : p_ext_raw + 3 * (k + 1)] == "CGG"]
            ugg_hits = [k for k in range(-6, 7) if ext_nt[p_ext_raw + 3 * k : p_ext_raw + 3 * (k + 1)] == "TGG"]
            cgg_in_pm6 = len(cgg_hits) > 0
            # Check if unique in-frame CGG exists AND gives GG immediately after C
            cgg_anchor_valid = False
            cgg_anchor_p = p_opt
            if len(cgg_hits) == 1:
                kp = p_ext_raw + 3 * cgg_hits[0]
                if ext_nt[kp : kp + 3] == "CGG" and kp + 4 <= len(ext_nt):
                    cgg_anchor_valid = True
                    cgg_anchor_p = kp
            # Use BLOSUM62-optimal position p_opt as PRIMARY (100% codon-blind!)
            p_use = p_opt
            c_start = c_start_opt
            skipped_base = ext_nt[p_use]
            a_site_codon = ext_nt[c_start : c_start + 3]
            plus1_codon = ext_nt[p_use + 1 : p_use + 4]
            fourth_base = plus1_codon[2] if len(plus1_codon) == 3 else ""
            minus1_codon = ext_nt[c_start - 3 : c_start]
            minus1_aa = CODON_TO_AA.get(minus1_codon, "*")

            # Also extract CGG-window anchored fields for sensitivity check!
            cgg_anc_m1 = ext_nt[cgg_anchor_p - 3 : cgg_anchor_p] if cgg_anchor_valid else ""
            cgg_anc_4th = ext_nt[cgg_anchor_p + 3 : cgg_anchor_p + 4] if cgg_anchor_valid else ""
            cgg_anc_plus1 = ext_nt[cgg_anchor_p + 1 : cgg_anchor_p + 4] if cgg_anchor_valid else ""
            cgg_anc_ref_aa = (
                ref_seq[ref_aa0 + cgg_hits[0]]
                if (cgg_anchor_valid and 0 <= ref_aa0 + cgg_hits[0] < len(ref_seq))
                else ""
            )

            # Classify motif strictly from primary codon-blind BLOSUM62-optimal break
            if p_use == c_start and plus1_codon.startswith("GG"):
                motif_class = f"{skipped_base}-GGN"
            elif phase_b62 != "other":
                motif_class = f"b62_{phase_b62}"
            else:
                motif_class = f"{skipped_base}-{plus1_codon}"

            # Exact reference protein residue directly from ref_seq (ZERO placeholder bug!)
            ref_pos0_opt = ref_aa0 + delta_aa
            ref_aa_plus1 = ref_seq[ref_pos0_opt] if 0 <= ref_pos0_opt < len(ref_seq) else ""

            # Check flanking stop codons in frame 0 upstream and +1 vs 0 downstream
            up_stops = sum(1 for k in range(-10, 0) if ext_nt[c_start + 3*k : c_start + 3*(k+1)] in STOP_CODONS)
            dn_stops_f1 = sum(1 for k in range(0, 10) if ext_nt[p_use + 1 + 3*k : p_use + 1 + 3*(k+1)] in STOP_CODONS)
            dn_stops_f0 = sum(1 for k in range(0, 10) if ext_nt[c_start + 3*k : c_start + 3*(k+1)] in STOP_CODONS)
            # Also stops for raw pm6 CGG anchor
            cgg_anc_stops_dn = (
                sum(1 for k in range(0, 10) if ext_nt[cgg_anchor_p + 1 + 3*k : cgg_anchor_p + 1 + 3*(k+1)] in STOP_CODONS)
                if cgg_anchor_valid else -1
            )

            # Check local protein identity ±6 aa around p_use
            prot_l = translate_dna(ext_nt[c_start - 18 : c_start]) if c_start >= 18 else ""
            ref_l = ref_seq[max(0, ref_pos0_opt - 6) : ref_pos0_opt]
            prot_r = translate_dna(ext_nt[p_use + 1 : p_use + 19]) if p_use + 19 <= len(ext_nt) else ""
            ref_r = ref_seq[ref_pos0_opt : ref_pos0_opt + 6]
            fl_id = sum(a == b for a, b in zip(prot_l, ref_l)) / max(1, len(ref_l))
            fr_id = sum(a == b for a, b in zip(prot_r, ref_r)) / max(1, len(ref_r))

            ps1 = PSITE_SINGLE.get(minus1_codon)
            psg = PSITE_G34.get(minus1_codon)
            eq_l, eq_r = find_equiv_deletion_window(ext_nt, p_use)

            breaks.append({
                "acc": acc, "contig": h["contig"], "strand": "+" if qframe > 0 else "-",
                "sseqid": h["sseqid"], "gene": h["gene"],
                "ref_aa_pos": ref_pos0_opt + 1, "fs_type": "+1",
                "pident": round(h["pident"], 2), "hsp_len_aa": h["length"],
                "phase_raw": phase_raw, "phase_b62": phase_b62,
                "motif_class": motif_class,
                "b62_opt_score": round(sc_opt, 1), "b62_raw_score": round(sc_raw, 1),
                "b62_delta_aa": delta_aa,
                "cgg_in_pm6": int(cgg_in_pm6), "n_cgg_in_pm6": len(cgg_hits),
                "cgg_anchor_valid": int(cgg_anchor_valid),
                "cgg_anc_m1": cgg_anc_m1, "cgg_anc_4th": cgg_anc_4th,
                "cgg_anc_plus1": cgg_anc_plus1, "cgg_anc_ref_aa": cgg_anc_ref_aa,
                "cgg_anc_stops_dn": cgg_anc_stops_dn,
                "ugg_in_pm6": int(len(ugg_hits) > 0),
                "skipped_base": skipped_base, "a_site_codon": a_site_codon,
                "plus1_codon": plus1_codon, "fourth_base": fourth_base,
                "minus1_codon": minus1_codon, "minus1_aa": minus1_aa,
                "minus1_b2": minus1_codon[1] if len(minus1_codon) == 3 else "",
                "minus1_b3": minus1_codon[2] if len(minus1_codon) == 3 else "",
                "c_run_before_skipped": c_run_length_before(ext_nt, p_use),
                "is_g34_decoded": int(minus1_codon in G34_DECODED_CODONS),
                "ref_aa_plus1": ref_aa_plus1,
                "flank_stops_up10": up_stops, "flank_stops_dn10_f1": dn_stops_f1,
                "flank_stops_dn10_f0": dn_stops_f0,
                "flank_id_l": round(fl_id, 3), "flank_id_r": round(fr_id, 3),
                "psite_single_score": ps1["total_score"] if ps1 else 0.0,
                "psite_single_pos12_ok": int(ps1["pos12_ok"]) if ps1 else 0,
                "psite_single_pos23_ok": int(ps1["pos23_ok"]) if ps1 else 0,
                "psite_g34_score": psg["total_score"] if psg else 0.0,
                "psite_g34_pos12_ok": int(psg["pos12_ok"]) if psg else 0,
                "psite_g34_pos23_ok": int(psg["pos23_ok"]) if psg else 0,
                "equiv_len": eq_r - eq_l + 1, "n_fs_in_hsp": len(fs_ops),
                "context_dna": ext_nt[max(0, c_start - 9) : min(len(ext_nt), c_start + 12)],
            })

            if motif_class == "C-GGN" and c_start >= 90 and p_use + 1 + 90 <= len(ext_nt):
                cggn_flanks.append({
                    "acc": acc, "sseqid": h["sseqid"], "gene": h["gene"],
                    "ref_aa_pos": ref_pos0_opt + 1,
                    "up30": ext_nt[c_start - 90 : c_start],
                    "dn30_f1": ext_nt[p_use + 1 : p_use + 1 + 90],
                    "dn30_f0": ext_nt[c_start : c_start + 90],
                })

    return {
        "acc": acc, "n_hsps": len(kept_hsps),
        "n_unique_genes": len({h["sseqid"] for h in kept_hsps}),
        "total_aa_aligned": total_aa_aligned,
        "total_raw_p1": total_raw_p1, "total_raw_m1": total_raw_m1,
        "cigar_fail": cigar_fail,
        "rand_win_total": rand_win_total, "rand_win_cgg": rand_win_cgg,
        "codon_counts": dict(codon_counts),
        "breaks": breaks, "unbroken_ggn": unbroken_ggn, "cggn_flanks": cggn_flanks,
    }


# ---- Stats helpers ----
def fisher_or_ci(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    odd, pval = stats.fisher_exact([[a, b], [c, d]])
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if 0 in (a, b, c, d):
        aa, bb, cc, dd = aa + 0.5, bb + 0.5, cc + 0.5, dd + 0.5
    or_est = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return {
        "table": [[int(a), int(b)], [int(c), int(d)]],
        "p_fisher": float(pval),
        "or_raw": None if not math.isfinite(odd) else float(odd),
        "or_haldane": float(or_est),
        "ci95_low": float(math.exp(math.log(or_est) - 1.959963984540054 * se)),
        "ci95_high": float(math.exp(math.log(or_est) + 1.959963984540054 * se)),
        "frac_row0": float(a / (a + b)) if (a + b) else 0.0,
        "frac_row1": float(c / (c + d)) if (c + d) else 0.0,
    }


def cmh_stratified_or(df_brk: pd.DataFrame, df_ctrl: pd.DataFrame, flag_col: str, strata_col: str) -> dict[str, Any]:
    gb = df_brk.groupby(strata_col, observed=True)[flag_col].agg(a="sum", n="count")
    gc = df_ctrl.groupby(strata_col, observed=True)[flag_col].agg(c="sum", m="count")
    joined = gb.join(gc, how="inner")
    tables = []
    for _, row in joined.iterrows():
        a, n, c, m = int(row["a"]), int(row["n"]), int(row["c"]), int(row["m"])
        b, d = n - a, m - c
        if (a + c) == 0 or (b + d) == 0:
            continue
        tables.append(np.array([[a, b], [c, d]], dtype=float))
    if not tables:
        return {"n_strata": 0, "cmh_or": None, "ci95_low": None, "ci95_high": None, "p_cmh": None, "p_breslow_day": None}
    st = StratifiedTable(tables)
    try:
        or_mh = float(st.oddsratio_pooled)
        lo, hi = st.oddsratio_pooled_confint(alpha=0.05)
        p_cmh = float(st.test_null_odds().pvalue)
        p_bd = float(st.test_equal_odds().pvalue) if len(tables) >= 2 else None
        return {
            "n_strata": len(tables),
            "cmh_or": or_mh if math.isfinite(or_mh) else None,
            "ci95_low": float(lo) if math.isfinite(lo) else None,
            "ci95_high": float(hi) if math.isfinite(hi) else None,
            "p_cmh": p_cmh if math.isfinite(p_cmh) else None,
            "p_breslow_day": p_bd if (p_bd is not None and math.isfinite(p_bd)) else None,
        }
    except Exception as exc:
        return {"n_strata": len(tables), "error": str(exc)}


def woold_roor_test(t1: tuple[int, int, int, int], t2: tuple[int, int, int, int]) -> dict[str, Any]:
    """Exact Woolf/Haldane ratio of odds ratios (OR1 / OR2) with 95% CI and z-test p."""
    def _log_or(t: tuple[int, int, int, int]) -> tuple[float, float]:
        a, b, c, d = [float(x) for x in t]
        if 0 in t:
            a += 0.5; b += 0.5; c += 0.5; d += 0.5
        return math.log((a * d) / (b * c)), (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    lor1, v1 = _log_or(t1)
    lor2, v2 = _log_or(t2)
    diff = lor1 - lor2
    se = math.sqrt(v1 + v2)
    z = diff / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "or_1": math.exp(lor1), "or_2": math.exp(lor2),
        "ratio_of_ors": math.exp(diff),
        "ci95_low": math.exp(diff - 1.959963984540054 * se),
        "ci95_high": math.exp(diff + 1.959963984540054 * se),
        "z": z, "p_wald": p,
    }


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if not math.isfinite(v) else v
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def assign_independent_site_ids(df_cggn: pd.DataFrame) -> pd.Series:
    """Cluster C-GGN breaks within the same (gene, clade-agnostic ref_aa_pos ± 2) into independent sites."""
    # Group by gene first, sort by ref_aa_pos, single-linkage gap <= 2 aa
    site_ids: dict[int, str] = {}
    for gene, sub in df_cggn.groupby("gene"):
        ordered = sub.sort_values("ref_aa_pos")
        cur_id = 0
        prev_pos = None
        for idx, r in ordered.iterrows():
            pos = int(r["ref_aa_pos"])
            if prev_pos is None or pos - prev_pos > 2:
                cur_id += 1
            site_ids[idx] = f"{gene}#{cur_id}"
            prev_pos = pos
    return pd.Series(site_ids).reindex(df_cggn.index)


def compute_purifying_selection(flanks: list[dict[str, Any]]) -> dict[str, Any]:
    # Cluster by (gene, ref_aa_pos gap <= 2)
    by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in flanks:
        by_gene[r["gene"]].append(r)

    def _pair_div(seqs: list[str]) -> tuple[int, int, int, int, int, int]:
        d1 = d2 = d3 = n1 = n2 = n3 = 0
        for i in range(len(seqs)):
            s1 = seqs[i]
            for j in range(i + 1, len(seqs)):
                s2 = seqs[j]
                if len(s1) != 90 or len(s2) != 90: continue
                diffs = sum(a != b for a, b in zip(s1, s2))
                if diffs < 2 or diffs > 54: continue
                for cp in range(0, 90, 3):
                    c1, c2 = s1[cp:cp+3], s2[cp:cp+3]
                    if not (set(c1).issubset("ACGT") and set(c2).issubset("ACGT")): continue
                    n1 += 1; n2 += 1; n3 += 1
                    if c1[0] != c2[0]: d1 += 1
                    if c1[1] != c2[1]: d2 += 1
                    if c1[2] != c2[2]: d3 += 1
        return d1, n1, d2, n2, d3, n3

    n_sites = 0
    up_t = [0]*6; dn1_t = [0]*6; dn0_t = [0]*6
    for gene, recs in by_gene.items():
        recs.sort(key=lambda r: r["ref_aa_pos"])
        clusters: list[list[dict[str, Any]]] = []
        for r in recs:
            if not clusters or r["ref_aa_pos"] - clusters[-1][-1]["ref_aa_pos"] > 2:
                clusters.append([r])
            else:
                clusters[-1].append(r)
        for cl in clusters:
            uniq = {r["acc"]: r for r in cl}
            if len(uniq) < 2: continue
            # Cap pairwise explosion at 15 genomes per site (deterministic sort)
            vals = [uniq[k] for k in sorted(uniq)[:15]]
            ur = _pair_div([v["up30"] for v in vals])
            dr1 = _pair_div([v["dn30_f1"] for v in vals])
            dr0 = _pair_div([v["dn30_f0"] for v in vals])
            if ur[1] == 0 or dr1[1] == 0: continue
            n_sites += 1
            for k in range(6):
                up_t[k] += ur[k]; dn1_t[k] += dr1[k]; dn0_t[k] += dr0[k]

    def _sum(t: list[int]) -> dict[str, Any]:
        d1, n1, d2, n2, d3, n3 = t
        p1 = d1/n1 if n1 else None; p2 = d2/n2 if n2 else None; p3 = d3/n3 if n3 else None
        p12 = (d1+d2)/(n1+n2) if (n1+n2) else None
        return {
            "d1": d1, "n1": n1, "p1": p1, "d2": d2, "n2": n2, "p2": p2,
            "d3": d3, "n3": n3, "p3": p3,
            "p3_over_p12": (p3 / p12) if (p3 is not None and p12) else None,
            "p3_vs_p12": fisher_or_ci(d3, n3 - d3, d1 + d2, (n1 + n2) - (d1 + d2)) if (n3 and n1 + n2) else None,
        }
    return {
        "n_shared_sites_ge2_genomes": n_sites,
        "upstream_30codons": _sum(up_t),
        "downstream_30codons_plus1_frame": _sum(dn1_t),
        "downstream_30codons_unshifted_frame0": _sum(dn0_t),
    }


def add_derived_flags(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["ends_C"] = (df["minus1_b3"] == "C").astype(int)
    df["ends_CC"] = ((df["minus1_b2"] == "C") & (df["minus1_b3"] == "C")).astype(int)
    df["is_CCC"] = (df["minus1_codon"] == "CCC").astype(int)
    df["single_C_noCC"] = ((df["minus1_b3"] == "C") & (df["minus1_b2"] != "C")).astype(int)
    df["ends_T"] = (df["minus1_b3"] == "T").astype(int)
    df["ends_A"] = (df["minus1_b3"] == "A").astype(int)
    df["ends_G"] = (df["minus1_b3"] == "G").astype(int)
    df["fourth_A"] = (df["fourth_base"] == "A").astype(int)
    df["fourth_G"] = (df["fourth_base"] == "G").astype(int)
    df["fourth_T"] = (df["fourth_base"] == "T").astype(int)
    df["fourth_C"] = (df["fourth_base"] == "C").astype(int)
    df["fourth_R"] = df["fourth_base"].isin(["A", "G"]).astype(int)
    df["b2_eq_b3"] = (df["minus1_b2"] == df["minus1_b3"]).astype(int)
    df["is_non_C_homodinucl"] = ((df["minus1_b2"] == df["minus1_b3"]) & (df["minus1_b3"] != "C")).astype(int)
    return df


def main() -> None:
    print("=== Conjecture #43 Pillar 3 (Full-Proteome v2): Frameshift Mechanism Audit ===")
    cohort = select_cohort()
    full_faa, full_dmnd, ref_seqs, gene_map = build_full_reference_db()

    # Ensure all genomes downloaded
    genome_paths: dict[str, Path] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(download_genome_fna, g["acc"], g.get("ncbi_asm_name")): g["acc"] for g in cohort}
        for fut in concurrent.futures.as_completed(futs):
            acc = futs[fut]; genome_paths[acc] = fut.result()

    # Load cached tRNAs + prepare canonical G37 & A37 queries for BLASTN verification
    trna_summary: dict[str, dict[str, Any]] = {}
    g37_rep_seq = a37_rep_seq = a37_cag465_seq = None
    for g in cohort:
        acc = g["acc"]
        hits = load_or_scan_trnas(acc, genome_paths[acc])
        gly_g37 = [t for t in hits if t["anticodon"] == "TCC" and t["pos37"] == "G"]
        gly_a37 = [t for t in hits if t["anticodon"] == "TCC" and t["pos37"] == "A"]
        arg_ccg = [t for t in hits if t["anticodon"] == "CCG"]
        trp_cca = [t for t in hits if t["anticodon"] == "CCA"]
        if gly_g37 and g37_rep_seq is None:
            g37_rep_seq = gly_g37[0]["seq"]
        if gly_a37 and a37_rep_seq is None and g["design_group"] == "TANB77_CAG508":
            a37_rep_seq = gly_a37[0]["seq"]
        trna_summary[acc] = {
            "total_trnas": len(hits),
            "n_gly_ucc_g37": len(gly_g37),
            "n_gly_ucc_a37": len(gly_a37),
            "n_arg_ccg": len(arg_ccg),
            "n_trp_cca": len(trp_cca),
        }

    # Run multi-query BLASTN tRNA-Gly(UCC) verification (up to 8 diverse G37 queries + A37 ref)
    # on all 16 branch, all 9 RGIG9151, and any genome where cloverleaf scanner missed G37!
    g37_queries: list[tuple[str, str]] = []
    seen_q_seqs: set[str] = set()
    for g in cohort:
        if trna_summary[g["acc"]]["n_gly_ucc_g37"] > 0:
            hits = load_or_scan_trnas(g["acc"], genome_paths[g["acc"]])
            for t in hits:
                if t["anticodon"] == "TCC" and t["pos37"] == "G" and t["seq"] not in seen_q_seqs:
                    g37_queries.append((g["acc"], t["seq"]))
                    seen_q_seqs.add(t["seq"])
                    break
        if len(g37_queries) >= 8:
            break
    assert g37_queries and a37_rep_seq
    q_fa = CACHE_DIR / "trna_gly_ucc_queries.fa"
    q_lines = [f">GlyUCC_G37_{acc}\n{seq}" for acc, seq in g37_queries] + [f">GlyUCC_A37_ref\n{a37_rep_seq}"]
    q_fa.write_text("\n".join(q_lines) + "\n")
    bn_cache_fp = CACHE_DIR / "trna_blastn_verify_v2.json"
    bn_map: dict[str, dict[str, Any]] = json.loads(bn_cache_fp.read_text()) if bn_cache_fp.exists() else {}
    need_bn = [
        g["acc"] for g in cohort
        if g["acc"] not in bn_map and (
            g["design_group"] in ("CAG465_branch_listed", "RGIG9151")
            or trna_summary[g["acc"]]["n_gly_ucc_g37"] == 0
        )
    ]
    for acc in need_bn:
        bn_map[acc] = blastn_verify_trna_gly(acc, genome_paths[acc], q_fa)
    if need_bn:
        bn_cache_fp.write_text(json.dumps(bn_map, indent=2))

    # Assign verified clade labels
    for g in cohort:
        acc = g["acc"]
        ts = trna_summary[acc]
        bn = bn_map.get(acc, {"blastn_g37": 0, "blastn_a37": 0, "blastn_loops": []})
        ts["blastn_g37"] = bn["blastn_g37"]
        ts["blastn_a37"] = bn["blastn_a37"]
        ts["blastn_loops"] = bn["blastn_loops"]
        has_g37 = (ts["n_gly_ucc_g37"] > 0) or (bn["blastn_g37"] > 0)
        if g["design_group"] == "Oscillospirales_ctrl":
            g["clade_verified"] = "Oscillospirales_ctrl"
        elif g["design_group"] == "RGIG9151":
            g["clade_verified"] = "RGIG9151"
        elif g["design_group"] == "CAG465_branch_listed":
            g["clade_verified"] = "CAG465_G37minus" if not has_g37 else "CAG465_branch_G37pos_UNEXPECTED"
        else:
            g["clade_verified"] = "TANB77_G37plus" if has_g37 else "TANB77_other_noG37_found"

    print("[tRNA verified] clades:", Counter(g["clade_verified"] for g in cohort))
    for g in cohort:
        if g["design_group"] != "Oscillospirales_ctrl" and g["clade_verified"] in ("TANB77_other_noG37_found", "CAG465_branch_G37pos_UNEXPECTED"):
            print("  NOTE:", g["acc"], g["design_group"], g["clade_verified"], trna_summary[g["acc"]])

    # Run full-proteome DIAMOND blastx across all 80 genomes (2 concurrent workers * 4 threads)
    print(f"[diamond_full] Aligning {len(cohort)} genomes against {len(ref_seqs)} Bsub168+Cdiff630 proteins...")
    t0 = time.time()
    tsv_paths: dict[str, Path] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_diamond_full, g["acc"], genome_paths[g["acc"]], full_dmnd): g["acc"] for g in cohort}
        done_n = 0
        for fut in concurrent.futures.as_completed(futs):
            acc = futs[fut]; tsv_paths[acc] = fut.result(); done_n += 1
            if done_n % 20 == 0 or done_n == len(cohort):
                print(f"  ... diamond {done_n}/{len(cohort)} ({time.time()-t0:.0f}s)")

    # Parse all 80 full-proteome alignment outputs
    print("[parse] Parsing alignments + codon-blind BLOSUM62 re-anchoring...")
    meta_by_acc = {g["acc"]: g for g in cohort}
    all_results: list[dict[str, Any]] = []
    for i, g in enumerate(cohort, 1):
        res = parse_genome_full(g, genome_paths[g["acc"]], tsv_paths[g["acc"]], ref_seqs, gene_map)
        all_results.append(res)
        if i % 20 == 0 or i == len(cohort):
            print(f"  ... parsed {i}/{len(cohort)}")

    # Build DataFrames
    brk_rows, ctrl_rows, all_flanks = [], [], []
    for res in all_results:
        g = meta_by_acc[res["acc"]]
        for b in res["breaks"]:
            b["design_group"] = g["design_group"]
            b["clade_verified"] = g["clade_verified"]
            b["family"] = g["family"]
            b["gc"] = g["gc"]
            brk_rows.append(b)
        for u in res["unbroken_ggn"]:
            u["design_group"] = g["design_group"]
            u["clade_verified"] = g["clade_verified"]
            u["family"] = g["family"]
            u["gc"] = g["gc"]
            ctrl_rows.append(u)
        all_flanks.extend(res["cggn_flanks"])

    df_brk = pd.DataFrame(brk_rows)
    df_ctrl = add_derived_flags(pd.DataFrame(ctrl_rows))
    df_p1 = add_derived_flags(df_brk[df_brk["fs_type"] == "+1"].copy())
    df_m1 = df_brk[df_brk["fs_type"] == "-1"].copy()

    # Primary C-GGN break set (codon-blind BLOSUM62-optimal!)
    df_cggn = df_p1[df_p1["motif_class"] == "C-GGN"].copy()
    df_cggn["site_id"] = assign_independent_site_ids(df_cggn)
    site_counts = df_cggn.groupby("site_id")["acc"].nunique().to_dict()
    df_cggn["n_genomes_sharing_site"] = df_cggn["site_id"].map(site_counts)
    df_cggn["is_shared_ge2"] = (df_cggn["n_genomes_sharing_site"] >= 2).astype(int)

    # Save catalog TSV (all +1 and -1 breaks with site_id)
    df_p1_out = df_p1.merge(df_cggn[["site_id", "n_genomes_sharing_site"]], left_index=True, right_index=True, how="left")
    cat_cols = [
        "acc", "clade_verified", "design_group", "family", "gc", "contig", "strand",
        "gene", "sseqid", "ref_aa_pos", "site_id", "n_genomes_sharing_site", "fs_type",
        "pident", "hsp_len_aa", "phase_raw", "phase_b62", "motif_class",
        "b62_opt_score", "b62_raw_score", "b62_delta_aa",
        "cgg_in_pm6", "cgg_anchor_valid", "cgg_anc_m1", "cgg_anc_4th", "cgg_anc_ref_aa",
        "skipped_base", "a_site_codon", "plus1_codon", "fourth_base",
        "minus1_codon", "minus1_aa", "c_run_before_skipped", "is_g34_decoded",
        "ref_aa_plus1", "flank_stops_up10", "flank_stops_dn10_f1", "flank_stops_dn10_f0",
        "flank_id_l", "flank_id_r", "psite_single_score", "psite_single_pos12_ok",
        "psite_single_pos23_ok", "psite_g34_score", "psite_g34_pos12_ok",
        "psite_g34_pos23_ok", "equiv_len", "n_fs_in_hsp", "context_dna",
    ]
    df_cat = pd.concat([df_p1_out, df_m1], ignore_index=True)
    for col in cat_cols:
        if col not in df_cat.columns:
            df_cat[col] = ""
    catalog_path = DATA_DIR / "p3_cggn_breaks_catalog.tsv"
    df_cat[cat_cols].sort_values(["fs_type", "clade_verified", "acc", "gene", "ref_aa_pos"]).to_csv(catalog_path, sep="\t", index=False)

    # Per-genome summary
    per_genome = []
    for res in all_results:
        acc = res["acc"]; g = meta_by_acc[acc]; ts = trna_summary[acc]
        cc = res["codon_counts"]
        n_cod = sum(cc.values())
        n_arg = sum(cc.get(c, 0) for c in ("CGA", "CGC", "CGG", "CGT", "AGA", "AGG"))
        n_cgg = cc.get("CGG", 0); n_ugg = cc.get("TGG", 0)
        n_ggn = sum(cc.get("GG" + b, 0) for b in "ACGT")
        gp1 = df_p1[df_p1["acc"] == acc]
        gm1 = df_m1[df_m1["acc"] == acc]
        per_genome.append({
            **g, **{k: v for k, v in ts.items() if k != "blastn_loops"},
            "n_hsps": res["n_hsps"], "n_unique_proteins": res["n_unique_genes"],
            "total_aa_aligned": res["total_aa_aligned"], "cigar_fail": res["cigar_fail"],
            "n_unbroken_codons": n_cod, "n_unbroken_arg": n_arg,
            "n_unbroken_cgg": n_cgg, "cgg_per_1000_codons": 1000.0 * n_cgg / max(1, n_cod),
            "cgg_frac_of_arg": n_cgg / max(1, n_arg),
            "n_unbroken_ugg": n_ugg, "ugg_per_1000_codons": 1000.0 * n_ugg / max(1, n_cod),
            "n_unbroken_ggn": n_ggn,
            "n_fs_plus1_valid": len(gp1), "n_fs_minus1_valid": len(gm1),
            "n_fs_plus1_raw": res["total_raw_p1"], "n_fs_minus1_raw": res["total_raw_m1"],
            "n_cggn_breaks": int((gp1["motif_class"] == "C-GGN").sum()),
            "n_cgg_pm6": int(gp1["cgg_in_pm6"].sum()),
            "n_phase0_raw": int((gp1["phase_raw"] == "phase0_C-GGN").sum()),
            "n_phase0_b62": int((gp1["phase_b62"] == "phase0_C-GGN").sum()),
            "n_phase12_raw": int(gp1["phase_raw"].isin(["phase1_XC-GG", "phase2_XXC-G"]).sum()),
            "n_phase12_b62": int(gp1["phase_b62"].isin(["phase1_XC-GG", "phase2_XXC-G"]).sum()),
            "n_uggn_breaks": int((gp1["motif_class"] == "T-GGN").sum()),
            "n_ugga_breaks": int(((gp1["motif_class"] == "T-GGN") & (gp1["fourth_base"] == "A")).sum()),
            "n_aggn_breaks": int((gp1["motif_class"] == "A-GGN").sum()),
            "n_gggn_breaks": int((gp1["motif_class"] == "G-GGN").sum()),
            "rand_win_total": res["rand_win_total"], "rand_win_cgg": res["rand_win_cgg"],
        })
    df_gen = pd.DataFrame(per_genome)

    # ---- Test 1: Phase specificity, conserved AA, and purifying selection ----
    main_clades = ["TANB77_G37plus", "CAG465_G37minus", "TANB77_other_noG37_found"]
    df_p1_main = df_p1[df_p1["clade_verified"].isin(main_clades)]
    df_cggn_main = df_cggn[df_cggn["clade_verified"].isin(main_clades)]
    df_gen_main = df_gen[df_gen["clade_verified"].isin(main_clades)]
    group_map = {g["acc"]: g["clade_verified"] for g in cohort}

    phase_summary = {
        "n_main_genomes": int(len(df_gen_main)),
        "total_plus1_valid": int(len(df_p1_main)),
        "total_minus1_valid": int((df_m1["clade_verified"].isin(main_clades)).sum()),
        "cgg_in_pm6_count": int(df_p1_main["cgg_in_pm6"].sum()),
        "cgg_in_pm6_frac": float(df_p1_main["cgg_in_pm6"].mean()),
        "rand_win_cgg_count": int(df_gen_main["rand_win_cgg"].sum()),
        "rand_win_total": int(df_gen_main["rand_win_total"].sum()),
        "rand_win_cgg_frac": float(df_gen_main["rand_win_cgg"].sum() / max(1, df_gen_main["rand_win_total"].sum())),
        "phase_raw_counts": {k: int(v) for k, v in df_p1_main["phase_raw"].value_counts().items()},
        "phase_b62_counts": {k: int(v) for k, v in df_p1_main["phase_b62"].value_counts().items()},
        "top20_motifs_plus1": {k: int(v) for k, v in df_p1_main["motif_class"].value_counts().head(20).items()},
        "ref_aa_at_cggn_plus1_exact": {k: int(v) for k, v in df_cggn_main["ref_aa_plus1"].value_counts().head(12).items()},
        "frac_cggn_ref_aa_G": float((df_cggn_main["ref_aa_plus1"] == "G").mean()) if len(df_cggn_main) else 0.0,
        "cggn_by_clade": {k: int(v) for k, v in df_cggn["clade_verified"].value_counts().items()},
        "cggn_by_family": {k: int(v) for k, v in df_cggn["family"].value_counts().items()},
        "n_unique_independent_sites_main": int(df_cggn_main["site_id"].nunique()),
        "n_cggn_shared_ge2": int(df_cggn_main["is_shared_ge2"].sum()),
        "n_cggn_singleton": int((df_cggn_main["is_shared_ge2"] == 0).sum()),
        "flank_stop_rates_cggn": {
            "n_breaks": int(len(df_cggn_main)),
            "up10_any_stop": int((df_cggn_main["flank_stops_up10"] > 0).sum()),
            "dn10_f1_any_stop": int((df_cggn_main["flank_stops_dn10_f1"] > 0).sum()),
            "dn10_f0_any_stop": int((df_cggn_main["flank_stops_dn10_f0"] > 0).sum()),
            "dn10_f1_stop_codon_frac": float(df_cggn_main["flank_stops_dn10_f1"].sum() / max(1, 10 * len(df_cggn_main))),
            "dn10_f0_stop_codon_frac": float(df_cggn_main["flank_stops_dn10_f0"].sum() / max(1, 10 * len(df_cggn_main))),
        },
        "purifying_selection_shared_cggn": compute_purifying_selection(
            [f for f in all_flanks if group_map[f["acc"]] in main_clades]
        ),
    }

    # Build independent-site-level table (1 vote per site_id within each clade, modal codon/4th base!)
    def collapse_to_sites(df_sub: pd.DataFrame) -> pd.DataFrame:
        if len(df_sub) == 0:
            return df_sub.copy()
        rows = []
        for sid, g in df_sub.groupby("site_id"):
            def _mode(col: str) -> Any:
                return g[col].value_counts().index[0]
            rows.append({
                "site_id": sid,
                "acc": g["acc"].iloc[0],
                "gene": g["gene"].iloc[0],
                "n_genomes": int(g["acc"].nunique()),
                "fourth_base": _mode("fourth_base"),
                "minus1_codon": _mode("minus1_codon"),
                "minus1_aa": _mode("minus1_aa"),
                "minus1_b2": _mode("minus1_b2"),
                "minus1_b3": _mode("minus1_b3"),
                "ref_aa_plus1": _mode("ref_aa_plus1"),
                "is_g34_decoded": int(g["is_g34_decoded"].mean() >= 0.5),
                "psite_single_score": float(g["psite_single_score"].mean()),
                "psite_single_pos12_ok": int(g["psite_single_pos12_ok"].mean() >= 0.5),
                "psite_single_pos23_ok": int(g["psite_single_pos23_ok"].mean() >= 0.5),
                "psite_g34_score": float(g["psite_g34_score"].mean()),
                "psite_g34_pos12_ok": int(g["psite_g34_pos12_ok"].mean() >= 0.5),
                "psite_g34_pos23_ok": int(g["psite_g34_pos23_ok"].mean() >= 0.5),
            })
        return add_derived_flags(pd.DataFrame(rows))

    # Helper for Test A & Test B
    def eval_subset(label: str, sb: pd.DataFrame, sc: pd.DataFrame, do_cmh_genome: bool = True) -> dict[str, Any]:
        out: dict[str, Any] = {
            "label": label,
            "n_genomes_brk": int(sb["acc"].nunique()) if len(sb) else 0,
            "n_rows": int(len(sb)),
            "n_unbroken_ggn": int(len(sc)),
        }
        if len(sb) == 0 or len(sc) == 0:
            return out
        b4 = {b: int((sb["fourth_base"] == b).sum()) for b in "AGTC"}
        c4 = {b: int((sc["fourth_base"] == b).sum()) for b in "AGTC"}
        chi2, p_chi4, _, _ = stats.chi2_contingency([[b4[b] for b in "AGTC"], [c4[b] for b in "AGTC"]])
        out["fourth_base_brk"] = b4
        out["fourth_base_ctrl"] = c4
        out["fourth_base_brk_frac"] = {b: b4[b] / len(sb) for b in "AGTC"}
        out["fourth_base_ctrl_frac"] = {b: c4[b] / len(sc) for b in "AGTC"}
        out["fourth_base_chi2"] = float(chi2); out["fourth_base_chi2_p"] = float(p_chi4)
        out["fourth_A_vs_other"] = fisher_or_ci(b4["A"], len(sb) - b4["A"], c4["A"], len(sc) - c4["A"])
        out["fourth_G_vs_other"] = fisher_or_ci(b4["G"], len(sb) - b4["G"], c4["G"], len(sc) - c4["G"])
        out["fourth_R_vs_Y"] = fisher_or_ci(b4["A"]+b4["G"], b4["T"]+b4["C"], c4["A"]+c4["G"], c4["T"]+c4["C"])
        out["fourth_A_vs_T"] = fisher_or_ci(b4["A"], b4["T"], c4["A"], c4["T"])
        if do_cmh_genome:
            out["fourth_A_cmh_genome"] = cmh_stratified_or(sb, sc, "fourth_A", "acc")
            out["fourth_R_cmh_genome"] = cmh_stratified_or(sb, sc, "fourth_R", "acc")
        metrics = [
            "ends_C", "ends_CC", "is_CCC", "single_C_noCC", "ends_T", "ends_A", "ends_G",
            "is_g34_decoded", "b2_eq_b3", "is_non_C_homodinucl",
            "psite_single_pos12_ok", "psite_single_pos23_ok",
            "psite_g34_pos12_ok", "psite_g34_pos23_ok",
        ]
        for met in metrics:
            a = int(sb[met].sum()); b = int(len(sb) - a)
            c = int(sc[met].sum()); d = int(len(sc) - c)
            rec = fisher_or_ci(a, b, c, d)
            if do_cmh_genome:
                rec["cmh_by_genome"] = cmh_stratified_or(sb, sc, met, "acc")
            rec["cmh_by_minus1_aa"] = cmh_stratified_or(sb, sc, met, "minus1_aa")
            out[f"psite_{met}"] = rec
        for scol in ("psite_single_score", "psite_g34_score"):
            vb = sb[scol].to_numpy(float); vc = sc[scol].to_numpy(float)
            out[f"{scol}_summary"] = {
                "mean_brk": float(vb.mean()), "mean_ctrl": float(vc.mean()),
                "median_brk": float(np.median(vb)), "median_ctrl": float(np.median(vc)),
                "mwu_p": float(stats.mannwhitneyu(vb, vc).pvalue),
            }
        # Top enriched -1 codons (count >= 3)
        cb = sb["minus1_codon"].value_counts(); cc = sc["minus1_codon"].value_counts()
        cod_e = []
        for cod in sorted(set(cb.index) | set(cc.index)):
            a = int(cb.get(cod, 0))
            if a < 3: continue
            c = int(cc.get(cod, 0))
            ft = fisher_or_ci(a, len(sb) - a, c, len(sc) - c)
            cod_e.append({
                "codon": cod, "aa": CODON_TO_AA.get(cod, "?"), "n_brk": a, "n_ctrl": c,
                "frac_brk": ft["frac_row0"], "frac_ctrl": ft["frac_row1"],
                "or": ft["or_haldane"], "p": ft["p_fisher"],
                "psite_single": PSITE_SINGLE.get(cod, {}).get("total_score"),
                "psite_g34": PSITE_G34.get(cod, {}).get("total_score"),
            })
        cod_e.sort(key=lambda r: -r["or"])
        out["top_minus1_codons"] = cod_e[:20]
        # Top enriched -1 amino acids
        ab = sb["minus1_aa"].value_counts(); ac = sc["minus1_aa"].value_counts()
        aa_e = []
        for aa in sorted(set(ab.index) | set(ac.index)):
            a = int(ab.get(aa, 0))
            if a < 3: continue
            c = int(ac.get(aa, 0))
            ft = fisher_or_ci(a, len(sb) - a, c, len(sc) - c)
            aa_e.append({"aa": aa, "n_brk": a, "n_ctrl": c, "frac_brk": ft["frac_row0"], "frac_ctrl": ft["frac_row1"], "or": ft["or_haldane"], "p": ft["p_fisher"]})
        aa_e.sort(key=lambda r: -r["or"])
        out["top_minus1_aas"] = aa_e[:12]
        return out

    b_g37 = df_cggn[df_cggn["clade_verified"] == "TANB77_G37plus"]
    c_g37 = df_ctrl[df_ctrl["clade_verified"] == "TANB77_G37plus"]
    b_m37 = df_cggn[df_cggn["clade_verified"] == "CAG465_G37minus"]
    c_m37 = df_ctrl[df_ctrl["clade_verified"] == "CAG465_G37minus"]
    b_g37_465 = b_g37[b_g37["family"] == "f__CAG-465"]
    c_g37_465 = c_g37[c_g37["family"] == "f__CAG-465"]
    b_g37_508 = b_g37[b_g37["family"] == "f__CAG-508"]
    c_g37_508 = c_g37[c_g37["family"] == "f__CAG-508"]
    b_g37_clean = b_g37[(b_g37["flank_stops_up10"] == 0) & (b_g37["flank_stops_dn10_f1"] == 0) & (b_g37["pident"] >= 30.0)]
    b_m37_clean = b_m37[(b_m37["flank_stops_up10"] == 0) & (b_m37["flank_stops_dn10_f1"] == 0) & (b_m37["pident"] >= 30.0)]

    # Independent site-level tables (eliminating phylogenetic pseudoreplication!)
    s_g37 = collapse_to_sites(b_g37)
    s_m37 = collapse_to_sites(b_m37)
    s_g37_465 = collapse_to_sites(b_g37_465)
    s_g37_508 = collapse_to_sites(b_g37_508)

    # Also Anthropic pm6 unique CGG anchor sensitivity check!
    def build_pm6_anchor_df(df_sub_p1: pd.DataFrame) -> pd.DataFrame:
        sub = df_sub_p1[(df_sub_p1["cgg_anchor_valid"] == 1) & (df_sub_p1["cgg_anc_m1"].str.len() == 3) & (df_sub_p1["cgg_anc_4th"].str.len() == 1)].copy()
        sub["minus1_codon"] = sub["cgg_anc_m1"]
        sub["minus1_aa"] = sub["minus1_codon"].map(lambda c: CODON_TO_AA.get(c, "*"))
        sub["minus1_b2"] = sub["minus1_codon"].str[1]
        sub["minus1_b3"] = sub["minus1_codon"].str[2]
        sub["fourth_base"] = sub["cgg_anc_4th"]
        sub["is_g34_decoded"] = sub["minus1_codon"].isin(G34_DECODED_CODONS).astype(int)
        sub["psite_single_score"] = sub["minus1_codon"].map(lambda c: PSITE_SINGLE.get(c, {}).get("total_score", 0.0))
        sub["psite_single_pos12_ok"] = sub["minus1_codon"].map(lambda c: int(PSITE_SINGLE.get(c, {}).get("pos12_ok", False)))
        sub["psite_single_pos23_ok"] = sub["minus1_codon"].map(lambda c: int(PSITE_SINGLE.get(c, {}).get("pos23_ok", False)))
        sub["psite_g34_score"] = sub["minus1_codon"].map(lambda c: PSITE_G34.get(c, {}).get("total_score", 0.0))
        sub["psite_g34_pos12_ok"] = sub["minus1_codon"].map(lambda c: int(PSITE_G34.get(c, {}).get("pos12_ok", False)))
        sub["psite_g34_pos23_ok"] = sub["minus1_codon"].map(lambda c: int(PSITE_G34.get(c, {}).get("pos23_ok", False)))
        return add_derived_flags(sub)

    pm6_g37 = build_pm6_anchor_df(df_p1[df_p1["clade_verified"] == "TANB77_G37plus"])
    pm6_m37 = build_pm6_anchor_df(df_p1[df_p1["clade_verified"] == "CAG465_G37minus"])

    subset_results = {
        "G37plus_all_breaks": eval_subset("G37plus_all_breaks", b_g37, c_g37, True),
        "G37plus_CAG508_breaks": eval_subset("G37plus_CAG508_breaks", b_g37_508, c_g37_508, True),
        "G37plus_CAG465_breaks": eval_subset("G37plus_CAG465_breaks", b_g37_465, c_g37_465, True),
        "CAG465_G37minus_breaks": eval_subset("CAG465_G37minus_breaks", b_m37, c_m37, True),
        "G37plus_clean_breaks": eval_subset("G37plus_clean_breaks", b_g37_clean, c_g37, True),
        "CAG465_G37minus_clean_breaks": eval_subset("CAG465_G37minus_clean_breaks", b_m37_clean, c_m37, True),
        "G37plus_INDEP_SITES": eval_subset("G37plus_INDEP_SITES", s_g37, c_g37, False),
        "G37plus_CAG508_INDEP_SITES": eval_subset("G37plus_CAG508_INDEP_SITES", s_g37_508, c_g37_508, False),
        "G37plus_CAG465_INDEP_SITES": eval_subset("G37plus_CAG465_INDEP_SITES", s_g37_465, c_g37_465, False),
        "CAG465_G37minus_INDEP_SITES": eval_subset("CAG465_G37minus_INDEP_SITES", s_m37, c_m37, False),
        "G37plus_pm6_anchor_sens": eval_subset("G37plus_pm6_anchor_sens", pm6_g37, c_g37, True),
        "CAG465_G37minus_pm6_anchor_sens": eval_subset("CAG465_G37minus_pm6_anchor_sens", pm6_m37, c_m37, True),
        "G37plus_singleton": eval_subset("G37plus_singleton", b_g37[b_g37["is_shared_ge2"] == 0], c_g37, True),
        "G37plus_shared_ge2": eval_subset("G37plus_shared_ge2", b_g37[b_g37["is_shared_ge2"] == 1], c_g37, True),
    }

    # Head-to-head G37+ vs CAG-465 (G37-) — BOTH break-level AND independent-site-level AND within-CAG-465!
    def head_to_head(brk1: pd.DataFrame, brk2: pd.DataFrame, ctrl1: pd.DataFrame, ctrl2: pd.DataFrame, tag: str, do_cluster_logit: bool = True) -> dict[str, Any]:
        h2h: dict[str, Any] = {"comparison": tag, "n1": len(brk1), "n2": len(brk2)}
        if len(brk1) == 0 or len(brk2) == 0:
            return h2h
        for m in ["fourth_A", "fourth_R", "fourth_G", "ends_C", "ends_CC", "is_CCC", "single_C_noCC",
                  "is_g34_decoded", "ends_T", "ends_A", "ends_G", "b2_eq_b3",
                  "psite_single_pos12_ok", "psite_single_pos23_ok",
                  "psite_g34_pos12_ok", "psite_g34_pos23_ok"]:
            a1, b1 = int(brk1[m].sum()), int(len(brk1) - brk1[m].sum())
            a2, b2 = int(brk2[m].sum()), int(len(brk2) - brk2[m].sum())
            c1, d1 = int(ctrl1[m].sum()), int(len(ctrl1) - ctrl1[m].sum())
            c2, d2 = int(ctrl2[m].sum()), int(len(ctrl2) - ctrl2[m].sum())
            rec: dict[str, Any] = {
                "direct_brk1_vs_brk2": fisher_or_ci(a1, b1, a2, b2),
                "woolf_ratio_of_ORs_1_over_2": woold_roor_test((a1, b1, c1, d1), (a2, b2, c2, d2)),
            }
            if do_cluster_logit and min(a1, b1, a2, b2) >= 2:
                # Exact frequency-weighted grouped Binomial GLM (mathematically identical to row-level logit, ~1000x faster!)
                tmp = pd.concat([
                    brk1[[m, "acc", "minus1_aa"]].assign(is_brk=1, is_g37p=1),
                    ctrl1[[m, "acc", "minus1_aa"]].assign(is_brk=0, is_g37p=1),
                    brk2[[m, "acc", "minus1_aa"]].assign(is_brk=1, is_g37p=0),
                    ctrl2[[m, "acc", "minus1_aa"]].assign(is_brk=0, is_g37p=0),
                ], ignore_index=True)
                grp_cols = ["acc", "is_g37p", m] if m.startswith("fourth_") else ["acc", "is_g37p", m, "minus1_aa"]
                gdf = tmp.groupby(grp_cols, observed=True)["is_brk"].agg(k="sum", n="count").reset_index()
                gdf["prop"] = gdf["k"] / gdf["n"]
                formula = f"prop ~ {m} * is_g37p" if m.startswith("fourth_") else f"prop ~ {m} * is_g37p + C(minus1_aa)"
                try:
                    fit = smf.glm(
                        formula, data=gdf,
                        family=sm.families.Binomial(),
                        freq_weights=gdf["n"],
                    ).fit(maxiter=100, cov_type="cluster", cov_kwds={"groups": gdf["acc"]})
                    term = f"{m}:is_g37p"
                    coef, se, pv = float(fit.params[term]), float(fit.bse[term]), float(fit.pvalues[term])
                    converged = bool(fit.converged)
                    if converged and math.isfinite(coef) and math.isfinite(se) and abs(coef) < 12 and se < 5:
                        rec["cluster_logit_interaction"] = {
                            "converged": True,
                            "ratio_of_ORs_G37p_over_G37m": math.exp(coef),
                            "ci95_low": math.exp(coef - 1.959963984540054 * se),
                            "ci95_high": math.exp(coef + 1.959963984540054 * se),
                            "p_cluster_wald": pv,
                        }
                    else:
                        rec["cluster_logit_interaction"] = {"converged": False}
                except Exception as exc:
                    rec["cluster_logit_interaction"] = {"error": str(exc)}
            h2h[m] = rec
        return h2h

    h2h_all_breaks = head_to_head(b_g37, b_m37, c_g37, c_m37, "G37plus_all_vs_CAG465_G37minus_breaks", True)
    h2h_cag465_breaks = head_to_head(b_g37_465, b_m37, c_g37_465, c_m37, "G37plus_CAG465_vs_CAG465_G37minus_breaks", True)
    h2h_all_sites = head_to_head(s_g37, s_m37, c_g37, c_m37, "G37plus_all_vs_CAG465_G37minus_INDEP_SITES", False)
    h2h_cag465_sites = head_to_head(s_g37_465, s_m37, c_g37_465, c_m37, "G37plus_CAG465_vs_CAG465_G37minus_INDEP_SITES", False)

    # Test B2: Within-G37+ compensatory trade-off (is CGGA higher when -1 is NOT slippery/ends_C?)
    b2_tradeoff = {}
    for label, sub in [("breaks", b_g37), ("indep_sites", s_g37)]:
        for flag in ("ends_C", "single_C_noCC", "is_g34_decoded", "psite_g34_pos23_ok"):
            slip = sub[sub[flag] == 1]; noslip = sub[sub[flag] == 0]
            b2_tradeoff[f"{label}__{flag}"] = fisher_or_ci(
                int(slip["fourth_A"].sum()), int(len(slip) - slip["fourth_A"].sum()),
                int(noslip["fourth_A"].sum()), int(len(noslip) - noslip["fourth_A"].sum()),
            )

    # C-GGN rate by clade (genome-level!)
    cggn_rate_by_clade = {}
    for cl in ["TANB77_G37plus", "CAG465_G37minus", "TANB77_other_noG37_found", "RGIG9151", "Oscillospirales_ctrl"]:
        sg = df_gen[df_gen["clade_verified"] == cl]
        if len(sg) == 0: continue
        rates = (sg["n_cggn_breaks"] / sg["n_unbroken_ggn"].clip(lower=1)).to_numpy(float) * 100.0
        cggn_rate_by_clade[cl] = {
            "n_genomes": int(len(sg)), "total_cggn": int(sg["n_cggn_breaks"].sum()),
            "total_unbroken_ggn": int(sg["n_unbroken_ggn"].sum()),
            "pooled_pct_of_ggn": float(100.0 * sg["n_cggn_breaks"].sum() / max(1, sg["n_unbroken_ggn"].sum())),
            "median_pct_per_genome": float(np.median(rates)),
            "iqr_pct_per_genome": [float(np.percentile(rates, 25)), float(np.percentile(rates, 75))],
            "mean_gc": float(sg["gc"].mean()), "mean_comp": float(sg["comp"].mean()),
        }
    r_g37 = (df_gen[df_gen["clade_verified"]=="TANB77_G37plus"]["n_cggn_breaks"] / df_gen[df_gen["clade_verified"]=="TANB77_G37plus"]["n_unbroken_ggn"].clip(lower=1)).to_numpy()
    r_m37 = (df_gen[df_gen["clade_verified"]=="CAG465_G37minus"]["n_cggn_breaks"] / df_gen[df_gen["clade_verified"]=="CAG465_G37minus"]["n_unbroken_ggn"].clip(lower=1)).to_numpy()
    r_g37_465 = (df_gen[(df_gen["clade_verified"]=="TANB77_G37plus") & (df_gen["family"]=="f__CAG-465")]["n_cggn_breaks"] / df_gen[(df_gen["clade_verified"]=="TANB77_G37plus") & (df_gen["family"]=="f__CAG-465")]["n_unbroken_ggn"].clip(lower=1)).to_numpy()
    cggn_rate_mwu = {
        "G37p_all_vs_G37m_p": float(stats.mannwhitneyu(r_g37, r_m37).pvalue) if len(r_g37) and len(r_m37) else None,
        "G37p_CAG465_vs_G37m_p": float(stats.mannwhitneyu(r_g37_465, r_m37).pvalue) if len(r_g37_465) and len(r_m37) else None,
    }

    # Test C: orphan CGG completeness
    orphan_cgg = {}
    for cl in ["TANB77_G37plus", "CAG465_G37minus", "TANB77_other_noG37_found", "RGIG9151", "Oscillospirales_ctrl"]:
        sg = df_gen[df_gen["clade_verified"] == cl]
        if len(sg) == 0: continue
        tc, ta, tgg, tug, tggn = int(sg["n_unbroken_codons"].sum()), int(sg["n_unbroken_arg"].sum()), int(sg["n_unbroken_cgg"].sum()), int(sg["n_unbroken_ugg"].sum()), int(sg["n_unbroken_ggn"].sum())
        orphan_cgg[cl] = {
            "n_genomes": int(len(sg)), "n_unbroken_codons": tc, "n_unbroken_arg": ta,
            "n_unbroken_cgg": tgg, "cgg_per_1000_codons": 1000.0 * tgg / max(1, tc),
            "cgg_frac_of_arg": tgg / max(1, ta),
            "genomes_with_zero_unbroken_cgg": int((sg["n_unbroken_cgg"] == 0).sum()),
            "n_unbroken_ugg": tug, "ugg_per_1000_codons": 1000.0 * tug / max(1, tc),
            "n_unbroken_ggn": tggn,
            "n_arg_ccg_genomes": int((sg["n_arg_ccg"] > 0).sum()),
            "n_trp_cca_genomes": int((sg["n_trp_cca"] > 0).sum()),
            "n_gly_ucc_g37_genomes": int(((sg["n_gly_ucc_g37"] > 0) | (sg["blastn_g37"] > 0)).sum()),
        }

    # Test D: Follow-up #1 (T-GGN / UGGA, A-GGN, G-GGN)
    followup1 = {}
    for cl in ["TANB77_G37plus", "CAG465_G37minus", "TANB77_other_noG37_found", "RGIG9151", "Oscillospirales_ctrl"]:
        sg = df_gen[df_gen["clade_verified"] == cl]
        sp1 = df_p1[df_p1["clade_verified"] == cl]
        if len(sg) == 0: continue
        tggn, tugg = int(sg["n_unbroken_ggn"].sum()), int(sg["n_unbroken_ugg"].sum())
        c_cnt = int((sp1["motif_class"] == "C-GGN").sum())
        u_df = sp1[sp1["motif_class"] == "T-GGN"]
        u_nocgg = u_df[u_df["cgg_in_pm6"] == 0]
        a_cnt = int((sp1["motif_class"] == "A-GGN").sum())
        g_cnt = int((sp1["motif_class"] == "G-GGN").sum())
        u_4th = {b: int((u_df["fourth_base"] == b).sum()) for b in "AGTC"}
        u_nocgg_4th = {b: int((u_nocgg["fourth_base"] == b).sum()) for b in "AGTC"}
        u_sites = u_df.groupby(["gene", "ref_aa_pos"]).size()
        u_clean = int(((u_df["flank_stops_up10"] == 0) & (u_df["flank_stops_dn10_f1"] == 0)).sum())
        u_refG = int((u_df["ref_aa_plus1"] == "G").sum())
        followup1[cl] = {
            "n_genomes": int(len(sg)), "total_plus1_valid": int(len(sp1)),
            "total_minus1_valid": int(sg["n_fs_minus1_valid"].sum()),
            "n_unbroken_ggn": tggn, "n_unbroken_ugg": tugg,
            "C_GGN": c_cnt, "C_GGN_per_1000_ggn": 1000.0 * c_cnt / max(1, tggn),
            "T_GGN": len(u_df), "T_GGN_excl_cgg_pm6": len(u_nocgg),
            "T_GGN_excl_cgg_pm6_4th": u_nocgg_4th,
            "T_GGN_clean_nostop": u_clean, "T_GGN_refG": u_refG,
            "T_GGN_n_shared_sites_ge2": int((u_sites >= 2).sum()),
            "T_GGN_per_1000_ggn": 1000.0 * len(u_df) / max(1, tggn),
            "T_GGN_excl_cgg_pm6_per_1000_ugg": 1000.0 * len(u_nocgg) / max(1, tugg),
            "T_GGN_per_1000_ugg": 1000.0 * len(u_df) / max(1, tugg),
            "T_GGN_4th": u_4th,
            "A_GGN": a_cnt, "A_GGN_per_1000_ggn": 1000.0 * a_cnt / max(1, tggn),
            "G_GGN": g_cnt, "G_GGN_per_1000_ggn": 1000.0 * g_cnt / max(1, tggn),
            "other_plus1": int(len(sp1) - c_cnt - len(u_df) - a_cnt - g_cnt),
        }

    # Non-CGGN +1 homopolymer control (controls for assembly/DNA polymerase slippage!)
    non_cggn = df_p1_main[df_p1_main["motif_class"] != "C-GGN"]
    non_cggn_ctrl = {
        "n_non_cggn_plus1": int(len(non_cggn)),
        "skipped_base_counts": {k: int(v) for k, v in non_cggn["skipped_base"].value_counts().items()},
        "minus1_b3_counts": {k: int(v) for k, v in non_cggn["minus1_b3"].value_counts().items()},
        "frac_skipped_eq_minus1_b3": float((non_cggn["skipped_base"] == non_cggn["minus1_b3"]).mean()) if len(non_cggn) else None,
        "by_skipped_base": {
            b: {
                "n": int((non_cggn["skipped_base"] == b).sum()),
                "n_b3_eq_b": int(((non_cggn["skipped_base"] == b) & (non_cggn["minus1_b3"] == b)).sum()),
                "frac_b3_eq_b": float((non_cggn[non_cggn["skipped_base"] == b]["minus1_b3"] == b).mean()) if (non_cggn["skipped_base"] == b).sum() else None,
            } for b in "ACGT"
        },
        "C_GGN_vs_nonCGGN_C_minus1_ends_C": fisher_or_ci(
            int(df_cggn_main["ends_C"].sum()), int(len(df_cggn_main) - df_cggn_main["ends_C"].sum()),
            int((non_cggn[non_cggn["skipped_base"] == "C"]["minus1_b3"] == "C").sum()),
            int((non_cggn[non_cggn["skipped_base"] == "C"]["minus1_b3"] != "C").sum()),
        ),
    }

    # Write stats TSV
    # ---- Deep mechanistic extensions (TCN/CTN/CCN -1 motif, within-AA, Leu(UAG) pos37, genome-level CGGA, clean Follow-up #1) ----
    ctrl_m1_g37 = Counter(c_g37["minus1_codon"].value_counts().to_dict())
    ctrl_m1_465p = Counter(c_g37_465["minus1_codon"].value_counts().to_dict())
    ctrl_m1_465m = Counter(c_m37["minus1_codon"].value_counts().to_dict())
    tot_c_g37, tot_c_465p, tot_c_465m = sum(ctrl_m1_g37.values()), sum(ctrl_m1_465p.values()), sum(ctrl_m1_465m.values())

    marginal_m1_g37_sites: dict[str, Any] = {}
    for pos_i, plbl in ((0, "b1"), (1, "b2"), (2, "b3")):
        marginal_m1_g37_sites[plbl] = {}
        for base in "ACGT":
            a = int((s_g37["minus1_codon"].str[pos_i] == base).sum())
            c = sum(v for k, v in ctrl_m1_g37.items() if k[pos_i] == base)
            marginal_m1_g37_sites[plbl][base] = fisher_or_ci(a, len(s_g37) - a, c, tot_c_g37 - c)

    within_aa_m1_g37_sites: dict[str, Any] = {}
    for aa_sym, cods in [
        ("S", ["TCA", "TCT", "TCC", "TCG", "AGT", "AGC"]),
        ("L", ["CTT", "CTA", "CTC", "CTG", "TTA", "TTG"]),
        ("P", ["CCA", "CCT", "CCC", "CCG"]),
        ("V", ["GTT", "GTA", "GTC", "GTG"]),
        ("C", ["TGT", "TGC"]),
        ("F", ["TTT", "TTC"]),
        ("G", ["GGA", "GGT", "GGC", "GGG"]),
        ("A", ["GCA", "GCT", "GCC", "GCG"]),
        ("T", ["ACA", "ACT", "ACC", "ACG"]),
    ]:
        sb = s_g37[s_g37["minus1_codon"].isin(cods)]
        nb = len(sb); nc = sum(ctrl_m1_g37[x] for x in cods)
        within_aa_m1_g37_sites[aa_sym] = {
            x: fisher_or_ci(int((sb["minus1_codon"] == x).sum()), nb - int((sb["minus1_codon"] == x).sum()),
                            ctrl_m1_g37[x], nc - ctrl_m1_g37[x])
            for x in cods
        }

    tcc_box_tests: dict[str, Any] = {}
    box_defs = [
        ("TC_CT_CC_all", lambda c: c[:2] in ("TC", "CT", "CC")),
        ("TCN_Ser4", lambda c: c[:2] == "TC"),
        ("CTN_Leu4", lambda c: c[:2] == "CT"),
        ("CCN_Pro4", lambda c: c[:2] == "CC"),
        ("AGY_Ser2_ctrl", lambda c: c in ("AGT", "AGC")),
        ("TTR_Leu2_ctrl", lambda c: c in ("TTA", "TTG")),
        ("m1G37_CNN_boxes", lambda c: c[:2] in ("CC", "CT", "CG")),
        ("b2_in_CT", lambda c: c[1] in "CT"),
    ]
    for bname, bfn in box_defs:
        a = int(s_g37["minus1_codon"].map(bfn).sum())
        c = sum(v for k, v in ctrl_m1_g37.items() if bfn(k))
        tcc_box_tests[f"G37p_sites__{bname}"] = fisher_or_ci(a, len(s_g37) - a, c, tot_c_g37 - c)
        ap = int(b_g37_465["minus1_codon"].map(bfn).sum())
        am = int(pm6_m37["minus1_codon"].map(bfn).sum())
        tcc_box_tests[f"CAG465_G37p_vs_G37m_pm6__{bname}"] = fisher_or_ci(ap, len(b_g37_465) - ap, am, len(pm6_m37) - am)

    # Shared >= 2 vs singleton inside G37+
    sh_g37 = b_g37[b_g37["is_shared_ge2"] == 1]; sg_g37 = b_g37[b_g37["is_shared_ge2"] == 0]
    shared_vs_singleton_g37 = {
        "TC_CT_CC": fisher_or_ci(
            int(sh_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"]).sum()),
            int((~sh_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"])).sum()),
            int(sg_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"]).sum()),
            int((~sg_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"])).sum()),
        ),
        "TCN_Ser4": fisher_or_ci(
            int((sh_g37["minus1_codon"].str[:2] == "TC").sum()), int((sh_g37["minus1_codon"].str[:2] != "TC").sum()),
            int((sg_g37["minus1_codon"].str[:2] == "TC").sum()), int((sg_g37["minus1_codon"].str[:2] != "TC").sum()),
        ),
        "single_C_noCC": fisher_or_ci(
            int(sh_g37["single_C_noCC"].sum()), int(len(sh_g37) - sh_g37["single_C_noCC"].sum()),
            int(sg_g37["single_C_noCC"].sum()), int(len(sg_g37) - sg_g37["single_C_noCC"].sum()),
        ),
        "fourth_A": fisher_or_ci(
            int(sh_g37["fourth_A"].sum()), int(len(sh_g37) - sh_g37["fourth_A"].sum()),
            int(sg_g37["fourth_A"].sum()), int(len(sg_g37) - sg_g37["fourth_A"].sum()),
        ),
    }

    # tRNA-Leu(UAG) pos37 stratification inside G37+
    leu_p37_map: dict[str, str] = {}
    for g in cohort:
        if g["clade_verified"] != "TANB77_G37plus":
            continue
        hits = load_or_scan_trnas(g["acc"], genome_paths[g["acc"]])
        tags = sorted({h["pos37"] for h in hits if h["anticodon"] == "TAG"})
        leu_p37_map[g["acc"]] = "".join(tags) if tags else "NONE"
    b_g37_lp = b_g37.assign(leu_uag_p37=b_g37["acc"].map(leu_p37_map))
    leu_p37_summary = {}
    for lp_val, lsub in b_g37_lp.groupby("leu_uag_p37"):
        leu_p37_summary[str(lp_val)] = {
            "n_genomes": int(lsub["acc"].nunique()),
            "n_breaks": int(len(lsub)),
            "frac_CTN": float((lsub["minus1_codon"].str[:2] == "CT").mean()),
            "frac_CTT": float((lsub["minus1_codon"] == "CTT").mean()),
            "frac_TCN": float((lsub["minus1_codon"].str[:2] == "TC").mean()),
            "frac_CCN": float((lsub["minus1_codon"].str[:2] == "CC").mean()),
            "frac_TC_CT_CC": float(lsub["minus1_codon"].str[:2].isin(["TC", "CT", "CC"]).mean()),
            "frac_4th_A": float(lsub["fourth_A"].mean()),
        }

    # pm6 site-deduplicated + genome-level CGGA MWU
    pm6_g37_all = pm6_g37.copy()
    pm6_g37_465 = pm6_g37[pm6_g37["family"] == "f__CAG-465"].copy()
    pm6_m37_c = pm6_m37.copy()
    for psub in (pm6_g37_all, pm6_g37_465, pm6_m37_c):
        psub["site_id"] = assign_independent_site_ids(psub)
    def _pm6_site_stats(psub: pd.DataFrame) -> tuple[int, int, int]:
        st = psub.groupby("site_id").agg(
            f4=("fourth_base", lambda s: s.value_counts().index[0]),
            m1=("minus1_codon", lambda s: s.value_counts().index[0]),
        )
        return len(st), int((st["f4"] == "A").sum()), int((st["m1"].str[2] == "C").sum())
    n_sp_all, a_sp_all, c_sp_all = _pm6_site_stats(pm6_g37_all)
    n_sp_465, a_sp_465, c_sp_465 = _pm6_site_stats(pm6_g37_465)
    n_sm_465, a_sm_465, c_sm_465 = _pm6_site_stats(pm6_m37_c)
    gf_all = pm6_g37_all.groupby("acc")["fourth_A"].mean()
    gf_465 = pm6_g37_465.groupby("acc")["fourth_A"].mean()
    gf_m37 = pm6_m37_c.groupby("acc")["fourth_A"].mean()

    # Non-CGGN +1 TC+CT+CC control & exact T-GGN / A-GGN breakdown
    non_cggn_g37 = df_p1[(df_p1["clade_verified"] == "TANB77_G37plus") & (df_p1["cgg_in_pm6"] == 0)]
    tggn_all_df = df_p1[df_p1["motif_class"] == "T-GGN"]
    tggn_nocgg_df = tggn_all_df[tggn_all_df["cgg_in_pm6"] == 0]
    tggn_true_cand = tggn_nocgg_df[tggn_nocgg_df["gene"] != "WP_003426509.1"]
    aggn_all_df = df_p1[df_p1["motif_class"] == "A-GGN"]

    deep_ext = {
        "marginal_minus1_bases_G37p_sites": marginal_m1_g37_sites,
        "within_aa_synonymous_minus1_G37p_sites": within_aa_m1_g37_sites,
        "tc_ct_cc_box_tests": tcc_box_tests,
        "shared_ge2_vs_singleton_G37p": shared_vs_singleton_g37,
        "tRNA_Leu_UAG_pos37_stratification_G37p": leu_p37_summary,
        "non_cggn_plus1_G37p_tc_ct_cc_ctrl": {
            "n": int(len(non_cggn_g37)),
            "n_tc_ct_cc": int(non_cggn_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"]).sum()),
            "frac_tc_ct_cc": float(non_cggn_g37["minus1_codon"].str[:2].isin(["TC", "CT", "CC"]).mean()) if len(non_cggn_g37) else None,
        },
        "pm6_site_dedup_and_genome_level_cgga": {
            "G37p_all_sites": {"n_sites": n_sp_all, "n_4A": a_sp_all, "frac_4A": a_sp_all / max(1, n_sp_all), "n_xxC": c_sp_all, "frac_xxC": c_sp_all / max(1, n_sp_all)},
            "G37p_CAG465_sites": {"n_sites": n_sp_465, "n_4A": a_sp_465, "frac_4A": a_sp_465 / max(1, n_sp_465), "n_xxC": c_sp_465, "frac_xxC": c_sp_465 / max(1, n_sp_465)},
            "CAG465_G37m_sites": {"n_sites": n_sm_465, "n_4A": a_sm_465, "frac_4A": a_sm_465 / max(1, n_sm_465), "n_xxC": c_sm_465, "frac_xxC": c_sm_465 / max(1, n_sm_465)},
            "G37p_all_vs_G37m_sites_4A": fisher_or_ci(a_sp_all, n_sp_all - a_sp_all, a_sm_465, n_sm_465 - a_sm_465),
            "G37p_CAG465_vs_G37m_sites_4A": fisher_or_ci(a_sp_465, n_sp_465 - a_sp_465, a_sm_465, n_sm_465 - a_sm_465),
            "genome_level_4A_G37p_all": {"n_genomes": int(len(gf_all)), "mean": float(gf_all.mean()), "median": float(gf_all.median())},
            "genome_level_4A_G37p_CAG465": {"n_genomes": int(len(gf_465)), "mean": float(gf_465.mean()), "median": float(gf_465.median())},
            "genome_level_4A_G37m": {"n_genomes": int(len(gf_m37)), "mean": float(gf_m37.mean()), "median": float(gf_m37.median())},
            "genome_level_MWU_p_all_vs_G37m": float(stats.mannwhitneyu(gf_all, gf_m37).pvalue) if len(gf_all) and len(gf_m37) else None,
            "genome_level_MWU_p_CAG465_vs_G37m": float(stats.mannwhitneyu(gf_465, gf_m37).pvalue) if len(gf_465) and len(gf_m37) else None,
        },
        "followup1_T_GGN_artifact_audit": {
            "total_T_GGN_raw": int(len(tggn_all_df)),
            "n_adjacent_cgg_in_pm6": int((tggn_all_df["cgg_in_pm6"] == 1).sum()),
            "n_no_cgg_in_pm6": int(len(tggn_nocgg_df)),
            "n_WP_003426509_1_conserved_WA_misshift": int((tggn_nocgg_df["gene"] == "WP_003426509.1").sum()),
            "n_remaining_singleton_candidates": int(len(tggn_true_cand)),
            "n_remaining_stop_free": int(((tggn_true_cand["flank_stops_up10"] == 0) & (tggn_true_cand["flank_stops_dn10_f1"] == 0)).sum()),
            "n_remaining_stop_free_refG_TGGA": int(((tggn_true_cand["flank_stops_up10"] == 0) & (tggn_true_cand["flank_stops_dn10_f1"] == 0) & (tggn_true_cand["ref_aa_plus1"] == "G") & (tggn_true_cand["fourth_base"] == "A")).sum()),
            "remaining_candidates": tggn_true_cand[["acc", "clade_verified", "gene", "ref_aa_pos", "fourth_base", "minus1_codon", "ref_aa_plus1", "flank_stops_up10", "flank_stops_dn10_f1", "pident", "context_dna"]].to_dict(orient="records"),
            "A_GGN_total": int(len(aggn_all_df)),
            "A_GGN_adjacent_cgg_in_pm6": int((aggn_all_df["cgg_in_pm6"] == 1).sum()),
            "A_GGN_minus1_is_CGG": int((aggn_all_df["minus1_codon"] == "CGG").sum()),
        },
        "unresolved_noG37_manual_notes": {
            "GCA_964468015.1": "CAG-508; 45 C-GGN breaks (64.4% CGGA); follow-up multi-G37 BLASTN against CAG-508 G37 queries recovers CTTCCGA at 98.2% identity (55 nt).",
            "GCA_934130595.1": "Non-listed f__CAG-465; 0 C-GGN breaks, A37 CTTCCAA recovered, 0 G37 across all queries (behaves like a 17th CAG-465 G37- species).",
            "GCA_018714565.1": "f__CAG-508; 32 C-GGN breaks (78.1% CGGA), 3 A:ATTCCAG hits, 0 G37 found (likely MAG gap or divergent G37).",
            "GCA_944388575.1": "f__CAG-465; 41 C-GGN breaks (61.0% CGGA), 0 Gly-UCC hits at all (incomplete MAG).",
        },
    }

    stats_rows = []
    for k, sr in subset_results.items():
        if sr.get("n_rows", 0) == 0: continue
        for met, lbl in [
            ("fourth_A_vs_other", "4th_base_A_CGGA"), ("fourth_G_vs_other", "4th_base_G_CGGG"),
            ("fourth_R_vs_Y", "4th_base_R_CGGA_CGGG"), ("fourth_A_vs_T", "4th_base_A_vs_T"),
            ("psite_ends_C", "minus1_ends_C"), ("psite_ends_CC", "minus1_ends_CC"),
            ("psite_is_CCC", "minus1_is_CCC"), ("psite_single_C_noCC", "minus1_single_C_noCC"),
            ("psite_is_g34_decoded", "minus1_g34_decoded_box"),
            ("psite_ends_T", "minus1_ends_T"), ("psite_ends_A", "minus1_ends_A"),
            ("psite_ends_G", "minus1_ends_G"), ("psite_is_non_C_homodinucl", "minus1_nonC_homodinucl"),
            ("psite_psite_single_pos12_ok", "psite_single_pos12_ok"),
            ("psite_psite_single_pos23_ok", "psite_single_pos23_ok"),
            ("psite_psite_g34_pos12_ok", "psite_g34_pos12_ok"),
            ("psite_psite_g34_pos23_ok", "psite_g34_pos23_ok"),
        ]:
            d = sr[met]
            cg = d.get("cmh_by_genome", sr.get("fourth_A_cmh_genome", {}) if met == "fourth_A_vs_other" else (sr.get("fourth_R_cmh_genome", {}) if met == "fourth_R_vs_Y" else {}))
            ca = d.get("cmh_by_minus1_aa", {})
            stats_rows.append({
                "cohort": k, "metric": lbl, "n_brk": sr["n_rows"], "n_ctrl": sr["n_unbroken_ggn"],
                "brk_pos": d["table"][0][0], "ctrl_pos": d["table"][1][0],
                "frac_brk": round(d["frac_row0"], 5), "frac_ctrl": round(d["frac_row1"], 5),
                "or_unstrat": round(d["or_haldane"], 4), "ci95_lo": round(d["ci95_low"], 4),
                "ci95_hi": round(d["ci95_high"], 4), "p_fisher": d["p_fisher"],
                "cmh_genome_or": cg.get("cmh_or"), "cmh_genome_p": cg.get("p_cmh"),
                "cmh_aa_or": ca.get("cmh_or"), "cmh_aa_p": ca.get("p_cmh"),
            })
    for tk, tv in tcc_box_tests.items():
        cohort_lbl, met_lbl = tk.split("__", 1)
        stats_rows.append({
            "cohort": cohort_lbl, "metric": met_lbl,
            "n_brk": tv["table"][0][0] + tv["table"][0][1],
            "n_ctrl": tv["table"][1][0] + tv["table"][1][1],
            "brk_pos": tv["table"][0][0], "ctrl_pos": tv["table"][1][0],
            "frac_brk": round(tv["frac_row0"], 5), "frac_ctrl": round(tv["frac_row1"], 5),
            "or_unstrat": round(tv["or_haldane"], 4), "ci95_lo": round(tv["ci95_low"], 4),
            "ci95_hi": round(tv["ci95_high"], 4), "p_fisher": tv["p_fisher"],
            "cmh_genome_or": None, "cmh_genome_p": None, "cmh_aa_or": None, "cmh_aa_p": None,
        })
    for cl, fd in followup1.items():
        for mk, ml in [("T_GGN", "followup1_T_GGN_per_GGN"), ("T_GGN_excl_cgg_pm6", "followup1_T_GGN_noCGGpm6_per_GGN"), ("A_GGN", "followup1_A_GGN_per_GGN"), ("G_GGN", "followup1_G_GGN_per_GGN")]:
            ft_m = fisher_or_ci(fd[mk], max(0, fd["n_unbroken_ggn"] - fd[mk]), fd["C_GGN"], max(0, fd["n_unbroken_ggn"] - fd["C_GGN"]))
            stats_rows.append({
                "cohort": f"FOLLOWUP1_{cl}", "metric": ml, "n_brk": fd["total_plus1_valid"],
                "n_ctrl": fd["n_unbroken_ggn"], "brk_pos": fd[mk], "ctrl_pos": fd["C_GGN"],
                "frac_brk": round(fd[mk] / max(1, fd["n_unbroken_ggn"]), 6),
                "frac_ctrl": round(fd["C_GGN"] / max(1, fd["n_unbroken_ggn"]), 6),
                "or_unstrat": round(ft_m["or_haldane"], 6), "ci95_lo": round(ft_m["ci95_low"], 6),
                "ci95_hi": round(ft_m["ci95_high"], 6), "p_fisher": ft_m["p_fisher"],
                "cmh_genome_or": None, "cmh_genome_p": None, "cmh_aa_or": None, "cmh_aa_p": None,
            })
    stats_tsv = DATA_DIR / "p3_psite_and_4thbase_stats.tsv"
    pd.DataFrame(stats_rows).to_csv(stats_tsv, sep="\t", index=False)

    # Save strict RFC 8259 JSON
    result_obj = {
        "audit": "Conjecture #43 — Pillar 3 (Full-Proteome v2): Four-Base Decoding vs. +1 Ribosomal Frameshifting",
        "seed": SEED,
        "reference_species": [{"label": l, "accession": a} for l, a in REF_SPECIES],
        "n_reference_proteins": len(ref_seqs),
        "cohort_counts_by_design_group": {k: int(v) for k, v in Counter(g["design_group"] for g in cohort).items()},
        "cohort_counts_by_clade_verified": {k: int(v) for k, v in Counter(g["clade_verified"] for g in cohort).items()},
        "trna_blastn_verification_subset": bn_map,
        "phase_specificity_and_selection": phase_summary,
        "cggn_rate_by_clade": cggn_rate_by_clade,
        "cggn_rate_mwu_tests": cggn_rate_mwu,
        "subset_tests_4thbase_and_psite": subset_results,
        "head_to_head_G37p_all_vs_CAG465_G37m_breaks": h2h_all_breaks,
        "head_to_head_G37p_CAG465_vs_CAG465_G37m_breaks": h2h_cag465_breaks,
        "head_to_head_G37p_all_vs_CAG465_G37m_INDEP_SITES": h2h_all_sites,
        "head_to_head_G37p_CAG465_vs_CAG465_G37m_INDEP_SITES": h2h_cag465_sites,
        "test_b2_within_G37p_compensatory_tradeoff": b2_tradeoff,
        "test_c_orphan_cgg_by_clade": orphan_cgg,
        "test_d_followup1_uggn_by_clade": followup1,
        "non_cggn_plus1_homopolymer_control": non_cggn_ctrl,
        "deep_mechanistic_extensions": deep_ext,
        "per_genome_summary": per_genome,
    }
    json_path = RESULTS_DIR / "p3_frameshift_mechanism_audit.json"
    json_path.write_text(json.dumps(sanitize_json(result_obj), indent=2, allow_nan=False))

    # Crisp summary print
    print("\n=== PHASE SPECIFICITY & SELECTION (FULL PROTEOME) ===")
    print(f"  +1 valid={phase_summary['total_plus1_valid']}, -1 valid={phase_summary['total_minus1_valid']}")
    print(f"  cgg_in_pm6={phase_summary['cgg_in_pm6_count']}/{phase_summary['total_plus1_valid']} ({100*phase_summary['cgg_in_pm6_frac']:.1f}%) vs rand={phase_summary['rand_win_cgg_count']}/{phase_summary['rand_win_total']} ({100*phase_summary['rand_win_cgg_frac']:.4f}%)")
    print(f"  phase_raw={phase_summary['phase_raw_counts']}")
    print(f"  phase_b62={phase_summary['phase_b62_counts']}")
    print(f"  exact ref_aa at C-GGN: {phase_summary['ref_aa_at_cggn_plus1_exact']} (frac G={100*phase_summary['frac_cggn_ref_aa_G']:.1f}%)")
    print(f"  indep sites={phase_summary['n_unique_independent_sites_main']}, shared>=2={phase_summary['n_cggn_shared_ge2']}, singleton={phase_summary['n_cggn_singleton']}")
    print(f"  clades C-GGN={phase_summary['cggn_by_clade']}")
    ps_sel = phase_summary["purifying_selection_shared_cggn"]
    print(f"  purifying sel ({ps_sel['n_shared_sites_ge2_genomes']} shared sites): "
          f"UP p3/p12={ps_sel['upstream_30codons']['p3_over_p12']:.2f} | "
          f"DN(+1) p3/p12={ps_sel['downstream_30codons_plus1_frame']['p3_over_p12']:.2f} | "
          f"DN(0) p3/p12={ps_sel['downstream_30codons_unshifted_frame0']['p3_over_p12']:.2f}")

    print("\n=== KEY COMPARISONS: 4TH BASE & P-SITE SLIPPAGE ===")
    for k in ("G37plus_all_breaks", "G37plus_CAG508_breaks", "G37plus_CAG465_breaks", "CAG465_G37minus_breaks",
              "G37plus_INDEP_SITES", "G37plus_CAG465_INDEP_SITES", "CAG465_G37minus_INDEP_SITES"):
        sr = subset_results[k]
        if sr.get("n_rows", 0) == 0: continue
        fA = sr["fourth_A_vs_other"]; fG = sr["fourth_G_vs_other"]; fAT = sr["fourth_A_vs_T"]
        eC = sr["psite_ends_C"]; eCC = sr["psite_ends_CC"]; eCCC = sr["psite_is_CCC"]; sC = sr["psite_single_C_noCC"]
        g34 = sr["psite_is_g34_decoded"]; p12s = sr["psite_psite_single_pos12_ok"]; p23g = sr["psite_psite_g34_pos23_ok"]
        print(f"\n[{k}] genomes={sr['n_genomes_brk']} n={sr['n_rows']} ctrl={sr['n_unbroken_ggn']}")
        print(f"  4th A/G/T/C={sr['fourth_base_brk']} | A={fA['frac_row0']:.3f} vs {fA['frac_row1']:.3f} OR={fA['or_haldane']:.2f} [{fA['ci95_low']:.2f},{fA['ci95_high']:.2f}] p={fA['p_fisher']:.2e} | G={fG['frac_row0']:.3f} vs {fG['frac_row1']:.3f} OR={fG['or_haldane']:.2f}")
        print(f"  -1 xxC={eC['frac_row0']:.3f} vs {eC['frac_row1']:.3f} OR={eC['or_haldane']:.2f} [{eC['ci95_low']:.2f},{eC['ci95_high']:.2f}] p={eC['p_fisher']:.2e} | CMH_aa OR={eC['cmh_by_minus1_aa'].get('cmh_or')}")
        print(f"  -1 xCC={eCC['frac_row0']:.3f} vs {eCC['frac_row1']:.3f} OR={eCC['or_haldane']:.2f} p={eCC['p_fisher']:.2e} | CCC={eCCC['table'][0][0]}/{sr['n_rows']} OR={eCCC['or_haldane']:.2f} p={eCCC['p_fisher']:.2e} | sglC={sC['frac_row0']:.3f} vs {sC['frac_row1']:.3f} OR={sC['or_haldane']:.2f} p={sC['p_fisher']:.2e}")
        print(f"  G34box={g34['frac_row0']:.3f} vs {g34['frac_row1']:.3f} OR={g34['or_haldane']:.2f} p={g34['p_fisher']:.2e} | P12(U34) OR={p12s['or_haldane']:.2f} p={p12s['p_fisher']:.2e} | P23(G34) OR={p23g['or_haldane']:.2f} p={p23g['p_fisher']:.2e}")

    print("\n=== HEAD-TO-HEAD G37+ vs CAG-465 (G37-) ===")
    for tag, h2h in [("ALL BREAKS", h2h_all_breaks), ("CAG-465 BREAKS", h2h_cag465_breaks), ("ALL INDEP SITES", h2h_all_sites), ("CAG-465 INDEP SITES", h2h_cag465_sites)]:
        print(f"  --- {tag} (n1={h2h['n1']}, n2={h2h['n2']}) ---")
        for m in ("fourth_A", "fourth_R", "ends_C", "ends_CC", "is_CCC", "single_C_noCC", "is_g34_decoded", "psite_single_pos12_ok", "psite_g34_pos23_ok"):
            d = h2h[m]["direct_brk1_vs_brk2"]
            w = h2h[m]["woolf_ratio_of_ORs_1_over_2"]
            cl = h2h[m].get("cluster_logit_interaction", {})
            print(f"    {m:22s}: dirOR={d['or_haldane']:.2f} (p={d['p_fisher']:.2e}) | Woolf RoOR={w['ratio_of_ors']:.2f} [{w['ci95_low']:.2f},{w['ci95_high']:.2f}] p={w['p_wald']:.2e} | logit={cl.get('ratio_of_ORs_G37p_over_G37m')} (p={cl.get('p_cluster_wald')})")

    print("\n=== TEST D: FOLLOW-UP #1 (U-GGN / A-GGN / G-GGN) ===")
    for cl, fd in followup1.items():
        print(f"  {cl:24s}: +1={fd['total_plus1_valid']:5d} | C-GGN={fd['C_GGN']:4d} ({fd['C_GGN_per_1000_ggn']:.2f}/1k) | T-GGN={fd['T_GGN']:2d} (noCGGpm6={fd['T_GGN_excl_cgg_pm6']:2d}, {fd['T_GGN_excl_cgg_pm6_per_1000_ugg']:.4f}/1k UGG, 4th={fd['T_GGN_excl_cgg_pm6_4th']}) | A-GGN={fd['A_GGN']:2d} | G-GGN={fd['G_GGN']:2d}")

    print("\n=== TEST B2: WITHIN-G37+ COMPENSATORY TRADEOFF (4th A vs SLIPPAGE) ===")
    for tk, tv in b2_tradeoff.items():
        print(f"  {tk:36s}: slip={tv['table'][0][0]}/{tv['table'][0][0]+tv['table'][0][1]} ({tv['frac_row0']:.3f}) vs non={tv['table'][1][0]}/{tv['table'][1][0]+tv['table'][1][1]} ({tv['frac_row1']:.3f}) OR={tv['or_haldane']:.2f} p={tv['p_fisher']:.2e}")

    print("\n=== TEST C: ORPHAN CGG COMPLETENESS ===")
    for cl, oc in orphan_cgg.items():
        print(f"  {cl:24s}: CGG={oc['n_unbroken_cgg']:5d} ({oc['cgg_per_1000_codons']:.3f}/1k, {100*oc['cgg_frac_of_arg']:.2f}% Arg, {oc['genomes_with_zero_unbroken_cgg']}/{oc['n_genomes']} zero) | UGG={oc['ugg_per_1000_codons']:.2f}/1k")

    print(f"\nWrote:\n  {json_path}\n  {catalog_path}\n  {stats_tsv}")


if __name__ == "__main__":
    main()
