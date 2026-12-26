#!/usr/bin/env python3
"""Pillar 1 audit for Anthropic Claude Conjecture #31 (FRIDGE nucleases).

Public FRIDGE family census, structural comparison vs. TIGR-TasR (PDB: 9MTY)
and IS621 (PDB: 8WT6), catalytic DEDD architecture & dimer geometry,
Microbacterium Cluster GD phage synteny, Pfam domain comparison, Foldseek
structural database profiling, and ML phylogeny (MAFFT + iqtree3).

All filesystem paths resolve relative to this repository or C31_CACHE via
`scripts/_paths.py` (never hardcoded personal paths). Outputs strict RFC 8259
JSON (`allow_nan=False`).
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from Bio import Align, SeqIO
from Bio.Blast import NCBIXML
from Bio.PDB import MMCIFParser, PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, get_cache_root, pillar_cache  # noqa: E402

CACHE = pillar_cache("p1_family_structure")
RAW_CACHE = get_cache_root() / "raw_inputs"
UA = {"User-Agent": "c31-fridge-audit/1.0"}

NCBI_LAST_CALL = 0.0


def ncbi_get(url: str, timeout: int = 60) -> bytes:
    global NCBI_LAST_CALL
    elapsed = time.monotonic() - NCBI_LAST_CALL
    if elapsed < 0.45:
        time.sleep(0.45 - elapsed)
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    NCBI_LAST_CALL = time.monotonic()
    return data


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: str | None = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = ""
            elif cur is not None:
                seqs[cur] += line.upper()
    return seqs


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def parse_gp_seqs(path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for block in path.read_text(encoding="utf-8").split("//\n"):
        if not block.strip():
            continue
        ver_m = re.search(r"^VERSION\s+(\S+)", block, re.M)
        if not ver_m:
            continue
        ver = ver_m.group(1)
        org_m = re.search(r"^\s+ORGANISM\s+(.+)", block, re.M)
        dbs_m = re.search(r"^DBSOURCE\s+accession\s+(\S+)", block, re.M)
        seq = "".join(
            "".join(ln.split()[1:]).upper()
            for ln in block.splitlines()
            if re.match(r"\s+\d+\s+[a-z]", ln)
        )
        out[ver] = {
            "seq": seq,
            "organism": org_m.group(1).strip() if org_m else "",
            "nucleotide_acc": dbs_m.group(1).strip() if dbs_m else "",
        }
    return out


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> dict[str, float]:
    if n == 0:
        return {"k": k, "n": n, "p": 0.0, "ci95_low": 0.0, "ci95_high": 0.0}
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return {
        "k": int(k),
        "n": int(n),
        "p": round(p, 6),
        "ci95_low": round(max(0.0, center - half), 6),
        "ci95_high": round(min(1.0, center + half), 6),
    }


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            return None
        return val
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def ensure_cached_inputs() -> None:
    """Download core public inputs into cache if absent (idempotent)."""
    RAW_CACHE.mkdir(parents=True, exist_ok=True)
    if not (RAW_CACHE / "QIG57856.1.faa").exists():
        data = ncbi_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            "?db=protein&id=QIG57856.1&rettype=fasta&retmode=text"
        )
        (RAW_CACHE / "QIG57856.1.faa").write_bytes(data)
    if not (RAW_CACHE / "MN908685.1.gb").exists():
        data = ncbi_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            "?db=nuccore&id=MN908685.1&rettype=gb&retmode=text",
            timeout=120,
        )
        (RAW_CACHE / "MN908685.1.gb").write_bytes(data)

    for pdb in ("9MTY", "8WT6"):
        cif = CACHE / f"{pdb}.cif"
        if not cif.exists():
            cif.write_bytes(urllib.request.urlopen(f"https://files.rcsb.org/download/{pdb}.cif", timeout=60).read())
        meta = CACHE / f"{pdb}_meta.json"
        if not meta.exists():
            meta.write_bytes(
                urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", timeout=30).read()
            )
        ent = CACHE / f"{pdb}_ent1.faa"
        if not ent.exists():
            em = json.loads(
                urllib.request.urlopen(
                    f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1", timeout=30
                ).read().decode()
            )
            desc = em.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
            chains = em.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids", ["A"])
            seq = em["entity_poly"]["pdbx_seq_one_letter_code_can"]
            ent.write_text(f">{pdb}_ent1_{chains[0]} {desc}\n{seq}\n", encoding="utf-8")

    # Archived exact-match AlphaFold2 model for QIG57856.1 (deleted TrEMBL A0A6G6XIK6)
    af_clean = CACHE / "AF_QIG57856_clean.pdb"
    if not af_clean.exists():
        af_meta = CACHE / "AF_A0A6G6XIK6_meta.json"
        if not af_meta.exists():
            af_meta.write_bytes(
                urllib.request.urlopen(
                    "https://alphafold.ebi.ac.uk/api/prediction/A0A6G6XIK6", timeout=30
                ).read()
            )
        af_pdb = CACHE / "AF_A0A6G6XIK6.pdb"
        if not af_pdb.exists():
            url = json.loads(af_meta.read_text())[0]["pdbUrl"]
            af_pdb.write_bytes(urllib.request.urlopen(url, timeout=30).read())
        raw = af_pdb.read_bytes()
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        clean_lines = [ln for ln in raw.decode("utf-8").splitlines(True) if ln.startswith(("ATOM  ", "TER", "END"))]
        af_clean.write_text("".join(clean_lines), encoding="utf-8")

    # GenBank records for 6 additional Microbacterium Cluster GD phages + 5 MAG contigs
    nuccores = [
        "MZ150783.1",
        "PZ531200.1",
        "ON637770.1",
        "OK040793.1",
        "NC_073468.1",
        "OP068343.1",
        "JAGWXX010000021.1",
        "JBXLPE010000182.1",
        "DASVIC010000062.1",
        "JAFMAK010000002.1",
        "DASRZB010000016.1",
    ]
    for acc in nuccores:
        p = CACHE / f"{acc}.gb"
        if not p.exists():
            p.write_bytes(
                ncbi_get(
                    f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                    f"?db=nuccore&id={acc}&rettype=gb&retmode=text",
                    timeout=120,
                )
            )
    # 3 unannotated circular Chloroflexota MFD MAG chromosomes (via ENA FASTA)
    for acc in ("OZ512466.1", "OZ516070.1", "OZ524933.1"):
        fa = CACHE / f"{acc}.fna"
        if not fa.exists():
            fa.write_bytes(
                urllib.request.urlopen(f"https://www.ebi.ac.uk/ena/browser/api/fasta/{acc}", timeout=120).read()
            )


def global_pct_id(a: str, b: str, aligner: Align.PairwiseAligner) -> float:
    al = aligner.align(a, b)[0]
    s1, s2 = al[0], al[1]
    idn = sum(1 for x, y in zip(s1, s2) if x == y and x != "-")
    denom = min(len(a), len(b))
    return round(100.0 * idn / denom, 2) if denom else 0.0


def analyze_af_model(af_pdb_path: Path, qseq: str) -> dict[str, Any]:
    from Bio.SeqUtils import seq1

    struct = PDBParser(QUIET=True).get_structure("af", str(af_pdb_path))
    residues = list(struct[0]["A"].get_residues())
    afseq = "".join(seq1(r.resname) for r in residues)
    plddts = [float(r["CA"].bfactor) for r in residues if "CA" in r]
    plddt_n = [float(r["CA"].bfactor) for r in residues if int(r.id[1]) <= 135 and "CA" in r]
    plddt_c = [float(r["CA"].bfactor) for r in residues if int(r.id[1]) >= 136 and "CA" in r]
    low = [
        {"resi": int(r.id[1]), "resn": r.resname, "plddt": round(float(r["CA"].bfactor), 2)}
        for r in residues
        if "CA" in r and float(r["CA"].bfactor) < 70.0
    ]
    meta_path = CACHE / "AF_A0A6G6XIK6_meta.json"
    meta = json.loads(meta_path.read_text())[0] if meta_path.exists() else {}
    return {
        "entry_id": meta.get("entryId", "AF-0000000000271511"),
        "uniprot_acc_archived": meta.get("uniprotAccession", "A0A6G6XIK6"),
        "uniparc_id": "UPI0013EFD8AE",
        "model_version": meta.get("latestVersion", 2),
        "exact_seq_match_QIG57856": afseq == qseq,
        "length_aa": len(afseq),
        "mean_plddt_full": round(float(np.mean(plddts)), 2),
        "median_plddt_full": round(float(np.median(plddts)), 2),
        "mean_plddt_N_1_135": round(float(np.mean(plddt_n)), 2),
        "mean_plddt_C_136_264": round(float(np.mean(plddt_c)), 2),
        "n_residues_plddt_ge_90": sum(1 for x in plddts if x >= 90.0),
        "n_residues_plddt_lt_70": len(low),
        "low_plddt_residues": low,
        "note": (
            "UniProtKB A0A6G6XIK6 (and identical A0A8F3E839) are marked Inactive/DELETED in UniProt 2025+ "
            "('Not part of a reference proteome'), but the v2 AlphaFold2 model remains archived at AlphaFold DB "
            "with exact 264/264 aa sequence identity to QIG57856.1. ESMFold v1 API (api.esmatlas.com) returned "
            "HTTP 410 (replaced by authenticated ESMFold2)."
        ),
    }


def run_pymol_structural_audit() -> dict[str, Any]:
    out_json = CACHE / "pymol_cealign_domains.json"
    af_clean = CACHE / "AF_QIG57856_clean.pdb"
    cif_9mty = CACHE / "9MTY.cif"
    cif_8wt6 = CACHE / "8WT6.cif"
    pymol_script = CACHE / "run_p1_pymol.py"
    pymol_script.write_text(
        f"""
from pymol import cmd
import json, math, numpy as np

cmd.load({str(af_clean)!r}, 'fridge_full')
cmd.load({str(cif_9mty)!r}, 'tasr')
cmd.load({str(cif_8wt6)!r}, 'is621')

def tm_score(aln_obj, Lnorm):
    aln = cmd.get_raw_alignment(aln_obj)
    d0 = 1.24 * ((Lnorm - 15.0) ** (1.0/3.0)) - 1.8 if Lnorm > 15 else 0.5
    s = 0.0
    n = 0
    for pair in aln:
        if len(pair) == 2:
            m1 = cmd.get_model(f"({{pair[0][0]}} and index {{pair[0][1]}})")
            m2 = cmd.get_model(f"({{pair[1][0]}} and index {{pair[1][1]}})")
            if m1.atom and m2.atom:
                d2 = sum((a-b)**2 for a,b in zip(m1.atom[0].coord, m2.atom[0].coord))
                s += 1.0 / (1.0 + d2 / (d0*d0))
                n += 1
    return (s / Lnorm if Lnorm else 0.0), n

def pair_dists(aln_obj):
    aln = cmd.get_raw_alignment(aln_obj)
    out = {{}}
    for pair in aln:
        if len(pair) == 2:
            m1 = cmd.get_model(f"({{pair[0][0]}} and index {{pair[0][1]}})")
            m2 = cmd.get_model(f"({{pair[1][0]}} and index {{pair[1][1]}})")
            if m1.atom and m2.atom:
                a1, a2 = m1.atom[0], m2.atom[0]
                if a1.model != 'fridge_full':
                    a1, a2 = a2, a1
                d = math.sqrt(sum((x-y)**2 for x,y in zip(a1.coord, a2.coord)))
                out[int(a1.resi)] = (a1.resn, a2.chain, a2.resn, int(a2.resi), round(d, 3))
    return out

domains = []
for dname, qsel, Lq in [
    ('FRIDGE_full_1-264', 'fridge_full', 264),
    ('FRIDGE_N_1-135', 'fridge_full and resi 1-135', 135),
    ('FRIDGE_C_136-264', 'fridge_full and resi 136-264', 129),
]:
    for tname, tsel in [
        ('9MTY_A_full', 'tasr and chain A and polymer.protein'),
        ('9MTY_B_full', 'tasr and chain B and polymer.protein'),
        ('9MTY_A_N_1-135', 'tasr and chain A and polymer.protein and resi 1-135'),
        ('9MTY_A_C_136-331', 'tasr and chain A and polymer.protein and resi 136-331'),
        ('8WT6_A_full', 'is621 and chain A and polymer.protein'),
        ('8WT6_C_full', 'is621 and chain C and polymer.protein'),
        ('8WT6_A_N_1-145', 'is621 and chain A and polymer.protein and resi 1-145'),
        ('8WT6_A_C_146-328', 'is621 and chain A and polymer.protein and resi 146-328'),
    ]:
        if 'full' not in dname and ('_B_' in tname or '_C_full' in tname):
            continue
        cmd.create('qobj', qsel)
        res = cmd.cealign(tsel, 'qobj', object='aln_tmp')
        lt = cmd.count_atoms(f'({{tsel}}) and name CA')
        tm_q, n = tm_score('aln_tmp', Lq)
        tm_t, _ = tm_score('aln_tmp', lt)
        domains.append({{
            'query': dname, 'target': tname, 'L_query': Lq, 'L_target': lt,
            'rmsd_A': round(float(res['RMSD']), 3), 'n_aligned': int(n),
            'tm_score_query': round(float(tm_q), 4), 'tm_score_target': round(float(tm_t), 4),
        }})
        cmd.delete('qobj')
        cmd.delete('aln_tmp')

# Catalytic residue overlay (full-length cealign onto 9MTY_A and 8WT6_A)
overlay = {{}}
for lbl, tsel in [('9MTY_A', 'tasr and chain A and polymer.protein'), ('8WT6_A', 'is621 and chain A and polymer.protein')]:
    cmd.delete('fridge_full')
    cmd.load({str(af_clean)!r}, 'fridge_full')
    cmd.cealign(tsel, 'fridge_full', object='aln_cat')
    pd = pair_dists('aln_cat')
    overlay[lbl] = {{str(r): pd.get(r) for r in [7, 45, 92, 95]}}
    cmd.delete('aln_cat')

# Dimer/tetramer active-site & DNA cut-site distances
mg9A = np.array(cmd.get_model('tasr and chain A and resn MG and resi 401').atom[0].coord)
mg9B = np.array(cmd.get_model('tasr and chain B and resn MG and resi 401').atom[0].coord)
p_f1 = np.array(cmd.get_model("tasr and chain F and resi 1 and name P").atom[0].coord)
p_g1 = np.array(cmd.get_model("tasr and chain G and resi 1 and name P").atom[0].coord)
mg8A = np.array(cmd.get_model('is621 and chain A and resn MG and resi 401').atom[0].coord)
mg8C = np.array(cmd.get_model('is621 and chain C and resn MG and resi 401').atom[0].coord)

# RNA-contacting residues in 9MTY chain A (<4.5 A)
cmd.select('rna9', '(tasr and chain A and polymer.protein) within 4.5 of (tasr and chain C)')
rna_res = sorted({{int(a.resi) for a in cmd.get_model('rna9').atom}})

# Protein-protein interface counts
cmd.select('i9ab', '(tasr and chain A and polymer.protein) within 4.5 of (tasr and chain B and polymer.protein)')
i9ab = len({{int(a.resi) for a in cmd.get_model('i9ab').atom}})
i8 = {{}}
for c1, c2 in [('A','B'), ('A','C'), ('A','D'), ('C','D')]:
    cmd.select('ii', f'(is621 and chain {{c1}} and polymer.protein) within 4.5 of (is621 and chain {{c2}} and polymer.protein)')
    i8[f'{{c1}}_{{c2}}'] = len({{int(a.resi) for a in cmd.get_model('ii').atom}})

# Trans Ser241 proximity to A:MG401 in 8WT6
cmd.select('s241_d', '(is621 and chain D and resi 241 and name OG)')
s241_og = np.array(cmd.get_model('s241_d').atom[0].coord)

# 8WT6 A:MG401 protein ligands (<4.5 A)
cmd.select('lig8', '(is621 and polymer.protein) within 4.5 of (is621 and chain A and resn MG and resi 401)')
lig8 = sorted({{f'{{a.chain}}:{{a.resn}}{{a.resi}}' for a in cmd.get_model('lig8').atom}})
cmd.select('lig9', '(tasr and chain A and polymer.protein) within 4.5 of (tasr and chain A and resn MG and resi 401)')
lig9 = sorted({{f'{{a.chain}}:{{a.resn}}{{a.resi}}' for a in cmd.get_model('lig9').atom}})

out = {{
    'domain_alignments': domains,
    'catalytic_overlay_ca': overlay,
    'dimer_geometry': {{
        'tasr_9MTY_Mg401_A_to_B_A': round(float(np.linalg.norm(mg9A - mg9B)), 2),
        'tasr_9MTY_DNA_cut_F1P_to_G1P_A': round(float(np.linalg.norm(p_f1 - p_g1)), 2),
        'tasr_9MTY_chainA_B_interface_residues_lt4p5A': i9ab,
        'tasr_9MTY_chainA_tigRNA_contacts_total': len(rna_res),
        'tasr_9MTY_chainA_tigRNA_contacts_N_1_135': sum(1 for r in rna_res if r <= 135),
        'tasr_9MTY_chainA_tigRNA_contacts_C_136_331': sum(1 for r in rna_res if r >= 136),
        'tasr_9MTY_Mg401_ligands_lt4p5A': lig9,
        'is621_8WT6_Mg401_A_to_C_A': round(float(np.linalg.norm(mg8A - mg8C)), 2),
        'is621_8WT6_D_Ser241_OG_to_A_Mg401_A': round(float(np.linalg.norm(s241_og - mg8A)), 2),
        'is621_8WT6_interface_residues_lt4p5A': i8,
        'is621_8WT6_Mg401_ligands_lt4p5A': lig8,
        'ideal_bform_8bp_span_A': 27.2,
    }}
}}
with open({str(out_json)!r}, 'w') as fh:
    json.dump(out, fh, indent=2)
""",
        encoding="utf-8",
    )
    subprocess.run(["pymol", "-cq", str(pymol_script)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    data = json.loads(out_json.read_text())

    # Add DEDD CA-CA distance matrices & RMSD comparison
    sf = PDBParser(QUIET=True).get_structure("f", str(af_clean))[0]["A"]
    st = MMCIFParser(QUIET=True).get_structure("t", str(cif_9mty))[0]["A"]
    si = MMCIFParser(QUIET=True).get_structure("i", str(cif_8wt6))[0]["A"]

    def dedd_vec(ch, resis):
        vals = {}
        arr = []
        for i in range(len(resis)):
            for j in range(i + 1, len(resis)):
                r1, r2 = ch[resis[i]], ch[resis[j]]
                d = float(np.linalg.norm(r1["CA"].coord - r2["CA"].coord))
                vals[f"{i+1}-{j+1} ({r1.resname}{resis[i]}-{r2.resname}{resis[j]})"] = round(d, 2)
                arr.append(d)
        return vals, np.array(arr)

    f_d, f_v = dedd_vec(sf, [7, 45, 92, 95])
    t_d, t_v = dedd_vec(st, [11, 43, 87, 90])
    i_d, i_v = dedd_vec(si, [11, 60, 102, 105])
    data["dedd_ca_distances_A"] = {
        "FRIDGE_QIG57856_D7_E45_D92_D95": f_d,
        "TasR_9MTY_D11_E43_D87_D90": t_d,
        "IS621_8WT6_D11_E60_D102_D105": i_d,
        "pairwise_6dist_rmsd_FRIDGE_vs_IS621_A": round(float(np.sqrt(np.mean((f_v - i_v) ** 2))), 3),
        "pairwise_6dist_rmsd_FRIDGE_vs_TasR_A": round(float(np.sqrt(np.mean((f_v - t_v) ** 2))), 3),
    }

    # Distance of conserved C-term motifs (DFER 207-215, RRxxR 246-254) to DEDD centroid
    cat_c = np.mean([sf[r]["CA"].coord for r in (7, 45, 92, 95)], axis=0)
    data["cterm_motif_geometry_to_DEDD_centroid_A"] = {
        f"{sf[r].resname}{r}": {
            "dist_A": round(float(np.linalg.norm(sf[r]["CA"].coord - cat_c)), 2),
            "plddt": round(float(sf[r]["CA"].bfactor), 1),
        }
        for r in [7, 45, 92, 95, 207, 208, 210, 212, 224, 225, 246, 247, 248, 250, 251, 253]
    }
    return data


def analyze_domain_charge(qseq: str, tseq: str, iseq: str) -> dict[str, Any]:
    def stats(s: str) -> dict[str, Any]:
        kr = sum(c in "KR" for c in s)
        de = sum(c in "DE" for c in s)
        return {
            "len": len(s),
            "KR": kr,
            "pct_KR": round(100.0 * kr / len(s), 2),
            "DE": de,
            "pct_DE": round(100.0 * de / len(s), 2),
            "net_charge_KR_minus_DE": kr - de,
        }

    return {
        "FRIDGE_QIG57856": {"full": stats(qseq), "N_1_135": stats(qseq[:135]), "C_136_264": stats(qseq[135:])},
        "TasR_9MTY": {"full": stats(tseq), "N_1_135": stats(tseq[:135]), "C_136_331": stats(tseq[135:])},
        "IS621_8WT6": {"full": stats(iseq), "N_1_145": stats(iseq[:145]), "C_146_328": stats(iseq[145:])},
    }


def analyze_gd_synteny_and_repeats() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    phages = [
        ("MN908685.1", "PauloDiaboli", RAW_CACHE / "MN908685.1.gb"),
        ("MZ150783.1", "A3Wally", CACHE / "MZ150783.1.gb"),
        ("PZ531200.1", "Dodo", CACHE / "PZ531200.1.gb"),
        ("ON637770.1", "Big4", CACHE / "ON637770.1.gb"),
        ("OK040793.1", "Zooman", CACHE / "OK040793.1.gb"),
        ("NC_073468.1", "Pumpernickel", CACHE / "NC_073468.1.gb"),
        ("OP068343.1", "Cece", CACHE / "OP068343.1.gb"),
    ]
    synteny = []
    for acc, name, path in phages:
        rec = SeqIO.read(str(path), "genbank")
        trnas = sum(1 for f in rec.features if f.type == "tRNA")
        pth = [f for f in rec.features if f.type == "CDS" and "peptidyl" in str(f.qualifiers.get("product", "")).lower()]
        maz = [f for f in rec.features if f.type == "CDS" and "mazg" in str(f.qualifiers.get("product", "")).lower()]
        fridge_pid = ""
        fridge_range = ""
        pth_maz_bp = None
        overlap_pth_fridge = None
        n_intervening = None
        if pth and maz:
            s0, e0 = int(pth[0].location.start), int(maz[0].location.end)
            pth_maz_bp = e0 - s0
            inner = [
                f
                for f in rec.features
                if f.type == "CDS" and int(f.location.start) >= s0 and int(f.location.end) <= e0
            ]
            n_intervening = max(0, len(inner) - 2)
            for f in inner:
                pid = f.qualifiers.get("protein_id", [""])[0]
                if pid in ("QIG57856.1", "QWY83972.1", "YFY45131.1"):
                    fridge_pid = pid
                    fridge_range = f"{int(f.location.start)+1}-{int(f.location.end)}"
                    overlap_pth_fridge = int(pth[0].location.end) - int(f.location.start)
        synteny.append(
            {
                "accession": acc,
                "phage_name": name,
                "genome_len_bp": len(rec.seq),
                "n_cds": sum(1 for f in rec.features if f.type == "CDS"),
                "n_tRNA": trnas,
                "has_fridge": bool(fridge_pid),
                "fridge_protein_id": fridge_pid or None,
                "fridge_coords": fridge_range or None,
                "pth_to_mazG_bp": pth_maz_bp,
                "n_cds_between_pth_and_mazG": n_intervening,
                "pth_fridge_overlap_nt": overlap_pth_fridge,
            }
        )

    # Exact 25-mer direct repeat scan (+/- 3 kb around FRIDGE ORF) across 9 long NCBI/ENA loci
    repeat_targets = [
        ("MN908685.1", "PauloDiaboli", RAW_CACHE / "MN908685.1.gb", "genbank", 85041, 85835),
        ("MZ150783.1", "A3Wally", CACHE / "MZ150783.1.gb", "genbank", 85698, 86492),
        ("PZ531200.1", "Dodo", CACHE / "PZ531200.1.gb", "genbank", 86041, 86835),
        ("JAGWXX010000021.1", "Acidobacteriota_MBU6201269", CACHE / "JAGWXX010000021.1.gb", "genbank", 4783, 5571),
        ("JBXLPE010000182.1", "Limnocylindria_MHS2006644", CACHE / "JBXLPE010000182.1.gb", "genbank", 47064, 47822),
        ("JAFMAK010000002.1", "Nitrososphaerota_MDG6918295", CACHE / "JAFMAK010000002.1.gb", "genbank", 32014, 33027),
        ("OZ512466.1", "Chloroflexia_MFD15072", CACHE / "OZ512466.1.fna", "fasta", 1630313, 1631167),
        ("OZ516070.1", "Chloroflexia_MFD15103", CACHE / "OZ516070.1.fna", "fasta", 3791062, 3791943),
        ("OZ524933.1", "Chloroflexota_MFD15205", CACHE / "OZ524933.1.fna", "fasta", 3691074, 3691853),
    ]
    repeats = []
    for acc, label, path, fmt, s, e in repeat_targets:
        rec = SeqIO.read(str(path), fmt)
        w0, w1 = max(0, s - 3000), min(len(rec.seq), e + 3000)
        sub = str(rec.seq[w0:w1]).upper()
        km = Counter(sub[i : i + 25] for i in range(len(sub) - 24))
        reps = [(k, v) for k, v in km.items() if v >= 3 and len(set(k)) > 2]
        repeats.append(
            {
                "accession": acc,
                "label": label,
                "window": f"{w0+1}-{w1}",
                "window_len_bp": len(sub),
                "exact_25mers_ge_3x": len(reps),
                "max_25mer_copy": max((v for _, v in reps), default=0),
            }
        )
    return synteny, repeats


def build_catalog_and_fasta() -> tuple[list[dict[str, Any]], dict[str, str], dict[str, Any]]:
    # Collect sequences from cached GenBank/GP/FASTA
    qseq = "".join(read_fasta(RAW_CACHE / "QIG57856.1.faa").values())
    seed_gp = parse_gp_seqs(CACHE / "seed_hits.gp")
    hex_gp = parse_gp_seqs(CACHE / "HEX7600131.1.gp")
    mdg_gp = parse_gp_seqs(CACHE / "MDG6918295.1.gp")
    hzv_gp = parse_gp_seqs(CACHE / "HZV24738.1.gp")

    # Dodo YFY45131.1 from PZ531200.1.gb
    dodo_rec = SeqIO.read(str(CACHE / "PZ531200.1.gb"), "genbank")
    dodo_seq = [
        f.qualifiers["translation"][0]
        for f in dodo_rec.features
        if f.type == "CDS" and f.qualifiers.get("protein_id", [""])[0] == "YFY45131.1"
    ][0]

    mg_full = read_fasta(CACHE / "seed8_mgnify30_c2.fullfasta")
    # Extract the 3 unannotated Chloroflexota MFD MAG FRIDGE ORFs
    def extract_oz_orf(acc: str, strand: int, s: int, e: int, start_idx: int) -> str:
        rec = SeqIO.read(str(CACHE / f"{acc}.fna"), "fasta")
        nt = rec.seq[s - 1 : e]
        if strand == -1:
            nt = nt.reverse_complement()
        aa = str(nt.translate(table=11))
        return ("M" + aa[start_idx + 1 :]) if start_idx >= 0 else aa

    oz1_seq = extract_oz_orf("OZ512466.1", +1, 1630313, 1631167, 10)  # 275 aa from ATG
    oz2_seq = extract_oz_orf("OZ516070.1", -1, 3791062, 3791943, 29)  # 265 aa from ATG
    oz3_c_seq = extract_oz_orf("OZ524933.1", -1, 3691074, 3691667, -1)  # 198 aa C-term (frameshift upstream)
    # Grab MGYP001092263721 sequence from Foldseek mgnify_esm30 result JSON
    fs_j = json.loads((CACHE / "foldseek_result_0.json").read_text(encoding="utf-8"))
    mg_109_seq = ""
    for blk in fs_j.get("results", []):
        if blk.get("db") == "mgnify_esm30":
            for h in blk["alignments"][0]:
                if "MGYP001092263721" in str(h.get("target", "")):
                    mg_109_seq = h.get("tSeq", "")
                    break

    mg_e = {
        "MGYP008469468752": "1.54e-90 (seed8 HMMER MGnify30-C2); 2.39e-89 (seed4)",
        "MGYP008780856986": "3.39e-85 (seed8 HMMER); 3.80e-88 (BLASTP cnr->QIG)",
        "MGYP001559723539": "2.48e-71 (seed8 HMMER); 3.26e-08 (seed4)",
        "MGYP010944710120": "3.08e-65 (seed8 HMMER); 4.49e-15 (BLASTP cnr->QIG)",
        "MGYP000971792374": "7.17e-24 (seed8 HMMER); 6.15e-32 (BLASTP cnr->MBU)",
        "MGYP011013323850": "9.20e-19 (seed8 HMMER); 1.28e-27 (BLASTP cnr->MBU N-term)",
        "MGYP001604800193": "2.12e-13 (seed8 HMMER); 8.16e-06 (seed4)",
        "MGYP001585452235": "1.66e-06 (seed8 HMMER); 1.10e-03 (seed4)",
    }

    entries = [
        ("QIG57856.1", "NCBI_GenBank_Phage", "MN908685.1", "Microbacterium phage PauloDiaboli", "phage_complete", 191968, qseq, "1-264", "standalone", "0 (seed)", "PF01548 (E=3.56e-4)", "Type I-like (phage clade)"),
        ("QWY83972.1", "NCBI_GenBank_Phage", "MZ150783.1", "Microbacterium phage A3Wally", "phage_complete", 194724, seed_gp["QWY83972.1"]["seq"], "1-264", "standalone", "0 (identical to QIG57856.1)", "PF01548 (inferred, 100% id)", "Type I-like (phage clade)"),
        ("YFY45131.1", "NCBI_GenBank_Phage", "PZ531200.1", "Microbacterium phage Dodo", "phage_complete", 193576, dodo_seq, "1-264", "standalone", "2.7e-179 (phmmer vs QIG; 1 aa diff A22T)", "PF01548 (inferred, 99.6% id)", "Type I-like (phage clade)"),
        ("MBU6201269.1", "NCBI_GenBank_MAG", "JAGWXX010000021.1", "Acidobacteriota bacterium (REEB477)", "cellular_or_mag_contig", 27612, seed_gp["MBU6201269.1"]["seq"], "1-262", "standalone", "2.33e-19 (BLASTP cnr->QIG)", "not_detected_at_E<=1", "MBU-like bacterial clade"),
        ("MHS2006644.1", "NCBI_GenBank_MAG", "JBXLPE010000182.1", "Candidatus Limnocylindria bacterium (SYD3_bin.5)", "prophage_or_mge_contig", 55585, seed_gp["MHS2006644.1"]["seq"], "1-252", "standalone (integrase/excisionase-adj.)", "1.96e-03 (QIG); 5.05e-07 (MBU)", "not_detected_at_E<=1", "Divergent MGE clade"),
        ("HEX7600131.1", "NCBI_GenBank_MAG", "DASVIC010000062.1", "Polyangiaceae bacterium (SMAG_U2983)", "short_mag_contig_partial", 1997, hex_gp["HEX7600131.1"]["seq"], "1-225 (N-trunc)", "partial_N_truncated", "1.58e-45 (BLASTP cnr->MHS)", "not_detected_at_E<=1", "Divergent MGE clade (partial)"),
        ("MDG6918295.1", "NCBI_GenBank_MAG", "JAFMAK010000002.1", "Nitrososphaerota archaeon (FK1_bin.88)", "archaeal_mag_contig", 311674, mdg_gp["MDG6918295.1"]["seq"], "1-337", "extended_N_term_or_divergent", "1.20e-22 (BLASTP cnr MGYP001559723539->MDG)", "not_detected_at_E<=1", "Extended/archaeal clade"),
        ("HZV24738.1", "NCBI_GenBank_MAG", "DASRZB010000016.1", "Acidothermaceae bacterium (SMAG_U13990)", "short_mag_contig_partial", 5279, hzv_gp["HZV24738.1"]["seq"], "1-213 (C-trunc)", "partial_C_truncated", "1.16e-20 (BLASTP cnr MGYP001604800193->HZV)", "not_detected_at_E<=1", "Extended/divergent clade (partial)"),
        ("OZ512466.1_ORF1", "ENA_MFD_MAG_Chr", "OZ512466.1", "Chloroflexia bacterium (MFD15072.bin.c.7, Denmark)", "bacterial_mag_chromosome", 3204715, oz1_seq, "1-275", "standalone", "9.8e-52 (6-frame HMMER seed4)", "unannotated_in_INSD", "Divergent MGE/Chloroflexota clade"),
        ("OZ516070.1_ORF1", "ENA_MFD_MAG_Chr", "OZ516070.1", "Chloroflexia bacterium (MFD15103.bin.s.54, Denmark)", "bacterial_mag_chromosome", 5022981, oz2_seq, "1-265", "standalone", "1.1e-41 (6-frame HMMER seed4)", "unannotated_in_INSD", "Divergent MGE/Chloroflexota clade"),
        ("OZ524933.1_ORF1", "ENA_MFD_MAG_Chr", "OZ524933.1", "Chloroflexota bacterium (MFD15205.bin.c.186, Denmark)", "bacterial_mag_chromosome", 4171139, oz3_c_seq, "1-198 (frameshift_upstream_MDW)", "partial_or_frameshifted", "2.3e-41 (6-frame HMMER seed4)", "unannotated_in_INSD", "Divergent MGE/Chloroflexota clade (frameshift)"),
        ("MGYP008780856986", "EBI_MGnify30_C2", "ERP143252 / ERZ23877655", "UK Crop Microbiome soil metagenome", "metagenome_cluster_rep", None, mg_full["MGYP008780856986"], "1-224 (N-trunc)", "partial_N_truncated", mg_e["MGYP008780856986"], "none (MGnify metadata)", "Type I-like (phage-proximal)"),
        ("MGYP008469468752", "EBI_MGnify30_C2", "ERP122124 / ERZ1426840", "Freshwater lakes & ponds metagenome", "metagenome_cluster_rep", None, mg_full["MGYP008469468752"], "321-568", "fusion_unknown_Nterm_320aa", mg_e["MGYP008469468752"], "none (N-term 1-320 no Pfam/CNR hit)", "MBU-like fusion"),
        ("MGYP000971792374", "EBI_MGnify30_C2", "ERP110969 / ERZ724539+", "Sewage/wastewater metagenome", "metagenome_cluster_rep", None, mg_full["MGYP000971792374"], "6-310", "standalone_with_insert", mg_e["MGYP000971792374"], "none (MGnify metadata)", "MBU-like (internal insert)"),
        ("MGYP010944710120", "EBI_MGnify30_C2", "ERP143252 / ERZ23877833", "UK Crop Microbiome soil metagenome", "metagenome_cluster_rep", None, mg_full["MGYP010944710120"], "2-191 (N-trunc)", "partial_N_truncated", mg_e["MGYP010944710120"], "none (MGnify metadata)", "Type I-like (soil)"),
        ("MGYP011013323850", "EBI_MGnify30_C2", "ERP122124 / ERZ1426840", "Freshwater lakes & ponds metagenome", "metagenome_cluster_rep", None, mg_full["MGYP011013323850"], "16-170", "fusion_Cterm_GIY_YIG_nuclease", mg_e["MGYP011013323850"], "none (C-term BLASTP E=5e-25 GIY-YIG)", "Chimeric FRIDGE-RuvC::GIY-YIG"),
        ("MGYP001559723539", "EBI_MGnify30_C2", "ERP119724 / ERZ1292619", "AquaDiva groundwater metagenome", "metagenome_cluster_rep", None, mg_full["MGYP001559723539"], "86-337", "extended_N_term_85aa", mg_e["MGYP001559723539"], "none (MGnify metadata)", "Extended/divergent clade"),
        ("MGYP001604800193", "EBI_MGnify30_C2", "ERP119724 / ERZ1292637", "AquaDiva groundwater metagenome", "metagenome_cluster_rep", None, mg_full["MGYP001604800193"], "113-359", "extended_N_term_112aa", mg_e["MGYP001604800193"], "none (MGnify metadata)", "Extended/divergent clade"),
        ("MGYP001585452235", "EBI_MGnify30_C2", "ERP119724 / ERZ1292632", "AquaDiva groundwater metagenome", "metagenome_cluster_rep", None, mg_full["MGYP001585452235"], "78-316", "extended_N_term_77aa", mg_e["MGYP001585452235"], "none (MGnify metadata)", "Extended/divergent clade"),
        ("MGYP001092263721", "Foldseek_MGnify_ESM30", "mgnify_esm30", "MGnify metagenomic ESM30 cluster", "metagenome_cluster_rep", None, mg_109_seq, "1-103 (RuvC_only_fragment)", "partial_N_RuvC_fragment", "4.82e-06 (Foldseek 31% id, p=1.00)", "unannotated", "Type I/MBU-like RuvC fragment"),
    ]

    # Align FRIDGE core domains (for fusions/extended seqs, keep FRIDGE span for motif extraction)
    motif_fasta = CACHE / "fridge_cohort_motifs.faa"
    motif_recs = []
    for e in entries:
        acc, sq = e[0], e[6]
        if acc == "MGYP008469468752":
            sq = sq[320:]
        elif acc == "MGYP011013323850":
            sq = sq[:175]
        elif acc == "MGYP001559723539":
            sq = sq[80:]
        elif acc == "MGYP001604800193":
            sq = sq[108:]
        elif acc == "MGYP001585452235":
            sq = sq[72:]
        motif_recs.append((acc, sq))
    write_fasta(motif_fasta, motif_recs)
    aln_txt = subprocess.check_output(
        ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(motif_fasta)], text=True
    )
    (CACHE / "fridge_cohort_motifs.afa").write_text(aln_txt, encoding="utf-8")
    aseqs: dict[str, str] = {}
    cur = None
    for ln in aln_txt.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            aseqs[cur] = ""
        elif cur:
            aseqs[cur] += ln.strip()
    qaln = aseqs["QIG57856.1"]
    p2c: dict[int, int] = {}
    p = 0
    for ci, ch in enumerate(qaln):
        if ch != "-":
            p += 1
            p2c[p] = ci

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -3
    aligner.extend_gap_score = -0.5

    mbu_seq = seed_gp["MBU6201269.1"]["seq"]
    catalog = []
    fasta_recs = []
    motif_summary = Counter()

    for e in entries:
        acc, src_db, nuc_acc, org, ctx, clen, sq, drange, arch, best_e, pfam_s, subnote = e
        core_sq = dict(motif_recs)[acc]
        a = aseqs[acc]

        def win(x: int, y: int) -> str:
            return a[p2c[x] : p2c[y] + 1].replace("-", "")

        m1 = win(4, 10)
        m2 = win(42, 48)
        m3 = win(89, 97)
        dfer = win(205, 213)
        rr = win(244, 255)
        # Check canonical IS621 trans-acting S241 motif: requires PF02371 domain (absent in all FRIDGE homologs).
        # Also record any raw RxxSG regex match in C-terminal region (after aa 180) as a diagnostic.
        raw_rxxsg = [
            f"{m.group(0)}@{180 + m.start() + 1}"
            for m in (re.finditer(r"R.{2}SG", sq[180:]) if len(sq) > 200 else [])
        ]
        has_s241_pf02371 = False  # 0/20 FRIDGE homologs carry PF02371 (checked via Pfam 37.2 / MGnify / INSD)

        # Classify catalytic tetrad on ungapped windows (conservatively checking alignment position)
        r_i = a[p2c[7]]
        r_ii = a[p2c[45]]
        r_iii1 = a[p2c[92]]
        r_iii2 = a[p2c[95]]
        tetrad = f"{r_i}{r_ii}{r_iii1}{r_iii2}"
        if tetrad == "DEDD":
            mclass = "DEDD_intact"
        elif r_i == "-" or len(m1) == 0 or len(m2) == 0:
            mclass = f"partial_or_N_trunc({tetrad})"
        elif tetrad in ("EEDD", "DEDH", "DDED", "DEED"):
            mclass = f"variant_{tetrad}"
        else:
            mclass = f"divergent_or_shifted({tetrad})"
        motif_summary[mclass] += 1

        row = {
            "protein_acc": acc,
            "source_db": src_db,
            "nucleotide_or_study_acc": nuc_acc,
            "organism_or_biome": org,
            "host_context": ctx,
            "contig_len_bp": clen if clen is not None else "",
            "aa_len": len(sq),
            "fridge_domain_range": drange,
            "architecture": arch,
            "pct_id_to_QIG57856": global_pct_id(qseq, core_sq, aligner),
            "pct_id_to_MBU6201269": global_pct_id(mbu_seq, core_sq, aligner),
            "best_evalue_source": best_e,
            "pfam_hits": pfam_s,
            "ruvc_I_D7_win": m1,
            "ruvc_II_E45_win": m2,
            "ruvc_III_D92_D95_win": m3,
            "tetrad_cols_7_45_92_95": tetrad,
            "catalytic_motif_class": mclass,
            "cterm_DFER_motif": dfer,
            "cterm_RRxxR_motif": rr,
            "raw_RxxSG_after_aa180": ";".join(raw_rxxsg),
            "has_IS621_S241_in_PF02371": has_s241_pf02371,
            "subfamily_note": subnote,
        }
        catalog.append(row)
        fasta_recs.append((f"{acc} {src_db} len={len(sq)} {ctx} | {org}", sq))

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    write_fasta(DATA_DIR / "p1_fridge_homologs.faa", fasta_recs)
    with open(DATA_DIR / "p1_fridge_catalog.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(catalog[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(catalog)

    # Also summarize cohort statistics
    ncbi_rows = [r for r in catalog if r["source_db"].startswith(("NCBI_", "ENA_"))]
    mg_rows = [r for r in catalog if r["source_db"] in ("EBI_MGnify30_C2", "Foldseek_MGnify_ESM30")]
    n_phage = sum(1 for r in ncbi_rows if r["host_context"] == "phage_complete")
    n_mge = sum(1 for r in ncbi_rows if r["host_context"] == "prophage_or_mge_contig")
    n_arch = sum(1 for r in ncbi_rows if r["host_context"] == "archaeal_mag_contig")
    n_chr = sum(1 for r in ncbi_rows if r["host_context"] == "bacterial_mag_chromosome")
    n_cell = sum(1 for r in ncbi_rows if r["host_context"] == "cellular_or_mag_contig")
    n_short = sum(1 for r in ncbi_rows if r["host_context"] == "short_mag_contig_partial")

    # Full-length motif stats (excluding N-truncated seqs where position 7 is absent)
    full_n = [r for r in catalog if r["ruvc_I_D7_win"] and r["ruvc_II_E45_win"]]
    dedd_exact_full = sum(1 for r in full_n if r["tetrad_cols_7_45_92_95"] == "DEDD")
    # Also check RuvC-III KxDxxD conservation across all seqs covering col 92-95
    cov_iii = [r for r in catalog if len(r["ruvc_III_D92_D95_win"]) >= 4]
    dxxd_count = sum(1 for r in cov_iii if re.search(r"D..D", r["ruvc_III_D92_D95_win"]))
    has_dedh = sum(1 for r in cov_iii if re.search(r"D..H", r["ruvc_III_D92_D95_win"]))
    dfer_count = sum(1 for r in catalog if re.search(r"[DEFM][FY][ED][RHY]", r["cterm_DFER_motif"]))
    rr_count = sum(1 for r in catalog if "RR" in r["cterm_RRxxR_motif"] or "RQ" in r["cterm_RRxxR_motif"])

    # Standalone FRIDGE lengths vs extended/fusions
    standalone_lens = [int(r["aa_len"]) for r in catalog if r["architecture"].startswith("standalone")]
    all_lens = [int(r["aa_len"]) for r in catalog]

    census_stats = {
        "n_total_curated": len(catalog),
        "n_ncbi_ena_genomic": len(ncbi_rows),
        "n_mgnify_metagenomic": len(mg_rows),
        "n_borderline_mgnify30_c2_seed8_unincluded": 3,
        "borderline_mgnify30_c2_hits": [
            {"acc": "MGYP009282860669", "E": 1.89e-3, "study": "ERP121831", "pfam": []},
            {"acc": "MGYP001195722947", "E": 5.06e-3, "study": "ERP114498", "pfam": ["PF01548"]},
            {"acc": "MGYP010431133962", "E": 6.03e-3, "study": "ERP122124", "pfam": []},
        ],
        "ncbi_ena_host_context_breakdown": {
            "phage_complete": wilson_ci(n_phage, len(ncbi_rows)),
            "bacterial_mag_chromosome": wilson_ci(n_chr, len(ncbi_rows)),
            "prophage_or_mge_contig": wilson_ci(n_mge, len(ncbi_rows)),
            "cellular_or_mag_contig": wilson_ci(n_cell, len(ncbi_rows)),
            "archaeal_mag_contig": wilson_ci(n_arch, len(ncbi_rows)),
            "short_mag_contig_partial": wilson_ci(n_short, len(ncbi_rows)),
            "note": (
                "All 3 complete phage genomes are closely related Microbacterium Cluster GD giant phages "
                "(PauloDiaboli, A3Wally, Dodo; 99.6-100% aa identity). Thus unique INSD (NCBI+ENA) sequence "
                "clusters number 9 (1 phage cluster + 8 prokaryotic/archaeal MAG lineages, including 3 complete "
                "circular Chloroflexota chromosomes released Aug 2026 in ENA/INSD)."
            ),
        },
        "microbacterium_gd_phage_presence": wilson_ci(3, 7),
        "length_aa_all_curated": {
            "min": min(all_lens),
            "median": float(np.median(all_lens)),
            "max": max(all_lens),
            "values": all_lens,
        },
        "length_aa_standalone_only": {
            "n": len(standalone_lens),
            "min": min(standalone_lens),
            "median": float(np.median(standalone_lens)),
            "max": max(standalone_lens),
        },
        "motif_conservation": {
            "aligned_cols_7_45_92_95_counts": dict(motif_summary),
            "exact_DEDD_among_N_complete_homologs": wilson_ci(dedd_exact_full, len(full_n)),
            "RuvC_III_DxxD_among_covering_homologs": wilson_ci(dxxd_count, len(cov_iii)),
            "RuvC_III_DxxH_count": has_dedh,
            "conserved_cterm_DFER_motif": wilson_ci(dfer_count, len(catalog)),
            "conserved_cterm_RRxxR_motif": wilson_ci(rr_count, len(catalog)),
            "IS621_S241_in_PF02371_present_count": 0,
            "raw_RxxSG_after_aa180_non_PF02371_hits": [
                {"acc": r["protein_acc"], "hits": r["raw_RxxSG_after_aa180"]}
                for r in catalog
                if r["raw_RxxSG_after_aa180"]
            ],
        },
    }
    return catalog, dict(motif_recs), census_stats


def summarize_foldseek() -> dict[str, Any]:
    fs_path = CACHE / "foldseek_result_0.json"
    if not fs_path.exists():
        return {"status": "missing"}
    fs = json.loads(fs_path.read_text(encoding="utf-8"))
    summary: dict[str, Any] = {}
    tsv_rows = []
    for blk in fs.get("results", []):
        db = blk.get("db", "")
        hits = blk["alignments"][0] if blk.get("alignments") else []
        hi_e = [h for h in hits if h.get("eval", 1.0) <= 1e-3]
        full_cov = [h for h in hi_e if (h["qEndPos"] - h["qStartPos"] + 1) / h["qLen"] >= 0.80]
        b_190_290 = sum(1 for h in full_cov if 190 <= h["dbLen"] <= 290)
        b_291_360 = sum(1 for h in full_cov if 291 <= h["dbLen"] <= 360)
        b_361_450 = sum(1 for h in full_cov if 361 <= h["dbLen"] <= 450)
        b_gt450 = sum(1 for h in full_cov if h["dbLen"] > 450)
        summary[db] = {
            "total_hits_returned": len(hits),
            "hits_E_le_1e3": len(hi_e),
            "hits_prob_ge_0p9": sum(1 for h in hits if h.get("prob", 0.0) >= 0.9),
            "hits_qcov_ge_80pct_E_le_1e3": len(full_cov),
            "len_bins_qcov80_Ele1e3": {
                "lt_190": sum(1 for h in full_cov if h["dbLen"] < 190),
                "190_290": b_190_290,
                "291_360": b_291_360,
                "361_450": b_361_450,
                "gt_450": b_gt450,
            },
            "prop_190_290_among_qcov80_Ele1e3": wilson_ci(b_190_290, len(full_cov)) if full_cov else None,
            "top_hits": [
                {
                    "target": h.get("target", ""),
                    "eval": float(h.get("eval", 1.0)),
                    "prob": float(h.get("prob", 0.0)),
                    "seqId": float(h.get("seqId", 0.0)),
                    "qStart": int(h.get("qStartPos", 0)),
                    "qEnd": int(h.get("qEndPos", 0)),
                    "dbStart": int(h.get("dbStartPos", 0)),
                    "dbEnd": int(h.get("dbEndPos", 0)),
                    "dbLen": int(h.get("dbLen", 0)),
                    "taxName": str(h.get("taxName", "")),
                }
                for h in sorted(hits, key=lambda x: x.get("eval", 1.0))[:10]
            ],
        }
        for rank, h in enumerate(sorted(hits, key=lambda x: x.get("eval", 1.0))[:25], 1):
            tsv_rows.append(
                {
                    "database": db,
                    "rank": rank,
                    "target": h.get("target", ""),
                    "evalue": h.get("eval", ""),
                    "prob": h.get("prob", ""),
                    "seq_id_pct": h.get("seqId", ""),
                    "q_start": h.get("qStartPos", ""),
                    "q_end": h.get("qEndPos", ""),
                    "q_len": h.get("qLen", ""),
                    "t_start": h.get("dbStartPos", ""),
                    "t_end": h.get("dbEndPos", ""),
                    "t_len": h.get("dbLen", ""),
                    "tax_name": h.get("taxName", ""),
                }
            )
    with open(DATA_DIR / "p1_structure_hits.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    # Foldseek UniProt validation check (PF02371 + S241 presence among top compact & full hits)
    cands_path = CACHE / "foldseek_uniprot_cands.json"
    checked = json.loads(cands_path.read_text()) if cands_path.exists() else {}
    val_rows = []
    for acc, info in checked.items():
        sq = info["seq"]
        has_s241 = bool(re.search(r"(?:DSG|RSG|QSG|SSG|TSG|HSG)", sq[180:]))
        val_rows.append(
            {
                "uniprot_acc": acc,
                "source_db": info["db"],
                "length_aa": info["len"],
                "foldseek_eval": info["fs_eval"],
                "pfam": info["pfam"],
                "has_PF02371": "PF02371" in info["pfam"],
                "has_IS621_xSG_motif": has_s241,
                "description": info["name"],
                "organism": info["org"],
            }
        )
    return {
        "note": (
            "Foldseek pdb100 v20240101 predates PDB 9MTY (2025) and 8WT6 (mid-2024), so 4LD0 (T. thermophilus RuvC) "
            "ranks #1 in pdb100; 9MTY and 8WT6 were aligned directly via PyMOL cealign. All active sampled "
            "afdb50/bfvd_v3 hits (including 263-281 aa compact hits) belong to canonical IS110 transposases "
            "(PF01548 +/- PF02371 + catalytic R/D/Q-x-SG Ser241 motif) or their N-terminal fragments."
        ),
        "databases": summary,
        "sampled_uniprot_verification": val_rows,
        "n_active_sampled_confirmed_IS110": sum(1 for v in val_rows if "PF01548" in v["pfam"]),
        "n_active_sampled": len(val_rows),
    }


def build_phylogeny(core_fridge_seqs: dict[str, str]) -> dict[str, Any]:
    """Run MAFFT L-INS-i + iqtree3 (-B 1000 -alrt 1000) on FRIDGE + TasR + IS110 + RuvC outgroups."""
    phylo_recs: list[tuple[str, str]] = []

    # Representative FRIDGE sequences covering all sub-clades (skip identical A3Wally/Dodo duplicates and 103-aa fragment)
    keep_fridge = [
        "QIG57856.1",
        "MGYP008780856986",
        "MGYP010944710120",
        "MBU6201269.1",
        "MGYP008469468752",
        "MGYP000971792374",
        "MGYP011013323850",
        "MHS2006644.1",
        "HEX7600131.1",
        "OZ512466.1_ORF1",
        "OZ516070.1_ORF1",
        "OZ524933.1_ORF1",
        "MDG6918295.1",
        "HZV24738.1",
        "MGYP001559723539",
        "MGYP001604800193",
        "MGYP001585452235",
    ]
    for acc in keep_fridge:
        phylo_recs.append((f"FRIDGE_{acc}", core_fridge_seqs[acc]))

    # TIGR-TasR (9MTY + ClusteredNR homologs if downloaded)
    t9 = "".join(read_fasta(CACHE / "9MTY_ent1.faa").values())
    phylo_recs.append(("TasR_9MTY_ref", t9))
    tasr_file = CACHE / "tasr_refs.faa"
    if tasr_file.exists():
        for hdr, sq in read_fasta(tasr_file).items():
            clean_id = re.sub(r"[^A-Za-z0-9_.]", "_", hdr)[:28]
            phylo_recs.append((f"TasR_{clean_id}", sq))

    # IS621 (8WT6) + canonical reviewed Swiss-Prot IS110/IS1111/PIVML/IS900/IS117
    i8 = "".join(read_fasta(CACHE / "8WT6_ent1.faa").values())
    phylo_recs.append(("IS110_IS621_8WT6", i8))
    refs = read_fasta(CACHE / "ref_outgroups.faa")
    for hdr, sq in refs.items():
        if hdr.startswith("sp|"):
            parts = hdr.split("|")
            acc = parts[1]
            mn = parts[2]
            phylo_recs.append((f"IS110_{acc}_{mn}", sq))
        elif hdr.startswith("TnpB_"):
            phylo_recs.append(("OUT_TnpB_ISDra2_8BF8", sq))
        elif hdr.startswith("Cas12f_9I8Y"):
            phylo_recs.append(("OUT_Cas12f_9I8Y", sq))

    # Primary tree: trim IS110/TasR/outgroups? Wait — compare FULL-LENGTH vs N-term RuvC core (approx 1-160 aa)
    full_faa = CACHE / "p1_phylogeny_full.faa"
    write_fasta(full_faa, phylo_recs)
    full_afa = CACHE / "p1_phylogeny_full.afa"
    aln_full = subprocess.check_output(
        ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(full_faa)], text=True
    )
    full_afa.write_text(aln_full, encoding="utf-8")

    # Trim poorly aligned gappy columns (>50% gaps) for cleaner ML tree
    def trim_afa(in_afa: Path, out_afa: Path, max_gap_frac: float = 0.50) -> tuple[int, int]:
        seqs = read_fasta(in_afa)
        keys = list(seqs.keys())
        L = len(seqs[keys[0]])
        keep_cols = [c for c in range(L) if sum(1 for k in keys if seqs[k][c] == "-") / len(keys) <= max_gap_frac]
        write_fasta(out_afa, [(k, "".join(seqs[k][c] for c in keep_cols)) for k in keys])
        return L, len(keep_cols)

    full_trim = CACHE / "p1_phylogeny_full_trim.afa"
    raw_cols, trim_cols = trim_afa(full_afa, full_trim, max_gap_frac=0.50)

    # Also build RuvC-only tree (keep only columns aligned to FRIDGE QIG57856 aa 1..135)
    fseqs = read_fasta(full_afa)
    qaln = fseqs["FRIDGE_QIG57856.1"]
    pos = 0
    ruvc_cols = []
    for ci, ch in enumerate(qaln):
        if ch != "-":
            pos += 1
        if 1 <= pos <= 135:
            gap_f = sum(1 for k in fseqs if fseqs[k][ci] == "-") / len(fseqs)
            if gap_f <= 0.60:
                ruvc_cols.append(ci)
    ruvc_trim = CACHE / "p1_phylogeny_ruvc_trim.afa"
    write_fasta(ruvc_trim, [(k, "".join(fseqs[k][c] for c in ruvc_cols)) for k in fseqs])

    # Run iqtree3 with -m MFP (or LG+F+G4 for speed? MFP on ~30 taxa x ~200 cols is super fast!)
    tree_results = {}
    for label, aln_path in [("full_trimmed", full_trim), ("ruvc_core_trimmed", ruvc_trim)]:
        prefix = CACHE / f"iqtree_{label}"
        cmd = [
            "iqtree3", "-s", str(aln_path), "-mset", "LG,WAG,Q.pfam,JTT", "-m", "MFP", "-B", "1000", "-alrt", "1000",
            "-nt", "4", "--seed", "42", "-redo", "-pre", str(prefix),
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        nwk = (Path(f"{prefix}.treefile")).read_text(encoding="utf-8").strip()
        log_txt = (Path(f"{prefix}.log")).read_text(encoding="utf-8")
        best_m = re.search(r"Best-fit model:\s*(\S+)", log_txt)
        # Parse exact unrooted bipartitions directly from IQ-TREE .treefile (never call root_with_outgroup,
        # which shifts Newick internal edge labels when outgroups are paraphyletic).
        from Bio import Phylo

        tree = Phylo.read(f"{prefix}.treefile", "newick")
        all_tips = {t.name for t in tree.get_terminals()}
        biparts: list[tuple[set[str], str]] = []
        for cl in tree.get_nonterminals():
            sub = {t.name for t in cl.get_terminals()}
            comp = all_tips - sub
            if not sub or not comp:
                continue
            lbl_str = str(cl.confidence) if cl.confidence is not None else (cl.name or "")
            biparts.append((sub, lbl_str))
            biparts.append((comp, lbl_str))

        def exact_bipart(target_set: set[str]) -> tuple[bool, str]:
            for side, sup in biparts:
                if side == target_set:
                    return True, sup
            return False, ""

        def clade_check(prefix_str: str) -> dict[str, Any]:
            targets = {t for t in all_tips if t.startswith(prefix_str)}
            if len(targets) < 2:
                return {"n_taxa": len(targets), "monophyletic": None, "support_SHaLRT_UFBoot": None}
            found, sup = exact_bipart(targets)
            return {
                "n_taxa": len(targets),
                "monophyletic": found,
                "support_SHaLRT_UFBoot": sup,
            }

        fridge_all = {t for t in all_tips if t.startswith("FRIDGE_")}
        out_all = {t for t in all_tips if t.startswith("OUT_")}
        out_mono, out_sup = exact_bipart(out_all)

        # Largest pure FRIDGE bipartition (strictly subset of FRIDGE)
        pure_fridge_max = 0
        pure_fridge_sup = ""
        pure_fridge_tips: list[str] = []
        for side, sup in biparts:
            if side and side.issubset(fridge_all) and len(side) > pure_fridge_max:
                pure_fridge_max = len(side)
                pure_fridge_sup = sup
                pure_fridge_tips = sorted(side)

        # Named unrooted bipartitions of interest (exact, zero label shift)
        named_sets = {
            "FRIDGE_17_vs_nonFRIDGE_16": fridge_all,
            "FRIDGE_backbone_15_vs_2": fridge_all - {"FRIDGE_HZV24738.1", "FRIDGE_MGYP001604800193"},
            "FRIDGE_Phage_Soil_3": {"FRIDGE_QIG57856.1", "FRIDGE_MGYP008780856986", "FRIDGE_MGYP010944710120"},
            "FRIDGE_Phage_Soil_core_2": {"FRIDGE_QIG57856.1", "FRIDGE_MGYP008780856986"},
            "FRIDGE_Chloroflexota_MGE_5": {
                "FRIDGE_HEX7600131.1", "FRIDGE_MHS2006644.1",
                "FRIDGE_OZ512466.1_ORF1", "FRIDGE_OZ516070.1_ORF1", "FRIDGE_OZ524933.1_ORF1",
            },
            "FRIDGE_Acidobacteriota_Fusions_4": {
                "FRIDGE_MBU6201269.1", "FRIDGE_MGYP000971792374",
                "FRIDGE_MGYP008469468752", "FRIDGE_MGYP011013323850",
            },
            "FRIDGE_Archaeal_Ext_3": {
                "FRIDGE_MDG6918295.1", "FRIDGE_MGYP001559723539", "FRIDGE_MGYP001585452235",
            },
            "FRIDGE_Acidothermaceae_GW_2": {"FRIDGE_HZV24738.1", "FRIDGE_MGYP001604800193"},
            "TIGR_TasR_6": {t for t in all_tips if t.startswith("TasR_")},
            "IS110_IS621_8": {t for t in all_tips if t.startswith("IS110_")},
        }
        named_biparts = {}
        for kname, tset in named_sets.items():
            ok, sup = exact_bipart(tset)
            sh_val, uf_val = (None, None)
            if ok and "/" in sup:
                p0, p1 = sup.split("/", 1)
                sh_val, uf_val = float(p0), float(p1)
            named_biparts[kname] = {
                "n_taxa": len(tset),
                "present": ok,
                "support_SHaLRT_UFBoot": sup if ok else None,
                "sh_alrt": sh_val,
                "ufboot2": uf_val,
            }

        tree_results[label] = {
            "n_taxa": len(phylo_recs),
            "alignment_raw_cols": raw_cols if label == "full_trimmed" else None,
            "alignment_used_cols": trim_cols if label == "full_trimmed" else len(ruvc_cols),
            "best_fit_model": best_m.group(1) if best_m else "unknown",
            "newick": nwk,
            "outgroup_monophyletic": out_mono,
            "outgroup_support_SHaLRT_UFBoot": out_sup if out_mono else None,
            "FRIDGE_clade": clade_check("FRIDGE_"),
            "largest_pure_FRIDGE_clade": {
                "n_taxa": pure_fridge_max,
                "of_total_FRIDGE": len(fridge_all),
                "support_SHaLRT_UFBoot": pure_fridge_sup,
                "tips": pure_fridge_tips,
            },
            "TasR_clade": clade_check("TasR_"),
            "IS110_clade": clade_check("IS110_"),
            "unrooted_bipartitions": named_biparts,
        }
        shutil.copy2(f"{prefix}.treefile", DATA_DIR / f"p1_phylogeny_{label}.treefile")
    return tree_results


def main() -> None:
    ensure_cached_inputs()
    qseq = "".join(read_fasta(RAW_CACHE / "QIG57856.1.faa").values())
    tseq = "".join(read_fasta(CACHE / "9MTY_ent1.faa").values())
    iseq = "".join(read_fasta(CACHE / "8WT6_ent1.faa").values())

    af_qc = analyze_af_model(CACHE / "AF_QIG57856_clean.pdb", qseq)
    pymol_res = run_pymol_structural_audit()
    charge = analyze_domain_charge(qseq, tseq, iseq)
    synteny, repeats = analyze_gd_synteny_and_repeats()
    catalog, core_fridge_seqs, census = build_catalog_and_fasta()
    foldseek_res = summarize_foldseek()
    phylo_res = build_phylogeny(core_fridge_seqs)

    # Pfam 37.2 comparison table from cached hmmscan JSONs
    pfam_cmp = {}
    for lbl, fn in [
        ("FRIDGE_QIG57856.1", CACHE / "hmmer_hmmscan_pfam.json"),
        ("TasR_9MTY", CACHE / "pfam_TasR_9MTY.json"),
        ("IS621_8WT6", CACHE / "pfam_IS621_8WT6.json"),
    ]:
        if fn.exists():
            d = json.loads(fn.read_text(encoding="utf-8"))
            hits = (d.get("result") or {}).get("hits") or []
            pfam_cmp[lbl] = [
                {
                    "acc": h.get("acc"),
                    "desc": (h.get("metadata") or {}).get("description"),
                    "evalue": float(h.get("evalue", 1.0)),
                    "included": bool(h.get("is_included")),
                    "ali_range": f"{h['domains'][0]['iali']}-{h['domains'][0]['jali']}" if h.get("domains") else "",
                }
                for h in hits[:5]
            ]

    report = {
        "audit_pillar": "p1_family_structure",
        "conjecture": 31,
        "title": "FRIDGE (five-ribonucleotide-instructed dual-guide endonucleases): family census, structure, catalysis, and TIGR-Tas/IS110 relationship",
        "provenance": {
            "seed_protein": "QIG57856.1 (Microbacterium phage PauloDiaboli gp138, 264 aa, MN908685.1:85041..85835)",
            "reference_pdbs": ["9MTY (TIGR-TasR-tigRNA-DNA, 3.05 A, doi:10.1126/science.adv9789)", "8WT6 (IS621-bridgeRNA-DNA, 2.50 A, doi:10.1038/s41586-024-07570-2)"],
            "alphafold_model": "AF-0000000000271511-model_v2 (archived A0A6G6XIK6, exact 264/264 match to QIG57856.1)",
            "flshclust_zenodo_verified": "https://zenodo.org/api/records/8371343 (doi:10.5281/zenodo.8371343; Data_S2_Redundant_Loci.zip 477.69 MB, Data_S4_ProteinProteinAssociations.tsv.zip 661.99 MB; inspected remotely without downloading 1.14 GB)",
            "search_databases": [
                "NCBI nr_cluster_seq BLASTP (iterative graph walk from QIG57856.1, MBU6201269.1, MHS2006644.1, HEX7600131.1, MDG6918295.1, HZV24738.1, and 5 MGnify seeds)",
                "NCBI nuccore 7 Microbacterium Cluster GD giant phages (186-195 kb)",
                "EBI HMMER v1 phmmer/jackhmmer/hmmsearch vs UniProt 2025_01 (245,001,337 seqs), RefProt 2025_01 (89,460,830 seqs), PDB 03.25 (170,694 seqs), Pfam 37.2 (24,076 models), and MGnify30-C2 v2026_07 (128,674,267 non-singleton clusters)",
                "Foldseek API (mode=3diaa) across afdb50, afdb_swissprot, bfvd_v3, cath50, mgnify_esm30, and pdb100",
            ],
            "note_full_ncbi_nr_queue": "Full NCBI nr, refseq_protein, and env_nr BLASTP RIDs remained in WAITING queue; nr_cluster_seq completed in ~30 s per query.",
        },
        "cohort_census": census,
        "microbacterium_gd_synteny": synteny,
        "direct_repeat_scan_pm3kb": repeats,
        "alphafold_model_qc": af_qc,
        "pfam_37_2_comparison": pfam_cmp,
        "structural_alignment_pymol": pymol_res,
        "domain_charge_polarity": charge,
        "foldseek_summary": foldseek_res,
        "phylogeny_iqtree3": phylo_res,
        "key_caveats": [
            "Anthropic's 14,702-member census pooled 1.94 billion metagenomic cluster representatives including Logan, IMG/M, IMG/VR, and structural clustering across 3,196 FLSHclust families; public sequence/HMM databases (NCBI ClusteredNR, ENA, UniProtKB, MGnify30-C2) capture only a tiny, deeply divergent slice (20 curated members, including 3 complete Microbacterium phage genomes representing a single >99.6%-identical cluster).",
            "Across all 11 INSD genomic loci (8 NCBI + 3 complete circular ENA Chloroflexota chromosomes), 3/11 (27.3%) FRIDGE-like proteins are in complete phage genomes (3/8 = 37.5% in NCBI alone), and all 3 belong to the same Cluster GD1 Microbacterium phage lineage (PauloDiaboli, A3Wally, Dodo); the remaining 8/11 (72.7%) reside on prokaryotic/archaeal MAG chromosomes and contigs (3 complete circular Chloroflexota chromosomes, 1 integrase/excisionase-adjacent MGE, 1 archaeal 312 kb contig, 1 27.6 kb cellular/defense-like contig, and 2 short 2.0-5.3 kb partial contigs).",
            "MGYP011013323850 (312 aa) is a natural chimeric fusion of an N-terminal FRIDGE RuvC domain (aa 16-170) to a C-terminal GIY-YIG nuclease domain (aa 171-312), and MGYP008469468752 (569 aa) fuses a C-terminal FRIDGE domain (aa 321-568) to a 320-aa unannotated N-terminal domain with zero Pfam/ClusteredNR hits.",
            "ESMFold v1 API returned HTTP 410 (replaced by authenticated ESMFold2), so structural modeling used the archived exact-match AlphaFold2 model AF-0000000000271511-model_v2 (pLDDT=91.11). Foldseek pdb100 v20240101 predates 9MTY and 8WT6, so direct superposition used PyMOL cealign.",
            "A single FRIDGE monomer possesses only one DEDD catalytic site (D7/E45/D92/D95). In 9MTY (TasR homodimer), the two active-site Mg2+ ions are 47.95 A apart and the DNA cuts are 41.02 A apart across a 16-18 bp bent target; dsDNA cleavage of an 8-bp site (~27.2 A B-form span) therefore requires either a distinct compact homodimerization geometry (consistent with the shorter, structurally divergent C-terminal domain) or sequential nicking.",
            "Several divergent homologs (e.g., MHS2006644.1, HEX7600131.1, MGYP001559723539, MGYP001604800193) show substitutions or alignment shifts in RuvC-I/III; experimental/structural confirmation is needed to distinguish active variants from catalytically dead homologs.",
        ],
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_json = RESULTS_DIR / "p1_family_structure_audit.json"
    out_json.write_text(json.dumps(sanitize_json(report), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} ({out_json.stat().st_size} bytes)")
    print(f"Wrote {DATA_DIR / 'p1_fridge_catalog.tsv'} ({len(catalog)} rows)")
    print(f"Wrote {DATA_DIR / 'p1_fridge_homologs.faa'}")
    print(f"Wrote {DATA_DIR / 'p1_structure_hits.tsv'}")
    for lbl, tr in phylo_res.items():
        print(
            f"PHYLO {lbl}: taxa={tr['n_taxa']} cols={tr['alignment_used_cols']} model={tr['best_fit_model']} "
            f"FRIDGE_mono={tr['FRIDGE_clade']['monophyletic']} ({tr['FRIDGE_clade']['support_SHaLRT_UFBoot']}) "
            f"max_pure_FRIDGE={tr['largest_pure_FRIDGE_clade']['n_taxa']}/{tr['largest_pure_FRIDGE_clade']['of_total_FRIDGE']} ({tr['largest_pure_FRIDGE_clade']['support_SHaLRT_UFBoot']}) "
            f"TasR_mono={tr['TasR_clade']['monophyletic']} ({tr['TasR_clade']['support_SHaLRT_UFBoot']}) "
            f"IS110_mono={tr['IS110_clade']['monophyletic']} ({tr['IS110_clade']['support_SHaLRT_UFBoot']})"
        )


if __name__ == "__main__":
    main()
