#!/usr/bin/env python3
"""Pillar 7 v2: reproducible custom-MSA ColabFold RdRp US-align benchmark.

Regenerates three tracked tables from tracked ColabFold models plus cached
reference structures:
  - data/p7_colabfold_rdrp_usalign.tsv      (L1 vs 21 PDB + AFDB, seq/-mm 3/-mm 6)
  - data/p7_colabfold_triad_geometry.json   (catalytic triad geometry + 4-atom RMSD)
  - data/p7_rdrp_60pair_pdb_baseline.tsv    (12-rep 66-pair baseline, full-chain AND
                                              RdRp-core-trimmed, intra vs inter phylum)
and merges a QC/summary block into results/p7_af3_structure_audit.json under
key "colabfold_v2_benchmark".

Inputs (no personal paths; all under $C216_CACHE, default /tmp/c216_cache):
  - $C216_CACHE/p7/colabfold_refs/<label>.pdb   chain-extracted reference structures
    (missing PDB entries are fetched from RCSB and chain-extracted with gemmi;
     missing AFDB models are fetched from the AlphaFold DB API)
  - ColabFold raw outputs (5 ranks, score JSONs, log.txt) from
    $C216_CACHE/p7/colabfold_results/ or, if absent, from
    zenodo_release/c216_01_colabfold_af3_structures.tar.gz
  - US-align binary: $USALIGN, else `USalign` on PATH, else $C216_CACHE/bin/USalign
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import PDBIO, PDBParser, Select

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from _paths import AUDIT_DIR, CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

USER_AGENT = "conjecture216-audit-p7-v2/1.0"
MODELS_DIR = DATA_DIR / "colabfold_models"
P7 = pillar_cache("p7")
REFS_DIR = P7 / "colabfold_refs"
US_CACHE = P7 / "usalign_cache"
CF_RESULTS_DIR = P7 / "colabfold_results"
ZENODO_TAR = AUDIT_DIR / "zenodo_release" / "c216_01_colabfold_af3_structures.tar.gz"
ZENODO_PREFIX = "c216_01_colabfold_af3_structures/colabfold_l4_rdrp_and_orf1/"
N_THREADS = int(os.environ.get("C216_THREADS", "8"))

# ---------------------------------------------------------------------------
# Reference structures (21 PDB entries = 18 distinct viruses; 3 apo/holo pairs)
# label, PDB id, chain, virus (for distinct-virus count), plotted in Fig 6C
# ---------------------------------------------------------------------------
PDB_REFS = [
    ("Birnaviridae_IBDV_VP1_2PGG_A", "2PGG", "A", "IBDV", True),
    ("Birnaviridae_IPNV_VP1_3ZED_A", "3ZED", "A", "IPNV", True),
    ("Birnaviridae_IPNV_VP1_2YIA_A", "2YIA", "A", "IPNV", True),
    ("Cystoviridae_phi6_P2_1HHS_A", "1HHS", "A", "phi6", True),
    ("Kitrinoviricota_DENV_NS5_2J7U_A", "2J7U", "A", "DENV", True),
    ("Kitrinoviricota_HCV_NS5B_1C2P_A", "1C2P", "A", "HCV", True),
    ("Kitrinoviricota_Nodavirus_8FMB_A", "8FMB", "A", "Nodavirus", False),
    ("Lenarviricota_Qbeta_3MMP_F", "3MMP", "F", "Qbeta", True),
    ("Negarnaviricota_BatIAV_PB1_4WSB_B", "4WSB", "B", "BatIAV", True),
    ("Negarnaviricota_H5N1_PB1_6QPF_B", "6QPF", "B", "H5N1", True),
    ("Negarnaviricota_VSV_L_6U1X_A", "6U1X", "A", "VSV", True),
    ("Permutotetraviridae_TaV_4XHI_A", "4XHI", "A", "TaV", True),
    ("Permutotetraviridae_TaV_RNA_7OM6_A", "7OM6", "A", "TaV", True),
    ("Picobirnaviridae_hPBV_5I61_A", "5I61", "A", "hPBV", True),
    ("Picornavirales_CVB3_3Dpol_4K4Z_A", "4K4Z", "A", "CVB3", True),
    ("Picornavirales_Polio_3Dpol_1RA6_A", "1RA6", "A", "Poliovirus", True),
    ("Pisuviricota_SARSCoV2_nsp12_6M71_A", "6M71", "A", "SARS-CoV-2", True),
    ("Reovirales_BmCPV_6TY8_A", "6TY8", "A", "BmCPV", True),
    ("Reovirales_Rotavirus_VP1_2R7R_A", "2R7R", "A", "Rotavirus", True),
    ("Reovirales_lambda3_1MUK_A", "1MUK", "A", "Reovirus", False),
    ("Reovirales_lambda3_elong_1N35_A", "1N35", "A", "Reovirus", True),
]
AF_REFS = {
    "AF_A0A2V0RJW6_GBH21712": "A0A2V0RJW6",
    "AF_A0A2V0RH22_GBH21828": "A0A2V0RH22",
    "AF_A0A2V0RBM0_PBV_ctrl": "A0A2V0RBM0",
    "AF_A0A0K8TX75_RdRp_ctrl": "A0A0K8TX75",
}

# 12 phylum representatives for the PDB-PDB baseline. RdRp-core trim ranges use
# author residue numbering and were checked against the PDB files: motif C
# 1MUK GDD@734-736 (RdRp 380-890; drops N-term 2-379 + C-term bracelet 891-1265),
# 6U1X GDN@714-716 (RdRp 35-865; drops PRNTase/connector/MT/CTD 866-2109),
# 6M71 SDD@760-761 (RdRp 366-932; drops NiRAN + interface 31-365).
# The other 9 reps are single polymerase domains/subunits (<=790 aa; 2J7U is
# already the NS5 RdRp domain 273-883) and are left untrimmed.
REPS_12 = [
    ("Pisuv_PBV_5I61", "Pisuviricota", "Picobirnaviridae_hPBV_5I61_A", None),
    ("Pisuv_Polio_1RA6", "Pisuviricota", "Picornavirales_Polio_3Dpol_1RA6_A", None),
    ("Pisuv_SARS2_6M71", "Pisuviricota", "Pisuviricota_SARSCoV2_nsp12_6M71_A", (366, 932, "SDD")),
    ("Kitr_HCV_1C2P", "Kitrinoviricota", "Kitrinoviricota_HCV_NS5B_1C2P_A", None),
    ("Kitr_DENV_2J7U", "Kitrinoviricota", "Kitrinoviricota_DENV_NS5_2J7U_A", None),
    ("Duplo_phi6_1HHS", "Duplornaviricota", "Cystoviridae_phi6_P2_1HHS_A", None),
    ("Duplo_Reo_1MUK", "Duplornaviricota", "Reovirales_lambda3_1MUK_A", (380, 890, "GDD")),
    ("Lenar_Qbeta_3MMP", "Lenarviricota", "Lenarviricota_Qbeta_3MMP_F", None),
    ("Negar_VSV_6U1X", "Negarnaviricota", "Negarnaviricota_VSV_L_6U1X_A", (35, 865, "GDN")),
    ("Negar_IAV_4WSB", "Negarnaviricota", "Negarnaviricota_BatIAV_PB1_4WSB_B", None),
    ("Birna_IPNV_3ZED", "Birnaviridae", "Birnaviridae_IPNV_VP1_3ZED_A", None),
    ("Permut_TaV_4XHI", "Permutotetraviridae", "Permutotetraviridae_TaV_4XHI_A", None),
]

# Catalytic triad residue numbers (author numbering): Motif A D, Motif B S, Motif C D1/D2(N)
TRIAD_SPECS = [
    ("l1_22760_rdrp_custom", "A-B-C", "model:l1_22760_rdrp.pdb", {"A": 338, "B": 376, "C_D1": 409, "C_D2": 410}),
    ("l1_22760_rdrp_plus_cab", "A-B-C", "model:l1_22760_rdrp_plus_cab.pdb", {"A": 338, "B": 376, "C_D1": 409, "C_D2": 410}),
    ("l1_104685_rdrp_custom", "A-B-C", "model:l1_104685_rdrp.pdb", {"A": 328, "B": 356, "C_D1": 391, "C_D2": 392}),
    ("AF_A0A2V0RJW6_F1_v6", "C-A-B", "ref:AF_A0A2V0RJW6_GBH21712", {"A": 334, "B": 365, "C_D1": 320, "C_D2": 321}),
    ("PDB_3ZED_A_IPNV", "C-A-B", "ref:Birnaviridae_IPNV_VP1_3ZED_A", {"A": 402, "B": 471, "C_D1": 388, "C_D2": 389}),
    ("PDB_2PGG_A_IBDV", "C-A-B", "ref:Birnaviridae_IBDV_VP1_2PGG_A", {"A": 416, "B": 484, "C_D1": 402, "C_D2": 403}),
    ("PDB_1RA6_A_Polio", "A-B-C", "ref:Picornavirales_Polio_3Dpol_1RA6_A", {"A": 233, "B": 288, "C_D1": 328, "C_D2": 329}),
]

CF_TARGETS = ["l1_22760_rdrp_custom", "l1_104685_rdrp_custom", "l1_22760_rdrp_plus_cab"]

USALIGN_FIELDS = ["query", "target", "lineage", "L_q", "L_t", "seq_aln", "seq_rmsd", "seq_id",
                  "seq_tm_q", "seq_tm_t", "seq_tm_max", "cp_aln", "cp_rmsd", "cp_tm_q", "cp_tm_t",
                  "sns_aln", "sns_rmsd", "sns_tm_q", "sns_tm_t"]
CP_SNS_LINEAGES_FULL = {"Birnaviridae", "Permutotetraviridae", "SG025_CAB_AFDB", "Picobirnaviridae",
                        "Cystoviridae", "Picornavirales", "Kitrinoviricota", "Lenarviricota"}
CP_SNS_LINEAGES_PALM = {"Birnaviridae", "Permutotetraviridae", "SG025_CAB_AFDB"}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def find_usalign() -> str:
    for cand in (os.environ.get("USALIGN"), shutil.which("USalign"), str(CACHE_ROOT / "bin" / "USalign")):
        if cand and Path(cand).exists():
            return cand
    raise FileNotFoundError("US-align not found: set $USALIGN, put USalign on PATH, or copy it to $C216_CACHE/bin/")


USALIGN = find_usalign()


def usalign_version() -> str:
    out = subprocess.run([USALIGN, "-h"], capture_output=True, text=True).stdout
    m = re.search(r"US-align \(Version (\d+)\)", out)
    return m.group(1) if m else "unknown"


US_VERSION = usalign_version()


def parse_usalign(out: str) -> dict:
    r = {}
    for line in out.splitlines():
        if line.startswith("Length of Structure_1:"):
            r["L1"] = int(line.split(":")[1].split()[0])
        elif line.startswith("Length of Structure_2:"):
            r["L2"] = int(line.split(":")[1].split()[0])
        elif line.startswith("Aligned length="):
            parts = line.split(",")
            r["aln"] = int(parts[0].split("=")[1].strip())
            r["rmsd"] = float(parts[1].split("=")[1].strip())
            r["seq_id"] = float(parts[2].split("=")[2].strip())
        elif line.startswith("TM-score="):
            val = float(line.split()[1])
            if "Structure_1" in line or "Chain_1" in line:
                r["tm1"] = val
            elif "Structure_2" in line or "Chain_2" in line:
                r["tm2"] = val
    r["tm_max"] = max(r["tm1"], r["tm2"])
    r["tm_shorter"] = r["tm1"] if r["L1"] <= r["L2"] else r["tm2"]
    r["tm_longer"] = r["tm2"] if r["L1"] <= r["L2"] else r["tm1"]
    return r


def run_usalign(p1: Path, p2: Path, flags: tuple[str, ...] = ()) -> dict:
    """US-align with an on-disk cache keyed by binary version, input bytes and flags."""
    h = hashlib.sha256()
    h.update(US_VERSION.encode())
    h.update(Path(p1).read_bytes())
    h.update(b"|")
    h.update(Path(p2).read_bytes())
    h.update(("|" + " ".join(flags)).encode())
    US_CACHE.mkdir(parents=True, exist_ok=True)
    cf = US_CACHE / f"{h.hexdigest()}.txt"
    if cf.exists() and cf.stat().st_size > 0:
        out = cf.read_text()
    else:
        out = subprocess.check_output([USALIGN, str(p1), str(p2), "-ter", "0", *flags],
                                      text=True, stderr=subprocess.DEVNULL)
        cf.write_text(out)
    return parse_usalign(out)


def http_get(url: str, timeout: int = 120) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def fetch_pdb_chain(pdb_id: str, chain: str, dest: Path) -> None:
    import gemmi
    with tempfile.TemporaryDirectory() as td:
        cif = Path(td) / f"{pdb_id}.cif"
        cif.write_bytes(http_get(f"https://files.rcsb.org/download/{pdb_id}.cif"))
        st = gemmi.read_structure(str(cif))
        st.remove_ligands_and_waters()
        st.remove_hydrogens()
        model = st[0]
        for name in [c.name for c in model if c.name != chain]:
            model.remove_chain(name)
        for i in range(len(st) - 1, 0, -1):
            del st[i]
        st.write_pdb(str(dest))


def fetch_afdb(acc: str, dest: Path) -> None:
    meta = json.loads(http_get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", 30).decode())
    dest.write_bytes(http_get(meta[0]["pdbUrl"]))


def ref_path(label: str) -> Path:
    REFS_DIR.mkdir(parents=True, exist_ok=True)
    p = REFS_DIR / f"{label}.pdb"
    if p.exists() and p.stat().st_size > 0:
        return p
    if label in AF_REFS:
        alt = REFS_DIR / f"AF-{AF_REFS[label]}-F1-model_v6.pdb"
        if alt.exists():
            return alt
        fetch_afdb(AF_REFS[label], alt)
        return alt
    spec = {x[0]: x for x in PDB_REFS}[label]
    fetch_pdb_chain(spec[1], spec[2], p)
    return p


def structure_path(key: str) -> Path:
    kind, name = key.split(":", 1)
    return MODELS_DIR / name if kind == "model" else ref_path(name)


def load_chain(path: Path):
    st = PDBParser(QUIET=True).get_structure("x", str(path))
    ch = next(next(st.get_models()).get_chains())
    res = [r for r in ch.get_residues() if r.id[0] == " " and "CA" in r]
    seq = "".join(protein_letters_3to1.get(r.get_resname().capitalize(), "X") for r in res)
    return res, {r.id[1]: r for r in res}, seq


def crop_by_resnum(src: Path, lo: int, hi: int, dst: Path) -> int:
    class _Sel(Select):
        def accept_residue(self, res):
            return res.id[0] == " " and lo <= res.id[1] <= hi
    io = PDBIO()
    io.set_structure(PDBParser(QUIET=True).get_structure("x", str(src)))
    io.save(str(dst), _Sel())
    return len(load_chain(dst)[0])


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    Pc, Qc = P - P.mean(axis=0), Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, np.sign(d)]) @ U.T
    return float(np.sqrt(((Pc @ R.T - Qc) ** 2).sum() / len(P)))


def polar_atoms(res):
    rn = res.get_resname()
    names = {"ASP": ["OD1", "OD2"], "ASN": ["OD1", "ND2"], "SER": ["OG"], "THR": ["OG1"]}.get(rn, ["CA"])
    pts = [res[a].get_coord() for a in names if a in res]
    return pts or [res["CA"].get_coord()]


def min_polar_dist(r1, r2) -> float:
    return float(min(np.linalg.norm(a - b) for a in polar_atoms(r1) for b in polar_atoms(r2)))


def fmt(v) -> str:
    return "" if v is None or v == "" else str(v)


# ---------------------------------------------------------------------------
# 1. L1 vs 21 PDB + AFDB US-align table (data/p7_colabfold_rdrp_usalign.tsv)
# ---------------------------------------------------------------------------
def build_usalign_table(tmp: Path) -> list[dict]:
    l1a = MODELS_DIR / "l1_22760_rdrp.pdb"
    l1b = MODELS_DIR / "l1_104685_rdrp.pdb"
    l1c = MODELS_DIR / "l1_22760_rdrp_plus_cab.pdb"
    palm_a, palm_b = tmp / "l1_22760_palm_255_430.pdb", tmp / "l1_104685_palm_235_410.pdb"
    assert crop_by_resnum(l1a, 255, 430, palm_a) == 176
    assert crop_by_resnum(l1b, 235, 410, palm_b) == 176
    queries = [("l1_22760_rdrp", l1a), ("l1_104685_rdrp", l1b), ("l1_22760_plus_cab", l1c),
               ("l1_22760_palm", palm_a), ("l1_104685_palm", palm_b)]
    targets = [("l1_22760_rdrp", "Lineage1_ABC", l1a), ("l1_104685_rdrp", "Lineage1_ABC", l1b),
               ("l1_22760_plus_cab", "Lineage1_ABC_deperm", l1c),
               ("AF_A0A2V0RJW6_GBH21712", "SG025_CAB_AFDB", ref_path("AF_A0A2V0RJW6_GBH21712"))]
    targets += [(lbl, lbl.split("_")[0], ref_path(lbl)) for lbl, *_ in PDB_REFS]

    jobs = []
    for qn, qp in queries:
        for tn, tlin, tp in targets:
            if qn == tn:
                continue
            palm = "palm" in qn
            do_extra = tlin in (CP_SNS_LINEAGES_PALM if palm else CP_SNS_LINEAGES_FULL)
            jobs.append((qn, qp, tn, tlin, tp, do_extra, True))

    # Supplementary rows: SG025 C-A-B AFDB models, PDB-PDB and AF2 positive-control calibration
    z3, x4 = "Birnaviridae_IPNV_VP1_3ZED_A", "Permutotetraviridae_TaV_4XHI_A"
    pbv, pol = "Picobirnaviridae_hPBV_5I61_A", "Picornavirales_Polio_3Dpol_1RA6_A"
    hcv, qb = "Kitrinoviricota_HCV_NS5B_1C2P_A", "Lenarviricota_Qbeta_3MMP_F"
    rh22 = "AF_A0A2V0RH22_GBH21828"
    supp = [("l1_22760_rdrp", l1a, rh22, "SG025_CAB_AFDB", True),
            ("l1_104685_rdrp", l1b, rh22, "SG025_CAB_AFDB", True)]
    for qn, qref, tl in [("PDB_PBV_5I61_A", pbv, [pol, hcv, z3, x4, qb]),
                         ("PDB_Polio_1RA6_A", pol, [hcv, z3, x4, qb])]:
        supp += [(qn, ref_path(qref), t, "Calibration_PDB_PDB", t in (z3, x4)) for t in tl]
    for qn in ("AF_A0A2V0RBM0_PBV_ctrl", "AF_A0A0K8TX75_RdRp_ctrl"):
        supp += [(qn, ref_path(qn), t, "Calibration_AF2_ctrl", False) for t in (pbv, pol, hcv, z3)]
    supp += [("AF_A0A2V0RJW6_GBH21712", ref_path("AF_A0A2V0RJW6_GBH21712"), t, "SG025_CAB_vs_PDB", t in (z3, x4))
             for t in (pbv, pol, hcv, z3, x4, qb)]
    supp += [(rh22, ref_path(rh22), t, "SG025_CAB_vs_PDB", False) for t in (pbv, pol, hcv, z3)]
    for qn, qp, tn, tlin, do_sns in supp:
        jobs.append((qn, qp, tn, tlin, ref_path(tn), do_sns, False))

    def work(job):
        qn, qp, tn, tlin, tp, do_extra, main_block = job
        s = run_usalign(qp, tp)
        row = {"query": qn, "target": tn, "lineage": tlin, "L_q": s["L1"], "L_t": s["L2"],
               "seq_aln": s["aln"], "seq_rmsd": s["rmsd"], "seq_id": s["seq_id"],
               "seq_tm_q": s["tm1"], "seq_tm_t": s["tm2"], "seq_tm_max": s["tm_max"]}
        if do_extra and main_block:
            c = run_usalign(qp, tp, ("-mm", "3"))
            row.update(cp_aln=c["aln"], cp_rmsd=c["rmsd"], cp_tm_q=c["tm1"], cp_tm_t=c["tm2"])
        if do_extra:
            n = run_usalign(qp, tp, ("-mm", "6"))
            row.update(sns_aln=n["aln"], sns_rmsd=n["rmsd"], sns_tm_q=n["tm1"], sns_tm_t=n["tm2"])
        return row

    with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
        return list(ex.map(work, jobs))


# ---------------------------------------------------------------------------
# 2. Catalytic triad geometry (data/p7_colabfold_triad_geometry.json)
# ---------------------------------------------------------------------------
def build_triad(cf_dir: Path | None) -> dict:
    geom, triad = {}, {}
    for name, order, key, idx in TRIAD_SPECS:
        _, by_id, _ = load_chain(structure_path(key))
        rA, rB, rC1, rC2 = (by_id[idx[k]] for k in ("A", "B", "C_D1", "C_D2"))
        caA, caB, caC1, caC2 = (r["CA"].get_coord() for r in (rA, rB, rC1, rC2))
        triad[name] = np.array([caA, caB, caC1, caC2])
        geom[name] = {
            "palm_order": order,
            "residues": {k: f"{by_id[v].get_resname()}{v}" for k, v in idx.items()},
            "motif_plddt_or_bfac": {k: round(float(by_id[v]["CA"].get_bfactor()), 2) for k, v in idx.items()},
            "A_to_C_D1_ca_A": round(float(np.linalg.norm(caA - caC1)), 2),
            "A_to_C_D1_polar_O_A": round(min_polar_dist(rA, rC1), 2),
            "A_to_C_D2_or_N_ca_A": round(float(np.linalg.norm(caA - caC2)), 2),
            "A_to_C_D2_or_N_polar_A": round(min_polar_dist(rA, rC2), 2),
            "A_to_B_ca_A": round(float(np.linalg.norm(caA - caB)), 2),
            "B_to_C_D1_ca_A": round(float(np.linalg.norm(caB - caC1)), 2),
            "C_D1_to_D2_or_N_ca_A": round(float(np.linalg.norm(caC1 - caC2)), 2),
            "C_D1_to_D2_or_N_polar_A": round(min_polar_dist(rC1, rC2), 2),
        }
    names = [x[0] for x in TRIAD_SPECS]
    rmsd = {f"{a}__vs__{b}": round(kabsch_rmsd(triad[a], triad[b]), 3) for a in names for b in names}
    out = {
        "species_note": ("PDB 3ZED chain A is infectious pancreatic necrosis virus (IPNV, Aquabirnavirus) VP1 "
                         "(Bahar et al. 2013, J. Virol. 87:3229); PDB 2PGG chain A is the true IBDV VP1 control."),
        "geometry": geom,
        "triad_4atom_kabsch_rmsd_A": rmsd,
    }
    if cf_dir is not None:
        conv = {}
        for stem, idx in [("l1_22760_rdrp_custom", TRIAD_SPECS[0][3]), ("l1_104685_rdrp_custom", TRIAD_SPECS[2][3]),
                          ("l1_22760_rdrp_plus_cab", TRIAD_SPECS[1][3])]:
            vals = []
            for p in sorted(cf_dir.glob(f"{stem}_unrelaxed_rank_00*.pdb")):
                _, by_id, _ = load_chain(p)
                pts = np.array([by_id[idx[k]]["CA"].get_coord() for k in ("A", "B", "C_D1", "C_D2")])
                vals.append(round(kabsch_rmsd(pts, triad["PDB_3ZED_A_IPNV"]), 3))
            conv[stem] = vals
        out["triad_rmsd_vs_3ZED_IPNV_all_5_ranks_A"] = conv
    return out


# ---------------------------------------------------------------------------
# 3. 12-rep PDB baseline, full-chain + RdRp-core-trimmed (data/p7_rdrp_60pair_pdb_baseline.tsv)
# ---------------------------------------------------------------------------
BASELINE_FIELDS = ["record_type", "struct1", "struct2", "seq_tm_max", "seq_tm1", "seq_tm2", "aln_len",
                   "rmsd", "seq_id", "pair_scope", "phylum1", "phylum2", "range1", "range2",
                   "tm_shorter_full", "tm_shorter_trimmed", "tm_longer_trimmed", "aln_len_trimmed",
                   "rmsd_trimmed", "seq_id_trimmed", "trimmed_any", "nn_value"]


def build_baseline(tmp: Path) -> tuple[list[dict], dict]:
    full, trim, rng, phy, trim_check = {}, {}, {}, {}, {}
    for name, phylum, label, tr in REPS_12:
        full[name] = ref_path(label)
        phy[name] = phylum
        if tr is None:
            trim[name] = full[name]
            rng[name] = "full"
        else:
            lo, hi, motif = tr
            tp = tmp / f"{name}_rdrp_{lo}_{hi}.pdb"
            n = crop_by_resnum(full[name], lo, hi, tp)
            res, _, seq = load_chain(full[name])
            hits = [res[m.start()].id[1] for m in re.finditer(motif, seq)]
            assert hits and all(lo <= h <= hi for h in hits), (name, motif, hits)
            trim_check[name] = {"range": f"{lo}-{hi}", "n_ca_trimmed": n, "n_ca_full": len(res),
                                "motif_C": motif, "motif_C_first_resnum": hits}
            trim[name] = tp
            rng[name] = f"{lo}-{hi}"

    names = [x[0] for x in REPS_12]
    jobs = [(names[i], names[j]) for i in range(len(names)) for j in range(i + 1, len(names))]

    def work(pair):
        a, b = pair
        f = run_usalign(full[a], full[b])
        t = f if (trim[a] == full[a] and trim[b] == full[b]) else run_usalign(trim[a], trim[b])
        return a, b, f, t

    with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
        pairs = list(ex.map(work, jobs))

    def row(rt, a, b, f, t, scope, nn=None):
        return {"record_type": rt, "struct1": a, "struct2": b,
                "seq_tm_max": f"{f['tm_max']:.3f}", "seq_tm1": f"{f['tm1']:.3f}",
                "seq_tm2": f"{f['tm2']:.3f}", "aln_len": f["aln"],
                "rmsd": f"{f['rmsd']:.2f}", "seq_id": f"{f['seq_id']:.3f}",
                "pair_scope": scope, "phylum1": phy.get(a, "Supergroup025"), "phylum2": phy.get(b, ""),
                "range1": rng.get(a, "full"), "range2": rng.get(b, "full"),
                "tm_shorter_full": f"{f['tm_shorter']:.5f}",
                "tm_shorter_trimmed": f"{t['tm_shorter']:.5f}",
                "tm_longer_trimmed": f"{t['tm_longer']:.5f}",
                "aln_len_trimmed": t["aln"],
                "rmsd_trimmed": f"{t['rmsd']:.2f}",
                "seq_id_trimmed": f"{t['seq_id']:.3f}",
                "trimmed_any": int(rng.get(a, "full") != "full" or rng.get(b, "full") != "full"),
                "nn_value": "" if nn is None else f"{nn:.3f}"}

    rows, recs = [], []
    for a, b, f, t in pairs:
        scope = "intra_phylum" if phy[a] == phy[b] else "inter_phylum"
        rows.append(row(scope, a, b, f, t, scope))
        recs.append((a, b, f, t, scope))

    nn = {"all66_full": {}, "inter_full": {}, "inter_trimmed": {}, "all66_trimmed": {}}
    for basis, rt in [("all66_full", "nearest_neighbor_max"), ("inter_full", "nearest_neighbor_inter_full"),
                      ("inter_trimmed", "nearest_neighbor_inter_trimmed")]:
        for name in sorted(names):
            cands = [r for r in recs if name in (r[0], r[1]) and (basis.startswith("all66") or r[4] == "inter_phylum")]
            key = (lambda r: r[3]["tm_shorter"]) if basis.endswith("trimmed") else (lambda r: r[2]["tm_max"])
            best = max(cands, key=key)
            other = best[1] if best[0] == name else best[0]
            nn[basis][name] = {"neighbor": other, "tm": key(best), "scope": best[4]}
            rows.append(row(rt, name, other, best[2], best[3], best[4], key(best)))
    for name in names:
        cands = [r for r in recs if name in (r[0], r[1])]
        best = max(cands, key=lambda r: r[3]["tm_shorter"])
        nn["all66_trimmed"][name] = {"neighbor": best[1] if best[0] == name else best[0],
                                    "tm": best[3]["tm_shorter"], "scope": best[4]}

    # L1a / L1b vs each of the 12 reps (full-chain and RdRp-core-trimmed)
    l1 = {"L1a_22760": MODELS_DIR / "l1_22760_rdrp.pdb", "L1b_104685": MODELS_DIR / "l1_104685_rdrp.pdb"}
    l1_jobs = [(q, n) for q in l1 for n in names]

    def l1_work(job):
        q, n = job
        f = run_usalign(l1[q], full[n])
        t = f if trim[n] == full[n] else run_usalign(l1[q], trim[n])
        return q, n, f, t

    with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
        l1_res = list(ex.map(l1_work, l1_jobs))
    for q, n, f, t in l1_res:
        rows.append(row("l1_vs_rep", q, n, f, t, "query_vs_rep"))
    return rows, {"pairs": recs, "nn": nn, "trim_check": trim_check, "l1": l1_res}


# ---------------------------------------------------------------------------
# 4. ColabFold 5-model QC, MSA verification, 21-PDB panel census & JSON merge
# ---------------------------------------------------------------------------
EXTRA_MULTIDOMAIN_21 = [
    ("Reovirales_lambda3_elong_1N35_A", (380, 890)),
    ("Reovirales_Rotavirus_VP1_2R7R_A", (333, 778)),
    ("Reovirales_BmCPV_6TY8_A", (369, 885)),
]


def ensure_colabfold_results() -> Path | None:
    if (CF_RESULTS_DIR / "log.txt").exists():
        return CF_RESULTS_DIR
    if not ZENODO_TAR.exists():
        return None
    CF_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with tarfile.open(ZENODO_TAR, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.startswith(ZENODO_PREFIX):
                continue
            bn = Path(m.name).name
            if bn in ("config.json", "log.txt") or any(bn.startswith(t) for t in CF_TARGETS) and (
                "_unrelaxed_rank_00" in bn or "_scores_rank_00" in bn
            ):
                src = tf.extractfile(m)
                if src is not None:
                    (CF_RESULTS_DIR / bn).write_bytes(src.read())
    return CF_RESULTS_DIR if (CF_RESULTS_DIR / "log.txt").exists() else None


def audit_custom_msas() -> dict:
    msa_dir = DATA_DIR / "custom_msas"
    out = {}
    hdr_sets = {}
    for fn in ("l1_22760_rdrp_custom.a3m", "l1_104685_rdrp_custom.a3m", "l1_22760_rdrp_plus_cab.a3m"):
        p = msa_dir / fn
        hdrs, seqs = [], []
        for ln in p.read_text().splitlines():
            if ln.startswith("#"):
                continue
            if ln.startswith(">"):
                hdrs.append(ln[1:].strip().split()[0])
                seqs.append([])
            elif seqs:
                seqs[-1].append(ln.strip())
        aln = ["".join(c for c in "".join(s) if not c.islower()) for s in seqs]
        arr = np.array([list(s) for s in aln])
        neff = 0.0
        for i in range(len(aln)):
            same = ((arr == arr[i]) & (arr[i] != "-")).sum(axis=1)
            n_aln = ((arr != "-") & (arr[i] != "-")).sum(axis=1)
            pid = np.where(n_aln > 0, same / n_aln, 0.0)
            neff += 1.0 / float((pid >= 0.80).sum())
        hdr_sets[fn] = set(hdrs)
        out[fn] = {"n_seqs": len(hdrs), "query_len": len(aln[0]), "neff_id80": round(neff, 1)}
    shared = len(hdr_sets["l1_22760_rdrp_custom.a3m"] & hdr_sets["l1_104685_rdrp_custom.a3m"])
    out["shared_headers_l1a_vs_l1b"] = shared
    return out


def parse_raw_log_ptm(log_path: Path) -> dict[str, dict[str, float]]:
    cur = None
    out: dict[str, dict[str, float]] = {}
    for ln in log_path.read_text().splitlines():
        mq = re.search(r"Query \d+/\d+: (\S+)", ln)
        if mq:
            cur = mq.group(1)
            out[cur] = {}
            continue
        mr = re.search(r"(rank_00\d+)_\S+\s+pLDDT=([0-9.]+)\s+pTM=([0-9.]+)", ln)
        if cur and mr:
            out[cur][mr.group(1)] = float(mr.group(3))
    return out


def audit_colabfold_5rank_qc(cf_dir: Path | None) -> dict:
    tracked_map = {
        "l1_22760_rdrp_custom": MODELS_DIR / "l1_22760_rdrp.pdb",
        "l1_104685_rdrp_custom": MODELS_DIR / "l1_104685_rdrp.pdb",
        "l1_22760_rdrp_plus_cab": MODELS_DIR / "l1_22760_rdrp_plus_cab.pdb",
    }
    if cf_dir is None:
        return {"status": "rank1_only_tracked", "models": {k: str(v.relative_to(AUDIT_DIR)) for k, v in tracked_map.items()}}

    cfg = json.loads((cf_dir / "config.json").read_text())
    raw_ptm = parse_raw_log_ptm(cf_dir / "log.txt")
    models_qc = {}
    for stem, tracked_pdb in tracked_map.items():
        pdbs = sorted(cf_dir.glob(f"{stem}_unrelaxed_rank_00*.pdb"))
        jsons = sorted(cf_dir.glob(f"{stem}_scores_rank_00*.json"))
        assert len(pdbs) == 5 and len(jsons) == 5, (stem, len(pdbs), len(jsons))
        h_tracked = hashlib.sha256(tracked_pdb.read_bytes()).hexdigest()
        h_rank1 = hashlib.sha256(pdbs[0].read_bytes()).hexdigest()
        assert h_tracked == h_rank1, f"{stem} tracked PDB differs from rank_001!"

        coords_list, plddt_list, ptm_json_list = [], [], []
        for p, j in zip(pdbs, jsons):
            res, _, _ = load_chain(p)
            coords_list.append(np.array([r["CA"].get_coord() for r in res], dtype=float))
            jd = json.loads(j.read_text())
            plddt_list.append(np.array(jd["plddt"], dtype=float))
            ptm_json_list.append(float(jd["ptm"]))

        r1_pl = plddt_list[0]
        core_mask = r1_pl >= 70.0
        pair_all = [kabsch_rmsd(coords_list[i], coords_list[k]) for i in range(5) for k in range(i + 1, 5)]
        pair_core = [kabsch_rmsd(coords_list[i][core_mask], coords_list[k][core_mask]) for i in range(5) for k in range(i + 1, 5)]
        models_qc[stem] = {
            "length_aa": int(len(r1_pl)),
            "tracked_pdb": str(tracked_pdb.relative_to(AUDIT_DIR)),
            "rank1_byte_identical_to_tracked": True,
            "rank1_sha256": h_rank1,
            "rank1_mean_plddt": round(float(r1_pl.mean()), 2),
            "rank1_median_plddt": round(float(np.median(r1_pl)), 2),
            "rank1_pct_plddt_ge70": round(float((r1_pl >= 70.0).mean() * 100.0), 1),
            "rank1_pct_plddt_ge90": round(float((r1_pl >= 90.0).mean() * 100.0), 1),
            "rank1_ptm_json_2dec": ptm_json_list[0],
            "rank1_ptm_raw_log_3dec": raw_ptm.get(stem, {}).get("rank_001"),
            "all5_ptm_raw_log_3dec": raw_ptm.get(stem, {}),
            "n_core_plddt_ge70": int(core_mask.sum()),
            "pair_rmsd_core_plddt_ge70_max_A": round(max(pair_core), 3),
            "pair_rmsd_core_plddt_ge70_mean_A": round(float(np.mean(pair_core)), 3),
            "pair_rmsd_full_length_max_A": round(max(pair_all), 3),
            "pair_rmsd_full_length_mean_A": round(float(np.mean(pair_all)), 3),
        }
    return {
        "colabfold_version": cfg.get("version"),
        "model_type": cfg.get("model_type"),
        "num_recycles": cfg.get("num_recycles"),
        "num_relax": cfg.get("num_relax"),
        "use_templates": cfg.get("use_templates"),
        "msa_audit": audit_custom_msas(),
        "models": models_qc,
    }


def audit_l1_vs_all21_trimmed(tmp: Path, usalign_rows: list[dict]) -> dict:
    trim_ranges = {lbl: (tr[0], tr[1]) for _, _, lbl, tr in REPS_12 if tr is not None}
    for lbl, rng in EXTRA_MULTIDOMAIN_21:
        trim_ranges[lbl] = rng

    trimmed_targets = {}
    for lbl, *_ in PDB_REFS:
        fp = ref_path(lbl)
        if lbl in trim_ranges:
            lo, hi = trim_ranges[lbl]
            tp = tmp / f"panel21_{lbl}_{lo}_{hi}.pdb"
            crop_by_resnum(fp, lo, hi, tp)
            trimmed_targets[lbl] = (tp, f"{lo}-{hi}")
        else:
            trimmed_targets[lbl] = (fp, "full")

    by_qt = {(r["query"], r["target"]): r for r in usalign_rows}
    summary = {}
    for qname, qpdb in [("l1_22760_rdrp", MODELS_DIR / "l1_22760_rdrp.pdb"),
                        ("l1_104685_rdrp", MODELS_DIR / "l1_104685_rdrp.pdb")]:
        full_scores, trim_scores, multidomain_drops = {}, {}, {}
        for lbl, *_ in PDB_REFS:
            f_tm = float(by_qt[(qname, lbl)]["seq_tm_max"])
            full_scores[lbl] = f_tm
            tp, rng_lbl = trimmed_targets[lbl]
            if rng_lbl == "full":
                trim_scores[lbl] = f_tm
            else:
                tr_res = run_usalign(qpdb, tp)
                trim_scores[lbl] = tr_res["tm_shorter"]
                multidomain_drops[lbl] = {
                    "trimmed_range": rng_lbl,
                    "tm_shorter_full": round(f_tm, 5),
                    "tm_shorter_trimmed": round(tr_res["tm_shorter"], 5),
                    "aln_full": int(by_qt[(qname, lbl)]["seq_aln"]),
                    "aln_trimmed": tr_res["aln"],
                }
        best_f = max(full_scores.items(), key=lambda x: x[1])
        best_t = max(trim_scores.items(), key=lambda x: x[1])
        summary[qname] = {
            "max_tm_full_21pdb": round(best_f[1], 5),
            "best_target_full_21pdb": best_f[0],
            "max_tm_trimmed_21pdb": round(best_t[1], 5),
            "best_target_trimmed_21pdb": best_t[0],
            "multidomain_trimmed_comparisons": multidomain_drops,
        }
    return summary


def sanitize(obj):
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if np.isnan(v) or np.isinf(v):
            return None
        return v
    if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize(x) for x in obj]
    return obj


def main() -> None:
    cf_dir = ensure_colabfold_results()
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        us_rows = build_usalign_table(tmp)
        triad_data = build_triad(cf_dir)
        base_rows, base_meta = build_baseline(tmp)
        qc_5rank = audit_colabfold_5rank_qc(cf_dir)
        l1_21_trim = audit_l1_vs_all21_trimmed(tmp, us_rows)

    # Write 1: data/p7_colabfold_rdrp_usalign.tsv
    us_tsv = DATA_DIR / "p7_colabfold_rdrp_usalign.tsv"
    with open(us_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=USALIGN_FIELDS, delimiter="\t")
        w.writeheader()
        for r in us_rows:
            w.writerow({k: fmt(r.get(k, "")) for k in USALIGN_FIELDS})

    # Write 2: data/p7_rdrp_60pair_pdb_baseline.tsv
    base_tsv = DATA_DIR / "p7_rdrp_60pair_pdb_baseline.tsv"
    with open(base_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=BASELINE_FIELDS, delimiter="\t")
        w.writeheader()
        for r in base_rows:
            w.writerow({k: fmt(r.get(k, "")) for k in BASELINE_FIELDS})

    # Compute exact baseline summary statistics
    inter_recs = [r for r in base_meta["pairs"] if r[4] == "inter_phylum"]
    intra_recs = [r for r in base_meta["pairs"] if r[4] == "intra_phylum"]
    inter_full_vals = [round(r[2]["tm_max"], 3) for r in inter_recs]
    inter_trim_vals = [round(r[3]["tm_shorter"], 3) for r in inter_recs]

    nn_summaries = {}
    for basis, d in base_meta["nn"].items():
        vals = [round(v["tm"], 3) for v in d.values()]
        nn_summaries[basis] = {
            "min": min(vals),
            "max": max(vals),
            "median": round(statistics.median(vals), 4),
            "per_rep": {k: {"neighbor": v["neighbor"], "tm": round(v["tm"], 3), "scope": v["scope"]} for k, v in d.items()},
        }

    pdb_census = {
        "n_pdb_entries": len(PDB_REFS),
        "n_distinct_viruses": len({x[3] for x in PDB_REFS}),
        "apo_holo_duplicate_virus_pairs": [
            {"virus": "Reovirus", "pdbs": ["1MUK", "1N35"]},
            {"virus": "IPNV", "pdbs": ["3ZED", "2YIA"]},
            {"virus": "TaV", "pdbs": ["4XHI", "7OM6"]},
        ],
        "n_plotted_in_fig6c": sum(1 for x in PDB_REFS if x[4]),
        "omitted_from_fig6c": ["Reovirales_lambda3_1MUK_A (duplicate of 1N35_A)", "Kitrinoviricota_Nodavirus_8FMB_A (333-aa partial fragment)"],
    }

    v2_summary = sanitize({
        "usalign_version": US_VERSION,
        "species_correction_3ZED": "PDB 3ZED chain A corrected from IBDV to IPNV (Infectious pancreatic necrosis virus, Aquabirnavirus, Bahar et al. 2013 J. Virol. 87:3229, taxid 11002); PDB 2PGG chain A retained as true IBDV control.",
        "pdb_panel_census": pdb_census,
        "colabfold_5rank_qc": qc_5rank,
        "triad_geometry_highlights_A": {
            "L1a_22760_vs_GBH21712_AF_A0A2V0RJW6": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_22760_rdrp_custom__vs__AF_A0A2V0RJW6_F1_v6"],
            "L1b_104685_vs_GBH21712_AF_A0A2V0RJW6": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_104685_rdrp_custom__vs__AF_A0A2V0RJW6_F1_v6"],
            "L1a_22760_vs_IPNV_3ZED": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_22760_rdrp_custom__vs__PDB_3ZED_A_IPNV"],
            "L1b_104685_vs_IPNV_3ZED": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_104685_rdrp_custom__vs__PDB_3ZED_A_IPNV"],
            "L1a_22760_vs_IBDV_2PGG": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_22760_rdrp_custom__vs__PDB_2PGG_A_IBDV"],
            "L1b_104685_vs_IBDV_2PGG": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_104685_rdrp_custom__vs__PDB_2PGG_A_IBDV"],
            "L1a_22760_vs_Polio_1RA6": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_22760_rdrp_custom__vs__PDB_1RA6_A_Polio"],
            "L1b_104685_vs_Polio_1RA6": triad_data["triad_4atom_kabsch_rmsd_A"]["l1_104685_rdrp_custom__vs__PDB_1RA6_A_Polio"],
        },
        "baseline_12rep_66pair_summary": {
            "rdrp_core_trims_verified": base_meta["trim_check"],
            "inter_phylum_60_full": {
                "n": len(inter_full_vals),
                "median": round(statistics.median(inter_full_vals), 4),
                "min": min(inter_full_vals),
                "max": max(inter_full_vals),
                "n_le_0_60": sum(1 for v in inter_full_vals if v <= 0.60),
            },
            "inter_phylum_60_trimmed": {
                "n": len(inter_trim_vals),
                "median": round(statistics.median(inter_trim_vals), 4),
                "min": min(inter_trim_vals),
                "max": max(inter_trim_vals),
                "n_le_0_60": sum(1 for v in inter_trim_vals if v <= 0.60),
            },
            "intra_phylum_6_pairs": [
                {
                    "struct1": a,
                    "struct2": b,
                    "tm_shorter_full": round(f["tm_max"], 3),
                    "tm_shorter_trimmed": round(t["tm_shorter"], 3),
                    "aln_full": f["aln"],
                    "aln_trimmed": t["aln"],
                }
                for a, b, f, t, _ in intra_recs
            ],
            "nearest_neighbor_12rep": nn_summaries,
        },
        "l1_vs_21pdb_full_and_trimmed": l1_21_trim,
    })

    # Write 3: data/p7_colabfold_triad_geometry.json
    triad_data["panel_and_5rank_qc_summary"] = {
        "pdb_panel_census": pdb_census,
        "colabfold_5rank_qc": qc_5rank,
    }
    triad_json = DATA_DIR / "p7_colabfold_triad_geometry.json"
    triad_json.write_text(json.dumps(sanitize(triad_data), indent=2, allow_nan=False) + "\n")

    # Write 4: Merge colabfold_v2_benchmark into results/p7_af3_structure_audit.json
    res_json = RESULTS_DIR / "p7_af3_structure_audit.json"
    if res_json.exists():
        af3_rep = json.loads(res_json.read_text())
        af3_rep["colabfold_v2_benchmark"] = v2_summary
        af3_rep.setdefault("outputs", {}).update({
            "colabfold_usalign_tsv": "data/p7_colabfold_rdrp_usalign.tsv",
            "colabfold_triad_json": "data/p7_colabfold_triad_geometry.json",
            "pdb_60pair_baseline_tsv": "data/p7_rdrp_60pair_pdb_baseline.tsv",
        })
        res_json.write_text(json.dumps(sanitize(af3_rep), indent=2, allow_nan=False) + "\n")

    print(f"Wrote {us_tsv.name} ({len(us_rows)} rows)")
    print(f"Wrote {triad_json.name} ({len(triad_data['geometry'])} structures)")
    print(f"Wrote {base_tsv.name} ({len(base_rows)} rows)")
    print(f"Updated {res_json.name} with colabfold_v2_benchmark")
    print(f"12-rep NN ranges: all66_full={nn_summaries['all66_full']['min']:.3f}-{nn_summaries['all66_full']['max']:.3f}, "
          f"inter_full={nn_summaries['inter_full']['min']:.3f}-{nn_summaries['inter_full']['max']:.3f}, "
          f"inter_trimmed={nn_summaries['inter_trimmed']['min']:.3f}-{nn_summaries['inter_trimmed']['max']:.3f}")


if __name__ == "__main__":
    main()
