#!/usr/bin/env python3
"""Pillar 4a: 3D ribosomal geometry, decoding-center steric envelope, and tRNA
span biophysics for Conjecture #29 (viral two-looped tRNAs).

Downloads a curated 16-structure experimentally solved panel from RCSB PDB
(~50 MB compressed total, well under the 120 MB cache cap), parses mmCIF
`_atom_site` records via a low-memory streaming parser (no Bio.PDB object
bloat on 8 GB RAM), and computes:
  1. Exact mRNA backbone step sizes (P-P, C3'-C3', Euclidean & contour) for
     3, 4, 5, 8, 9, 15, and 16 nt across bacterial 70S (7K00, 4V6F, 8HTZ),
     archaeal 30S (7ZHG), human 80S (6Y0G), quadruplet +1 frameshift (4L47),
     and T4 gp60 pre-bypass (5NP6) vs A-form RNA helix and extended ssRNA.
  2. Ribosome mRNA channel occupancy and exact heavy-atom clearances (A) around
     the A-site codon (16S G530/A1492/A1493/C1054/U1498/G1401, 23S H69, uS12,
     uS13, uS19, uS3, uS4, uS5, P-site tRNA).
  3. Intramolecular distances across canonical single-loop tRNAs (1EHZ, 4TRA,
     7K00 Y/Z, 4V6F) and Type II long-variable-arm tRNAs (1SER, 4ARC, 3A3A),
     plus Follow-up #1 CrPV IRES (6D90, 4V84) and T4 gp60 stem-loop (5NP6).
  4. Native clash sanity checks (7K00 A-site tRNA & 4L47 SufA6 ASL), followed
     by generous minimum-clash rigid-body placement of a 2nd anticodon motif
     (7-nt loop, 11-nt mini-ASL, 17-nt full ASL) at mRNA offsets +4..+15 nt
     AND across a 60-direction Fibonacci shell (12-32 A) in the 7K00 70S frame.
  5. 3D voxel cavity / bulge-extrusion volume test directly around the A-site
     codon comparing free cavity volume vs a 5-6 nt mRNA bulge / gp60 hairpin.
  6. Sequential double-stepping geometry (Follow-up #1): A-site <-> P-site
     anticodon step vs PTC / CCA-76 geometry vs Type II variable-arm reach.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import time
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy.spatial import cKDTree

from _paths import DATA_DIR, pillar_cache

CACHE_ROOT = pillar_cache("p4_ribosome_3d_and_priorart")
PDB_DIR = CACHE_ROOT / "pdb"
PDB_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Conjecture29Audit/1.0 (mailto:audit@example.org)"}

# Curated 16-structure panel (~50 MB total compressed .cif.gz)
PDB_PANEL: list[dict[str, str]] = [
    {"id": "7K00", "category": "bacterial_70S", "role": "E. coli 70S high-res A/P-tRNA + 28-nt mRNA"},
    {"id": "4V6F", "category": "bacterial_70S", "role": "T. thermophilus 70S A/P/E-tRNA + 30-nt mRNA"},
    {"id": "8HTZ", "category": "bacterial_70S_archaeal_tRNA", "role": "E. coli 70S + H. marismortui tRNA-Ile2 + 48-nt mRNA"},
    {"id": "7ZHG", "category": "archaeal_30S", "role": "P. abyssi archaeal 30S + 17-nt mRNA + Met-tRNAiMet"},
    {"id": "9SRE", "category": "archaeal_70S", "role": "P. abyssi archaeal 70S + E-site tRNA-Met"},
    {"id": "6Y0G", "category": "eukaryotic_80S_surrogate", "role": "Human 80S classical-PRE A/P/E-tRNA + 28-nt mRNA"},
    {"id": "4L47", "category": "quadruplet_frameshift", "role": "T. thermophilus 70S + SufA6 ASL on 4-nt CCC-U codon"},
    {"id": "2UXC", "category": "quadruplet_frameshift", "role": "T. thermophilus 30S + extended ASL on 4-nt UCGU"},
    {"id": "5NP6", "category": "bypass_gp60", "role": "E. coli 70S prior to T4 gp60 50-nt bypassing"},
    {"id": "6D90", "category": "mimic_CrPV_IRES", "role": "Mammalian 80S + double-translocated CrPV IRES"},
    {"id": "4V84", "category": "mimic_CrPV_IRES", "role": "T. thermophilus 70S + CrPV IGR IRES domain 3"},
    {"id": "1SER", "category": "typeII_tRNA", "role": "T. thermophilus tRNA-Ser (long variable arm, partial crystal coords)"},
    {"id": "4ARC", "category": "typeII_tRNA", "role": "E. coli tRNA-Leu5 (long variable arm, AC loop disordered)"},
    {"id": "3A3A", "category": "typeII_tRNA", "role": "Human tRNA-Sec (extra-long variable arm, 90 nt)"},
    {"id": "3RG5", "category": "typeII_tRNA", "role": "Mouse tRNA-Sec (2.0 A, long variable arm, 86 nt)"},
    {"id": "3ADD", "category": "typeII_tRNA", "role": "Archaeal/euk? M. jannaschii tRNA-Sec (2.4 A, 92 nt)"},
    {"id": "2BTE", "category": "typeII_tRNA", "role": "T. thermophilus tRNA-Leu (2.9 A, 83 nt)"},
    {"id": "1WZ2", "category": "typeII_tRNA", "role": "P. horikoshii archaeal tRNA-Leu (3.21 A, 88 nt)"},
    {"id": "1EHZ", "category": "canonical_tRNA", "role": "Yeast tRNA-Phe (canonical single-loop, 76 nt)"},
    {"id": "4TRA", "category": "canonical_tRNA", "role": "Yeast tRNA-Phe (classic reference, 76 nt)"},
]

RNA_RESNAMES = {
    "A", "C", "G", "U", "DA", "DC", "DG", "DT", "I",
    "PSU", "5MU", "7MG", "M2G", "2MG", "1MA", "OMG", "OMC", "5MC",
    "H2U", "YG", "YYG", "OMU", "1MG", "2MA", "6MZ", "T6A", "MIA",
    "G7M", "4SU", "QUO", "UR3", "MA6", "M7G", "FHU", "CMO", "C4J",
}


@dataclass
class AtomSet:
    coords: np.ndarray  # (N, 3) float32
    chains: list[str] = field(default_factory=list)
    resseqs: list[int] = field(default_factory=list)
    resnames: list[str] = field(default_factory=list)
    atom_names: list[str] = field(default_factory=list)
    elements: list[str] = field(default_factory=list)


def download_cif_gz(pdb_id: str) -> Path:
    dest = PDB_DIR / f"{pdb_id}.cif.gz"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
    with requests.get(url, headers=HEADERS, stream=True, timeout=60) as r:
        r.raise_for_status()
        tmp = dest.with_suffix(".tmp")
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 16):
                if chunk:
                    fh.write(chunk)
        tmp.replace(dest)
    time.sleep(0.25)
    return dest


def fetch_rcsb_metadata(pdb_id: str) -> dict[str, Any]:
    meta_path = CACHE_ROOT / "pdb_meta" / f"{pdb_id}.json"
    meta_path.parent.mkdir(parents=True, exist_ok=True)
    if meta_path.exists():
        return json.loads(meta_path.read_text(encoding="utf-8"))
    info = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", headers=HEADERS, timeout=20).json()
    ents = info.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
    chain_desc: dict[str, str] = {}
    chain_len: dict[str, int] = {}
    chain_type: dict[str, str] = {}
    for eid in ents:
        e = requests.get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{eid}", headers=HEADERS, timeout=20).json()
        desc = e.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
        et = e.get("entity_poly", {}).get("type", "")
        seq = e.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", "")
        for ch in e.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids", []):
            chain_desc[ch] = desc
            chain_len[ch] = len(seq)
            chain_type[ch] = et
    out = {
        "pdb_id": pdb_id,
        "title": info.get("struct", {}).get("title", ""),
        "method": (info.get("exptl") or [{}])[0].get("method", ""),
        "resolution_A": (info.get("rcsb_entry_info", {}).get("resolution_combined") or [None])[0],
        "release_date": (info.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10],
        "chain_desc": chain_desc,
        "chain_len": chain_len,
        "chain_type": chain_type,
    }
    meta_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def _split_cif_line(line: str) -> list[str]:
    """Fast mmCIF whitespace tokenizer supporting single/double quotes."""
    if "'" not in line and '"' not in line:
        return line.split()
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i] <= " ":
            i += 1
        if i >= n:
            break
        c = line[i]
        if c in ("'", '"'):
            q = c
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1] <= " ")):
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] > " ":
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_mmcif_atoms(
    cif_gz: Path,
    keep_chains: set[str] | None = None,
    heavy_only: bool = True,
    first_model_only: bool = True,
    hetatm: bool = False,
) -> AtomSet:
    """Streaming mmCIF parser for `_atom_site.` lines only."""
    cols: list[str] = []
    col_idx: dict[str, int] = {}
    in_atom_site = False
    coords: list[tuple[float, float, float]] = []
    chains: list[str] = []
    resseqs: list[int] = []
    resnames: list[str] = []
    atom_names: list[str] = []
    elements: list[str] = []
    first_model: str | None = None

    with gzip.open(cif_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("loop_"):
                if in_atom_site and coords:
                    break
                in_atom_site = False
                cols = []
                continue
            if line.startswith("_atom_site."):
                in_atom_site = True
                cname = line.strip().split(".")[1]
                cols.append(cname)
                continue
            if in_atom_site:
                if line.startswith("#") or line.startswith("_"):
                    if coords:
                        break
                    in_atom_site = False
                    continue
                if not col_idx:
                    col_idx = {c: idx for idx, c in enumerate(cols)}
                    i_grp = col_idx.get("group_PDB", 0)
                    i_el = col_idx.get("type_symbol", -1)
                    i_an = col_idx.get("auth_atom_id", col_idx.get("label_atom_id", -1))
                    i_alt = col_idx.get("label_alt_id", -1)
                    i_rn = col_idx.get("auth_comp_id", col_idx.get("label_comp_id", -1))
                    i_ch = col_idx.get("auth_asym_id", col_idx.get("label_asym_id", -1))
                    i_rs = col_idx.get("auth_seq_id", col_idx.get("label_seq_id", -1))
                    i_x = col_idx.get("Cartn_x", -1)
                    i_y = col_idx.get("Cartn_y", -1)
                    i_z = col_idx.get("Cartn_z", -1)
                    i_mod = col_idx.get("pdbx_PDB_model_num", -1)

                tok = _split_cif_line(line)
                if len(tok) < len(cols):
                    continue
                grp = tok[i_grp]
                if grp != "ATOM" and not (hetatm and grp == "HETATM"):
                    continue
                if first_model_only and i_mod >= 0:
                    m = tok[i_mod]
                    if first_model is None:
                        first_model = m
                    elif m != first_model:
                        continue
                ch = tok[i_ch]
                if keep_chains is not None and ch not in keep_chains:
                    continue
                if i_alt >= 0 and tok[i_alt] not in (".", "?", "A"):
                    continue
                el = tok[i_el].upper() if i_el >= 0 else ""
                if heavy_only and el in ("H", "D"):
                    continue
                try:
                    rs = int(tok[i_rs])
                    x = float(tok[i_x])
                    y = float(tok[i_y])
                    z = float(tok[i_z])
                except ValueError:
                    continue
                coords.append((x, y, z))
                chains.append(ch)
                resseqs.append(rs)
                resnames.append(tok[i_rn])
                atom_names.append(tok[i_an])
                elements.append(el)

    arr = np.array(coords, dtype=np.float32) if coords else np.zeros((0, 3), dtype=np.float32)
    return AtomSet(arr, chains, resseqs, resnames, atom_names, elements)


def group_residues(aset: AtomSet, chain: str, rna_only: bool = True) -> dict[int, dict[str, Any]]:
    res: dict[int, dict[str, Any]] = {}
    for i, ch in enumerate(aset.chains):
        if ch != chain:
            continue
        rs = aset.resseqs[i]
        d = res.setdefault(rs, {"resname": aset.resnames[i], "atoms": {}, "coords": []})
        an = aset.atom_names[i]
        c = aset.coords[i]
        d["atoms"][an] = c
        d["coords"].append(c)
    if rna_only:
        res = {
            rs: d for rs, d in res.items()
            if ("C3'" in d["atoms"] or "P" in d["atoms"] or "O4'" in d["atoms"])
            and d["resname"] not in ("HOH", "MG", "MN", "ZN", "K", "NA", "CL", "SO4", "PO4")
        }
    for d in res.values():
        d["arr"] = np.array(d["coords"], dtype=np.float32)
        d["centroid"] = d["arr"].mean(axis=0)
    return res


def residue_coords_in_chain(aset: AtomSet, chain: str, resseq_set: set[int]) -> np.ndarray:
    idx = [i for i, (c, r) in enumerate(zip(aset.chains, aset.resseqs)) if c == chain and r in resseq_set]
    return aset.coords[idx] if idx else np.zeros((0, 3), dtype=np.float32)


def ordered_backbone(res_dict: dict[int, dict[str, Any]], atom: str = "P") -> list[tuple[int, str, np.ndarray]]:
    out = []
    for rs in sorted(res_dict):
        a = res_dict[rs]["atoms"].get(atom)
        if a is not None:
            out.append((rs, res_dict[rs]["resname"], a))
    return out


def compute_mrna_window_stats(
    mrna_res: dict[int, dict[str, Any]],
    start_rs: int,
    label: str,
    pdb_id: str,
    chain: str,
    window_lens: tuple[int, ...] = (3, 4, 5, 8, 9, 15, 16),
) -> list[dict[str, Any]]:
    """Compute Euclidean P-P / C3'-C3' spans and contour lengths from start_rs."""
    keys = sorted(mrna_res)
    if start_rs not in mrna_res:
        return []
    # Build contiguous segments starting near start_rs
    idx0 = keys.index(start_rs)
    rows: list[dict[str, Any]] = []
    for k in window_lens:
        if idx0 + k - 1 >= len(keys):
            continue
        sub_keys = keys[idx0 : idx0 + k]
        # Verify sequence numbering is contiguous (no missing-density jumps)
        contiguous = all(sub_keys[j + 1] - sub_keys[j] == 1 for j in range(len(sub_keys) - 1))
        if not contiguous:
            continue
        p_pts = [mrna_res[r]["atoms"].get("P") for r in sub_keys]
        c3_pts = [mrna_res[r]["atoms"].get("C3'") for r in sub_keys]
        if all(x is not None for x in c3_pts):
            c3_steps = [float(np.linalg.norm(c3_pts[j + 1] - c3_pts[j])) for j in range(k - 1)]
            c3_euclid = float(np.linalg.norm(c3_pts[-1] - c3_pts[0]))
            c3_contour = float(sum(c3_steps))
            c3_mean_step = float(np.mean(c3_steps))
        else:
            c3_euclid = c3_contour = c3_mean_step = float("nan")

        if all(x is not None for x in p_pts):
            p_steps = [float(np.linalg.norm(p_pts[j + 1] - p_pts[j])) for j in range(k - 1)]
            p_euclid = float(np.linalg.norm(p_pts[-1] - p_pts[0]))
            p_contour = float(sum(p_steps))
            p_mean_step = float(np.mean(p_steps))
        else:
            p_euclid = p_contour = p_mean_step = float("nan")

        # Also end-to-end including next nucleotide step (P_i -> P_{i+k}) when available
        p_span_full = float("nan")
        if idx0 + k < len(keys) and keys[idx0 + k] - keys[idx0 + k - 1] == 1:
            p0 = mrna_res[sub_keys[0]]["atoms"].get("P")
            pk = mrna_res[keys[idx0 + k]]["atoms"].get("P")
            if p0 is not None and pk is not None:
                p_span_full = float(np.linalg.norm(pk - p0))

        tort = (c3_euclid / c3_contour) if (not math.isnan(c3_euclid) and c3_contour > 0) else float("nan")
        rows.append({
            "pdb_id": pdb_id,
            "chain": chain,
            "state": label,
            "window_nt": k,
            "res_start": sub_keys[0],
            "res_end": sub_keys[-1],
            "seq": "".join(mrna_res[r]["resname"][0] for r in sub_keys),
            "P_P_euclid_A": None if math.isnan(p_euclid) else round(p_euclid, 2),
            "P_P_contour_A": None if math.isnan(p_contour) else round(p_contour, 2),
            "P_P_mean_step_A": None if math.isnan(p_mean_step) else round(p_mean_step, 2),
            "P_to_next_codon_A": None if math.isnan(p_span_full) else round(p_span_full, 2),
            "C3_C3_euclid_A": None if math.isnan(c3_euclid) else round(c3_euclid, 2),
            "C3_C3_contour_A": None if math.isnan(c3_contour) else round(c3_contour, 2),
            "C3_C3_mean_step_A": None if math.isnan(c3_mean_step) else round(c3_mean_step, 2),
            "tortuosity_euclid_over_contour": None if math.isnan(tort) else round(tort, 3),
        })
    return rows


def find_codon_matching_trna(
    mrna_res: dict[int, dict[str, Any]],
    trna_res: dict[int, dict[str, Any]],
    trna_ac_resseqs: list[int] | None = None,
) -> tuple[list[int], list[int], float]:
    """Identify the 3 contiguous mRNA residues closest to a tRNA anticodon loop."""
    if trna_ac_resseqs is None:
        # Infer anticodon loop by finding the 3 contiguous tRNA residues closest to mRNA
        t_keys = sorted(trna_res)
        m_coords = np.vstack([d["arr"] for d in mrna_res.values()])
        mtree = cKDTree(m_coords)
        scored = []
        for r in t_keys:
            dists, _ = mtree.query(trna_res[r]["arr"])
            scored.append((float(dists.min()), r))
        scored.sort()
        closest_t = sorted(r for _, r in scored[:5])
        # pick best 3 contiguous
        best_t, best_d = closest_t[:3], 1e9
        for i in range(len(t_keys) - 2):
            tri = t_keys[i : i + 3]
            if tri[2] - tri[0] != 2:
                continue
            pts = np.vstack([trna_res[r]["arr"] for r in tri])
            dd, _ = mtree.query(pts)
            val = float(np.median(dd.min(axis=0)) if dd.ndim > 1 else np.mean(np.sort(dd)[:6]))
            if val < best_d:
                best_d = val
                best_t = tri
        trna_ac_resseqs = best_t

    ac_pts = np.vstack([trna_res[r]["arr"] for r in trna_ac_resseqs if r in trna_res])
    atree = cKDTree(ac_pts)
    m_keys = sorted(mrna_res)
    best_m, best_mean = [], 1e9
    for i in range(len(m_keys) - 2):
        tri = m_keys[i : i + 3]
        if tri[2] - tri[0] != 2:
            continue
        pts = np.vstack([mrna_res[r]["arr"] for r in tri])
        dd, _ = atree.query(pts)
        # mean minimum distance of each mRNA nt to AC
        per_nt = [float(atree.query(mrna_res[r]["arr"])[0].min()) for r in tri]
        val = float(np.mean(per_nt))
        if val < best_mean:
            best_mean = val
            best_m = tri
    return best_m, trna_ac_resseqs, best_mean


def min_dist(pts_a: np.ndarray, pts_b: np.ndarray) -> float:
    if len(pts_a) == 0 or len(pts_b) == 0:
        return float("nan")
    tree = cKDTree(pts_b)
    d, _ = tree.query(pts_a)
    return float(d.min())


def count_clashes(mobile_coords: np.ndarray, tree: cKDTree) -> dict[str, int | float]:
    if len(mobile_coords) == 0:
        return {"n_lt_2_2": 0, "n_lt_2_6": 0, "n_lt_3_0": 0, "min_dist_A": 99.0}
    d, _ = tree.query(mobile_coords, k=1)
    return {
        "n_lt_2_2": int(np.sum(d < 2.2)),
        "n_lt_2_6": int(np.sum(d < 2.6)),
        "n_lt_3_0": int(np.sum(d < 3.0)),
        "min_dist_A": round(float(d.min()), 2),
    }


def fibonacci_sphere(n: int) -> np.ndarray:
    idx = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = math.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


def random_rotation_matrices(n: int, seed: int = 42) -> list[np.ndarray]:
    """Uniform SO(3) rotation matrices including identity as first element."""
    rng = np.random.default_rng(seed)
    mats = [np.eye(3, dtype=np.float32)]
    for _ in range(n - 1):
        u1, u2, u3 = rng.random(3)
        q = np.array([
            math.sqrt(1 - u1) * math.sin(2 * math.pi * u2),
            math.sqrt(1 - u1) * math.cos(2 * math.pi * u2),
            math.sqrt(u1) * math.sin(2 * math.pi * u3),
            math.sqrt(u1) * math.cos(2 * math.pi * u3),
        ])
        w, x, y, z = q
        R = np.array([
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ], dtype=np.float32)
        mats.append(R)
    return mats


def motif_dimensions(coords: np.ndarray) -> dict[str, float]:
    c = coords - coords.mean(axis=0)
    cov = np.cov(c.T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    proj = c @ eigvecs
    spans = np.ptp(proj, axis=0)
    spans_sorted = sorted(float(x) for x in spans)
    # Approximate excluded molecular volume via 1.0 A voxelization + 1.8 A heavy-atom radius
    mins = coords.min(axis=0) - 2.0
    maxs = coords.max(axis=0) + 2.0
    xs = np.arange(mins[0], maxs[0], 1.0)
    ys = np.arange(mins[1], maxs[1], 1.0)
    zs = np.arange(mins[2], maxs[2], 1.0)
    grid = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
    d, _ = cKDTree(coords).query(grid, distance_upper_bound=1.8)
    vol = float(np.sum(np.isfinite(d)))  # 1 A^3 per voxel
    # Also max pairwise atom distance
    from scipy.spatial.distance import pdist
    max_d = float(pdist(coords).max()) if len(coords) > 1 else 0.0
    return {
        "n_atoms": int(len(coords)),
        "pca_extent_min_A": round(spans_sorted[0], 2),
        "pca_extent_mid_A": round(spans_sorted[1], 2),
        "pca_extent_max_A": round(spans_sorted[2], 2),
        "max_pairwise_A": round(max_d, 2),
        "approx_vdw_volume_A3": round(vol, 0),
    }


def analyze_trna_molecule(aset: AtomSet, chain: str, label: str, pdb_id: str, is_type_ii: bool) -> dict[str, Any]:
    res = group_residues(aset, chain, rna_only=True)
    keys = sorted(res)
    gaps = [(keys[i], keys[i + 1]) for i in range(len(keys) - 1) if keys[i + 1] - keys[i] > 1]
    end3 = keys[-1]
    c3 = res[end3]["centroid"]
    # Anticodon tip is always the furthest contiguous 3-nt stretch from CCA-3' end (if AC loop is ordered!)
    best_ac, best_d = keys[:3], -1.0
    for i in range(len(keys) - 2):
        tri = keys[i : i + 3]
        if tri[2] - tri[0] != 2:
            continue
        cent = np.mean([res[r]["centroid"] for r in tri], axis=0)
        dd = float(np.linalg.norm(cent - c3))
        if dd > best_d:
            best_d = dd
            best_ac = tri
    ac_complete = (best_d >= 60.0) and (len(keys) >= 65 or not any(g[0] < best_ac[0] < g[1] for g in gaps))
    ac_cent = np.mean([res[r]["centroid"] for r in best_ac], axis=0)
    ac_p_dist = float(np.linalg.norm(ac_cent - c3))

    axis = c3 - ac_cent
    axis_u = axis / (np.linalg.norm(axis) + 1e-8)
    ac_to_var_tip = float("nan")
    var_tip_rs = None
    var_tip_to_cca = float("nan")
    var_tip_perp = float("nan")
    ac_idx_end = keys.index(best_ac[-1])
    var_candidates = keys[ac_idx_end + 6 : max(ac_idx_end + 7, len(keys) - 22)]
    if var_candidates:
        # For Type II tRNA variable arm apex: select the residue in variable arm furthest from AC-CCA axis
        vd_perp = []
        for r in var_candidates:
            v = res[r]["centroid"] - ac_cent
            proj = float(np.dot(v, axis_u))
            perp = float(np.linalg.norm(v - proj * axis_u))
            vd_perp.append((perp, float(np.linalg.norm(res[r]["centroid"] - ac_cent)), r))
        vd_perp.sort(reverse=True)
        var_tip_perp, ac_to_var_tip, var_tip_rs = vd_perp[0]
        var_tip_to_cca = float(np.linalg.norm(res[var_tip_rs]["centroid"] - c3))
    # Also maximum distance from anticodon within variable region
    var_max_ac_dist = (
        max(float(np.linalg.norm(res[r]["centroid"] - ac_cent)) for r in var_candidates)
        if var_candidates else float("nan")
    )
    perp_list = []
    for r in keys:
        v = res[r]["centroid"] - ac_cent
        proj = float(np.dot(v, axis_u))
        perp = float(np.linalg.norm(v - proj * axis_u))
        perp_list.append((perp, r))
    perp_list.sort(reverse=True)
    elbow_rs = perp_list[0][1]
    elbow_dist_ac = float(np.linalg.norm(res[elbow_rs]["centroid"] - ac_cent))
    elbow_dist_cca = float(np.linalg.norm(res[elbow_rs]["centroid"] - c3))

    all_c = np.vstack([res[r]["arr"] for r in keys])
    trna_dim = motif_dimensions(all_c)
    var_tip_resname = res[var_tip_rs]["resname"] if var_tip_rs is not None else ""
    var_p_coords = np.vstack([res[r]["arr"] for r in var_candidates]) if var_candidates else np.zeros((0, 3), dtype=np.float32)
    var_dims = motif_dimensions(var_p_coords) if len(var_p_coords) > 0 else {}

    return {
        "pdb_id": pdb_id,
        "chain": chain,
        "label": label,
        "is_type_ii": is_type_ii,
        "n_ordered_nt": len(keys),
        "res_range": f"{keys[0]}-{keys[-1]}",
        "missing_gaps": gaps,
        "has_complete_AC_to_3end": ac_complete,
        "anticodon_resseqs": best_ac,
        "anticodon_seq": "".join(res[r]["resname"][0] for r in best_ac),
        "cca_3end_resseq": end3,
        "anticodon_to_3end_centroid_A": round(ac_p_dist, 2),
        "anticodon_to_3end_max_A": round(float(max(np.linalg.norm(res[best_ac[1]]["arr"] - c3, axis=1).max(), best_d)), 2),
        "var_region_n_nt_scanned": len(var_candidates),
        "var_arm_apex_resseq": var_tip_rs,
        "var_arm_apex_resname": var_tip_resname,
        "anticodon_to_var_apex_A": None if math.isnan(ac_to_var_tip) else round(ac_to_var_tip, 2),
        "anticodon_to_var_region_max_A": None if math.isnan(var_max_ac_dist) else round(var_max_ac_dist, 2),
        "var_apex_to_3end_A": None if math.isnan(var_tip_to_cca) else round(var_tip_to_cca, 2),
        "elbow_resseq": elbow_rs,
        "anticodon_to_elbow_A": round(elbow_dist_ac, 2),
        "elbow_to_3end_A": round(elbow_dist_cca, 2),
        "elbow_perp_height_A": round(perp_list[0][0], 2),
        "trna_max_pairwise_A": trna_dim["max_pairwise_A"],
        "var_region_dims": var_dims,
    }


def main() -> None:
    # 1. Download & collect metadata for all 16 PDBs
    inventory_rows: list[dict[str, Any]] = []
    meta_by_id: dict[str, dict[str, Any]] = {}
    cif_by_id: dict[str, Path] = {}
    total_bytes = 0

    print("=== Downloading / checking 16 RCSB PDB structures ===")
    for item in PDB_PANEL:
        pid = item["id"]
        meta = fetch_rcsb_metadata(pid)
        cif = download_cif_gz(pid)
        sz_mb = cif.stat().st_size / (1024 * 1024)
        total_bytes += cif.stat().st_size
        meta_by_id[pid] = meta
        cif_by_id[pid] = cif
        inventory_rows.append({
            "pdb_id": pid,
            "category": item["category"],
            "role": item["role"],
            "method": meta["method"],
            "resolution_A": meta["resolution_A"],
            "release_date": meta["release_date"],
            "cif_gz_MB": round(sz_mb, 2),
            "title": meta["title"],
        })
        print(f"  {pid} ({meta['resolution_A']} A, {meta['method'][:7]}, {sz_mb:.2f} MB): {meta['title'][:80]}")
    print(f"Total compressed PDB cache size: {total_bytes / (1024 * 1024):.2f} MB")

    # 2. Intramolecular tRNA measurements (canonical + Type II long variable arm)
    print("\n=== Measuring tRNA intramolecular geometry ===")
    trna_stats: list[dict[str, Any]] = []
    trna_specs = [
        ("1EHZ", "A", "yeast_tRNA_Phe_canonical", False),
        ("4TRA", "A", "yeast_tRNA_Phe_ref", False),
        ("1SER", "T", "T_thermophilus_tRNA_Ser_TypeII_partial", True),
        ("4ARC", "B", "E_coli_tRNA_Leu5_TypeII_partial", True),
        ("3A3A", "A", "human_tRNA_Sec_TypeII", True),
        ("3RG5", "A", "mouse_tRNA_Sec_TypeII_2.0A", True),
        ("3ADD", "C", "M_jannaschii_archaeal_tRNA_Sec_TypeII", True),
        ("2BTE", "B", "T_thermophilus_tRNA_Leu_TypeII", True),
        ("1WZ2", "C", "P_horikoshii_archaeal_tRNA_Leu_TypeII", True),
    ]
    for pid, ch, lbl, is_ii in trna_specs:
        aset = parse_mmcif_atoms(cif_by_id[pid], keep_chains={ch}, hetatm=True)
        st = analyze_trna_molecule(aset, ch, lbl, pid, is_ii)
        trna_stats.append(st)
        print(f"  {pid}:{ch} ({lbl}) nt={st['n_ordered_nt']} gaps={st['missing_gaps']} "
              f"complete={st['has_complete_AC_to_3end']} AC={st['anticodon_resseqs']}({st['anticodon_seq']}) "
              f"AC->3'={st['anticodon_to_3end_centroid_A']}A AC->VarApex={st['anticodon_to_var_apex_A']}A "
              f"AC->VarMax={st['anticodon_to_var_region_max_A']}A VarApex->3'={st['var_apex_to_3end_A']}A "
              f"max={st['trna_max_pairwise_A']}A")

    # Also measure an actual A-form RNA helix step from 1EHZ acceptor stem (nt 1-7 & 66-72)
    ehz = parse_mmcif_atoms(cif_by_id["1EHZ"], keep_chains={"A"}, hetatm=True)
    ehz_res = group_residues(ehz, "A", rna_only=True)
    aform_rows = compute_mrna_window_stats(ehz_res, 1, "A_form_helix_1EHZ_stem", "1EHZ", "A", window_lens=(3, 4, 5, 7))
    # And measure actual ASL dimensions from 7K00 A-site tRNA-Val (later below)

    # 3. Analyze ribosome complexes: mRNA backbone, A/P/E sites, clearances, double-stepping
    mrna_rows: list[dict[str, Any]] = list(aform_rows)
    ribosome_summaries: dict[str, Any] = {}
    clearance_rows: list[dict[str, Any]] = []

    def inspect_complex(
        pid: str,
        label: str,
        ssu_ch: str,
        lsu_ch: str | None,
        mrna_ch: str,
        trna_chains: dict[str, str],
        is_70s_ecoli_numbering: bool = True,
    ) -> dict[str, Any]:
        print(f"\n=== Analyzing {pid} ({label}) ===")
        keep = {ssu_ch, mrna_ch} | set(trna_chains.values())
        if lsu_ch:
            keep.add(lsu_ch)
        aset = parse_mmcif_atoms(cif_by_id[pid], keep_chains=keep, hetatm=True)
        m_res = group_residues(aset, mrna_ch, rna_only=True)
        m_keys = sorted(m_res)
        print(f"  mRNA {mrna_ch}: {len(m_keys)} ordered nt ({m_keys[0]}..{m_keys[-1]}), "
              f"seq={''.join(m_res[r]['resname'][0] for r in m_keys)}")
        site_info: dict[str, Any] = {
            "pdb_id": pid,
            "label": label,
            "mrna_chain": mrna_ch,
            "n_ordered_mrna_nt": len(m_keys),
            "mrna_res_range": [m_keys[0], m_keys[-1]],
            "mrna_seq": "".join(m_res[r]["resname"][0] for r in m_keys),
        }
        # Find each tRNA's paired codon
        site_codons: dict[str, list[int]] = {}
        site_ac: dict[str, list[int]] = {}
        trna_centroids: dict[str, np.ndarray] = {}
        trna_cca: dict[str, np.ndarray] = {}
        for role, tch in trna_chains.items():
            tres = group_residues(aset, tch)
            if not tres:
                continue
            m_tri, ac_tri, mean_d = find_codon_matching_trna(m_res, tres)
            site_codons[role] = m_tri
            site_ac[role] = ac_tri
            ac_c = np.mean([tres[r]["centroid"] for r in ac_tri], axis=0)
            trna_centroids[role] = ac_c
            t_keys = sorted(tres)
            if len(tres) >= 70:
                trna_cca[role] = tres[t_keys[-1]]["centroid"]
                ac_cca_d = float(np.linalg.norm(ac_c - trna_cca[role]))
            else:
                ac_cca_d = float("nan")
            site_info[f"{role}_site"] = {
                "chain": tch,
                "n_nt": len(tres),
                "codon_resseqs": m_tri,
                "codon_seq": "".join(m_res[r]["resname"][0] for r in m_tri),
                "anticodon_resseqs": ac_tri,
                "anticodon_to_codon_mean_min_A": round(mean_d, 2),
                "anticodon_to_CCA_A": None if math.isnan(ac_cca_d) else round(ac_cca_d, 2),
            }
            print(f"  {role}-site ({tch}): codon={m_tri} ({''.join(m_res[r]['resname'][0] for r in m_tri)}), "
                  f"AC={ac_tri}, min_d={mean_d:.2f} A, AC->CCA={ac_cca_d:.2f} A")

        # Measure A->P, P->E anticodon step sizes & CCA distances
        if "A" in trna_centroids and "P" in trna_centroids:
            ap_d = float(np.linalg.norm(trna_centroids["A"] - trna_centroids["P"]))
            site_info["A_to_P_anticodon_dist_A"] = round(ap_d, 2)
            print(f"  A<->P anticodon step: {ap_d:.2f} A")
        if "P" in trna_centroids and "E" in trna_centroids:
            pe_d = float(np.linalg.norm(trna_centroids["P"] - trna_centroids["E"]))
            site_info["P_to_E_anticodon_dist_A"] = round(pe_d, 2)
        if "A" in trna_cca and "P" in trna_cca:
            site_info["A_to_P_CCA_dist_A"] = round(float(np.linalg.norm(trna_cca["A"] - trna_cca["P"])), 2)

        # Compute mRNA windows starting from A-site codon (+1), P-site codon, and E-site / earliest nt
        if "A" in site_codons:
            mrna_rows.extend(compute_mrna_window_stats(m_res, site_codons["A"][0], f"{label}_from_A1", pid, mrna_ch))
        if "P" in site_codons:
            mrna_rows.extend(compute_mrna_window_stats(m_res, site_codons["P"][0], f"{label}_from_P1", pid, mrna_ch))
        if "E" in site_codons:
            mrna_rows.extend(compute_mrna_window_stats(m_res, site_codons["E"][0], f"{label}_from_E1", pid, mrna_ch))
        # Also full ordered mRNA span
        first_c3 = m_res[m_keys[0]]["atoms"].get("C3'")
        last_c3 = m_res[m_keys[-1]]["atoms"].get("C3'")
        if first_c3 is not None and last_c3 is not None:
            site_info["full_ordered_mrna_C3_span_A"] = round(float(np.linalg.norm(last_c3 - first_c3)), 2)

        # Decoding-center nearest heavy-atom clearances around A-site codon (and P-site codon in 7ZHG)
        ssu_res = group_residues(aset, ssu_ch)
        lsu_res = group_residues(aset, lsu_ch) if lsu_ch else {}
        if "A" in site_codons:
            acod = site_codons["A"]
            a_pts = np.vstack([m_res[r]["arr"] for r in acod])
            # Check conserved 16S rRNA decoding bases in bacterial numbering
            check_bases = [530, 1492, 1493, 1054, 1498, 1401] if is_70s_ecoli_numbering else []
            for bn in check_bases:
                if bn in ssu_res:
                    d = min_dist(a_pts, ssu_res[bn]["arr"])
                    clearance_rows.append({
                        "pdb_id": pid, "label": label, "target_mrna": f"A_codon({acod[0]}-{acod[-1]})",
                        "neighbor": f"16S_{ssu_res[bn]['resname']}{bn}", "min_heavy_atom_A": round(d, 2),
                    })
            if is_70s_ecoli_numbering and 1913 in lsu_res:
                d = min_dist(a_pts, lsu_res[1913]["arr"])
                clearance_rows.append({
                    "pdb_id": pid, "label": label, "target_mrna": f"A_codon({acod[0]}-{acod[-1]})",
                    "neighbor": f"23S_H69_{lsu_res[1913]['resname']}1913", "min_heavy_atom_A": round(d, 2),
                })
            # P-site tRNA clearance to A-site codon
            if "P" in trna_chains:
                p_pts = residue_coords_in_chain(aset, trna_chains["P"], set(range(1, 100)))
                d = min_dist(a_pts, p_pts)
                clearance_rows.append({
                    "pdb_id": pid, "label": label, "target_mrna": f"A_codon({acod[0]}-{acod[-1]})",
                    "neighbor": "P_site_tRNA", "min_heavy_atom_A": round(d, 2),
                })
            # P-A mRNA kink angle: vectors (P2->P3) vs (A1->A2) or (P3->A1)
            if "P" in site_codons:
                pc = site_codons["P"]
                if all(r in m_res for r in (pc[0], pc[-1], acod[0], acod[-1])):
                    v_p = m_res[pc[-1]]["atoms"].get("C3'", m_res[pc[-1]]["centroid"]) - m_res[pc[0]]["atoms"].get("C3'", m_res[pc[0]]["centroid"])
                    v_a = m_res[acod[-1]]["atoms"].get("C3'", m_res[acod[-1]]["centroid"]) - m_res[acod[0]]["atoms"].get("C3'", m_res[acod[0]]["centroid"])
                    cosang = float(np.clip(np.dot(v_p, v_a) / (np.linalg.norm(v_p) * np.linalg.norm(v_a) + 1e-8), -1, 1))
                    ang = math.degrees(math.acos(cosang))
                    site_info["P_to_A_codon_kink_deg"] = round(ang, 1)
                    print(f"  P-to-A codon kink angle: {ang:.1f} deg")
                    # Also P3 -> A1 direct P-P step
                    p3 = m_res[pc[-1]]["atoms"].get("P")
                    a1 = m_res[acod[0]]["atoms"].get("P")
                    if p3 is not None and a1 is not None:
                        site_info["P3_to_A1_P_step_A"] = round(float(np.linalg.norm(a1 - p3)), 2)

        return site_info

    # Inspect complexes
    ribosome_summaries["7K00"] = inspect_complex("7K00", "Ecoli_70S_AP", "A", "a", "X", {"A": "Y", "P": "Z"}, True)
    ribosome_summaries["4V6F"] = inspect_complex("4V6F", "Tth_70S_APE", "BA", "AA", "B1", {"A": "BB", "P": "BC", "E": "BD"}, True)
    # Double-check 4V6F tRNA ordering (BB/BC/BD might be A/P/E or E/P/A) — remap from codon positions!
    # Also inspect 8HTZ (E. coli 70S + archaeal tRNA-Ile2 + 48-nt mRNA!)
    ribosome_summaries["8HTZ"] = inspect_complex("8HTZ", "Ecoli_70S_archtRNA", "A", "a", "W", {"A": "X", "P": "V"}, True)
    # Archaeal 30S 7ZHG (P. abyssi: P-site Met-tRNAiMet chain 4, mRNA chain 5, 16S chain 2)
    ribosome_summaries["7ZHG"] = inspect_complex("7ZHG", "Pabyssi_30S_arch", "2", None, "5", {"P": "4"}, False)
    # Human 80S classical-PRE 6Y0G (mRNA A4, tRNAs B4/D4 — infer A/P by residue order)
    ribosome_summaries["6Y0G"] = inspect_complex("6Y0G", "Human_80S_PRE", "S2", "L5", "A4", {"t1": "B4", "t2": "D4"}, False)
    # Quadruplet frameshift 4L47 — NOTE verified chain identity: QX=8-nt mRNA (AUGCCCUA), QY=13-nt SufA6 ASL, QV=P-site tRNA-fMet
    ribosome_summaries["4L47"] = inspect_complex("4L47", "Tth_70S_SufA6_4nt", "QA", "RA", "QX", {"A": "QY", "P": "QV"}, True)
    # Also check 4L47 SufA6 copy 2 just in case (XA/YA/XY/XX/XV) — QY is 1st copy
    # T4 gp60 pre-bypass 5NP6 (E. coli 70S + 29-nt mRNA hairpin chain A + P-site tRNA-Gly chain B!)
    ribosome_summaries["5NP6"] = inspect_complex("5NP6", "Ecoli_70S_T4_gp60", "D", "Y", "A", {"P": "B"}, True)

    # Measure T4 gp60 hairpin geometry directly in 5NP6 chain A!
    np6_m = parse_mmcif_atoms(cif_by_id["5NP6"], keep_chains={"A", "D", "Y", "B"})
    gp60_mres = group_residues(np6_m, "A")
    gp60_keys = sorted(gp60_mres)
    gp60_all = np.vstack([gp60_mres[r]["arr"] for r in gp60_keys])
    p_cod = ribosome_summaries["5NP6"]["P_site"]["codon_resseqs"]
    downstream_gp60 = [r for r in gp60_keys if r > p_cod[-1]]
    gp60_ds_coords = np.vstack([gp60_mres[r]["arr"] for r in downstream_gp60]) if downstream_gp60 else gp60_all
    gp60_dims = motif_dimensions(gp60_ds_coords)
    ribosome_summaries["5NP6"]["downstream_gp60_stemloop"] = {
        "resseqs": [downstream_gp60[0], downstream_gp60[-1]] if downstream_gp60 else [],
        "n_nt": len(downstream_gp60),
        "seq": "".join(gp60_mres[r]["resname"][0] for r in downstream_gp60),
        **gp60_dims,
    }
    print(f"  5NP6 downstream gp60 hairpin ({len(downstream_gp60)} nt): dims={gp60_dims}")

    # Measure CrPV IRES mimicry (6D90 mammalian 80S double-translocated & 4V84 domain 3 on 70S)
    c6d = parse_mmcif_atoms(cif_by_id["6D90"], keep_chains={"2", "3", "4"})
    c6d_ires = group_residues(c6d, "4")
    c6d_pt = group_residues(c6d, "3")
    c6d_keys = sorted(c6d_ires)
    # Closest 3-nt segment of CrPV IRES to P-site tRNA vs furthest extent
    c6d_dims = motif_dimensions(np.vstack([c6d_ires[r]["arr"] for r in c6d_keys]))
    # Closest distance between CrPV IRES and P-site tRNA anticodon stem-loop
    d_ires_pt = min_dist(
        np.vstack([c6d_ires[r]["arr"] for r in c6d_keys]),
        np.vstack([c6d_pt[r]["arr"] for r in sorted(c6d_pt)]),
    )
    ribosome_summaries["6D90"] = {
        "pdb_id": "6D90",
        "label": "Mammalian_80S_double_translocated_CrPV_IRES",
        "ires_chain": "4",
        "ires_n_ordered_nt": len(c6d_keys),
        "ires_dims": c6d_dims,
        "ires_to_P_tRNA_min_dist_A": round(d_ires_pt, 2),
    }

    c4v84 = parse_mmcif_atoms(cif_by_id["4V84"], keep_chains={"AA", "AV", "BA"})
    av_res = group_residues(c4v84, "AV")
    av_keys = sorted(av_res)
    av_dims = motif_dimensions(np.vstack([av_res[r]["arr"] for r in av_keys]))
    ribosome_summaries["4V84"] = {
        "pdb_id": "4V84",
        "label": "Tth_70S_CrPV_IGR_IRES_domain3",
        "ires_chain": "AV",
        "ires_n_ordered_nt": len(av_keys),
        "ires_dims": av_dims,
    }
    print(f"  CrPV IRES 6D90 ({len(c6d_keys)} nt): max_pairwise={c6d_dims['max_pairwise_A']} A, min_to_P_tRNA={d_ires_pt:.2f} A")
    print(f"  CrPV IRES dom3 4V84 ({len(av_keys)} nt): dims={av_dims}")

    # 4. Full-70S protein + rRNA decoding-center clearance, steric clash test, and cavity analysis on 7K00!
    print("\n=== Full-70S steric envelope & rigid-body 2nd-ASL clash analysis on 7K00 (1.98 A) ===")
    k7 = parse_mmcif_atoms(cif_by_id["7K00"], keep_chains=None, heavy_only=True)
    k7_meta = meta_by_id["7K00"]
    k7_mrna = group_residues(k7, "X")
    k7_a_trna = group_residues(k7, "Y")
    k7_p_trna = group_residues(k7, "Z")

    a_cod = ribosome_summaries["7K00"]["A_site"]["codon_resseqs"]
    p_cod = ribosome_summaries["7K00"]["P_site"]["codon_resseqs"]
    a_ac = ribosome_summaries["7K00"]["A_site"]["anticodon_resseqs"]
    a_cod_pts = np.vstack([k7_mrna[r]["arr"] for r in a_cod])
    a_cod_center = a_cod_pts.mean(axis=0)
    print(f"  7K00 A-site codon={a_cod}, P-site codon={p_cod}, A-tRNA AC={a_ac}")

    # Identify uS12, uS13, uS19, uS3, uS4, uS5 chains dynamically from RCSB metadata
    prot_chains: dict[str, list[str]] = defaultdict(list)
    for ch, desc in k7_meta["chain_desc"].items():
        dl = desc.lower()
        for key, pats in [
            ("uS12", ["s12"]), ("uS13", ["s13"]), ("uS19", ["s19"]),
            ("uS3", ["s3 ", "protein s3", "us3"]), ("uS4", ["s4 ", "protein s4", "us4"]),
            ("uS5", ["s5 ", "protein s5", "us5"]), ("uS7", ["s7 ", "protein s7", "us7"]),
            ("uS11", ["s11"]), ("bL27", ["l27"]), ("uL16", ["l16"]),
        ]:
            if any(p in dl for p in pats):
                prot_chains[key].append(ch)
    for pname, chs in sorted(prot_chains.items()):
        p_pts = np.array([k7.coords[i] for i, c in enumerate(k7.chains) if c in chs], dtype=np.float32)
        if len(p_pts) == 0:
            continue
        d_a = min_dist(a_cod_pts, p_pts)
        # Also downstream mRNA (+4..+9 if present)
        ds_res = [r for r in sorted(k7_mrna) if r > a_cod[-1] and r <= a_cod[-1] + 6]
        d_ds = min_dist(np.vstack([k7_mrna[r]["arr"] for r in ds_res]), p_pts) if ds_res else float("nan")
        clearance_rows.append({
            "pdb_id": "7K00", "label": "Ecoli_70S_AP",
            "target_mrna": f"A_codon({a_cod[0]}-{a_cod[-1]})",
            "neighbor": f"{pname}(ch={','.join(chs)})",
            "min_heavy_atom_A": round(d_a, 2),
        })
        if not math.isnan(d_ds):
            clearance_rows.append({
                "pdb_id": "7K00", "label": "Ecoli_70S_AP",
                "target_mrna": f"downstream_+4_to_+9({ds_res[0]}-{ds_res[-1]})",
                "neighbor": f"{pname}(ch={','.join(chs)})",
                "min_heavy_atom_A": round(d_ds, 2),
            })
        print(f"  7K00 {pname} (ch={chs}): min_dist to A-codon={d_a:.2f} A, to +4..+9={d_ds:.2f} A")

    # Build obstacle atom clouds for 7K00:
    # (a) Full ribosome WITHOUT A-site tRNA (Y) and WITHOUT mRNA (X) — sanity check for native Y!
    mask_no_AY = np.array([c not in ("Y", "X") for c in k7.chains], dtype=bool)
    tree_no_AY = cKDTree(k7.coords[mask_no_AY])
    # (b) Full ribosome WITH P-site tRNA (Z) AND Loop 1 A-site tRNA (Y) + ALL rRNA/proteins (excluding only downstream mRNA X > a_cod[-1])
    mask_with_L1 = np.array([
        not (c == "X" and r > a_cod[-1]) for c, r in zip(k7.chains, k7.resseqs)
    ], dtype=bool)
    tree_with_L1 = cKDTree(k7.coords[mask_with_L1])
    # (c) Ribosome WITHOUT A-site tRNA (for cavity mapping relative to ribosome walls + P-site tRNA)
    mask_no_Y_keep_mRNA = np.array([c != "Y" for c in k7.chains], dtype=bool)
    tree_no_Y = cKDTree(k7.coords[mask_no_Y_keep_mRNA])

    # Extract real anticodon motifs from 7K00 chain Y (A-site tRNA-Val)
    # Note: center on the 3 anticodon bases (nt 34-36 -> a_ac)
    y_keys = sorted(k7_a_trna)
    ac_mid_idx = y_keys.index(a_ac[1])
    motifs: dict[str, np.ndarray] = {
        "loop_7nt": np.vstack([k7_a_trna[r]["arr"] for r in y_keys[ac_mid_idx - 3 : ac_mid_idx + 4]]),
        "mini_ASL_11nt": np.vstack([k7_a_trna[r]["arr"] for r in y_keys[ac_mid_idx - 5 : ac_mid_idx + 6]]),
        "full_ASL_17nt": np.vstack([k7_a_trna[r]["arr"] for r in y_keys[ac_mid_idx - 8 : ac_mid_idx + 9]]),
    }
    # Measure exact motif dimensions + 1SER variable arm tip for comparison
    motif_dims: dict[str, Any] = {k: motif_dimensions(v) for k, v in motifs.items()}
    print("  Real 7K00 tRNA-Val ASL motif dimensions:")
    for mk, md in motif_dims.items():
        print(f"    {mk}: {md}")

    # Sanity check 1: native 7K00 A-site tRNA-Val motifs vs ribosome (excluding X & Y)
    clash_rows: list[dict[str, Any]] = []
    for mk, mpts in motifs.items():
        cl = count_clashes(mpts, tree_no_AY)
        clash_rows.append({
            "test_type": "sanity_native_7K00_A_tRNA",
            "motif": mk,
            "offset_or_dist": "native_A_site",
            "direction": "native",
            "n_poses_tested": 1,
            **cl,
        })
        print(f"  SANITY native 7K00 {mk}: {cl}")

    # Sanity check 2: native 4L47 SufA6 4-nt frameshift suppressor ASL (chain QY) vs 4L47 70S (excluding QY & QX)
    l47 = parse_mmcif_atoms(cif_by_id["4L47"], keep_chains=None, heavy_only=True, hetatm=True)
    # 4L47 copy 1 chains start with Q or R or Z6
    l47_obs = np.array([
        (c not in ("QX", "QY") and (c.startswith("Q") or c.startswith("R") or c == "Z6"))
        for c in l47.chains
    ], dtype=bool)
    l47_qy = group_residues(l47, "QY", rna_only=True)
    l47_qy_pts = np.vstack([l47_qy[r]["arr"] for r in sorted(l47_qy)])
    cl47 = count_clashes(l47_qy_pts, cKDTree(l47.coords[l47_obs]))
    clash_rows.append({
        "test_type": "sanity_native_4L47_SufA6_4nt",
        "motif": "SufA6_ASL_13nt_ordered",
        "offset_or_dist": "native_4nt_CCCU",
        "direction": "native",
        "n_poses_tested": 1,
        **cl47,
    })
    print(f"  SANITY native 4L47 SufA6 (QY on 4-nt CCC-U in QX): {cl47}")

    # Compute local mRNA tangent vector exiting A-site toward +4..+9 entry tunnel
    k7_mkeys = sorted(k7_mrna)
    ds_exit_keys = [r for r in k7_mkeys if r >= a_cod[0]]
    p_start = k7_mrna[a_cod[0]]["atoms"].get("C3'", k7_mrna[a_cod[0]]["centroid"])
    # Use codon +3 -> +6 vector if available for entry tunnel direction
    last_ds = ds_exit_keys[min(len(ds_exit_keys) - 1, 6)]
    p_exit = k7_mrna[last_ds]["atoms"].get("C3'", k7_mrna[last_ds]["centroid"])
    tunnel_dir = p_exit - p_start
    tunnel_dir = tunnel_dir / (np.linalg.norm(tunnel_dir) + 1e-8)

    # Also build canonical motif centered at its anticodon (nt 34-36) centroid
    ac_origin = np.mean([k7_a_trna[r]["centroid"] for r in a_ac], axis=0)
    rots = random_rotation_matrices(48, seed=2026)

    # Test A: Place 2nd anticodon motif along the mRNA channel at offsets +4, +5, +6, +8, +9, +11, +12, +15 nt
    # Use real mRNA coordinates where present in 7K00, else extend along tunnel_dir at 6.0 A/nt (or 4.8 A/nt — report actual!)
    print("  Testing rigid-body placement of 2nd ASL along mRNA channel (+4..+15 nt, best of 48 SO(3) rotations):")
    for offset in (4, 5, 6, 8, 9, 11, 12, 15):
        target_rs = a_cod[0] + offset - 1  # offset=4 => +4 nt (1 nt after codon start +3)
        if target_rs in k7_mrna:
            target_pt = k7_mrna[target_rs]["centroid"]
            coord_src = f"7K00_mRNA_nt_{target_rs}"
        else:
            extra_nt = target_rs - ds_exit_keys[-1]
            # Extend linearly along the last 3-nt direction inside the entry tunnel at 5.5 A/nt
            end_dir = k7_mrna[ds_exit_keys[-1]]["centroid"] - k7_mrna[ds_exit_keys[-4]]["centroid"]
            end_dir = end_dir / (np.linalg.norm(end_dir) + 1e-8)
            target_pt = k7_mrna[ds_exit_keys[-1]]["centroid"] + end_dir * (5.5 * extra_nt)
            coord_src = f"extrapolated_+{extra_nt}nt_5.5A"
        dist_from_L1 = float(np.linalg.norm(target_pt - ac_origin))
        d_target_to_ribo = float(tree_with_L1.query(target_pt, k=1)[0])
        for mk, mpts in motifs.items():
            centered = mpts - ac_origin
            best_cl = None
            for R in rots:
                placed = (centered @ R.T) + target_pt
                cl = count_clashes(placed, tree_with_L1)
                if best_cl is None or (cl["n_lt_2_2"], cl["n_lt_2_6"], cl["n_lt_3_0"]) < (best_cl["n_lt_2_2"], best_cl["n_lt_2_6"], best_cl["n_lt_3_0"]):
                    best_cl = cl
            clash_rows.append({
                "test_type": "mrna_channel_placement",
                "motif": mk,
                "offset_or_dist": f"+{offset}nt ({dist_from_L1:.1f}A)",
                "direction": f"{coord_src}|d_ribo={d_target_to_ribo:.1f}A",
                "n_poses_tested": len(rots),
                **best_cl,
            })
            if mk in ("loop_7nt", "full_ASL_17nt"):
                print(f"    +{offset:2d} nt ({dist_from_L1:4.1f} A, {coord_src}, d_ribo={d_target_to_ribo:.1f}A) {mk:13s}: "
                      f"<2.2A={best_cl['n_lt_2_2']:3d}, <2.6A={best_cl['n_lt_2_6']:3d}, <3.0A={best_cl['n_lt_3_0']:3d}")

    # Test B: Generous 60-direction Fibonacci sphere shell around Loop 1 anticodon (distances 12, 16, 20, 24, 28, 32 A)
    # Reports the BEST (minimum-clash) direction, its nearest ribosome atom/chain neighborhood, and fraction clash-free!
    print("  Testing 60-direction Fibonacci shell around Loop 1 anticodon (12..32 A, 12 rotations each):")
    dirs = fibonacci_sphere(60)
    rots12 = rots[:12]
    k7_obs_idx = np.where(mask_with_L1)[0]
    k7_cca_y = k7_a_trna[sorted(k7_a_trna)[-1]]["centroid"]
    k7_p_ac = np.mean([k7_p_trna[r]["centroid"] for r in ribosome_summaries["7K00"]["P_site"]["anticodon_resseqs"]], axis=0)
    shell_summary: dict[str, Any] = {}
    for mk in ("loop_7nt", "mini_ASL_11nt", "full_ASL_17nt"):
        centered = motifs[mk] - ac_origin
        shell_summary[mk] = {}
        for rad in (12, 16, 20, 24, 28, 32):
            n_free_22 = 0
            n_free_26 = 0
            best_cl = None
            best_tp = None
            med_cl22 = []
            for u in dirs:
                tp = ac_origin + rad * u
                d_best = None
                for R in rots12:
                    placed = (centered @ R.T) + tp
                    cl = count_clashes(placed, tree_with_L1)
                    if d_best is None or (cl["n_lt_2_2"], cl["n_lt_2_6"]) < (d_best["n_lt_2_2"], d_best["n_lt_2_6"]):
                        d_best = cl
                med_cl22.append(d_best["n_lt_2_2"])
                if d_best["n_lt_2_2"] == 0:
                    n_free_22 += 1
                if d_best["n_lt_2_6"] == 0:
                    n_free_26 += 1
                if best_cl is None or (d_best["n_lt_2_2"], d_best["n_lt_2_6"], -d_best["min_dist_A"]) < (best_cl["n_lt_2_2"], best_cl["n_lt_2_6"], -best_cl["min_dist_A"]):
                    best_cl = d_best
                    best_tp = tp
            # Identify nearest ribosome chain/residue to the best pose center
            dn, ni = tree_with_L1.query(best_tp, k=3)
            nn_desc = []
            for dist_val, obs_pos in zip(dn, ni):
                raw_i = int(k7_obs_idx[obs_pos])
                ch_n = k7.chains[raw_i]
                rs_n = k7.resseqs[raw_i]
                rn_n = k7.resnames[raw_i]
                cdesc = k7_meta["chain_desc"].get(ch_n, ch_n).split()[0]
                nn_desc.append(f"{ch_n}:{rn_n}{rs_n}({dist_val:.1f}A)")
            d_best_cca = round(float(np.linalg.norm(best_tp - k7_cca_y)), 2)
            d_best_p_ac = round(float(np.linalg.norm(best_tp - k7_p_ac)), 2)
            frac22 = round(n_free_22 / len(dirs), 3)
            frac26 = round(n_free_26 / len(dirs), 3)
            med22 = float(np.median(med_cl22))
            shell_summary[mk][f"{rad}A"] = {
                "radius_A": rad,
                "n_dirs": len(dirs),
                "n_dirs_zero_clash_lt_2_2A": n_free_22,
                "frac_dirs_zero_clash_lt_2_2A": frac22,
                "n_dirs_zero_clash_lt_2_6A": n_free_26,
                "frac_dirs_zero_clash_lt_2_6A": frac26,
                "median_min_clashes_lt_2_2A": round(med22, 1),
                "global_best_pose": best_cl,
                "best_pose_nearest_neighbors": nn_desc,
                "best_pose_dist_to_A_tRNA_CCA76_A": d_best_cca,
                "best_pose_dist_to_P_AC_A": d_best_p_ac,
            }
            clash_rows.append({
                "test_type": "fibonacci_shell_best_of_60x12",
                "motif": mk,
                "offset_or_dist": f"{rad}A",
                "direction": f"free2.2={n_free_22}/60,free2.6={n_free_26}/60,dCCA={d_best_cca}A,nn={nn_desc[0]}",
                "n_poses_tested": len(dirs) * len(rots12),
                **best_cl,
            })
            print(f"    {mk:13s} R={rad:2d}A: free(<2.2A)={n_free_22:2d}/60, free(<2.6A)={n_free_26:2d}/60, "
                  f"med_<2.2={med22:5.1f}, dCCA={d_best_cca:.1f}A, nn={nn_desc[0]}, best={best_cl}")

    # Test C: 3D voxel cavity / bulge-extrusion test directly around A-site codon (with Loop 1 IN vs Loop 1 OUT)
    print("  Running 3D voxel cavity / mRNA-bulge pocket test (1.0 A grid, radius 20 A around A-site codon):")
    step = 1.0
    rng = np.arange(-18.0, 19.0, step)
    gx, gy, gz = np.meshgrid(rng, rng, rng, indexing="ij")
    pts = np.stack([gx, gy, gz], axis=-1).reshape(-1, 3)
    rn = np.linalg.norm(pts, axis=1)
    sphere_pts = pts[rn <= 18.0] + a_cod_center
    # Heavy-atom vdW + probe clearance: > 2.6 A from any ribosome/tRNA heavy atom = sterically open to RNA heavy atom
    d_with_L1, _ = tree_with_L1.query(sphere_pts, k=1)
    d_no_L1, _ = tree_no_Y.query(sphere_pts, k=1)
    # Within 12 A and 18 A of A-site codon center
    r_from_a = np.linalg.norm(sphere_pts - a_cod_center, axis=1)
    cavity_stats = {}
    for R_cut in (8.0, 12.0, 15.0, 18.0):
        m = r_from_a <= R_cut
        tot_v = int(np.sum(m))
        free_with_L1_26 = int(np.sum(d_with_L1[m] >= 2.6))
        free_with_L1_30 = int(np.sum(d_with_L1[m] >= 3.0))
        free_no_L1_26 = int(np.sum(d_no_L1[m] >= 2.6))
        cavity_stats[f"R_{int(R_cut)}A"] = {
            "sphere_volume_A3": tot_v,
            "free_vol_with_L1_clear_ge_2_6A_A3": free_with_L1_26,
            "free_frac_with_L1_ge_2_6A": round(free_with_L1_26 / tot_v, 3),
            "free_vol_with_L1_clear_ge_3_0A_A3": free_with_L1_30,
            "free_vol_without_L1_clear_ge_2_6A_A3": free_no_L1_26,
            "free_frac_without_L1_ge_2_6A": round(free_no_L1_26 / tot_v, 3),
        }
        print(f"    R<={R_cut:4.1f}A: sphere={tot_v:5d} A^3 | with_L1 free(>=2.6A)={free_with_L1_26:5d} A^3 ({free_with_L1_26/tot_v:.1%}), "
              f"without_L1 free={free_no_L1_26:5d} A^3 ({free_no_L1_26/tot_v:.1%})")

    # Also compute largest contiguous connected free pocket directly adjacent to A-site (+1..+3) at >=2.6 A clearance
    # Using scipy.ndimage.label on the 3D mask (with L1 present!)
    from scipy.ndimage import label as nd_label
    shape = (len(rng), len(rng), len(rng))
    all_grid = np.stack([gx, gy, gz], axis=-1).reshape(-1, 3) + a_cod_center
    dg, _ = tree_with_L1.query(all_grid, k=1)
    free_mask = (dg >= 2.6).reshape(shape) & (rn.reshape(shape) <= 18.0)
    labeled, n_comp = nd_label(free_mask)
    comp_sizes = sorted([(int(np.sum(labeled == c)), c) for c in range(1, n_comp + 1)], reverse=True)
    top_pockets = []
    for sz, cid in comp_sizes[:5]:
        cp = all_grid.reshape(shape + (3,))[labeled == cid]
        d_min_a = float(np.linalg.norm(cp - a_cod_center, axis=1).min())
        top_pockets.append({"volume_A3": sz, "min_dist_to_A_codon_center_A": round(d_min_a, 2)})
    print(f"  Largest free pockets (with L1 in, >=2.6A clear, <=18A from A-codon): {top_pockets}")

    # Test D: Single-tRNA volume benchmark AND explicit steric clash test for a 5-nt / 6-nt mRNA bulge extruded beside A-site (+3/+4)
    bulge5_pts = np.vstack([k7_a_trna[r]["arr"] for r in y_keys[ac_mid_idx - 2 : ac_mid_idx + 3]])
    bulge6_pts = np.vstack([k7_a_trna[r]["arr"] for r in y_keys[ac_mid_idx - 2 : ac_mid_idx + 4]])
    # Anchor 5-nt bulge at distances 8, 10, 12 A from A-site codon center across 60 Fibonacci dirs x 12 rotations (with L1 in!)
    bulge_dock_summary = {}
    b5_orig = bulge5_pts.mean(axis=0)
    b5_cent = bulge5_pts - b5_orig
    for b_rad in (8.0, 10.0, 12.0, 15.0):
        n_bfree22 = 0
        n_bfree26 = 0
        best_bcl = None
        for u in dirs:
            tp = a_cod_center + b_rad * u
            db = None
            for R in rots12:
                placed = (b5_cent @ R.T) + tp
                cl = count_clashes(placed, tree_with_L1)
                if db is None or (cl["n_lt_2_2"], cl["n_lt_2_6"]) < (db["n_lt_2_2"], db["n_lt_2_6"]):
                    db = cl
            if db["n_lt_2_2"] == 0:
                n_bfree22 += 1
            if db["n_lt_2_6"] == 0:
                n_bfree26 += 1
            if best_bcl is None or (db["n_lt_2_2"], db["n_lt_2_6"]) < (best_bcl["n_lt_2_2"], best_bcl["n_lt_2_6"]):
                best_bcl = db
        bulge_dock_summary[f"R_{int(b_rad)}A"] = {
            "radius_from_A_codon_A": b_rad,
            "n_dirs_free_lt_2_2A": n_bfree22,
            "n_dirs_free_lt_2_6A": n_bfree26,
            "best_pose": best_bcl,
        }
        print(f"    5-nt mRNA bulge dock R={b_rad:4.1f}A: free(<2.2A)={n_bfree22}/60, free(<2.6A)={n_bfree26}/60, best={best_bcl}")
    bulge_bench = {
        "real_5nt_loop_7K00_Y": motif_dimensions(bulge5_pts),
        "real_6nt_loop_7K00_Y": motif_dimensions(bulge6_pts),
        "real_gp60_stemloop_5NP6": ribosome_summaries["5NP6"]["downstream_gp60_stemloop"],
        "bulge_5nt_docking_with_L1_in": bulge_dock_summary,
    }
    print(f"  RNA bulge volume benchmarks: 5nt={bulge_bench['real_5nt_loop_7K00_Y']['approx_vdw_volume_A3']} A^3, "
          f"6nt={bulge_bench['real_6nt_loop_7K00_Y']['approx_vdw_volume_A3']} A^3")

    # Test E: Can the 7-nt/11-nt/17-nt ASL2 fit specifically inside the A-site/P-site intersubunit face
    # AND test exact Type II variable-arm span constraint vs required mRNA spans!
    ap_step_7k00 = ribosome_summaries["7K00"]["A_to_P_anticodon_dist_A"]
    complete_type2 = [s["anticodon_to_var_apex_A"] for s in trna_stats if s["is_type_ii"] and s["has_complete_AC_to_3end"] and s["anticodon_to_var_apex_A"]]
    complete_type2_max = [s["anticodon_to_var_region_max_A"] for s in trna_stats if s["is_type_ii"] and s["has_complete_AC_to_3end"] and s["anticodon_to_var_region_max_A"]]
    max_type2_ac_var = max(complete_type2) if complete_type2 else None
    min_type2_ac_var = min(complete_type2) if complete_type2 else None
    canon_ac_var = [s["anticodon_to_var_apex_A"] for s in trna_stats if not s["is_type_ii"] and s["has_complete_AC_to_3end"]]

    # 5. Write TSV outputs
    def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    write_tsv(
        DATA_DIR / "p4_pdb_inventory.tsv",
        inventory_rows,
        ["pdb_id", "category", "role", "method", "resolution_A", "release_date", "cif_gz_MB", "title"],
    )
    write_tsv(
        DATA_DIR / "p4_ribosome_distances.tsv",
        mrna_rows,
        ["pdb_id", "chain", "state", "window_nt", "res_start", "res_end", "seq",
         "P_P_euclid_A", "P_P_contour_A", "P_P_mean_step_A", "P_to_next_codon_A",
         "C3_C3_euclid_A", "C3_C3_contour_A", "C3_C3_mean_step_A",
         "tortuosity_euclid_over_contour"],
    )
    write_tsv(
        DATA_DIR / "p4_steric_clashes.tsv",
        clash_rows,
        ["test_type", "motif", "offset_or_dist", "direction", "n_poses_tested",
         "n_lt_2_2", "n_lt_2_6", "n_lt_3_0", "min_dist_A"],
    )

    # Save structured summary for assembly
    summary = {
        "n_pdb_structures": len(PDB_PANEL),
        "pdb_cache_total_MB": round(total_bytes / (1024 * 1024), 2),
        "inventory": inventory_rows,
        "trna_intramolecular_geometry": trna_stats,
        "ribosome_complex_summaries": ribosome_summaries,
        "decoding_center_clearances": clearance_rows,
        "mrna_backbone_windows": mrna_rows,
        "asl_motif_dimensions": motif_dims,
        "steric_clash_records": clash_rows,
        "fibonacci_shell_summary": shell_summary,
        "cavity_and_bulge_test": {
            "grid_spacing_A": step,
            "clearance_threshold_A": 2.6,
            "sphere_stats_around_7K00_A_codon": cavity_stats,
            "largest_contiguous_pockets_with_L1": top_pockets,
            "rna_bulge_benchmarks": bulge_bench,
        },
        "analytical_polymer_benchmarks_A": {
            "extended_ssRNA_P_P_per_nt_range": [6.3, 7.0],
            "extended_ssRNA_8nt_contour_A": [44.1, 49.0],
            "extended_ssRNA_9nt_contour_A": [50.4, 56.0],
            "extended_ssRNA_15nt_contour_A": [88.2, 98.0],
            "extended_ssRNA_16nt_contour_A": [94.5, 105.0],
            "A_form_helix_axial_rise_per_nt_A": [2.8, 3.0],
            "A_form_helix_8nt_rise_A": [19.6, 21.0],
            "A_form_helix_15nt_rise_A": [39.2, 42.0],
        },
        "followup1_double_step_comparison": {
            "7K00_A_to_P_anticodon_step_A": ap_step_7k00,
            "4V6F_A_to_P_anticodon_step_A": ribosome_summaries["4V6F"].get("A_to_P_anticodon_dist_A"),
            "typeII_tRNA_AC_to_var_apex_range_A": [min_type2_ac_var, max_type2_ac_var],
            "typeII_tRNA_AC_to_var_region_max_range_A": [min(complete_type2_max), max(complete_type2_max)] if complete_type2_max else None,
            "canonical_tRNA_AC_to_var_loop_A": canon_ac_var,
            "note": (
                "Compare A->P translocation step (~21-24 A) and A-site->CCA-76 distance (~72-77 A) "
                "against Type II variable-arm reach from anticodon (~35-52 A) and distance from variable tip to CCA-76."
            ),
        },
    }
    out_json = CACHE_ROOT / "p4_ribosome_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(f"\nWrote p4_pdb_inventory.tsv, p4_ribosome_distances.tsv ({len(mrna_rows)} rows), "
          f"p4_steric_clashes.tsv ({len(clash_rows)} rows)")
    print(f"Summary JSON: {out_json}")


if __name__ == "__main__":
    main()
