#!/usr/bin/env python3
"""Exact insertion-code-aware intramolecular geometry for canonical and Type II tRNAs.

Uses (auth_seq_id, pdbx_PDB_ins_code) ordered by first appearance in mmCIF
`_atom_site` (plus explicit modified HETATM RNA filtering) so Type II variable
arms (`47A..47Q`) are measured completely without colliding at key `47`.
"""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path
from typing import Any

import numpy as np

from _paths import DATA_DIR, pillar_cache

CACHE_ROOT = pillar_cache("p4_ribosome_3d_and_priorart")
PDB_DIR = CACHE_ROOT / "pdb"


def parse_chain_ordered_residues(cif_gz: Path, chain: str) -> list[dict[str, Any]]:
    cols: list[str] = []
    ci: dict[str, int] = {}
    in_as = False
    res_map: dict[tuple[str, str], dict[str, Any]] = {}
    order: list[tuple[str, str]] = []
    with gzip.open(cif_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("loop_"):
                if in_as and order:
                    break
                in_as = False
                cols = []
                continue
            if line.startswith("_atom_site."):
                in_as = True
                cols.append(line.strip().split(".")[1])
                continue
            if in_as:
                if line.startswith("#") or line.startswith("_"):
                    if order:
                        break
                    in_as = False
                    continue
                if not ci:
                    ci = {c: idx for idx, c in enumerate(cols)}
                tok = line.split()
                if len(tok) < len(cols):
                    continue
                grp = tok[ci["group_PDB"]]
                if grp not in ("ATOM", "HETATM"):
                    continue
                if tok[ci["auth_asym_id"]] != chain:
                    continue
                alt = tok[ci["label_alt_id"]] if "label_alt_id" in ci else "."
                if alt not in (".", "?", "A"):
                    continue
                rn = tok[ci["auth_comp_id"]]
                if rn in ("HOH", "MG", "MN", "ZN", "K", "NA", "CL", "SO4", "PO4"):
                    continue
                rs = tok[ci["auth_seq_id"]]
                ins = tok[ci["pdbx_PDB_ins_code"]] if "pdbx_PDB_ins_code" in ci else "."
                ins = "" if ins in (".", "?") else ins
                key = (rs, ins)
                if key not in res_map:
                    res_map[key] = {"resseq": rs, "ins": ins, "label": f"{rs}{ins}", "resname": rn, "atoms": {}, "coords": []}
                    order.append(key)
                an = tok[ci["auth_atom_id"]].strip('"')
                xyz = np.array([float(tok[ci["Cartn_x"]]), float(tok[ci["Cartn_y"]]), float(tok[ci["Cartn_z"]])], dtype=np.float32)
                res_map[key]["atoms"][an] = xyz
                res_map[key]["coords"].append(xyz)

    out = []
    for k in order:
        d = res_map[k]
        if "C3'" in d["atoms"] or "P" in d["atoms"] or "O4'" in d["atoms"]:
            d["arr"] = np.array(d["coords"], dtype=np.float32)
            d["centroid"] = d["arr"].mean(axis=0)
            out.append(d)
    return out


def main() -> None:
    specs = [
        # (pdb_id, chain, label, type, ac_labels, var_labels_hint, cca_label)
        ("1EHZ", "A", "Yeast tRNA-Phe (canonical, 1.93 A)", "canonical", ["34", "35", "36"], ["44", "45", "46", "47", "48"], "76"),
        ("4TRA", "A", "Yeast tRNA-Phe (canonical ref, 3.0 A)", "canonical", ["34", "35", "36"], ["44", "45", "46", "47", "48"], "76"),
        ("3RG5", "A", "Mouse tRNA-Sec (Type II, 2.0 A)", "TypeII_Sec", ["34", "35", "36"], None, "72"),
        ("3A3A", "A", "Human tRNA-Sec (Type II, 3.1 A)", "TypeII_Sec", ["34", "35", "36"], None, "72"),
        ("3ADD", "C", "M. jannaschii archaeal tRNA-Sec (Type II, 2.4 A)", "TypeII_Sec_arch", None, None, "76"),
        ("1WZ2", "C", "P. horikoshii archaeal tRNA-Leu (Type II, 3.21 A)", "TypeII_Leu_arch", ["952", "953", "954"], None, "988"),
        ("2BTE", "B", "T. thermophilus tRNA-Leu (Type II, 2.9 A)", "TypeII_Leu", None, None, "76"),
        ("1SER", "T", "T. thermophilus tRNA-Ser (Type II, partial)", "TypeII_Ser_partial", None, None, "71"),
    ]
    rows: list[dict[str, Any]] = []
    for pid, ch, lbl, ttype, ac_lbls, var_lbls, cca_lbl in specs:
        res_list = parse_chain_ordered_residues(PDB_DIR / f"{pid}.cif.gz", ch)
        by_lbl = {d["label"]: d for d in res_list}
        # Note 3RG5/3A3A may have 47A..47N insertion codes!
        ins_items = [d["label"] for d in res_list if d["ins"]]
        # Resolve CCA-3' (last residue if cca_lbl absent)
        cca_d = by_lbl.get(cca_lbl, res_list[-1])
        cca_c = cca_d["centroid"]

        # Resolve anticodon centroid if specified
        ac_note = "explicit"
        if ac_lbls and all(a in by_lbl for a in ac_lbls):
            ac_ds = [by_lbl[a] for a in ac_lbls]
            ac_c = np.mean([d["centroid"] for d in ac_ds], axis=0)
            ac_str = "-".join(ac_lbls) + "(" + "".join(d["resname"][0] for d in ac_ds) + ")"
            ac_to_cca = float(np.linalg.norm(ac_c - cca_c))
        else:
            ac_c = None
            ac_str = "DISORDERED_IN_CRYSTAL"
            ac_to_cca = None
            ac_note = "missing_AC"

        # Resolve variable arm (all 47*/46* insertion-coded residues, or 960..975 for 1WZ2, or explicit)
        if var_lbls is not None:
            v_ds = [by_lbl[v] for v in var_lbls if v in by_lbl]
        elif pid == "1WZ2":
            v_ds = [d for d in res_list if 959 <= int(d["resseq"]) <= 974]
        else:
            v_ds = [d for d in res_list if d["resseq"] in ("45", "46", "47", "48") and d["ins"] != "" or d["label"] in ("46", "47", "48")]

        # Measure distance from AC to EVERY residue in variable arm; find apex (furthest from AC-CCA axis or furthest from AC)
        var_apex_lbl = ""
        ac_to_var_apex = None
        var_apex_to_cca = None
        var_len_nt = len(v_ds)
        var_base_to_apex = None
        if v_ds and ac_c is not None:
            axis = cca_c - ac_c
            axis_u = axis / (np.linalg.norm(axis) + 1e-8)
            scored = []
            for d in v_ds:
                v = d["centroid"] - ac_c
                proj = float(np.dot(v, axis_u))
                perp = float(np.linalg.norm(v - proj * axis_u))
                scored.append((float(np.linalg.norm(v)), perp, d))
            scored.sort(key=lambda x: x[0], reverse=True)
            ac_to_var_apex = round(scored[0][0], 2)
            apex_d = scored[0][2]
            var_apex_lbl = f"{apex_d['label']}({apex_d['resname'][0]})"
            var_apex_to_cca = round(float(np.linalg.norm(apex_d["centroid"] - cca_c)), 2)
            var_base_to_apex = round(float(max(np.linalg.norm(d["centroid"] - apex_d["centroid"]) for d in v_ds)), 2)
        elif v_ds:
            apex_d = max(v_ds, key=lambda d: float(np.linalg.norm(d["centroid"] - cca_c)))
            var_apex_lbl = f"{apex_d['label']}({apex_d['resname'][0]})"
            var_apex_to_cca = round(float(np.linalg.norm(apex_d["centroid"] - cca_c)), 2)
            var_base_to_apex = round(float(max(np.linalg.norm(d["centroid"] - apex_d["centroid"]) for d in v_ds)), 2)

        row = {
            "pdb_id": pid,
            "chain": ch,
            "label": lbl,
            "type": ttype,
            "n_ordered_nt_true": len(res_list),
            "n_ins_coded_nt": len(ins_items),
            "anticodon": ac_str,
            "cca_3end_res": cca_d["label"],
            "AC_to_3end_A": None if ac_to_cca is None else round(ac_to_cca, 2),
            "var_arm_n_nt": var_len_nt,
            "var_arm_apex_res": var_apex_lbl,
            "AC_to_var_apex_A": ac_to_var_apex,
            "var_apex_to_3end_A": var_apex_to_cca,
            "var_arm_internal_span_A": var_base_to_apex,
            "status_note": ac_note,
        }
        rows.append(row)
        print(f"{pid}:{ch} n={len(res_list):2d}(ins={len(ins_items):2d}) AC={ac_str:18s} "
              f"AC->3'={str(row['AC_to_3end_A']):>6s}A var_n={var_len_nt:2d} apex={var_apex_lbl:6s} "
              f"AC->VarApex={str(row['AC_to_var_apex_A']):>6s}A VarApex->3'={str(row['var_apex_to_3end_A']):>6s}A "
              f"var_span={str(var_base_to_apex):>5s}A")

    out_tsv = DATA_DIR / "p4_trna_landmarks.tsv"
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (CACHE_ROOT / "p4_trna_landmarks.json").write_text(json.dumps(rows, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out_tsv} ({len(rows)} rows)")

    # Quick check for insertion codes in 7K00 X/Y/Z and 4V6F B1/BB/BC/BD
    for pid, ch in [("7K00", "X"), ("7K00", "Y"), ("7K00", "Z"), ("4V6F", "B1"), ("4V6F", "BB"), ("4V6F", "BC"), ("8HTZ", "W")]:
        rl = parse_chain_ordered_residues(PDB_DIR / f"{pid}.cif.gz", ch)
        ins = [d["label"] for d in rl if d["ins"]]
        if ins:
            print(f"  INS CODE CHECK {pid}:{ch}: {len(ins)} ins-coded: {ins[:10]}")
        else:
            print(f"  INS CODE CHECK {pid}:{ch}: NONE (n={len(rl)})")


if __name__ == "__main__":
    main()
