#!/usr/bin/env python3
"""Summarize AlphaFold 3 Server predictions and live Foldseek structural searches
for the 6 pan-oceanic dark-core candidate proteins (Conjecture #312), including
explicit segment-tier, terminal-motif, and same-filter metagenomic DNA provenance.

Reads AF3 Server mmCIF / summary_confidences_0.json outputs and Foldseek API JSON
responses (bfvd_v3, pdb100, afdb50, cath50, mgnify_esm30) from C312_CACHE
(falling back to ROOT/.cache) and writes results/af3_foldseek_dark_core.json.
"""
from __future__ import annotations

import json
from pathlib import Path

from _paths import CACHE_DIR, RESULTS_DIR, ROOT

CANDIDATES = [
    {
        "job": "c312_dark4_1405350_core6oc",
        "contig": "ERR1740121_1405350",
        "ocean_span": "6/6 oceans",
        "tier": "end_motif_polyG (Stn 81)",
        "terminal_motif": "AAAACTTGAGGGGG (g_run=4)",
        "same_filter_dna_hits": 0,
        "provenance_status": "strict_verified_segment",
        "dN_dS": 0.239,
        "arctic_id_pct": 18.2,
        "motif_note": "Single-copy 6-ocean strict segment (end_motif_polyG, 0 DNA hits)",
        "inferred_fold": (
            "High-confidence AlkB-family Fe(II)/2-oxoglutarate nucleic-acid repair dioxygenase "
            "(CATH 2.60.120.590; AFDB50 E=9.96e-19; 276 viral BFVD v3 hits E=2.82e-12; PDB 3RZL/3BTZ E=1.60e-11)"
        ),
        "is_rdrp_palm": False,
    },
    {
        "job": "c312_dark2_415312_core6oc",
        "contig": "ERR1719296_415312",
        "ocean_span": "6/6 oceans",
        "tier": "comp_shift (Stn 67); Stn 81 ortholog ERR1740121_377797 = end_motif_trunc",
        "terminal_motif": "Stn 81 ortholog: AAACAAAAAACTTGAG",
        "same_filter_dna_hits": 0,
        "provenance_status": "motif_backed_ortholog_segment",
        "dN_dS": 0.065,
        "arctic_id_pct": 23.3,
        "motif_note": "Single-copy 6-ocean core (strongest purifying selection; 23.3% Arctic id, no GDD)",
        "inferred_fold": "Unresolved low-confidence fold (pTM 0.15, mean pLDDT 33.7; 0 BFVD viral hits; weak PPAT/MTase hints)",
        "is_rdrp_palm": False,
    },
    {
        "job": "c312_dark6_603261_core3oc",
        "contig": "ERR1740121_603261",
        "ocean_span": "3/6 oceans (arctic+st67+st81)",
        "tier": "end_motif_polyG (Stn 81) + end_motif (Stn 67) + 5_motif (Arctic)",
        "terminal_motif": "AGAAACTTGAGG (Stn 81); Stn 67 g_run=4",
        "same_filter_dna_hits": 0,
        "provenance_status": "strict_verified_segment",
        "dN_dS": None,
        "arctic_id_pct": None,
        "motif_note": "Strict motif-verified 3-ocean single-copy orphan",
        "inferred_fold": "Unresolved low-confidence fold (pTM 0.19, mean pLDDT 30.8; 0 BFVD viral hits)",
        "is_rdrp_palm": False,
    },
    {
        "job": "c312_dark1_824044_d4d",
        "contig": "ERR1719296_824044",
        "ocean_span": "5/6 oceans (incl. Arctic)",
        "tier": "comp_shift (Stn 67; no terminal motif in Stn 67/81/Arctic Logan c/)",
        "terminal_motif": "none (g_run=0)",
        "same_filter_dna_hits": 0,
        "provenance_status": "comp_shift_unverified_tier",
        "dN_dS": 0.179,
        "arctic_id_pct": 29.1,
        "motif_note": "Closest behavioral twin to Anthropic N-half (29.1% Arctic id; 4-ocean GFDP[CL]GED broken in Arctic; comp_shift tier)",
        "inferred_fold": (
            "Tentative, low-global-confidence local core hit (pTM 0.36, mean pLDDT 41.0; core q=134-262 mean pLDDT 54.7) "
            "to RNase H-like / 3'->5' exonuclease fold (AFDB50 prob=0.999 E=0.022; CATH 3.30.420.10 prob=0.992 E=0.019; 0 BFVD viral hits)"
        ),
        "is_rdrp_palm": False,
    },
    {
        "job": "c312_dark5_97028_gdd",
        "contig": "ERR1719296_97028",
        "ocean_span": "5/6 oceans",
        "tier": "comp_shift (Stn 67; no motif-verified ortholog in segments_st81/arctic)",
        "terminal_motif": "none (g_run=0)",
        "same_filter_dna_hits": 0,
        "provenance_status": "likely_host_comp_shift_spillover",
        "dN_dS": None,
        "arctic_id_pct": None,
        "motif_note": "GDD-bearing dark candidate (RGVGDDACQ) from Stn 67 comp_shift tier",
        "inferred_fold": (
            "High-confidence GT-A nucleotide-diphospho-sugar glycosyltransferase (CATH 3.90.550.10 prob=1.0; "
            "AFDB50 E=1.58e-12, 56.5% id to dinoflagellate Alexandrium catenella; 0 BFVD hits — likely host comp_shift spillover)"
        ),
        "is_rdrp_palm": False,
    },
    {
        "job": "c312_dark3_223169_core6oc",
        "contig": "ERR1719296_223169",
        "ocean_span": "6/6 oceans",
        "tier": "comp_shift (Stn 67; DIRECT Stn 67 DNA hit in ERR599295: n_exact31=1, n_exon30=2)",
        "terminal_motif": "none (g_run=0)",
        "same_filter_dna_hits": 1,
        "provenance_status": "confirmed_dna_positive_host_spillover",
        "dN_dS": 0.272,
        "arctic_id_pct": 19.7,
        "motif_note": "Stn 67 comp_shift contig directly hitting Stn 67 metagenomic DNA (ERR599295 ~114 bp exact match)",
        "inferred_fold": (
            "High-confidence LRR horseshoe solenoid (CATH 3.80.10.10 prob=1.0; AFDB50 E=2.28e-8, 32.6% id to "
            "Alexandrium andersonii; PDB 7VTP E=4.24e-4, 3TSR E=0.011; 0 BFVD hits — DNA-positive host dinoflagellate mRNA spillover)"
        ),
        "is_rdrp_palm": False,
    },
]


def parse_ca_plddt(cif_path: Path) -> list[float]:
    vals: list[float] = []
    for line in cif_path.read_text().splitlines():
        if line.startswith("ATOM ") and " CA " in line:
            parts = line.split()
            try:
                vals.append(float(parts[14]))
            except (IndexError, ValueError):
                pass
    return vals


def resolve_subdir(name: str) -> Path:
    primary = CACHE_DIR / name
    if primary.exists():
        return primary
    return ROOT / ".cache" / name


def main() -> None:
    af3_root = resolve_subdir("af3_out")
    fs_root = resolve_subdir("foldseek_out")
    out_records = []

    for meta in CANDIDATES:
        j = meta["job"]
        sc_files = list((af3_root / j).glob("*summary_confidences_0.json"))
        cif_files = list((af3_root / j).glob("*_model_0.cif"))
        sc = json.loads(sc_files[0].read_text()) if sc_files else {}
        plddts = parse_ca_plddt(cif_files[0]) if cif_files else []

        fs_path = fs_root / f"{j}_all_dbs.json"
        fs_raw = json.loads(fs_path.read_text()) if fs_path.exists() else {}
        db_summary = {}
        for block in fs_raw.get("results", []):
            db = block.get("db")
            alns_outer = block.get("alignments") or []
            alns = alns_outer[0] if alns_outer and isinstance(alns_outer[0], list) else []
            db_summary[db] = {
                "n_hits": len(alns),
                "top_hits": [
                    {
                        "target": a.get("target"),
                        "prob": a.get("prob"),
                        "eval": a.get("eval"),
                        "seqId": a.get("seqId"),
                        "qStart": a.get("qStartPos"),
                        "qEnd": a.get("qEndPos"),
                        "taxName": a.get("taxName"),
                    }
                    for a in alns[:3]
                ],
            }

        out_records.append(
            {
                **meta,
                "af3_metrics": {
                    "n_residues": len(plddts),
                    "ptm": sc.get("ptm"),
                    "ranking_score": sc.get("ranking_score"),
                    "fraction_disordered": sc.get("fraction_disordered"),
                    "mean_plddt": round(sum(plddts) / len(plddts), 1) if plddts else None,
                    "n_res_plddt_ge70": sum(1 for x in plddts if x >= 70),
                    "n_res_plddt_ge90": sum(1 for x in plddts if x >= 90),
                },
                "foldseek": db_summary,
            }
        )

    payload = {
        "audit": "Conjecture #312 Structural Follow-Up — AlphaFold 3 Server + Live Foldseek (5 DBs) on 6 Pan-Oceanic Dark Cores",
        "af3_engine": "AlphaFold Server (AlphaFold 3, auto seed, monomer proteinChain, full stop-to-stop sense ORFs, non-commercial personal account)",
        "foldseek_mode": "3diaa",
        "foldseek_databases": ["bfvd_v3", "pdb100", "afdb50", "cath50", "mgnify_esm30"],
        "summary": (
            "Anthropic did not publish contig IDs or ESMFold2 coordinates for their proposed split-RdRp halves. "
            "Folding 6 pan-oceanic dark-core candidates on AlphaFold 3 Server yields 0/6 RdRp or viral RRM palm folds "
            "and reveals a sharp provenance split: (1) strict motif-verified, DNA-absent ERR1740121_1405350 "
            "(end_motif_polyG, 6 oceans) resolves at high confidence (pTM=0.65, 160 res >=90) as an AlkB-family "
            "Fe(II)/2OG RNA/DNA repair dioxygenase (AFDB50 E=9.96e-19, 276 viral BFVD v3 hits E=2.82e-12, PDB 3RZL/3BTZ "
            "E=1.60e-11); (2) two strict/motif-backed orphans (ERR1719296_415312, ERR1740121_603261) yield unresolved "
            "low-pTM folds (0.15-0.19, 0 BFVD hits); (3) comp_shift candidate ERR1719296_824044 (29.1% Arctic id, "
            "4-ocean DxxxxD broken in Arctic, 0 DNA hits) yields only a tentative low-global-confidence local core hit "
            "(pTM=0.36, mean pLDDT=41.0, AFDB50 E=0.022, CATH 3.30.420.10 E=0.019, 0 BFVD hits) to an RNase H-like / "
            "3'->5' exonuclease fold; and (4) Stn 67 comp_shift candidates ERR1719296_97028 (GDD; GT-A transferase, "
            "56.5% id to Alexandrium catenella) and ERR1719296_223169 (LRR solenoid, 32.6% id to Alexandrium andersonii; "
            "DIRECTLY hits Stn 67 metagenomic DNA ERR599295) expose Alexandrium-clade host dinoflagellate spillover "
            "inside Stn 67's non-strict comp_shift tier."
        ),
        "candidates": out_records,
    }

    out_path = RESULTS_DIR / "af3_foldseek_dark_core.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"Wrote {out_path} ({len(out_records)} candidates)")


if __name__ == "__main__":
    main()
