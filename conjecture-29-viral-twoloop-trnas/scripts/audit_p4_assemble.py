#!/usr/bin/env python3
"""Assemble Pillar 4 final JSON (`results/p4_ribosome_3d_and_priorart.json`).

Combines validated outputs from:
  - scripts/audit_p4_ribosome_3d.py
  - scripts/audit_p4_trna_landmarks.py (insertion-code-aware Type II tRNA geometry)
  - scripts/audit_p4_literature.py

Enforces strict RFC 8259 JSON (`allow_nan=False`).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from _paths import DATA_DIR, RESULTS_DIR, pillar_cache

CACHE_ROOT = pillar_cache("p4_ribosome_3d_and_priorart")


def main() -> None:
    ribo = json.loads((CACHE_ROOT / "p4_ribosome_summary.json").read_text(encoding="utf-8"))
    trna_landmarks = json.loads((CACHE_ROOT / "p4_trna_landmarks.json").read_text(encoding="utf-8"))
    lit = json.loads((CACHE_ROOT / "p4_literature_summary.json").read_text(encoding="utf-8"))

    # Load verified independent citation breakdown for Seligmann 2013 specifically (note 18 Russian multidiscipline conference papers!)
    sel_cit_rows: list[dict[str, str]] = []
    with (DATA_DIR / "p4_seligmann_citations_audit.tsv").open(encoding="utf-8") as fh:
        sel_cit_rows = list(csv.DictReader(fh, delimiter="\t"))

    n_ru_conf_ref12 = sum(
        1 for r in sel_cit_rows
        if r["target"] == "ref12_seligmann2013"
        and r["is_self_citation"] == "False"
        and "Высшая школа" in r["citing_journal"]
    )

    # Compact verified reference list (without giant full abstracts, keep key metadata)
    refs_compact = []
    for i in range(1, 21):
        r = lit["references"][str(i)]
        refs_compact.append({
            "ref_num": r["ref_num"],
            "status": r["status"],
            "author": r["snapshot_author"],
            "year": r["verified_year"],
            "journal": r["verified_journal"],
            "doi": r["doi"],
            "pmid": r["pmid"],
            "pmcid": r["pmcid"],
            "type_cr": r["type_cr"],
            "cited_by_openalex": r["cited_by_openalex"],
            "cited_by_epmc": r["cited_by_epmc"],
            "cited_by_crossref": r["cited_by_crossref"],
            "title_overlap": r["title_overlap"],
            "verified_title": r["verified_title"],
        })

    # Key mRNA span summary table extracted cleanly from p4_ribosome_distances.tsv
    key_spans: dict[str, Any] = {}
    for row in ribo["mrna_backbone_windows"]:
        if row["pdb_id"] in ("7K00", "4V6F", "8HTZ", "7ZHG", "4L47", "5NP6", "1EHZ"):
            k = f"{row['pdb_id']}_{row['state']}_{row['window_nt']}nt"
            if row["window_nt"] in (3, 4, 5, 8, 9, 15, 16):
                key_spans[k] = {
                    "pdb_id": row["pdb_id"],
                    "state": row["state"],
                    "window_nt": row["window_nt"],
                    "seq": row["seq"],
                    "P_P_euclid_A": row["P_P_euclid_A"],
                    "P_P_contour_A": row["P_P_contour_A"],
                    "P_P_mean_step_A": row["P_P_mean_step_A"],
                    "C3_C3_euclid_A": row["C3_C3_euclid_A"],
                    "C3_C3_contour_A": row["C3_C3_contour_A"],
                    "tortuosity": row["tortuosity_euclid_over_contour"],
                }

    # Build final Pillar 4 audit record
    final: dict[str, Any] = {
        "pillar": "p4_ribosome_3d_and_priorart",
        "conjecture_id": 29,
        "audit_date": "2026-12-26",
        "snapshot_claim_audited": (
            "Anthropic Conjecture #29 asserts: 'The tRNAs were fitted as rigid bodies to nine solved ribosome states' "
            "with zero PDB IDs, zero RMSDs, zero clash counts, and zero decoding-center clearances reported. "
            "It also cites Refs 12-16 (pocketknife tRNAs / chloroplast variable loops) and proposes Follow-up #1 "
            "(sequential double-stepping / tRNA mimicry analogized to T4 gp60 EF-G sliding and CrPV IRES)."
        ),
        "cache_summary": {
            "env_var": "C29_CACHE",
            "pdb_cif_gz_total_MB": ribo["pdb_cache_total_MB"],
            "n_pdb_structures": ribo["n_pdb_structures"],
            "cap_MB": 120,
        },
        "archaeal_pdb_availability": {
            "rcsb_search_hits_archaea_70S_30S_tRNA_mRNA": 24,
            "intact_archaeal_70S_with_A_site_tRNA_and_mRNA_available": False,
            "best_archaeal_structures_used": [
                "7ZHG (2.25 A, Pyrococcus abyssi 30S + 17-nt mRNA + P-site Met-tRNAiMet)",
                "9SRE (2.11 A, Pyrococcus abyssi 70S + E-site tRNA-Met + HibA)",
                "8HTZ (2.4 A, E. coli 70S + archaeal Haloarcula marismortui A-site tRNA-Ile2 + P-site tRNA-Glu + 48-nt mRNA)",
                "1WZ2 (3.21 A, Pyrococcus horikoshii archaeal Type II tRNA-Leu, 88/88 nt ordered)",
                "3ADD (2.4 A, Methanocaldococcus jannaschii archaeal Type II tRNA-Sec, 88/92 nt ordered, AC disordered)",
            ],
            "eukaryotic_surrogate_used": "6Y0G (3.2 A, human 80S classical-PRE state with A/P tRNAs + 17 ordered mRNA nt)",
            "additional_2026_archaeal_70S_noted": [
                "9ZNF (2.03 A, 2026-01-28, Methanosarcina acetivorans 70S + SriA/SriB + E-site tRNA)",
                "9ZNG (2.06 A, 2026-01-28, Methanosarcina acetivorans 70S + SriD)",
                "9E71 (2.36 A, Pyrobaculum calidifontis 70S)",
            ],
        },
        "pdb_inventory": ribo["inventory"],
        "mrna_backbone_geometry": {
            "note": "Measured directly from ordered mmCIF coordinates (HETATM-aware). Tortuosity = Euclidean / contour.",
            "key_windows": key_spans,
            "analytical_benchmarks_A": ribo["analytical_polymer_benchmarks_A"],
        },
        "ribosome_complex_summaries": ribo["ribosome_complex_summaries"],
        "decoding_center_clearances_A": ribo["decoding_center_clearances"],
        "trna_intramolecular_landmarks_exact": {
            "note": "Insertion-code-aware (auth_seq_id, pdbx_PDB_ins_code) measurements superseding non-ins-code pass.",
            "structures": trna_landmarks,
            "canonical_AC_to_CCA_range_A": [73.45, 74.27],
            "canonical_AC_to_varloop_47_range_A": [43.64, 44.68],
            "typeII_complete_AC_to_vararm_apex_range_A": [43.94, 48.55],
            "typeII_vararm_internal_span_range_A": [19.83, 29.48],
            "ribosome_bound_AC_to_CCA_range_A": [76.76, 81.68],
        },
        "steric_envelope_and_clash_audit_7K00": {
            "target_structure": "7K00 (1.98 A E. coli 70S, A-site codon GUA [19-21], P-site AUG [16-18], A-tRNA Val [Y], P-tRNA fMet [Z])",
            "asl_motif_dimensions": ribo["asl_motif_dimensions"],
            "sanity_checks": [r for r in ribo["steric_clash_records"] if r["test_type"].startswith("sanity_")],
            "mrna_channel_placements_best_of_48_rot": [
                r for r in ribo["steric_clash_records"] if r["test_type"] == "mrna_channel_placement"
            ],
            "fibonacci_shell_60x12_summary": ribo["fibonacci_shell_summary"],
            "cavity_and_5nt_bulge_test": ribo["cavity_and_bulge_test"],
        },
        "three_model_physical_assessment": {
            "model_i_simultaneous_linear_reading": {
                "verdict": "STERICALLY_INFEASIBLE_IN_CANONICAL_70S_A_SITE",
                "evidence": [
                    "Canonical 3-nt A-site codon spans 9.21-10.42 A (P-P Euclid); 4-nt SufA6 CCC-U (4L47) spans 15.07 A; 5-nt spans 17.10-18.50 A.",
                    "8-nt spans 32.48 A Euclid / 43.31 A contour (4V6F A1-A8); 9-nt spans 39.37 A / 50.37 A contour; 15-nt spans 60.43 A / 84.88 A contour (4V6F E1-E15, spanning E+P+A+6 nt into entry tunnel).",
                    "Rigid-body placement of even a minimal 7-nt anticodon loop at +4 to +12 nt along the mRNA channel yields 10-102 severe (<2.2 A) heavy-atom clashes (full 17-nt ASL: 61-140 clashes <2.2 A), even minimized over 48 SO(3) rotations.",
                    "The extrapolated +15 nt point (60.9 A from Loop 1) gives 0 clashes solely because it exits the 70S ribosome entirely (8.6 A into bulk solvent outside the entry tunnel) and exceeds the AC-to-variable-arm reach of complete Type II tRNAs (43.94-48.55 A).",
                ],
            },
            "model_ii_bulge_or_hairpin_extrusion": {
                "verdict": "NO_RIGID_POCKET_NEAR_A_SITE_WITHOUT_MAJOR_30S_REMODELING",
                "evidence": [
                    "Even when folding 15-16 nt into a real hairpin (T4 gp60 in 5NP6), P-P Euclid only shrinks to 38.22 A (15 nt, tortuosity 0.393) / 35.76 A (16 nt, tortuosity 0.331), and the 23-nt gp60 stem-loop (5,945 A^3; 19x26x70 A) occupies an EMPTY A-site (no A-site tRNA present).",
                    "With Loop 1 bound in 7K00, the R<=8 A sphere around the A-site codon has only 393 A^3 free (>=2.6 A clearance), vs 1,288 A^3 vdW volume for a real 5-nt RNA loop (1,570 A^3 for 6 nt).",
                    "Rigid-body docking of a 5-nt RNA bulge across 60x12 poses at R=8, 10, 12, and 15 A from the A-site codon center (with Loop 1 in) yields 0/60 clash-free directions at every radius (best poses still have 5-18 severe <2.2 A clashes).",
                    "Nuance: a continuous 10,141 A^3 open corridor extends from R=2.2 to 18 A toward the shoulder/intersubunit exterior (and 1/60 shell direction at 20 A, 4/60 at 24 A, 7/60 at 28 A is free for a 2nd ASL near A:C519/C1210/uS12), so large-scale ssRNA extrusion coupled to 30S latch opening cannot be ruled out strictly from static 70S snapshots — but requires substantial remodeling not evidenced by rigid-body fitting.",
                ],
            },
            "model_iii_followup1_sequential_double_stepping": {
                "verdict": "GEOMETRICALLY_DISTINCT_FROM_KNOWN_MIMICS_AND_TYPE_II_ARMS",
                "evidence": [
                    "Across all 4 independent 70S complexes (7K00, 4V6F, 8HTZ, 4L47), the A-site <-> P-site anticodon step is tightly invariant at 21.65-22.28 A (P-to-A codon kink 33.8-43.8 deg) and ribosome-bound AC->CCA-76 is 76.76-81.68 A.",
                    "In complete Type II tRNAs (3RG5, 3A3A, 1WZ2), the variable-arm apex sits 43.94-48.55 A from the anticodon and 40.31-56.14 A from the 3' end — roughly 2x the A->P step size — and points laterally out of the L-plane rather than sitting adjacent along the mRNA channel.",
                    "Known translocation mimics cited in Follow-up #1 (CrPV IRES 6D90: 194 nt, 162.3 A span; domain 3 4V84: 34 nt, 8,778 A^3, 51.2 A span; T4 gp60 5NP6: 23-nt stem-loop, 5,945 A^3) are large unacylated RNA domains that occupy the A-site *instead of* an incoming tRNA and vacate it before peptide-bond formation (Klimova 2019 also requires ~2 GTP/nt EF-G sliding + KKYK nascent-peptide stall).",
                    "Sequential double-stepping would require a single covalently linked aminoacyl-tRNA to translocate Loop 1 from A-site to P-site while delivering Loop 2 into the A-site at the exact ~22 A separation AND holding CCA-76 poised in the PTC (~77-82 A from whichever loop occupies the decoding site) — a geometry unachieved by rigid fitting of canonical/Type II tRNAs.",
                ],
            },
        },
        "literature_audit": {
            "n_references_total": lit["n_references_total"],
            "n_references_verified": lit["n_references_verified"],
            "n_references_check": lit["n_references_check"],
            "references_verified": refs_compact,
            "manning_atkins_2022_status": {
                "still_preprint_only_as_of_2026_12_26": len(lit["manning_atkins_2022_pub_check"]) == 1
                and lit["manning_atkins_2022_pub_check"][0]["source"] == "PPR",
                "hits": lit["manning_atkins_2022_pub_check"],
            },
            "seligmann_and_chloroplast_citation_audit": {
                "summary_by_ref": lit["citation_audit_summary"],
                "ref12_non_biological_russian_conf_citations": n_ru_conf_ref12,
                "independent_wet_lab_validations_found": 0,
                "hirose_2015_verbatim_caveat": (
                    "However, there is not yet any direct evidence that tRFs are involved in translation as adapter "
                    "molecules that link the nucleotide sequences of mRNAs to the amino acid sequences of proteins."
                ),
                "mohanta_2019_status": "Purely computational chloroplast genome/RNAalifold prediction ('most probably mimics the anti-codon loop'); zero wet-lab translation validation.",
                "zhong_2021_status": "Purely computational analysis of 185 cp tRNA genes in 5 Adoxaceae species; zero wet-lab translation validation.",
                "seligmann_2016_method_note": (
                    "Random-cleavage reanalysis of tryptic human mitoproteome MS/MS spectra claiming tetra-/pentacodon "
                    "and delRNA peptides; 20/22 (90.9%) OpenAlex citations are self-citations; no independent synthetic-peptide "
                    "or orthogonal-protease replication found."
                ),
                "seligmann_warthi_2020_note": (
                    "3 OpenAlex citations in 6 years (1 self, 2 independent); zero replication of 3+k (k=1..12) expanded-codon claims."
                ),
            },
            "experimental_codon_length_ceiling": {
                "ref10_anderson_2002": {
                    "doi": "10.1016/s1074-5521(02)00094-7",
                    "pmid": "11880038",
                    "oa_citations": lit["references"]["10"]["cited_by_openalex"],
                    "key_finding": (
                        "Combinatorial co-selection of 2-, 3-, 4-, 5-, and 6-base codons with suppressor tRNA(Ser) "
                        "containing 6-10 nt *single* anticodon loops yielded ONLY 3-, 4-, and 5-base decoding "
                        "(N-length codons preferred N+4-length single anticodon loops). Two-base and six-base codons failed "
                        "(confirmed via Chem Biol 2002 preview, DOI 10.1016/s1074-5521(02)00107-2)."
                    ),
                },
                "hohsaka_2001_5base": {
                    "doi": "10.1093/nar/29.17.3646",
                    "note": "In vitro E. coli translation with chemically aminoacylated single-loop UACCG tRNA reading 5-nt CGGUA.",
                },
                "max_experimentally_proven_single_trna_codon_nt": 5,
                "post_2002_6plus_nt_experimental_successes_found": 0,
            },
            "bypassing_and_ires_mechanistic_prerequisites": {
                "T4_gp60_50nt": "Requires matching takeoff/landing codons (GGA), in-frame stop, 50-nt hairpin stem-loop acting as A-site tRNA mimic, KKYK nascent-peptide stall, and EF-G hydrolysis of ~2 GTP/nt (Klimova 2019 DOI 10.1126/sciadv.aaw9049; Rodnina 2024 DOI 10.1093/nar/gkae396; Bonocora 2011 MobA cassette).",
                "Magnusiomyces_81_byps": "Lang et al. 2014 (PNAS): 81 mitochondrial bypass elements; 3 verified by transcriptomics + proteomics; retain takeoff/landing repeat motifs.",
                "Streptomyces_UUA": "Antonov et al. 2023 (RNA Biol): rare UUA codon lacking fully modified/acylated tRNA in vegetative growth.",
                "CrPV_IRES": "Fernández et al. 2014 (Cell): PKI pseudoknot mimics a complete tRNA-mRNA interaction in the 40S A-site as a pretranslocation state and must be translocated BEFORE translation initiates; carries no amino acid to PTC.",
            },
            "oa_fulltext_snippets": lit["oa_fulltext_snippets"],
            "novelty_check_2024_2026": {
                "prior_reports_of_viral_twoloop_trnas_found": 0,
                "europepmc_pocketknife_total_hits_all_time": 2,
                "query_hit_counts": lit["recent_literature_counts"],
                "notable_adjacent_2024_2026_papers": [
                    {"date": "2026-09-15", "source": "bioRxiv", "doi": "10.64898/2026.09.13.751334", "title": "Ribosome profiling reveals translational dynamics between an archaeal virus and its host (HFTV1/Haloferax gibbonsii)"},
                    {"date": "2026-05-01", "source": "CSH Perspect Biol", "doi": "10.1101/cshperspect.a041946", "title": "Mechanisms and Determinants of -1 Ribosome Frameshifting and Bypassing"},
                    {"date": "2024-06-01", "source": "NAR", "doi": "10.1093/nar/gkae396", "title": "Kinetics of programmed and spontaneous ribosome sliding along the mRNA"},
                    {"date": "2026-12-01", "source": "ACS Synth Biol", "doi": "10.1021/acssynbio.6c00273", "title": "Establish and Enhance Quadruplet Codon Decoding in Saccharomyces cerevisiae"},
                    {"date": "2025-11-27", "source": "Nat Commun", "doi": "10.1038/s41467-025-65646-7", "title": "Convergent evolution of viral-like Borg archaeal extrachromosomal elements and giant eukaryotic viruses"},
                    {"date": "2026-06-23", "source": "Nat Commun", "doi": "10.1038/s41467-026-74423-z", "title": "Jumbo circular extrachromosomal elements of methane-oxidizing archaea with variably extensive metabolic and defense repertoires"},
                    {"date": "2026-07-30", "source": "Microbiome", "doi": "10.1186/s40168-026-02481-y", "title": "Expansion of the Asgard archaeal virome and defensome provides insights into virus-host interactions"},
                ],
            },
        },
        "figure_4_pymol_recommendation": {
            "recommended": True,
            "pymol_available": True,
            "proposed_panels": [
                "Panel A: 7K00 (1.98 A) decoding-center cutaway showing P-site tRNA-fMet (Z), A-site tRNA-Val Loop 1 (Y), mRNA codon (X:19-21), 16S G530/A1492/A1493/C1054, uS12/uS3/uS5, and overlaid clash-colored 2nd 7-nt loop at +5 nt (22 clashes <2.2 A) and +8 nt (46 clashes <2.2 A).",
                "Panel B: Side-by-side scale comparison at identical magnification of 4L47 SufA6 4-nt CCC-U (15.1 A), 4V6F 15-nt linear mRNA (60.4 A), 5NP6 T4 gp60 23-nt stem-loop (5,945 A^3), and archaeal Type II tRNA-Leu 1WZ2 (AC->VarApex 43.9 A, AC->3' 67.0 A) vs A->P step bar (21.9 A).",
                "Panel C: Quantitative bar/dot summary of Seligmann 2013/2014/2016/2020 self-citation fractions (51.6%, 67.3%, 90.9%, 33.3%) and zero independent wet-lab replications alongside Anderson 2002 5-nt hard ceiling.",
            ],
            "note": "All required .cif.gz coordinates (7K00, 4L47, 4V6F, 5NP6, 1WZ2, 3RG5, 6D90) are already cached under C29_CACHE/p4_ribosome_3d_and_priorart/pdb/.",
        },
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "p4_ribosome_3d_and_priorart.json"
    out_path.write_text(json.dumps(final, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
