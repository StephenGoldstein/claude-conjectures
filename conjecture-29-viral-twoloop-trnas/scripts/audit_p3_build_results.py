#!/usr/bin/env python3
"""Combine Pillar 3 outputs into results/p3_stats_complementarity_validation.json.

Strict RFC 8259 JSON (allow_nan=False), zero hardcoded user paths.
"""
from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path
from typing import Any

from _paths import DATA_DIR, RESULTS_DIR, pillar_cache


def dir_size_bytes(path: Path) -> int:
    total = 0
    if not path.exists():
        return 0
    for p in path.rglob("*"):
        if p.is_file():
            total += p.stat().st_size
    return total


def main() -> None:
    cache_dir = pillar_cache("p3_stats_complementarity_validation")
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    stats_data = json.loads((DATA_DIR / "p3_statistical_audit.json").read_text(encoding="utf-8"))
    ena_data = json.loads((DATA_DIR / "p3_ena_prjna_comparison.json").read_text(encoding="utf-8"))

    s3_rows: list[dict[str, Any]] = []
    with (DATA_DIR / "p3_s3_availability.tsv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            s3_rows.append(row)

    contigs_avail = [r for r in s3_rows if r["contigs_available"] == "True"]
    unitigs_only = [r for r in s3_rows if r["contigs_available"] != "True" and r["unitigs_available"] == "True"]
    missing = [r for r in s3_rows if r["contigs_available"] != "True" and r["unitigs_available"] != "True"]
    total_contigs_gb = round(sum(float(r["contigs_mb"]) for r in contigs_avail if r["contigs_mb"]) / 1024.0, 2)
    total_unitigs_gb = round(sum(float(r["unitigs_mb"]) for r in s3_rows if r["unitigs_mb"]) / 1024.0, 2)

    hmm_manifest_path = cache_dir / "hmms" / "manifest.json"
    hmm_manifest = json.loads(hmm_manifest_path.read_text(encoding="utf-8")) if hmm_manifest_path.exists() else {"status": "missing"}

    # Check if P1/P2 final contig files exist
    p1_final = DATA_DIR / "p1_contigs.fa"
    p2_final = DATA_DIR / "p2_insert_contigs.fa"
    p1_cited = DATA_DIR / "p1_cited_contigs.fa"
    p2_seed = DATA_DIR / "p2_seed_contigs.fa"

    m = ena_data["manatee_springs_comparison"]
    cache_bytes = dir_size_bytes(cache_dir)

    combined = {
        "audit_pillar": "p3_stats_complementarity_validation",
        "conjecture": "Conjecture #29: Viral tRNAs with two anticodon-like loops may read 8-16 nucleotides as a single codon",
        "status": "part_a_complete_part_b_ready_for_contigs",
        "disk_usage": {
            "pillar_cache_bytes": cache_bytes,
            "pillar_cache_mb": round(cache_bytes / (1024 * 1024), 3),
            "budget_mb": 100.0,
            "within_budget": cache_bytes < 100 * 1024 * 1024,
        },
        "statistical_audit": stats_data,
        "manatee_springs_duplicate_study_audit": {
            "prjna666620_title": "Manatee Springs Temporal Raw sequence reads",
            "prjna666620_first_public": "2020-12-09",
            "prjna540674_title": "Survey of Florida's First Magnitude Springs",
            "prjna540674_first_public": "2019-05-10",
            "prjna666620_n_runs": m["prjna666620_n_runs"],
            "prjna540674_n_runs": m["prjna540674_n_runs"],
            "exact_fastq_md5_matches": len(m["exact_fastq_md5_matches"]),
            "exact_read_and_base_count_matches": m["exact_read_and_base_count_matches"],
            "exact_duplicate_mapping": [
                {
                    "prjna666620_run": "SRR12852567",
                    "prjna666620_title": "SP_M3_Replicate1_Metagenome",
                    "prjna666620_date": "2020-05",
                    "prjna666620_instrument": "Illumina NovaSeq 6000",
                    "prjna540674_run": "SRR8996931",
                    "prjna540674_title": "M3_DNA",
                    "prjna540674_date": "2017-05",
                    "prjna540674_instrument": "NextSeq 500",
                    "read_count": 42481767,
                    "base_count": 12829493634,
                    "mean_bases_per_spot": 302.0,
                },
                {
                    "prjna666620_run": "SRR12852569",
                    "prjna666620_title": "SP_M2_Replicate1_Metagenome",
                    "prjna666620_date": "2020-05",
                    "prjna666620_instrument": "Illumina NovaSeq 6000",
                    "prjna540674_run": "SRR8996937",
                    "prjna540674_title": "M2_DNA",
                    "prjna540674_date": "2017-05",
                    "prjna540674_instrument": "NextSeq 500",
                    "read_count": 47428038,
                    "base_count": 14323267476,
                    "mean_bases_per_spot": 302.0,
                },
                {
                    "prjna666620_run": "SRR12852570",
                    "prjna666620_title": "SP_M1_Replicate1_Metagenome",
                    "prjna666620_date": "2020-05",
                    "prjna666620_instrument": "Illumina NovaSeq 6000",
                    "prjna540674_run": "SRR8996938",
                    "prjna540674_title": "M1_DNA",
                    "prjna540674_date": "2017-05",
                    "prjna540674_instrument": "NextSeq 500",
                    "read_count": 33590807,
                    "base_count": 10144423714,
                    "mean_bases_per_spot": 302.0,
                },
            ],
            "named_manatee_runs_are_exact_duplicates": False,
            "named_manatee_runs_single_spring_coords": "29.5, -82.98 (Manatee Springs, FL)",
            "total_probable_duplicate_pairs_flagged": len(m["probable_duplicate_pairs"]),
            "interpretation": (
                "Anthropic correctly flags 'likely duplicates in PRJNA540674'. ENA proves 3 runs in "
                "PRJNA666620 (SRR12852567/69/70, labeled SP_M3/M2/M1, collection_date 2020-05, "
                "instrument 'Illumina NovaSeq 6000', first_public 2021-07-04) share EXACT identical "
                "read_count AND base_count (2x151 = 302.000 bp/spot) with PRJNA540674 runs "
                "SRR8996931/37/38 (M3_DNA/M2_DNA/M1_DNA, collection_date 2017-05, 'NextSeq 500', "
                "first_public 2019-05-10) — proving duplicate submission with overwritten metadata "
                "(date and instrument label!). Note none of the 5 named Manatee Springs runs "
                "(SRR12852557/60/72/74/75) nor SRR12852579 is one of those 3 exact duplicates, though "
                "all 6 originate from the single Manatee Springs site (29.5, -82.98), concentrating "
                "38/45 (84.4%) of 9-nt sites in one spring. Note fastq_md5 differs between the pairs, "
                "consistent with re-export/re-compression or header rewriting upon re-submission."
            ),
            "full_comparison_file": "data/p3_ena_prjna_comparison.json",
        },
        "prjna1475440_riverbank_runs_summary": {
            "total_public_runs": len(ena_data["prjna1475440_riverbank_runs"]),
            "run_range": "SRR39021940-SRR39021960",
            "library_strategy_all": sorted({r["library_strategy"] for r in ena_data["prjna1475440_riverbank_runs"]}),
            "library_source_all": sorted({r["library_source"] for r in ena_data["prjna1475440_riverbank_runs"]}),
            "note": "Conjecture #29 scanned 10 of 21 public runs (SRR39021947-56) and found the 15-nt insert in 7 (47, 49-53, 56); 11 other runs in PRJNA1475440 (40-46, 57-60) are public and available as out-of-sample checks.",
        },
        "named_run_metadata_verification": {
            "n_checked": len(ena_data["named_runs_ena_verification"]),
            "n_found_in_ena": sum(1 for r in ena_data["named_runs_ena_verification"] if r["found_in_ena"]),
            "verified_notes": [
                "SRR39021949 (PRJNA1475440) and SRR29948366 (PRJNA1137933) are both filed as RNA-Seq / METAGENOMIC, matching #29's disclosure.",
                "ERR17500359 (PRJEB112502) is filed as WGA / GENOMIC / Desulfamplus sp., matching #29's disclosure.",
                "ERR17627338 (PRJEB114667, MFD15119) is OXFORD_NANOPORE / WGS / METAGENOMIC, matching #29's disclosure.",
                "ERR3281027 (PRJEB32173) is filed as WGS / GENOMIC / bacterium (groundwater), not METAGENOMIC.",
            ],
        },
        "logan_s3_availability": {
            "n_named_runs_checked": len(s3_rows),
            "n_contigs_available": len(contigs_avail),
            "n_unitigs_only": len(unitigs_only),
            "unitigs_only_runs": [r["run"] for r in unitigs_only],
            "n_missing": len(missing),
            "total_contigs_gb": total_contigs_gb,
            "total_unitigs_gb": total_unitigs_gb,
            "largest_run_err17627338": {
                "contigs_mb": next((float(r["contigs_mb"]) for r in s3_rows if r["run"] == "ERR17627338" and r["contigs_mb"]), None),
                "unitigs_mb": next((float(r["unitigs_mb"]) for r in s3_rows if r["run"] == "ERR17627338" and r["unitigs_mb"]), None),
            },
            "smallest_run_err17500359": {
                "contigs_mb": next((float(r["contigs_mb"]) for r in s3_rows if r["run"] == "ERR17500359" and r["contigs_mb"]), None),
                "unitigs_mb": next((float(r["unitigs_mb"]) for r in s3_rows if r["run"] == "ERR17500359" and r["unitigs_mb"]), None),
            },
            "tsv_file": "data/p3_s3_availability.tsv",
        },
        "followup2_and_phylogeny_readiness": {
            "script": "scripts/audit_p3_followup2_and_phylogeny.py",
            "hmm_manifest_summary": {
                "n_requested": hmm_manifest.get("n_requested"),
                "n_ok": hmm_manifest.get("n_ok"),
                "n_err": hmm_manifest.get("n_err"),
                "total_mb": hmm_manifest.get("total_mb"),
                "combined_hmm_path": hmm_manifest.get("combined_hmm_path"),
            },
            "p1_contigs_fa_exists": p1_final.exists(),
            "p2_insert_contigs_fa_exists": p2_final.exists(),
            "p1_cited_contigs_fa_exists": p1_cited.exists(),
            "p2_seed_contigs_fa_exists": p2_seed.exists(),
        },
    }

    out_path = RESULTS_DIR / "p3_stats_complementarity_validation.json"
    out_path.write_text(json.dumps(combined, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes); cache={combined['disk_usage']['pillar_cache_mb']} MB")


if __name__ == "__main__":
    main()
