#!/usr/bin/env python3
"""Pillar 2 Step 1: Complete ENA/NCBI metadata audit for Conjecture #29.

Audits all cited BioProjects, studies, and runs, verifies library prep/source/
strategy/platform/size/descriptions, checks Anthropic's disclosures, and
searches those BioProjects and related freshwater terms for genuine RNA-seq /
metatranscriptome runs.
"""
from __future__ import annotations

import csv
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

THROTTLE_S = 0.45
_LAST_CALL = 0.0

ENA_FIELDS = ",".join([
    "run_accession",
    "study_accession",
    "secondary_study_accession",
    "sample_accession",
    "experiment_accession",
    "library_name",
    "library_strategy",
    "library_source",
    "library_selection",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "read_count",
    "base_count",
    "nominal_length",
    "fastq_bytes",
    "fastq_ftp",
    "submitted_bytes",
    "first_public",
    "collection_date",
    "country",
    "lat",
    "lon",
    "sample_title",
    "study_title",
    "experiment_title",
    "description",
    "scientific_name",
    "tax_id",
])

CITED_STUDIES = [
    "PRJNA666620",
    "PRJNA540674",
    "PRJNA1316352",
    "ERP114820",
    "PRJNA1475440",
]

MANATEE_RUNS = [
    "SRR12852557",
    "SRR12852560",
    "SRR12852572",
    "SRR12852574",
    "SRR12852575",
]

GENE_INSERT_RUNS = [
    "SRR35384741",
    "ERR3281027",
    "SRR16110263",
    "SRR39021949",
    "SRR29948366",
    "ERR17500359",
    "ERR17627338",
]

EXTRA_CITED_RUNS = [
    "SRR39021947",
    "SRR39021948",
    "SRR39021950",
    "SRR39021951",
    "SRR39021952",
    "SRR39021953",
    "SRR39021954",
    "SRR39021955",
    "SRR39021956",
    "SRR34066007",
    "SRR34066069",
]

EIGHT_NT_RUNS = [
    "ERR3281021",
    "ERR3281027",
    "ERR3281029",
    "SRR12852574",
    "SRR12852579",
    "SRR10520207",
    "SRR15927530",
    "SRR12852560",
    "SRR23882320",
    "SRR35363256",
    "SRR35384393",
    "SRR22387764",
    "SRR35384459",
    "SRR35384740",
    "SRR35384741",
    "SRR7616076",
    "SRR7616090",
    "SRR7617176",
    "SRR7617220",
    "SRR8535442",
]


def http_get(url: str, timeout: int = 45) -> str:
    global _LAST_CALL
    dt = time.monotonic() - _LAST_CALL
    if dt < THROTTLE_S:
        time.sleep(THROTTLE_S - dt)
    req = urllib.request.Request(url, headers={"User-Agent": "c29-audit-p2/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    finally:
        _LAST_CALL = time.monotonic()


def ena_filereport(accession: str) -> list[dict[str, str]]:
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        + urllib.parse.urlencode({
            "accession": accession,
            "result": "read_run",
            "fields": ENA_FIELDS,
            "format": "tsv",
            "limit": "0",
        })
    )
    txt = http_get(url)
    if not txt.strip():
        return []
    reader = csv.DictReader(io.StringIO(txt), delimiter="\t")
    return [dict(r) for r in reader if r.get("run_accession")]


def ena_search(query: str, limit: int = 50) -> list[dict[str, str]]:
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/search?"
        + urllib.parse.urlencode({
            "result": "read_run",
            "query": query,
            "fields": ENA_FIELDS,
            "format": "tsv",
            "limit": str(limit),
        })
    )
    txt = http_get(url)
    if not txt.strip():
        return []
    reader = csv.DictReader(io.StringIO(txt), delimiter="\t")
    return [dict(r) for r in reader if r.get("run_accession")]


def ncbi_sra_summary(accessions: list[str]) -> dict[str, dict[str, Any]]:
    """Fetch NCBI SRA esummary XML/JSON metadata (experiment XML snippet)."""
    out: dict[str, dict[str, Any]] = {}
    for acc in accessions:
        search_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
            + urllib.parse.urlencode({"db": "sra", "term": f"{acc}[ACCN]", "retmode": "json"})
        )
        try:
            sj = json.loads(http_get(search_url))
            ids = sj.get("esearchresult", {}).get("idlist", [])
            if not ids:
                out[acc] = {"error": "no_sra_uid"}
                continue
            fetch_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
                + urllib.parse.urlencode({"db": "sra", "id": ids[0], "retmode": "xml"})
            )
            xml_txt = http_get(fetch_url)
            # Extract key fields without heavy deps
            import xml.etree.ElementTree as ET
            root = ET.fromstring(xml_txt)
            info: dict[str, Any] = {"sra_uid": ids[0]}
            for tag in [
                "STUDY_TITLE",
                "STUDY_ABSTRACT",
                "DESIGN_DESCRIPTION",
                "LIBRARY_NAME",
                "LIBRARY_STRATEGY",
                "LIBRARY_SOURCE",
                "LIBRARY_SELECTION",
                "LIBRARY_CONSTRUCTION_PROTOCOL",
                "TITLE",
                "SCIENTIFIC_NAME",
            ]:
                el = root.find(f".//{tag}")
                if el is not None and el.text:
                    info[tag.lower()] = " ".join(el.text.split())
            bioproj = root.find(".//EXTERNAL_ID[@namespace='BioProject']")
            if bioproj is not None and bioproj.text:
                info["bioproject"] = bioproj.text.strip()
            sample_attrs = {}
            for sa in root.findall(".//SAMPLE_ATTRIBUTE"):
                t = sa.findtext("TAG")
                v = sa.findtext("VALUE")
                if t and v:
                    sample_attrs[t.strip()] = v.strip()
            info["sample_attributes"] = sample_attrs
            # Read length stats from RUN Statistics if present
            run_el = root.find(f".//RUN[@accession='{acc}']")
            if run_el is not None:
                info["total_spots"] = run_el.attrib.get("total_spots")
                info["total_bases"] = run_el.attrib.get("total_bases")
                info["size_bytes"] = run_el.attrib.get("size")
                stats = []
                for rd in run_el.findall(".//Read"):
                    stats.append(dict(rd.attrib))
                info["read_stats"] = stats
            out[acc] = info
        except Exception as e:
            out[acc] = {"error": str(e)}
    return out


def parse_fastq_bytes(val: str) -> int:
    if not val:
        return 0
    total = 0
    for part in val.split(";"):
        part = part.strip()
        if part.isdigit():
            total += int(part)
    return total


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    all_cited_runs = sorted(set(MANATEE_RUNS + GENE_INSERT_RUNS + EXTRA_CITED_RUNS + EIGHT_NT_RUNS))

    print(f"Querying ENA filereport for {len(all_cited_runs)} unique cited runs...")
    runs_meta: dict[str, dict[str, Any]] = {}
    for acc in all_cited_runs:
        rows = ena_filereport(acc)
        if rows:
            row = rows[0]
            rc = int(row["read_count"]) if row.get("read_count", "").isdigit() else 0
            bc = int(row["base_count"]) if row.get("base_count", "").isdigit() else 0
            fb = parse_fastq_bytes(row.get("fastq_bytes", ""))
            sb = parse_fastq_bytes(row.get("submitted_bytes", ""))
            row["avg_read_len_calc"] = round(bc / rc, 1) if rc > 0 else 0.0
            row["fastq_bytes_total"] = fb
            row["fastq_mb_total"] = round(fb / (1024 * 1024), 2)
            row["submitted_mb_total"] = round(sb / (1024 * 1024), 2)
            runs_meta[acc] = row
        else:
            runs_meta[acc] = {"run_accession": acc, "error": "not_found_in_ena"}

    # Discover all studies linked to cited runs
    discovered_studies = sorted(
        set(CITED_STUDIES)
        | {
            r.get("study_accession", "")
            for r in runs_meta.values()
            if r.get("study_accession")
        }
        | {
            r.get("secondary_study_accession", "")
            for r in runs_meta.values()
            if r.get("secondary_study_accession")
        }
    )
    print(f"Discovered {len(discovered_studies)} unique studies: {discovered_studies}")

    studies_runs: dict[str, list[dict[str, Any]]] = {}
    study_rna_runs: dict[str, list[dict[str, str]]] = {}
    for st in CITED_STUDIES + sorted(
        s for s in discovered_studies
        if s not in CITED_STUDIES and s.startswith(("PRJ", "ERP", "SRP", "DRP"))
    ):
        try:
            rows = ena_filereport(st)
        except Exception as e:
            print(f"  Study {st} error: {e}")
            rows = []
        if not rows:
            continue
        # Deduplicate by study_accession canonical
        key = st
        summary_rows = []
        rna_rows = []
        for r in rows:
            rc = int(r["read_count"]) if r.get("read_count", "").isdigit() else 0
            bc = int(r["base_count"]) if r.get("base_count", "").isdigit() else 0
            fb = parse_fastq_bytes(r.get("fastq_bytes", ""))
            sr = {
                "run_accession": r["run_accession"],
                "study_accession": r.get("study_accession", ""),
                "library_strategy": r.get("library_strategy", ""),
                "library_source": r.get("library_source", ""),
                "library_selection": r.get("library_selection", ""),
                "library_layout": r.get("library_layout", ""),
                "instrument_platform": r.get("instrument_platform", ""),
                "instrument_model": r.get("instrument_model", ""),
                "read_count": rc,
                "base_count": bc,
                "fastq_mb_total": round(fb / (1024 * 1024), 2),
                "sample_title": r.get("sample_title", ""),
                "library_name": r.get("library_name", ""),
                "description": r.get("description", ""),
            }
            summary_rows.append(sr)
            if (
                "RNA" in sr["library_strategy"].upper()
                or "TRANSCRIPT" in sr["library_source"].upper()
                or "RNA" in sr["sample_title"].upper()
                or "RNA" in sr["library_name"].upper()
                or "CDNA" in sr["library_selection"].upper()
            ):
                rna_rows.append(sr)
        studies_runs[key] = summary_rows
        if rna_rows:
            study_rna_runs[key] = rna_rows
        print(f"  Study {st}: {len(summary_rows)} runs, {len(rna_rows)} RNA-flagged")

    # Fetch detailed NCBI SRA XML for key disclosure/focal runs (to catch DESIGN_DESCRIPTION & LIBRARY_CONSTRUCTION_PROTOCOL)
    focal_ncbi = sorted(set(
        GENE_INSERT_RUNS
        + ["SRR39021947", "SRR39021950", "SRR39021951", "SRR39021952", "SRR39021953", "SRR39021956"]
        + MANATEE_RUNS
        + ["SRR34066007", "SRR34066069"]
    ))
    print(f"Fetching NCBI SRA XML metadata for {len(focal_ncbi)} focal runs...")
    ncbi_details = ncbi_sra_summary(focal_ncbi)

    # Search ENA for any freshwater RNA / metatranscriptome runs mentioning Manatee Springs / Lake Matano / riverbank filtration
    rna_searches = {}
    for label, q in [
        ("manatee_springs_rna", '(study_title="*Manatee*" OR sample_title="*Manatee*" OR description="*Manatee*") AND (library_source="METATRANSCRIPTOMIC" OR library_source="TRANSCRIPTOMIC" OR library_strategy="RNA-Seq")'),
        ("lake_matano_rna", '(study_title="*Matano*" OR sample_title="*Matano*" OR description="*Matano*") AND (library_source="METATRANSCRIPTOMIC" OR library_source="TRANSCRIPTOMIC" OR library_strategy="RNA-Seq")'),
        ("riverbank_filtration_rna", '(study_title="*riverbank*" OR description="*riverbank*") AND (library_source="METATRANSCRIPTOMIC" OR library_source="TRANSCRIPTOMIC" OR library_strategy="RNA-Seq")'),
        ("jiangxi_viral_rna", '(study_title="*Jiangxi*" OR sample_title="*Jiangxi*") AND (library_source="METATRANSCRIPTOMIC" OR library_source="TRANSCRIPTOMIC" OR library_strategy="RNA-Seq") AND (study_title="*vir*" OR study_title="*archae*" OR study_title="*pond*" OR study_title="*lake*" OR study_title="*spring*" OR study_title="*freshwater*")'),
    ]:
        try:
            hits = ena_search(q, limit=25)
            rna_searches[label] = [
                {
                    "run_accession": h["run_accession"],
                    "study_accession": h.get("study_accession", ""),
                    "library_strategy": h.get("library_strategy", ""),
                    "library_source": h.get("library_source", ""),
                    "instrument_model": h.get("instrument_model", ""),
                    "read_count": h.get("read_count", ""),
                    "base_count": h.get("base_count", ""),
                    "fastq_mb_total": round(parse_fastq_bytes(h.get("fastq_bytes", "")) / (1024 * 1024), 2),
                    "study_title": h.get("study_title", ""),
                    "sample_title": h.get("sample_title", ""),
                }
                for h in hits
            ]
            print(f"  RNA search {label}: {len(hits)} hits")
        except Exception as e:
            rna_searches[label] = [{"error": str(e)}]
            print(f"  RNA search {label} error: {e}")

    # Check Logan S3 availability header (no download) note: done separately via aws s3 ls if needed
    # Save compact TSV + JSON under data/p2_*
    out_tsv = DATA_DIR / "p2_ena_metadata.tsv"
    tsv_cols = [
        "run_accession", "study_accession", "secondary_study_accession",
        "library_strategy", "library_source", "library_selection", "library_layout",
        "instrument_platform", "instrument_model", "read_count", "base_count",
        "avg_read_len_calc", "fastq_mb_total", "submitted_mb_total",
        "collection_date", "country", "first_public", "scientific_name",
        "library_name", "sample_title", "study_title", "description",
    ]
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for acc in all_cited_runs:
            w.writerow(runs_meta[acc])

    # Identify exact disclosure checks
    disclosures = {
        "SRR39021949": {
            "ena_strategy": runs_meta.get("SRR39021949", {}).get("library_strategy"),
            "ena_source": runs_meta.get("SRR39021949", {}).get("library_source"),
            "ena_selection": runs_meta.get("SRR39021949", {}).get("library_selection"),
            "ncbi_design_description": ncbi_details.get("SRR39021949", {}).get("design_description"),
            "ncbi_construction_protocol": ncbi_details.get("SRR39021949", {}).get("library_construction_protocol"),
            "ncbi_study_abstract": ncbi_details.get("SRR39021949", {}).get("study_abstract"),
        },
        "SRR29948366": {
            "ena_strategy": runs_meta.get("SRR29948366", {}).get("library_strategy"),
            "ena_source": runs_meta.get("SRR29948366", {}).get("library_source"),
            "ena_selection": runs_meta.get("SRR29948366", {}).get("library_selection"),
            "ncbi_design_description": ncbi_details.get("SRR29948366", {}).get("design_description"),
            "ncbi_construction_protocol": ncbi_details.get("SRR29948366", {}).get("library_construction_protocol"),
            "ncbi_study_abstract": ncbi_details.get("SRR29948366", {}).get("study_abstract"),
        },
        "ERR17500359": {
            "ena_strategy": runs_meta.get("ERR17500359", {}).get("library_strategy"),
            "ena_source": runs_meta.get("ERR17500359", {}).get("library_source"),
            "ena_selection": runs_meta.get("ERR17500359", {}).get("library_selection"),
            "ena_scientific_name": runs_meta.get("ERR17500359", {}).get("scientific_name"),
            "ena_study_title": runs_meta.get("ERR17500359", {}).get("study_title"),
            "ena_sample_title": runs_meta.get("ERR17500359", {}).get("sample_title"),
            "ncbi_design_description": ncbi_details.get("ERR17500359", {}).get("design_description"),
            "ncbi_construction_protocol": ncbi_details.get("ERR17500359", {}).get("library_construction_protocol"),
        },
    }

    # Check strategy/source/selection counts across all 20 8-nt runs & all cited runs
    def count_field(accs: list[str], field: str) -> dict[str, int]:
        c: dict[str, int] = {}
        for a in accs:
            v = str(runs_meta.get(a, {}).get(field, "MISSING") or "EMPTY")
            c[v] = c.get(v, 0) + 1
        return dict(sorted(c.items(), key=lambda kv: (-kv[1], kv[0])))

    out_json = DATA_DIR / "p2_ena_metadata.json"
    payload = {
        "cited_run_count": len(all_cited_runs),
        "cited_studies": CITED_STUDIES,
        "discovered_studies": discovered_studies,
        "disclosures_verification": disclosures,
        "eight_nt_runs_summary": {
            "n_runs": len(EIGHT_NT_RUNS),
            "library_strategy": count_field(EIGHT_NT_RUNS, "library_strategy"),
            "library_source": count_field(EIGHT_NT_RUNS, "library_source"),
            "library_selection": count_field(EIGHT_NT_RUNS, "library_selection"),
            "instrument_platform": count_field(EIGHT_NT_RUNS, "instrument_platform"),
        },
        "all_cited_runs_summary": {
            "library_strategy": count_field(all_cited_runs, "library_strategy"),
            "library_source": count_field(all_cited_runs, "library_source"),
            "library_selection": count_field(all_cited_runs, "library_selection"),
            "instrument_platform": count_field(all_cited_runs, "instrument_platform"),
        },
        "runs": runs_meta,
        "ncbi_sra_details": ncbi_details,
        "study_run_counts": {k: len(v) for k, v in studies_runs.items()},
        "study_rna_flagged_runs": study_rna_runs,
        "external_rna_searches": rna_searches,
    }
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, allow_nan=False)
    # Also save full study tables in cache only if small
    cache_studies = cache / "p2_studies_runs.json"
    with cache_studies.open("w", encoding="utf-8") as fh:
        json.dump(studies_runs, fh, indent=2, allow_nan=False)
    print(f"Wrote {out_tsv} ({out_tsv.stat().st_size} B), {out_json} ({out_json.stat().st_size} B), {cache_studies} ({cache_studies.stat().st_size} B)")


if __name__ == "__main__":
    main()
