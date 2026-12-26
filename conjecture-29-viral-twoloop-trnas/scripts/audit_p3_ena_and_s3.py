#!/usr/bin/env python3
"""Pillar 3 (part B): ENA/SRA duplicate-study audit & Logan S3 existence check.

1. Queries ENA Portal API (+ NCBI BioSample XML where useful) for ALL runs in:
   - PRJNA666620 (SRP286307) — Manatee Springs
   - PRJNA540674 (SRP194404) — Manatee Springs (suspected duplicates)
   Compares sample titles, BioSamples, coordinates, collection dates, read/base
   counts, instrument models, library metadata, and MD5 hashes to identify exact
   and probable duplicate runs.
2. Fetches ENA metadata for every other named SRA run on Conjecture #29 (including
   PRJNA1475440 to recover the 3 unnamed riverbank-filtration runs if public) to
   verify Anthropic's library/source annotations.
3. Runs `aws s3 ls --no-sign-request` (ZERO downloads!) against s3://logan-pub/
   for every named SRA run on Conjecture #29 to document exact public availability
   and `.contigs.fa.zst` / `.unitigs.fa.zst` sizes.

Writes:
  data/p3_ena_prjna_comparison.json
  data/p3_s3_availability.tsv
"""
from __future__ import annotations

import csv
import json
import subprocess
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from _paths import DATA_DIR, pillar_cache

ENA_FIELDS = ",".join([
    "run_accession",
    "experiment_accession",
    "sample_accession",
    "secondary_sample_accession",
    "study_accession",
    "secondary_study_accession",
    "study_title",
    "sample_title",
    "sample_alias",
    "experiment_title",
    "scientific_name",
    "tax_id",
    "library_strategy",
    "library_source",
    "library_selection",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "read_count",
    "base_count",
    "collection_date",
    "lat",
    "lon",
    "location",
    "country",
    "center_name",
    "first_public",
    "fastq_md5",
    "submitted_md5",
    "description",
    "sra_bytes",
    "fastq_bytes",
])

MANATEE_NAMED = ["SRR12852557", "SRR12852560", "SRR12852572", "SRR12852574", "SRR12852575"]
GENE_AND_INSERT_RUNS = [
    "SRR35384741", "ERR3281027", "SRR16110263", "SRR39021949",
    "SRR29948366", "ERR17500359", "ERR17627338",
]
RIVERBANK_RUNS = [f"SRR390219{n}" for n in range(47, 57)]  # 47..56 (10 runs)
CREEK_RUNS = ["SRR34066007", "SRR34066069"]
EIGHT_NT_RUNS = [
    "ERR3281021", "ERR3281027", "ERR3281029", "SRR12852574", "SRR12852579",
    "SRR10520207", "SRR15927530", "SRR12852560", "SRR23882320", "SRR35363256",
    "SRR35384393", "SRR22387764", "SRR35384459", "SRR35384740", "SRR35384741",
    "SRR7616076", "SRR7616090", "SRR7617176", "SRR7617220", "SRR8535442",
]


def http_get(url: str, timeout: int = 45) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "claude-conjectures-audit/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def ena_query_study(study_acc: str) -> list[dict[str, Any]]:
    params = urllib.parse.urlencode({
        "result": "read_run",
        "query": f'study_accession="{study_acc}"',
        "fields": ENA_FIELDS,
        "format": "json",
        "limit": "0",
    })
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    raw = http_get(url)
    time.sleep(0.45)
    if not raw.strip():
        return []
    return json.loads(raw.decode("utf-8"))


def ena_query_runs(runs: list[str]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    chunk_size = 25
    for i in range(0, len(runs), chunk_size):
        chunk = runs[i : i + chunk_size]
        q = " OR ".join(f'run_accession="{r}"' for r in chunk)
        params = urllib.parse.urlencode({
            "result": "read_run",
            "query": q,
            "fields": ENA_FIELDS,
            "format": "json",
            "limit": "0",
        })
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        raw = http_get(url)
        time.sleep(0.45)
        if raw.strip():
            out.extend(json.loads(raw.decode("utf-8")))
    return out


def fetch_ncbi_biosample_attrs(biosamples: list[str]) -> dict[str, dict[str, str]]:
    """Fetch BioSample XML attributes in small batches (throttled >=0.45s)."""
    attrs: dict[str, dict[str, str]] = {}
    uniq = sorted({b for b in biosamples if b})
    for i in range(0, len(uniq), 40):
        batch = uniq[i : i + 40]
        params = urllib.parse.urlencode({
            "db": "biosample",
            "id": ",".join(batch),
            "retmode": "xml",
        })
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"
        try:
            raw = http_get(url, timeout=45)
            time.sleep(0.45)
            root = ET.fromstring(raw)
            for bs in root.findall(".//BioSample"):
                acc = bs.attrib.get("accession", "")
                info: dict[str, str] = {}
                title_el = bs.find(".//Description/Title")
                if title_el is not None and title_el.text:
                    info["ncbi_title"] = title_el.text.strip()
                for attr in bs.findall(".//Attributes/Attribute"):
                    name = attr.attrib.get("harmonized_name") or attr.attrib.get("attribute_name") or ""
                    if name and attr.text:
                        info[name] = attr.text.strip()
                if acc:
                    attrs[acc] = info
        except Exception as exc:
            attrs[f"_batch_err_{i}"] = {"error": str(exc)}
            time.sleep(0.6)
    return attrs


def safe_int(v: Any) -> int | None:
    try:
        if v is None or v == "":
            return None
        return int(v)
    except Exception:
        return None


def compare_studies(runs_a: list[dict[str, Any]], runs_b: list[dict[str, Any]], bs_attrs: dict[str, dict[str, str]]) -> dict[str, Any]:
    """Identify exact and probable duplicate runs between PRJNA666620 and PRJNA540674."""
    def enrich(r: dict[str, Any]) -> dict[str, Any]:
        bs = r.get("sample_accession", "")
        ba = bs_attrs.get(bs, {})
        rc = safe_int(r.get("read_count"))
        bc = safe_int(r.get("base_count"))
        return {
            "run": r.get("run_accession"),
            "study": r.get("study_accession"),
            "biosample": bs,
            "srs": r.get("secondary_sample_accession"),
            "sample_title": r.get("sample_title") or ba.get("ncbi_title", ""),
            "sample_alias": r.get("sample_alias", ""),
            "experiment_title": r.get("experiment_title", ""),
            "collection_date": r.get("collection_date") or ba.get("collection_date", ""),
            "lat": r.get("lat") or ba.get("lat_lon", ""),
            "lon": r.get("lon", ""),
            "depth": ba.get("depth", ""),
            "geo_loc_name": ba.get("geo_loc_name") or r.get("country", ""),
            "instrument_model": r.get("instrument_model", ""),
            "library_strategy": r.get("library_strategy", ""),
            "library_source": r.get("library_source", ""),
            "library_layout": r.get("library_layout", ""),
            "read_count": rc,
            "base_count": bc,
            "first_public": r.get("first_public", ""),
            "fastq_md5": r.get("fastq_md5", ""),
            "submitted_md5": r.get("submitted_md5", ""),
            "sra_bytes": safe_int(r.get("sra_bytes")),
        }

    ea = [enrich(r) for r in sorted(runs_a, key=lambda x: x.get("run_accession", ""))]
    eb = [enrich(r) for r in sorted(runs_b, key=lambda x: x.get("run_accession", ""))]

    exact_md5 = []
    exact_counts = []
    near_matches = []
    for a in ea:
        a_md5 = set(m for m in (a["fastq_md5"] or "").split(";") if m)
        a_smd5 = set(m for m in (a["submitted_md5"] or "").split(";") if m)
        for b in eb:
            b_md5 = set(m for m in (b["fastq_md5"] or "").split(";") if m)
            b_smd5 = set(m for m in (b["submitted_md5"] or "").split(";") if m)
            reasons = []
            if a_md5 and b_md5 and (a_md5 & b_md5):
                exact_md5.append({"a": a["run"], "b": b["run"], "shared_fastq_md5": sorted(a_md5 & b_md5)})
                reasons.append("shared_fastq_md5")
            if a_smd5 and b_smd5 and (a_smd5 & b_smd5):
                reasons.append("shared_submitted_md5")
            if a["read_count"] and b["read_count"] and a["read_count"] == b["read_count"] and a["base_count"] == b["base_count"]:
                exact_counts.append({"a": a["run"], "b": b["run"], "read_count": a["read_count"], "base_count": a["base_count"]})
                reasons.append("exact_read_and_base_count")
            # Check relative count closeness (within 1% and within 5%) and date/title
            rc_rel = None
            bc_rel = None
            if a["read_count"] and b["read_count"]:
                rc_rel = abs(a["read_count"] - b["read_count"]) / max(a["read_count"], b["read_count"])
            if a["base_count"] and b["base_count"]:
                bc_rel = abs(a["base_count"] - b["base_count"]) / max(a["base_count"], b["base_count"])
            if rc_rel is not None and rc_rel <= 0.05:
                reasons.append(f"read_count_within_{rc_rel*100:.2f}pct")
            if bc_rel is not None and bc_rel <= 0.05:
                reasons.append(f"base_count_within_{bc_rel*100:.2f}pct")
            if a["collection_date"] and b["collection_date"] and a["collection_date"] == b["collection_date"]:
                reasons.append(f"same_collection_date:{a['collection_date']}")
            if a["lat"] and b["lat"] and a["lat"] == b["lat"] and a["lon"] == b["lon"]:
                reasons.append("same_lat_lon")
            if a["biosample"] and b["biosample"] and a["biosample"] == b["biosample"]:
                reasons.append("same_biosample")
            if reasons and (
                "shared_fastq_md5" in reasons
                or "shared_submitted_md5" in reasons
                or "exact_read_and_base_count" in reasons
                or "same_biosample" in reasons
                or (rc_rel is not None and rc_rel <= 0.02 and bc_rel is not None and bc_rel <= 0.05)
                or (a["collection_date"] and b["collection_date"] and a["collection_date"] == b["collection_date"] and a["lat"] == b["lat"])
            ):
                near_matches.append({
                    "prjna666620_run": a["run"],
                    "prjna540674_run": b["run"],
                    "a_title": a["sample_title"],
                    "b_title": b["sample_title"],
                    "a_date": a["collection_date"],
                    "b_date": b["collection_date"],
                    "a_reads": a["read_count"],
                    "b_reads": b["read_count"],
                    "a_bases": a["base_count"],
                    "b_bases": b["base_count"],
                    "a_instrument": a["instrument_model"],
                    "b_instrument": b["instrument_model"],
                    "rc_rel_diff": round(rc_rel, 6) if rc_rel is not None else None,
                    "bc_rel_diff": round(bc_rel, 6) if bc_rel is not None else None,
                    "reasons": reasons,
                })

    # Also compute closest read-count match for each PRJNA666620 run
    best_by_readcount = []
    for a in ea:
        if not a["read_count"] or not eb:
            continue
        ranked = sorted(
            [b for b in eb if b["read_count"]],
            key=lambda b: abs(b["read_count"] - a["read_count"]) / max(a["read_count"], b["read_count"]),
        )
        if ranked:
            top = ranked[0]
            rc_rel = abs(top["read_count"] - a["read_count"]) / max(a["read_count"], top["read_count"])
            bc_rel = (
                abs(top["base_count"] - a["base_count"]) / max(a["base_count"], top["base_count"])
                if a["base_count"] and top["base_count"]
                else None
            )
            best_by_readcount.append({
                "prjna666620_run": a["run"],
                "a_title": a["sample_title"],
                "a_date": a["collection_date"],
                "a_reads": a["read_count"],
                "a_bases": a["base_count"],
                "closest_prjna540674_run": top["run"],
                "b_title": top["sample_title"],
                "b_date": top["collection_date"],
                "b_reads": top["read_count"],
                "b_bases": top["base_count"],
                "rc_rel_diff": round(rc_rel, 6),
                "bc_rel_diff": round(bc_rel, 6) if bc_rel is not None else None,
                "same_instrument": a["instrument_model"] == top["instrument_model"],
                "same_biosample": a["biosample"] == top["biosample"],
            })

    return {
        "prjna666620_n_runs": len(ea),
        "prjna540674_n_runs": len(eb),
        "prjna666620_runs": ea,
        "prjna540674_runs": eb,
        "exact_fastq_md5_matches": exact_md5,
        "exact_read_and_base_count_matches": exact_counts,
        "probable_duplicate_pairs": near_matches,
        "closest_readcount_pairing_per_666620_run": best_by_readcount,
    }


def aws_s3_ls_run(acc: str) -> dict[str, Any]:
    """List s3://logan-pub/u/{acc}/ and s3://logan-pub/c/{acc}/ (ZERO downloads!)."""
    u_prefix = f"s3://logan-pub/u/{acc}/"
    c_prefix = f"s3://logan-pub/c/{acc}/"
    contigs_bytes = None
    unitigs_bytes = None
    contigs_date = ""
    unitigs_date = ""
    contigs_s3_prefix = ""
    rc_u = rc_c = -1
    errs: list[str] = []
    for pfx, tag in ((c_prefix, "c"), (u_prefix, "u")):
        try:
            proc = subprocess.run(
                ["aws", "s3", "ls", "--no-sign-request", pfx],
                capture_output=True,
                text=True,
                timeout=30,
            )
            if tag == "c":
                rc_c = proc.returncode
            else:
                rc_u = proc.returncode
            if proc.stderr.strip():
                errs.append(f"{tag}:{proc.stderr.strip()[:90]}")
            for ln in proc.stdout.splitlines():
                parts = ln.strip().split()
                if len(parts) >= 4:
                    dt, sz_s, name = parts[0], parts[2], parts[3]
                    if name == f"{acc}.contigs.fa.zst":
                        contigs_bytes = int(sz_s)
                        contigs_date = dt
                        contigs_s3_prefix = pfx
                    elif name == f"{acc}.unitigs.fa.zst":
                        unitigs_bytes = int(sz_s)
                        unitigs_date = dt
        except Exception as exc:
            errs.append(f"{tag}:{str(exc)[:90]}")
    return {
        "run": acc,
        "s3_prefix": contigs_s3_prefix or c_prefix,
        "rc": f"c={rc_c},u={rc_u}",
        "contigs_available": contigs_bytes is not None,
        "contigs_bytes": contigs_bytes,
        "contigs_mb": round(contigs_bytes / (1024 * 1024), 2) if contigs_bytes is not None else None,
        "contigs_date": contigs_date,
        "unitigs_available": unitigs_bytes is not None,
        "unitigs_bytes": unitigs_bytes,
        "unitigs_mb": round(unitigs_bytes / (1024 * 1024), 2) if unitigs_bytes is not None else None,
        "unitigs_date": unitigs_date,
        "stderr": "; ".join(errs)[:200],
    }


def main() -> None:
    import sys
    s3_only = "--s3-only" in sys.argv
    _ = pillar_cache("p3_stats_complementarity_validation")

    other_named = sorted(set(MANATEE_NAMED + GENE_AND_INSERT_RUNS + RIVERBANK_RUNS + CREEK_RUNS + EIGHT_NT_RUNS))
    ena_path = DATA_DIR / "p3_ena_prjna_comparison.json"

    if s3_only and ena_path.exists():
        saved = json.loads(ena_path.read_text(encoding="utf-8"))
        other_ena_map = {r["run"]: r for r in saved["named_runs_ena_verification"] if r.get("found_in_ena")}
        print(f"Loaded ENA metadata for {len(other_ena_map)} runs from {ena_path}; running S3-only check...")
    else:
        print("Querying ENA for PRJNA666620, PRJNA540674, PRJNA1475440...")
        runs_666620 = ena_query_study("PRJNA666620")
        runs_540674 = ena_query_study("PRJNA540674")
        runs_1475440 = ena_query_study("PRJNA1475440")
        print(f"  PRJNA666620: {len(runs_666620)} runs | PRJNA540674: {len(runs_540674)} runs | PRJNA1475440: {len(runs_1475440)} runs")

        bs_list = [r.get("sample_accession", "") for r in runs_666620 + runs_540674]
        bs_attrs = fetch_ncbi_biosample_attrs(bs_list) if bs_list else {}
        print(f"  Fetched NCBI BioSample attributes for {len(bs_attrs)} entries")

        comparison = compare_studies(runs_666620, runs_540674, bs_attrs)

        other_ena = ena_query_runs(other_named)
        other_ena_map = {r["run_accession"]: r for r in other_ena}
        missing_from_ena = [r for r in other_named if r not in other_ena_map]
        print(f"  Other named runs found in ENA: {len(other_ena)}/{len(other_named)} (missing: {missing_from_ena})")

        ena_out = {
            "audit_pillar": "p3_stats_complementarity_validation",
            "part": "B_ena_duplicate_and_metadata_audit",
            "manatee_springs_comparison": comparison,
            "prjna1475440_riverbank_runs": [
                {
                    "run": r.get("run_accession"),
                    "sample_title": r.get("sample_title"),
                    "library_strategy": r.get("library_strategy"),
                    "library_source": r.get("library_source"),
                    "instrument_model": r.get("instrument_model"),
                    "read_count": safe_int(r.get("read_count")),
                    "base_count": safe_int(r.get("base_count")),
                    "first_public": r.get("first_public"),
                }
                for r in sorted(runs_1475440, key=lambda x: x.get("run_accession", ""))
            ],
            "named_runs_ena_verification": [
                {
                    "run": r,
                    "found_in_ena": r in other_ena_map,
                    "study": other_ena_map.get(r, {}).get("study_accession"),
                    "study_title": other_ena_map.get(r, {}).get("study_title"),
                    "sample_title": other_ena_map.get(r, {}).get("sample_title"),
                    "scientific_name": other_ena_map.get(r, {}).get("scientific_name"),
                    "library_strategy": other_ena_map.get(r, {}).get("library_strategy"),
                    "library_source": other_ena_map.get(r, {}).get("library_source"),
                    "library_layout": other_ena_map.get(r, {}).get("library_layout"),
                    "instrument_platform": other_ena_map.get(r, {}).get("instrument_platform"),
                    "instrument_model": other_ena_map.get(r, {}).get("instrument_model"),
                    "read_count": safe_int(other_ena_map.get(r, {}).get("read_count")),
                    "base_count": safe_int(other_ena_map.get(r, {}).get("base_count")),
                    "collection_date": other_ena_map.get(r, {}).get("collection_date"),
                    "country": other_ena_map.get(r, {}).get("country"),
                    "first_public": other_ena_map.get(r, {}).get("first_public"),
                }
                for r in other_named
            ],
            "missing_from_ena": missing_from_ena,
        }
        ena_path.write_text(json.dumps(ena_out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote {ena_path} ({ena_path.stat().st_size} bytes)")

    # S3 availability check (zero downloads!) for every named SRA run on #29
    # Tag categories for readability
    def cats_for(acc: str) -> str:
        c = []
        if acc in MANATEE_NAMED:
            c.append("manatee_named")
        if acc in GENE_AND_INSERT_RUNS:
            c.append("gene_and_insert")
        if acc in RIVERBANK_RUNS:
            c.append("riverbank_PRJNA1475440")
        if acc in CREEK_RUNS:
            c.append("creek")
        if acc in EIGHT_NT_RUNS:
            c.append("8nt_insert_list")
        return ";".join(c)

    print(f"Running aws s3 ls --no-sign-request (zero downloads) for {len(other_named)} named runs...")
    s3_rows = []
    for acc in other_named:
        res = aws_s3_ls_run(acc)
        res["categories"] = cats_for(acc)
        res["in_ena"] = acc in other_ena_map
        res["ena_library_strategy"] = other_ena_map.get(acc, {}).get("library_strategy", "")
        res["ena_instrument_platform"] = other_ena_map.get(acc, {}).get("instrument_platform", "")
        s3_rows.append(res)
        status = "CONTIGS" if res["contigs_available"] else ("UNITIGS_ONLY" if res["unitigs_available"] else "MISSING")
        print(f"  {acc}: {status} (contigs={res['contigs_mb']} MB, unitigs={res['unitigs_mb']} MB) [{res['categories']}]")

    tsv_path = DATA_DIR / "p3_s3_availability.tsv"
    fieldnames = [
        "run", "categories", "in_ena", "ena_library_strategy", "ena_instrument_platform",
        "contigs_available", "contigs_bytes", "contigs_mb", "contigs_date",
        "unitigs_available", "unitigs_bytes", "unitigs_mb", "unitigs_date",
        "s3_prefix", "rc", "stderr",
    ]
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for row in s3_rows:
            w.writerow({k: row.get(k, "") for k in fieldnames})
    print(f"Wrote {tsv_path} ({tsv_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
