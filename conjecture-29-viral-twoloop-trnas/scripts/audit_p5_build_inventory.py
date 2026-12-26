#!/usr/bin/env python3
"""Pillar 5 Step 1: Build verified, deduplicated ENA inventory of genuine
freshwater groundwater, aquifer, spring, and curated lake/river metatranscriptomes,
and check Logan S3 contigs availability via zero-download HEAD requests.

Outputs:
  - data/p5_metatranscriptome_inventory.tsv
  - $C29_CACHE/p5_freshwater_metatranscriptomes/ena_inventory_raw.json
"""
from __future__ import annotations

import concurrent.futures
import csv
import json
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ",".join([
    "run_accession",
    "study_accession",
    "secondary_study_accession",
    "sample_accession",
    "experiment_accession",
    "library_strategy",
    "library_source",
    "library_selection",
    "library_layout",
    "instrument_platform",
    "read_count",
    "base_count",
    "country",
    "collection_date",
    "first_public",
    "scientific_name",
    "sample_title",
    "study_title",
    "description",
])

KEEP_STRATEGIES = {"RNA-Seq", "ssRNA-seq", "FL-cDNA", "OTHER"}
KNOWN_MISLABELED_DNA_STUDIES = {"PRJNA1475440", "PRJNA1137933", "PRJNA540674"}

QUERIES = [
    (
        "groundwater_aquifer",
        'library_source="METATRANSCRIPTOMIC" AND '
        '(study_title="*groundwater*" OR study_title="*aquifer*" OR '
        'sample_title="*groundwater*" OR sample_title="*aquifer*" OR '
        'study_title="*borehole*" OR sample_title="*borehole*")',
    ),
    (
        "spring",
        'library_source="METATRANSCRIPTOMIC" AND '
        '(study_title="*spring*" OR study_title="*springs*" OR '
        'sample_title="*spring*" OR sample_title="*springs*" OR '
        'study_title="*geyser*" OR sample_title="*geyser*" OR '
        'study_title="*karst*" OR sample_title="*karst*")',
    ),
    (
        "lake_river_fw",
        'library_source="METATRANSCRIPTOMIC" AND '
        '(study_title="*freshwater*" OR study_title="*lake*" OR '
        'study_title="*river*" OR study_title="*meromictic*" OR '
        'study_title="*hyporheic*" OR study_title="*riverbank*" OR '
        'study_title="*subsurface*")',
    ),
    (
        "named_anoxic_lakes",
        'library_source="METATRANSCRIPTOMIC" AND '
        '(study_title="*pavin*" OR study_title="*matano*" OR '
        'study_title="*cadagno*" OR study_title="*kivu*" OR '
        'study_title="*tanganyika*" OR study_title="*lugano*" OR '
        'study_title="*biwa*" OR study_title="*baikal*" OR '
        'study_title="*manatee*")',
    ),
]

# Compiled regex filters for clean habitat classification & false-positive rejection
RE_FALSE_SPRING_SEASON = re.compile(
    r"\b(spring\s+(?:wheat|barley|maize|corn|rice|soybean|oat|oats|canola|rapeseed|"
    r"bloom|tide|tides|sampling|season|cohort|campaign|survey|time\s*point|runoff|thaw|"
    r"migration|planting|sowing|crop|grass|alfalfa|beetle|bird|insect|plankton|phytoplankton|"
    r"ice|snowmelt|melt|flood|hurricane|storm|drought|cruise|transect|mesocosm|fertiliz\w*|"
    r"autumn|fall|winter|summer|20\d{2}|19\d{2})|"
    r"(?:early|late|mid)[-\s]spring|in\s+spring|during\s+spring|over\s+spring|"
    r"spring[/,\s&-]+(?:summer|autumn|fall|winter)|"
    r"(?:summer|autumn|fall|winter)[/,\s&-]+spring|"
    r"offspring|wellspring|springtail|springerville|springfield|colorado\s+springs)\b",
    re.I,
)
RE_NON_AQUATIC_HOST = re.compile(
    r"\b(rhizosphere|phyllosphere|rumen|gut\s+microbi\w*|fecal|faecal|stool|human|mouse|mice|"
    r"zebrafish|rat\s+|chicken|swine|piglet|bovine|cattle|ovine|sheep|coral|sponge|mussel|"
    r"oyster|salmon|trout|shrimp|termite|honey\s*bee|drosophila|arabidopsis|soybean|wheat|"
    r"barley|maize|sorghum|switchgrass|rice\s+paddy|poplar|pine|forest\s+soil|grassland\s+soil|"
    r"agricultural\s+soil|tundra\s+soil|permafrost\s+soil|crop|root\s+endophyt\w*|saliva|oral|"
    r"vaginal|skin\s+microbi\w*|lung\s+microbi\w*|hospital|patient|sewage\s+sludge|digester\s+sludge|"
    r"bioreactor|wastewater\s+treatment\s+plant|activated\s+sludge|cheese|ferment\w*|sourdough|"
    r"wine|kimchi|kefir|compost|landfill\s+leachate)\b",
    re.I,
)
RE_MARINE = re.compile(
    r"\b(marine|ocean|oceanic|seawater|sea\s+water|pelagic|abyssal|bathypelagic|mesopelagic|"
    r"deep[-\s]?sea|hydrothermal\s+vent|black\s+smoker|white\s+smoker|cold\s+seep|brine\s+pool|"
    r"coral\s+reef|estuar(?:y|ine)|mangrove|salt\s*marsh|intertidal|coastal\s+water|"
    r"coastal\s+ocean|north\s+sea|baltic\s+sea|mediterranean|pacific\s+ocean|atlantic\s+ocean|"
    r"indian\s+ocean|arctic\s+ocean|southern\s+ocean|south\s+china\s+sea|red\s+sea|black\s+sea|"
    r"arabian\s+sea|gulf\s+of\s+mexico|chesapeake\s+bay|monterey\s+bay|sargasso|mariana|"
    r"guaymas|east\s+pacific\s+rise|mid[-\s]atlantic\s+ridge|juan\s+de\s+fuca|kelp|seagrass|"
    r"hypersaline|saltern|solar\s+saltern|dead\s+sea)\b",
    re.I,
)
RE_GEOTHERMAL_SPRING = re.compile(
    r"\b(hot\s+spring|hot\s+springs|thermal\s+spring|thermal\s+springs|geothermal|"
    r"geyser|yellowstone|sulfur\s+spring|sulphur\s+spring|sulfidic\s+spring|fumarole|"
    r"solfatara|travertine|terrestrial\s+hydrothermal|acidic\s+hot\s+spring|"
    r"alkaline\s+hot\s+spring|thermophil\w*|volcanic\s+spring|warm\s+spring|sinter|"
    r"kamchatka|tengchong|taupo|iceland\w*\s+(?:hot|thermal|spring)|beijing\s+hot|"
    r"caldera|boiling\s+spring|octopus\s+spring|mushroom\s+spring|bison\s+pool|"
    r"obsidian\s+pool|grand\s+prismatic|cistern\s+spring|washburn)\b",
    re.I,
)
RE_TRUE_GW_AQ = re.compile(
    r"\b(groundwater|ground\s+water|aquifer|borehole|subsurface\s+(?:water|fluid|microbi\w*|sediment|fracture|brine)|"
    r"deep\s+subsurface|well\s+water|drinking\s+water\s+well|monitoring\s+well|"
    r"artesian|phreatic|vadose|alluvial\s+aquifer|karst\s+aquifer|fractured\s+rock|"
    r"rifle\s+aquifer|rifle,?\s+co|crystal\s+geyser|chalk\s+aquifer|sandstone\s+aquifer|"
    r"carbonate\s+aquifer|basalt\s+aquifer|granit\w*\s+aquifer|bed\s*rock\s+water|"
    r"cave\s+(?:water|drip|stream|pool)|hyporheic)\b",
    re.I,
)
RE_TRUE_FW_SPRING = re.compile(
    r"\b(freshwater\s+spring|cold\s+spring|karst\s+spring|mineral\s+spring|spring\s+water|"
    r"spring[-\s]fed|manatee\s+spring|florida\s+spring|limestone\s+spring|artesian\s+spring|"
    r"spring\s+brook|headwater\s+spring|natural\s+spring|seepage\s+spring|submerged\s+spring|"
    r"alpine\s+spring|mountain\s+spring|cave\s+spring|iron\s+spring|methane\s+spring|"
    r"serpentin\w*\s+spring|alkaline\s+spring|springs?\s+(?:ecosystem|microbi\w*|sediment|biofilm|aquifer)|"
    r"crystal\s+springs?|silver\s+springs?|rainbow\s+springs?|wakulla\s+springs?|blue\s+springs?|"
    r"lost\s+springs?|spring\s+pool|spring\s+channel|spring\s+source|spring\s+creek|"
    r"spring\s+wetland|cold[-\s]water\s+spring|carbonate\s+spring|saline\s+spring)\b",
    re.I,
)
RE_PRIORITY_LAKE_RIVER = re.compile(
    r"\b(meromictic|anoxic|hypox\w*|stratified|chemocline|oxycline|monimolimnion|"
    r"hypolimnion|archaea|archaeal|methanogen\w*|methanotroph\w*|nanobdell\w*|dpann|wose\w*|"
    r"pacearchae\w*|pavin|matano|cadagno|kivu|lugano|tanganyika|baikal|biwa|"
    r"riverbank|hyporheic|sediment|biofilm|porewater|pore\s+water|viral|virome|virus|"
    r"phage|groundwater[-\s]fed|spring[-\s]fed|peat|bog|fen|subsurface|sulfid\w*|iron[-\s]rich|"
    r"ferruginous|soda\s+lake|acid\s+lake|karst\s+lake|volcanic\s+lake|crater\s+lake)\b",
    re.I,
)
RE_FRESH_LAKE_RIVER = re.compile(
    r"\b(freshwater|lake|pond|river|stream|creek|reservoir|watershed|limnolog\w*|"
    r"lacustrine|fluvial|riparian|wetland|bog|fen|peatland|marsh|lagoon|basin)\b",
    re.I,
)
RE_GENERIC_SPRING = re.compile(r"\bsprings?\b", re.I)


def fetch_ena(query: str, label: str) -> list[dict]:
    params = urllib.parse.urlencode({
        "result": "read_run",
        "query": query,
        "fields": FIELDS,
        "limit": 0,
        "format": "json",
    })
    url = f"{ENA_URL}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "c29-p5-audit/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            print(f"[ENA] {label}: fetched {len(data)} rows", flush=True)
            return data
        except Exception as exc:
            print(f"[ENA] {label} attempt {attempt+1} failed: {exc}", flush=True)
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"ENA query failed for {label}")


def classify_run(row: dict) -> tuple[str, str, int]:
    """Return (habitat_tag, exclude_reason, priority_score)."""
    study = row.get("study_accession", "")
    strat = row.get("library_strategy", "")
    if study in KNOWN_MISLABELED_DNA_STUDIES:
        return ("excluded_known_dna_study", f"known_mislabeled_dna:{study}", 0)
    if strat not in KEEP_STRATEGIES:
        return ("excluded_non_rna_strategy", f"library_strategy={strat}", 0)

    title_st = row.get("study_title", "") or ""
    title_sa = row.get("sample_title", "") or ""
    desc = row.get("description", "") or ""
    sci = row.get("scientific_name", "") or ""
    combined = " | ".join([title_st, title_sa, desc, sci])

    # Explicit non-aquatic host/plant/soil exclusion (unless clearly groundwater/aquifer/hot spring)
    if re.search(r"\b(human|patient|gut\s+microbi\w*|fecal|faecal|stool|rumen|swine|mouse|mice|"
                 r"arabidopsis|wheat|barley|maize|soybean|rice\s+paddy|oral|saliva|vaginal|"
                 r"skin\s+microbi\w*|hospital|cheese|sourdough|kimchi|kefir|wine|termite|honey\s*bee)\b",
                 combined, re.I):
        return ("excluded_host_or_non_freshwater", "non_aquatic_host_or_food", 0)

    if re.search(r"\b(rhizosphere|phyllosphere|forest\s+soil|agricultural\s+soil|grassland\s+soil|"
                 r"crop|root\s+endophyt\w*|activated\s+sludge|digester\s+sludge|sewage\s+sludge)\b",
                 combined, re.I) and not RE_TRUE_GW_AQ.search(combined):
        return ("excluded_host_or_non_freshwater", "soil_or_sludge_non_target", 0)

    # Marine hydrothermal vents / ocean exclusion (keep terrestrial geothermal springs!)
    is_marine = bool(RE_MARINE.search(combined))
    is_geo = bool(RE_GEOTHERMAL_SPRING.search(combined))
    is_gw = bool(RE_TRUE_GW_AQ.search(combined))
    is_fw_sp = bool(RE_TRUE_FW_SPRING.search(combined))

    if is_marine and not (is_gw or is_fw_sp):
        if re.search(r"\b(hydrothermal\s+vent|deep[-\s]?sea|black\s+smoker|white\s+smoker|"
                     r"guaymas|east\s+pacific\s+rise|mid[-\s]atlantic\s+ridge|juan\s+de\s+fuca)\b",
                     combined, re.I):
            return ("excluded_marine_hydrothermal", "deep_sea_hydrothermal_vent", 0)
        if not is_geo:
            return ("excluded_marine_or_hypersaline", "marine_or_estuarine_or_hypersaline", 0)

    # Groundwater / aquifer takes highest priority
    if is_gw:
        prio = 100
        if re.search(r"\b(aquifer|groundwater|borehole|crystal\s+geyser|karst)\b", combined, re.I):
            prio += 20
        if re.search(r"\b(archaea|dpann|virus|viral|phage|anoxic|methane|methan\w*|sulfid\w*|iron)\b", combined, re.I):
            prio += 15
        if re.search(r"\b(sediment|biofilm|fracture|deep)\b", combined, re.I):
            prio += 5
        if strat == "RNA-Seq":
            prio += 5
        return ("groundwater_aquifer", "", prio)

    # Geothermal terrestrial springs
    if is_geo:
        # Exclude deep-sea vent already caught above; exclude seasonal "spring" if no geothermal cue (impossible since is_geo)
        prio = 85
        if re.search(r"\b(archaea|viral|virus|phage|anoxic|sulfur|sulphur|sulfid\w*|yellowstone|geyser|acid|alkaline)\b",
                     combined, re.I):
            prio += 10
        if strat == "RNA-Seq":
            prio += 5
        return ("geothermal_spring", "", prio)

    # Freshwater springs (carefully reject seasonal "spring"!)
    if is_fw_sp:
        prio = 95
        if re.search(r"\b(karst|manatee|cold\s+spring|artesian|methane|alkaline|sulfid\w*|archaea|viral|virus)\b",
                     combined, re.I):
            prio += 10
        if strat == "RNA-Seq":
            prio += 5
        return ("freshwater_spring", "", prio)

    # Ambiguous generic "spring" word: check if false seasonal/offspring
    if RE_GENERIC_SPRING.search(title_st + " " + title_sa):
        # Strip clear false seasonal phrases first; if "spring" still remains without season words, inspect
        cleaned = RE_FALSE_SPRING_SEASON.sub("", title_st + " " + title_sa)
        if not RE_GENERIC_SPRING.search(cleaned):
            return ("excluded_false_spring_word", "seasonal_or_non_hydrologic_spring", 0)
        # Check if metagenome/aquatic/water/microbial spring
        if re.search(r"\b(water|aquatic|sediment|biofilm|microbial\s+mat|spring\s+mat|well|creek|stream|karst|mineral|thermal|hot|cold|freshwater)\b",
                     combined, re.I):
            return ("freshwater_spring", "", 80)
        if not RE_FRESH_LAKE_RIVER.search(combined):
            return ("excluded_false_spring_word", "ambiguous_non_aquatic_spring", 0)

    # Freshwater lake / river / meromictic / wetland
    if RE_FRESH_LAKE_RIVER.search(combined):
        if RE_NON_AQUATIC_HOST.search(combined):
            return ("excluded_host_or_non_freshwater", "non_aquatic_host_context", 0)
        # Reject marine/salt lakes caught in sci_name
        if re.search(r"\b(sea|ocean|estuar\w*|mangrove|salt\s*marsh|coral|hypersaline|brine|great\s+salt\s+lake)\b",
                     combined, re.I):
            return ("excluded_marine_or_hypersaline", "marine_or_saline_lake", 0)
        prio = 40
        if RE_PRIORITY_LAKE_RIVER.search(combined):
            prio += 30
        if re.search(r"\b(meromictic|anoxic|pavin|matano|cadagno|kivu|chemocline|monimolimnion)\b", combined, re.I):
            prio += 20
        if re.search(r"\b(viral|virus|phage|virome|archaea|archaeal|methanogen|dpann)\b", combined, re.I):
            prio += 15
        if strat == "RNA-Seq":
            prio += 5
        if re.search(r"\b(freshwater\s+metagenome|lake\s+water\s+metagenome|freshwater\s+sediment\s+metagenome|river\s+metagenome|aquatic\s+metagenome|metagenome)\b", sci, re.I):
            prio += 5
        return ("freshwater_lake_river", "", prio)

    return ("excluded_other", "unmatched_habitat", 0)


def s3_head(run: str) -> tuple[str, bool, float, str]:
    key = f"c/{run}/{run}.contigs.fa.zst"
    cmd = [
        "aws", "s3api", "head-object",
        "--no-sign-request",
        "--bucket", "logan-pub",
        "--key", key,
        "--output", "json",
    ]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
        if p.returncode == 0 and p.stdout.strip():
            obj = json.loads(p.stdout)
            size_mb = round(int(obj.get("ContentLength", 0)) / (1024 * 1024), 3)
            return (run, True, size_mb, "")
        err = (p.stderr or "").strip().splitlines()
        msg = err[-1][:80] if err else f"rc={p.returncode}"
        if "404" in msg or "Not Found" in msg:
            return (run, False, 0.0, "not_on_logan_s3")
        return (run, False, 0.0, msg)
    except Exception as exc:
        return (run, False, 0.0, f"err:{type(exc).__name__}")


def select_lake_river_candidates(runs: list[dict], max_candidates: int = 350, max_per_study: int = 12) -> list[dict]:
    """Select diverse, high-priority anoxic/meromictic/sediment/archaeal/viral freshwater lake/river runs."""
    # Sort by priority desc, then study diversity via round-robin per study
    by_study: dict[str, list[dict]] = defaultdict(list)
    for r in runs:
        by_study[r["study_accession"]].append(r)
    for st in by_study:
        by_study[st].sort(key=lambda x: (-x["_prio"], int(x.get("base_count") or 0) * -1, x["run_accession"]))
    # Order studies by top priority run, then round-robin
    studies_ordered = sorted(by_study.keys(), key=lambda st: (-by_study[st][0]["_prio"], st))
    selected: list[dict] = []
    idx = 0
    while len(selected) < max_candidates:
        added_any = False
        for st in studies_ordered:
            if idx < min(max_per_study, len(by_study[st])):
                selected.append(by_study[st][idx])
                added_any = True
                if len(selected) >= max_candidates:
                    break
        if not added_any:
            break
        idx += 1
    return selected


def main() -> None:
    cache = pillar_cache("p5_freshwater_metatranscriptomes")
    raw_cache = cache / "ena_inventory_raw.json"

    if raw_cache.exists():
        print(f"Loading cached ENA inventory from {raw_cache}")
        dedup = json.loads(raw_cache.read_text(encoding="utf-8"))
    else:
        dedup_map: dict[str, dict] = {}
        query_counts: dict[str, int] = {}
        for label, q in QUERIES:
            rows = fetch_ena(q, label)
            query_counts[label] = len(rows)
            time.sleep(0.5)
            for row in rows:
                acc = row.get("run_accession", "").strip()
                if not acc:
                    continue
                if acc not in dedup_map:
                    row["_matched_queries"] = [label]
                    dedup_map[acc] = row
                else:
                    if label not in dedup_map[acc]["_matched_queries"]:
                        dedup_map[acc]["_matched_queries"].append(label)
        dedup = {
            "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "query_counts": query_counts,
            "rows": list(dedup_map.values()),
        }
        raw_cache.write_text(json.dumps(dedup, indent=2), encoding="utf-8")
        print(f"Saved {len(dedup['rows'])} deduplicated raw ENA runs to {raw_cache}")

    rows = dedup["rows"]
    tag_counts = Counter()
    excl_counts = Counter()
    kept_by_tag: dict[str, list[dict]] = defaultdict(list)

    for r in rows:
        tag, excl, prio = classify_run(r)
        r["_tag"] = tag
        r["_excl"] = excl
        r["_prio"] = prio
        tag_counts[tag] += 1
        if excl:
            excl_counts[excl] += 1
        else:
            kept_by_tag[tag].append(r)

    print("\n=== Classification summary ===")
    for k, v in tag_counts.most_common():
        studies = {r["study_accession"] for r in rows if r["_tag"] == k}
        print(f"  {k:36s}: {v:5d} runs ({len(studies):4d} studies)")
    print("  Exclusions detail:", dict(excl_counts.most_common(15)))

    # Select runs to HEAD-check on Logan S3:
    # ALL groundwater_aquifer, ALL freshwater_spring, ALL geothermal_spring!
    to_check: list[dict] = []
    for t in ("groundwater_aquifer", "freshwater_spring", "geothermal_spring"):
        lst = sorted(kept_by_tag[t], key=lambda x: (-x["_prio"], x["study_accession"], x["run_accession"]))
        for r in lst:
            r["_check_group"] = "core_gw_spring"
        to_check.extend(lst)

    core_count = len(to_check)
    # Also check curated diverse high-priority freshwater_lake_river runs (anoxic/meromictic/riverbank/sediment/archaeal/viral)
    # so even after Logan S3 attrition we comfortably exceed 300-450 genuine metatranscriptomes!
    lake_sel = select_lake_river_candidates(kept_by_tag["freshwater_lake_river"], max_candidates=450, max_per_study=12)
    for r in lake_sel:
        r["_check_group"] = "curated_lake_river"
    to_check.extend(lake_sel)

    print(f"\nChecking Logan S3 HEAD availability for {len(to_check)} runs "
          f"(core_gw_spring={core_count}, curated_lake_river={len(lake_sel)})...", flush=True)

    s3_results: dict[str, tuple[bool, float, str]] = {}
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
        futs = {ex.submit(s3_head, r["run_accession"]): r["run_accession"] for r in to_check}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            run, ok, mb, err = fut.result()
            s3_results[run] = (ok, mb, err)
            done += 1
            if done % 100 == 0 or done == len(to_check):
                avail = sum(1 for v in s3_results.values() if v[0])
                print(f"  HEAD {done}/{len(to_check)} (avail={avail}, elapsed={time.time()-t0:.1f}s)", flush=True)

    # Summarize Logan availability by habitat tag
    print("\n=== Logan S3 availability ===")
    avail_by_tag = Counter()
    checked_by_tag = Counter()
    mb_by_tag = defaultdict(list)
    for r in to_check:
        ok, mb, err = s3_results[r["run_accession"]]
        checked_by_tag[r["_tag"]] += 1
        if ok:
            avail_by_tag[r["_tag"]] += 1
            mb_by_tag[r["_tag"]].append(mb)
    for t in ("groundwater_aquifer", "freshwater_spring", "geothermal_spring", "freshwater_lake_river"):
        mbs = sorted(mb_by_tag[t])
        tot_gb = sum(mbs) / 1024.0
        med_mb = mbs[len(mbs) // 2] if mbs else 0.0
        gt2g = sum(1 for x in mbs if x > 2048.0)
        print(f"  {t:24s}: {avail_by_tag[t]:4d}/{checked_by_tag[t]:4d} avail | "
              f"total={tot_gb:6.2f} GB | median={med_mb:5.1f} MB | >2GB={gt2g}")

    # Write pinned TSV inventory (include ALL core + curated checked runs, plus summarize unchecked kept lake/river counts in stdout/JSON)
    out_tsv = DATA_DIR / "p5_metatranscriptome_inventory.tsv"
    checked_set = {r["run_accession"] for r in to_check}
    all_kept_sorted = sorted(
        [r for r in rows if not r["_excl"]],
        key=lambda r: (
            0 if r["run_accession"] in checked_set else 1,
            0 if s3_results.get(r["run_accession"], (False, 0, ""))[0] else 1,
            0 if r["_tag"] in ("groundwater_aquifer", "freshwater_spring", "geothermal_spring") else 1,
            -r["_prio"],
            r["study_accession"],
            r["run_accession"],
        ),
    )

    cols = [
        "run_accession", "study_accession", "secondary_study_accession",
        "habitat_tag", "check_group", "priority_score",
        "library_strategy", "library_source", "library_selection", "library_layout",
        "read_count", "base_count", "country", "collection_date", "first_public",
        "scientific_name", "s3_checked", "s3_available", "contigs_mb",
        "scanned_bool", "n_contigs", "n_bp", "n_hits", "skip_reason",
        "study_title", "sample_title",
    ]
    def clean(val: str) -> str:
        return re.sub(r"[\t\r\n]+", " ", str(val or "")).strip()

    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in all_kept_sorted:
            acc = r["run_accession"]
            checked = acc in s3_results
            ok, mb, err = s3_results.get(acc, (False, 0.0, "not_s3_checked"))
            # Only write checked runs OR all core runs (avoid bloating git with 2500 unchecked lake runs; wait — write all checked runs only!)
            if not checked:
                continue
            w.writerow([
                clean(acc),
                clean(r.get("study_accession", "")),
                clean(r.get("secondary_study_accession", "")),
                r["_tag"],
                r.get("_check_group", ""),
                r["_prio"],
                clean(r.get("library_strategy", "")),
                clean(r.get("library_source", "")),
                clean(r.get("library_selection", "")),
                clean(r.get("library_layout", "")),
                clean(r.get("read_count", "")),
                clean(r.get("base_count", "")),
                clean(r.get("country", "")),
                clean(r.get("collection_date", "")),
                clean(r.get("first_public", "")),
                clean(r.get("scientific_name", "")),
                "true" if checked else "false",
                "true" if ok else "false",
                f"{mb:.3f}" if ok else "",
                "false",
                "",
                "",
                "",
                clean(err) if not ok else "",
                clean(r.get("study_title", ""))[:180],
                clean(r.get("sample_title", ""))[:140],
            ])

    # Save exact summary stats for downstream JSON assembly
    summary = {
        "fetched_utc": dedup["fetched_utc"],
        "query_counts": dedup["query_counts"],
        "total_deduplicated_runs": len(rows),
        "classification_counts": dict(tag_counts),
        "exclusion_counts": dict(excl_counts),
        "kept_total_before_s3_curation": sum(len(v) for v in kept_by_tag.values()),
        "kept_unchecked_lake_river_runs": len(kept_by_tag["freshwater_lake_river"]) - len(lake_sel),
        "s3_checked_total": len(to_check),
        "s3_checked_by_tag": dict(checked_by_tag),
        "s3_available_total": sum(avail_by_tag.values()),
        "s3_available_by_tag": dict(avail_by_tag),
        "s3_total_gb_by_tag": {t: round(sum(mb_by_tag[t]) / 1024.0, 3) for t in mb_by_tag},
        "s3_gt_2gb_by_tag": {t: sum(1 for x in mb_by_tag[t] if x > 2048.0) for t in mb_by_tag},
        "studies_s3_available": len({r["study_accession"] for r in to_check if s3_results[r["run_accession"]][0]}),
        "known_mislabeled_dna_studies_excluded": sorted(KNOWN_MISLABELED_DNA_STUDIES),
    }
    (cache / "inventory_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nWrote {out_tsv} and {cache / 'inventory_summary.json'}")


if __name__ == "__main__":
    main()
