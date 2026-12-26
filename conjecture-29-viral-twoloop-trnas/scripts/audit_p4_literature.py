#!/usr/bin/env python3
"""Pillar 4b: Prior-art & 2024-2026 literature audit for Conjecture #29.

Verifies all 20 references cited by Conjecture #29 against CrossRef, PubMed
E-utilities, Europe PMC, and OpenAlex; audits citation counts, self-citation
rates, independent replications, and explicit caveats for Seligmann's
pocketknife/expanded-codon papers (Refs 7, 8, 12, 13), Hirose 2015 (Ref 14),
and chloroplast variable-loop papers (Refs 15, 16); extracts mechanistic
abstract/OA snippets for Anderson 2002 (Ref 10), T4 gp60 / Klimova 2019
(Refs 4, 17, 20), Lang 2014 (Ref 5), Antonov 2023 (Ref 6), and CrPV IRES
(Ref 18); and searches 2024-2026 published + preprint (SRC:PPR) literature
for viral two-looped tRNAs / long codons / archaeal viral recoding.

All API calls are throttled >= 0.4 s and cached under C29_CACHE.
"""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import requests

from _paths import DATA_DIR, pillar_cache

CACHE_DIR = pillar_cache("p4_ribosome_3d_and_priorart") / "lit_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {
    "User-Agent": "Conjecture29Audit/1.0 (mailto:audit@example.org)"
}
MIN_DELAY = 0.42
_last_call = 0.0


def _throttle() -> None:
    global _last_call
    elapsed = time.monotonic() - _last_call
    if elapsed < MIN_DELAY:
        time.sleep(MIN_DELAY - elapsed)
    _last_call = time.monotonic()


def fetch_json(url: str, cache_name: str, params: dict[str, Any] | None = None) -> Any:
    path = CACHE_DIR / f"{cache_name}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            _throttle()
            resp = requests.get(url, params=params, headers=HEADERS, timeout=(10, 25))
            resp.raise_for_status()
            data = resp.json()
            path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
            return data
        except (requests.RequestException, ValueError) as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"fetch_json failed for {cache_name} ({url}): {last_err}")


def fetch_text(url: str, cache_name: str, params: dict[str, Any] | None = None, optional: bool = False) -> str:
    path = CACHE_DIR / f"{cache_name}.xml"
    if path.exists():
        return path.read_text(encoding="utf-8")
    last_err: Exception | None = None
    for attempt in range(2 if optional else 3):
        try:
            _throttle()
            resp = requests.get(url, params=params, headers=HEADERS, timeout=(10, 20))
            if resp.status_code == 404:
                path.write_text("", encoding="utf-8")
                return ""
            resp.raise_for_status()
            text = resp.text
            path.write_text(text, encoding="utf-8")
            return text
        except requests.RequestException as exc:
            last_err = exc
            time.sleep(1.0 * (attempt + 1))
    if optional:
        print(f"  WARN optional fetch skipped: {cache_name} ({last_err})", flush=True)
        path.write_text("", encoding="utf-8")
        return ""
    raise RuntimeError(f"fetch_text failed for {cache_name} ({url}): {last_err}")


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", (s or "").lower()).strip()


def title_overlap(a: str, b: str) -> float:
    sa = set(norm(a).split())
    sb = set(norm(b).split())
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / max(len(sa), len(sb))


REFERENCES: list[dict[str, Any]] = [
    {"num": 1, "first_author": "Atkins", "year": 2016, "journal_snap": "Nucleic Acids Research",
     "title": "Ribosomal frameshifting and transcriptional slippage: From genetic steganography and cryptography to adventitious use"},
    {"num": 2, "first_author": "Gornik", "year": 2022, "journal_snap": "Molecular Biology and Evolution",
     "title": "Mitochondrial Genomes in Perkinsus Decode Conserved Frameshifts in All Genes"},
    {"num": 3, "first_author": "Gaydukova", "year": 2023, "journal_snap": "Proceedings of the National Academy of Sciences",
     "title": "Nontriplet feature of genetic code in Euplotes ciliates is a result of neutral evolution"},
    {"num": 4, "first_author": "Manning", "year": 2022, "journal_snap": "bioRxiv",
     "title": "An RNA sequence that reprograms ribosomes to bypass a 50 nucleotide coding gap is encoded by a mobile element whose sequence conservation illuminates its bypass mechanisms"},
    {"num": 5, "first_author": "Lang", "year": 2014, "journal_snap": "Proceedings of the National Academy of Sciences",
     "title": "Massive programmed translational jumping in mitochondria"},
    {"num": 6, "first_author": "Antonov", "year": 2023, "journal_snap": "RNA Biology",
     "title": "Streptomyces rare codon UUA: from features associated with 2 adpA related locations to candidate phage regulatory translational bypassing"},
    {"num": 7, "first_author": "Seligmann", "year": 2016, "journal_snap": "Computational and Structural Biotechnology Journal",
     "title": "Unbiased Mitoproteome Analyses Confirm Non-canonical RNA, Expanded Codon Translations"},
    {"num": 8, "first_author": "Seligmann", "year": 2020, "journal_snap": "Biosystems",
     "title": "Natural pyrrolysine-biased translation of stop codons in mitochondrial peptides entirely coded by expanded codons"},
    {"num": 9, "first_author": "Szabóová", "year": 2018, "journal_snap": "FEMS Yeast Research",
     "title": "The complete mitochondrial DNA sequence from Kazachstania sinensis reveals a general +1C frameshift mechanism in CTGY codons"},
    {"num": 10, "first_author": "Anderson", "year": 2002, "journal_snap": "Chemistry & Biology",
     "title": "Exploring the Limits of Codon and Anticodon Size"},
    {"num": 11, "first_author": "Mangkalaphiban", "year": 2021, "journal_snap": "PLoS Genetics",
     "title": "Transcriptome-wide investigation of stop codon readthrough in Saccharomyces cerevisiae"},
    {"num": 12, "first_author": "Seligmann", "year": 2013, "journal_snap": "Biosystems",
     "title": "Pocketknife tRNA hypothesis: Anticodons in mammal mitochondrial tRNA side-arm loops translate proteins?"},
    {"num": 13, "first_author": "Seligmann", "year": 2014, "journal_snap": "Journal of Theoretical Biology",
     "title": "Putative anticodons in mitochondrial tRNA sidearm loops: Pocketknife tRNAs?"},
    {"num": 14, "first_author": "Hirose", "year": 2015, "journal_snap": "BMC Genetics",
     "title": "Precise mapping and dynamics of tRNA-derived fragments (tRFs) in the development of Triops cancriformis (tadpole shrimp)"},
    {"num": 15, "first_author": "Mohanta", "year": 2019, "journal_snap": "BMC Plant Biology",
     "title": "Genomic and evolutionary aspects of chloroplast tRNA in monocot plants"},
    {"num": 16, "first_author": "Zhong", "year": 2021, "journal_snap": "Ecology and Evolution",
     "title": "Phylogeny and evolution of chloroplast tRNAs in Adoxaceae"},
    {"num": 17, "first_author": "Klimova", "year": 2019, "journal_snap": "Science Advances",
     "title": "EF-G–induced ribosome sliding along the noncoding mRNA"},
    {"num": 18, "first_author": "Fernández", "year": 2014, "journal_snap": "Cell",
     "title": "Initiation of Translation by Cricket Paralysis Virus IRES Requires Its Translocation in the Ribosome"},
    {"num": 19, "first_author": "Stoddard", "year": 2005, "journal_snap": "Quarterly Reviews of Biophysics",
     "title": "Homing endonuclease structure and function"},
    {"num": 20, "first_author": "Bonocora", "year": 2011, "journal_snap": "Proceedings of the National Academy of Sciences",
     "title": "A homing endonuclease and the 50-nt ribosomal bypass sequence of phage T4 constitute a mobile DNA cassette"},
]


def query_crossref(ref: dict[str, Any]) -> dict[str, Any]:
    data = fetch_json(
        "https://api.crossref.org/works",
        f"cr_ref{ref['num']:02d}",
        params={"query.title": ref["title"], "rows": 5, "mailto": "audit@example.org"},
    )
    items = data.get("message", {}).get("items", [])
    best, best_score = None, -1.0
    for it in items:
        t = (it.get("title") or [""])[0]
        ov = title_overlap(ref["title"], t)
        # Prefer matching year/type (avoid bioRxiv when journal published except ref 4)
        yr = None
        for dk in ("published-print", "published-online", "issued", "created"):
            parts = it.get(dk, {}).get("date-parts", [[]])
            if parts and parts[0]:
                yr = parts[0][0]
                break
        yr_bonus = 0.25 if yr == ref["year"] else 0.0
        type_bonus = -0.1 if (ref["num"] != 4 and it.get("type") == "posted-content") else 0.0
        score = ov + yr_bonus + type_bonus
        if score > best_score:
            best_score = score
            best = (it, ov, yr)
    if not best:
        return {}
    it, ov, yr = best
    authors = [f"{a.get('given','')} {a.get('family','')}".strip() for a in it.get("author", [])]
    return {
        "doi": it.get("DOI", ""),
        "title_cr": (it.get("title") or [""])[0],
        "journal_cr": (it.get("container-title") or [""])[0],
        "year_cr": yr,
        "type_cr": it.get("type", ""),
        "authors_cr": authors,
        "cited_by_cr": it.get("is-referenced-by-count", 0),
        "title_overlap_cr": round(ov, 3),
        "published_print": it.get("published-print", {}).get("date-parts", [[]])[0],
        "published_online": it.get("published-online", {}).get("date-parts", [[]])[0],
    }


def query_epmc_by_doi_or_title(ref: dict[str, Any], doi: str) -> dict[str, Any]:
    q = f'DOI:"{doi}"' if doi else f'TITLE:"{ref["title"][:80]}"'
    data = fetch_json(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        f"epmc_ref{ref['num']:02d}",
        params={"query": q, "format": "json", "pageSize": 5, "resultType": "core"},
    )
    results = data.get("resultList", {}).get("result", [])
    if not results and doi:
        data = fetch_json(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            f"epmc_ref{ref['num']:02d}_t",
            params={"query": f'TITLE:"{ref["title"][:70]}"', "format": "json", "pageSize": 5, "resultType": "core"},
        )
        results = data.get("resultList", {}).get("result", [])
    best, best_ov = None, -1.0
    for r in results:
        ov = title_overlap(ref["title"], r.get("title", ""))
        if ov > best_ov:
            best_ov = ov
            best = r
    if not best:
        return {}
    return {
        "pmid": best.get("pmid", ""),
        "pmcid": best.get("pmcid", ""),
        "epmc_id": best.get("id", ""),
        "epmc_src": best.get("source", ""),
        "doi_epmc": best.get("doi", ""),
        "title_epmc": best.get("title", ""),
        "journal_epmc": best.get("journalInfo", {}).get("journal", {}).get("title", ""),
        "pub_year_epmc": best.get("pubYear", ""),
        "pub_date_epmc": best.get("firstPublicationDate", ""),
        "cited_by_epmc": best.get("citedByCount", 0),
        "is_oa": best.get("isOpenAccess", ""),
        "abstract": best.get("abstractText", ""),
        "author_string": best.get("authorString", ""),
        "title_overlap_epmc": round(best_ov, 3),
    }


def query_openalex_by_doi_or_title(ref: dict[str, Any], doi: str) -> dict[str, Any]:
    if doi:
        enc = urllib.parse.quote(f"https://doi.org/{doi}", safe="")
        try:
            data = fetch_json(
                f"https://api.openalex.org/works/{enc}",
                f"oa_ref{ref['num']:02d}",
            )
            if data.get("id"):
                return _parse_oa(data)
        except requests.HTTPError:
            pass
    data = fetch_json(
        "https://api.openalex.org/works",
        f"oa_ref{ref['num']:02d}_s",
        params={"search": ref["title"], "per-page": 5},
    )
    best, best_ov = None, -1.0
    for w in data.get("results", []):
        ov = title_overlap(ref["title"], w.get("title") or "")
        if w.get("publication_year") == ref["year"]:
            ov += 0.15
        if ov > best_ov:
            best_ov = ov
            best = w
    return _parse_oa(best) if best else {}


def _parse_oa(w: dict[str, Any]) -> dict[str, Any]:
    loc = w.get("primary_location") or {}
    src = loc.get("source") or {}
    authors = [a.get("author", {}).get("display_name", "") for a in w.get("authorships", [])]
    return {
        "oa_id": (w.get("id") or "").split("/")[-1],
        "oa_doi": (w.get("doi") or "").replace("https://doi.org/", ""),
        "oa_title": w.get("title") or "",
        "oa_year": w.get("publication_year"),
        "oa_date": w.get("publication_date", ""),
        "oa_type": w.get("type", ""),
        "oa_journal": src.get("display_name", ""),
        "oa_cited_by": w.get("cited_by_count", 0),
        "oa_is_oa": (w.get("open_access") or {}).get("is_oa", False),
        "oa_authors": authors,
        "oa_counts_by_year": w.get("counts_by_year", []),
    }


def verify_pubmed_efetch(pmid: str, tag: str) -> dict[str, Any]:
    if not pmid:
        return {}
    xml_txt = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
        f"pm_{tag}_{pmid}",
        params={"db": "pubmed", "id": pmid, "retmode": "xml"},
    )
    if not xml_txt:
        return {}
    root = ET.fromstring(xml_txt)
    art = root.find(".//PubmedArticle")
    if art is None:
        return {}
    title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
    journal = art.findtext(".//Journal/Title", "")
    year = art.findtext(".//Journal/JournalIssue/PubDate/Year", "")
    medline_date = art.findtext(".//Journal/JournalIssue/PubDate/MedlineDate", "")
    abs_parts = ["".join(e.itertext()) for e in art.findall(".//Abstract/AbstractText")]
    abstract = " ".join(abs_parts)
    doi = ""
    for aid in art.findall(".//ArticleIdList/ArticleId"):
        if aid.attrib.get("IdType") == "doi":
            doi = (aid.text or "").strip()
    return {
        "pm_title": title.strip(),
        "pm_journal": journal.strip(),
        "pm_year": year or medline_date,
        "pm_doi": doi,
        "pm_abstract": abstract.strip(),
    }


def reconstruct_abstract(inv: dict[str, list[int]] | None) -> str:
    if not inv:
        return ""
    max_pos = max(p for positions in inv.values() for p in positions)
    words = [""] * (max_pos + 1)
    for w, positions in inv.items():
        for p in positions:
            words[p] = w
    return " ".join(words)


def audit_citations(oa_id: str, label: str, self_surname: str = "Seligmann") -> list[dict[str, Any]]:
    if not oa_id:
        return []
    out: list[dict[str, Any]] = []
    for page in (1, 2):
        data = fetch_json(
            "https://api.openalex.org/works",
            f"cites_{label}_p{page}",
            params={"filter": f"cites:{oa_id}", "per-page": 100, "page": page,
                    "sort": "cited_by_count:desc"},
        )
        results = data.get("results", [])
        for w in results:
            authors = [a.get("author", {}).get("display_name", "") for a in w.get("authorships", [])]
            is_self = any(self_surname.lower() in a.lower() for a in authors)
            loc = w.get("primary_location") or {}
            src = (loc.get("source") or {}).get("display_name", "")
            out.append({
                "target": label,
                "target_oa_id": oa_id,
                "citing_oa_id": (w.get("id") or "").split("/")[-1],
                "citing_doi": (w.get("doi") or "").replace("https://doi.org/", ""),
                "citing_year": w.get("publication_year"),
                "citing_journal": src,
                "citing_cited_by": w.get("cited_by_count", 0),
                "is_self_citation": is_self,
                "citing_authors": "; ".join(authors[:6]),
                "citing_title": (w.get("title") or "").replace("\n", " "),
                "citing_abstract_snippet": reconstruct_abstract(w.get("abstract_inverted_index"))[:320],
            })
        if len(results) < 100:
            break
    return out


def fetch_epmc_fulltext_snippets(pmcid: str, label: str, keywords: list[str]) -> list[str]:
    if not pmcid:
        return []
    xml_txt = fetch_text(
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
        f"ft_{label}_{pmcid}",
        optional=True,
    )
    if not xml_txt or "<body" not in xml_txt.lower():
        return []
    plain = re.sub(r"<[^>]+>", " ", xml_txt)
    plain = re.sub(r"\s+", " ", plain)
    snippets: list[str] = []
    for kw in keywords:
        for m in re.finditer(re.escape(kw), plain, flags=re.IGNORECASE):
            start = max(0, m.start() - 180)
            end = min(len(plain), m.end() + 260)
            snippets.append(f"[{kw}] ...{plain[start:end].strip()}...")
            if len(snippets) >= 6:
                return snippets
            break
    return snippets


def search_epmc_recent(query: str, tag: str, page_size: int = 25) -> list[dict[str, Any]]:
    data = fetch_json(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        f"recent_{tag}",
        params={"query": query, "format": "json", "pageSize": page_size, "resultType": "core",
                "sort": "P_PDATE_D desc"},
    )
    out = []
    for r in data.get("resultList", {}).get("result", []):
        out.append({
            "query_tag": tag,
            "source": r.get("source", ""),
            "id": r.get("id", ""),
            "pmid": r.get("pmid", ""),
            "doi": r.get("doi", ""),
            "pub_year": r.get("pubYear", ""),
            "pub_date": r.get("firstPublicationDate", ""),
            "journal": r.get("journalInfo", {}).get("journal", {}).get("title", "") or r.get("bookOrReportDetails", {}).get("publisher", ""),
            "cited_by": r.get("citedByCount", 0),
            "authors": r.get("authorString", "")[:120],
            "title": (r.get("title") or "").replace("\n", " "),
            "abstract_snippet": (r.get("abstractText") or "")[:360].replace("\n", " "),
        })
    return out


def main() -> None:
    # 1. Verify all 20 references
    verified_rows: list[dict[str, Any]] = []
    ref_details: dict[int, dict[str, Any]] = {}

    for ref in REFERENCES:
        cr = query_crossref(ref)
        doi = cr.get("doi", "")
        # Ref 4 check: if CrossRef returned a bioRxiv DOI, also search for peer-reviewed version
        epmc = query_epmc_by_doi_or_title(ref, doi)
        oa = query_openalex_by_doi_or_title(ref, doi or epmc.get("doi_epmc", ""))
        pm = verify_pubmed_efetch(epmc.get("pmid", ""), f"ref{ref['num']:02d}") if epmc.get("pmid") else {}

        best_doi = doi or epmc.get("doi_epmc", "") or oa.get("oa_doi", "") or pm.get("pm_doi", "")
        best_title = pm.get("pm_title") or cr.get("title_cr") or epmc.get("title_epmc") or oa.get("oa_title")
        best_journal = pm.get("pm_journal") or cr.get("journal_cr") or epmc.get("journal_epmc") or oa.get("oa_journal")
        best_year = cr.get("year_cr") or epmc.get("pub_year_epmc") or oa.get("oa_year")
        ov = title_overlap(ref["title"], best_title or "")
        year_match = str(ref["year"]) == str(best_year)
        first_author_match = (
            norm(ref["first_author"]).split()[0] in norm(epmc.get("author_string", "") + " " + " ".join(cr.get("authors_cr", [])[:2]))
        )
        status = "VERIFIED" if (ov >= 0.70 and year_match and first_author_match) else "CHECK"
        row = {
            "ref_num": ref["num"],
            "status": status,
            "snapshot_author": ref["first_author"],
            "snapshot_year": ref["year"],
            "verified_year": best_year,
            "snapshot_journal": ref["journal_snap"],
            "verified_journal": best_journal,
            "doi": best_doi,
            "pmid": epmc.get("pmid", ""),
            "pmcid": epmc.get("pmcid", ""),
            "oa_id": oa.get("oa_id", ""),
            "title_overlap": round(ov, 3),
            "cited_by_openalex": oa.get("oa_cited_by", 0),
            "cited_by_epmc": epmc.get("cited_by_epmc", 0),
            "cited_by_crossref": cr.get("cited_by_cr", 0),
            "is_oa": oa.get("oa_is_oa", False),
            "verified_title": best_title,
            "authors_first3": "; ".join((cr.get("authors_cr") or oa.get("oa_authors") or [])[:3]),
            "pub_date": epmc.get("pub_date_epmc") or oa.get("oa_date", ""),
            "type_cr": cr.get("type_cr", ""),
        }
        verified_rows.append(row)
        ref_details[ref["num"]] = {
            **row,
            "abstract": (pm.get("pm_abstract") or epmc.get("abstract") or "")[:1800],
            "counts_by_year": oa.get("oa_counts_by_year", []),
        }
        print(f"Ref {ref['num']:2d} [{status}] {ref['first_author']} {best_year} | DOI={best_doi} | PMID={row['pmid']} | OA_cites={row['cited_by_openalex']} | ov={ov:.2f}")

    # Check explicitly whether Ref 4 (Manning & Atkins 2022 bioRxiv) has a peer-reviewed journal publication
    manning_check = search_epmc_recent(
        'AUTHOR:"Manning" AND TITLE:"50 nucleotide coding gap"',
        "manning_atkins_pub_check", page_size=10
    )

    # Check explicitly for Anderson 2002 details + later >5-nt codon searches
    ref10_detail = ref_details[10]
    ref10_cites = audit_citations(ref10_detail["oa_id"], "ref10_anderson2002", self_surname="Anderson")

    # 2. Deep-dive citation audit for Seligmann papers (7, 8, 12, 13), Hirose (14), Mohanta (15), Zhong (16)
    cit_targets = [
        (7, "ref07_seligmann2016", "Seligmann"),
        (8, "ref08_seligmann_warthi2020", "Seligmann"),
        (12, "ref12_seligmann2013", "Seligmann"),
        (13, "ref13_seligmann2014", "Seligmann"),
        (14, "ref14_hirose2015", "Hirose"),
        (15, "ref15_mohanta2019", "Mohanta"),
        (16, "ref16_zhong2021", "Zhong"),
    ]
    all_cit_rows: list[dict[str, Any]] = []
    cit_summary: dict[str, Any] = {}
    for rnum, label, self_sur in cit_targets:
        oa_id = ref_details[rnum]["oa_id"]
        rows = audit_citations(oa_id, label, self_surname=self_sur)
        all_cit_rows.extend(rows)
        n_tot = len(rows)
        n_self = sum(1 for r in rows if r["is_self_citation"])
        n_indep = n_tot - n_self
        indep_titles = [
            f"{r['citing_year']} ({r['citing_journal']}): {r['citing_title']}"
            for r in rows if not r["is_self_citation"]
        ][:12]
        cit_summary[label] = {
            "ref_num": rnum,
            "oa_id": oa_id,
            "oa_reported_cited_by": ref_details[rnum]["cited_by_openalex"],
            "fetched_citing_count": n_tot,
            "self_citations": n_self,
            "independent_citations": n_indep,
            "self_citation_frac": round(n_self / n_tot, 3) if n_tot else 0.0,
            "top_independent_citing": indep_titles,
        }
        print(f"Cites {label}: fetched={n_tot} (OA={ref_details[rnum]['cited_by_openalex']}), self={n_self}, indep={n_indep}")

    # 3. Extract OA full-textXML evidence snippets for key cited papers
    oa_snippets: dict[str, list[str]] = {}
    snippet_specs = [
        (7, "seligmann2016", ["tryptic", "random-cleavage", "pentacodon", "tetracodon", "bias", "validation", "MS/MS", "false positive"]),
        (14, "hirose2015", ["pocketknife", "direct evidence", "adapter", "sidearm", "Seligmann"]),
        (15, "mohanta2019", ["ACUUUUG", "variable", "anticodon", "mimic", "experimental", "predicted"]),
        (16, "zhong2021", ["variable", "anticodon", "tRNA-Tyr", "secondary", "supplement"]),
        (17, "klimova2019", ["sliding", "stem-loop", "mimic", "EF-G", "50-nt", "bypass"]),
        (20, "bonocora2011", ["MobA", "bypass", "50-nt", "homing", "cassette", "T4"]),
    ]
    for rnum, label, kws in snippet_specs:
        pmcid = ref_details[rnum].get("pmcid", "")
        if pmcid:
            oa_snippets[label] = fetch_epmc_fulltext_snippets(pmcid, label, kws)
        else:
            oa_snippets[label] = []

    # 4. Also search PubMed/EuropePMC for critiques of Seligmann / pocketknife / expanded codons
    critique_searches = [
        ("seligmann_critique", '("pocketknife tRNA" OR ("Seligmann" AND ("expanded codon" OR "mitochondrial" AND "artifact" OR "critique" OR "swinger")))'),
        ("five_nt_limit_followup", '("pentanucleotide codon" OR "pentacodon" OR "hexanucleotide codon" OR "six-base codon" OR "6-nt codon") AND (tRNA OR ribosome OR decoding)'),
    ]
    critique_hits: dict[str, list[dict[str, Any]]] = {}
    for tag, q in critique_searches:
        critique_hits[tag] = search_epmc_recent(q, tag, page_size=20)

    # 5. Broad 2024-2026 published + preprint search (SRC:PPR covers bioRxiv/medRxiv!)
    recent_queries = [
        ("twoloop_anticodon_all", '("two-looped tRNA" OR "two anticodon-like" OR "double anticodon" OR "two anticodon loops" OR "dual anticodon" OR "bifunctional tRNA")'),
        ("pocketknife_all", '"pocketknife tRNA"'),
        ("long_codon_2024_2026", '("8-nt codon" OR "9-nt codon" OR "15-nt" OR "long codon" OR "expanded codon" OR "quadruplet codon" OR "pentanucleotide codon") AND (tRNA OR ribosome OR virus) AND (FIRST_PDATE:[2024-01-01 TO 2026-12-31])'),
        ("archaeal_virus_trna_2023_2026", '((archaeal OR archaea) AND virus AND tRNA AND (anticodon OR bypass OR frameshift OR recoding OR insert OR intron)) AND (FIRST_PDATE:[2023-01-01 TO 2026-12-31])'),
        ("giant_virus_trna_2023_2026", '("giant virus" OR "nucleocytoviricota" OR "borg") AND tRNA AND (anticodon OR recoding OR frameshift OR "variable loop" OR loop) AND (FIRST_PDATE:[2023-01-01 TO 2026-12-31])'),
        ("metagenomic_trna_recoding_2024_2026", '(metagenomic OR metagenome) AND tRNA AND (bypass OR "stop codon" OR "genetic code" OR frameshift OR "anticodon-like") AND (FIRST_PDATE:[2024-01-01 TO 2026-12-31])'),
        ("preprints_twoloop_bypass_2024_2026", 'SRC:PPR AND (tRNA AND ("two anticodon" OR "double anticodon" OR "pocketknife" OR "bypassing" OR "8-nt" OR "15-nt" OR "expanded codon" OR "archaeal virus")) AND (FIRST_PDATE:[2024-01-01 TO 2026-12-31])'),
        ("translational_bypass_2024_2026", '("translational bypassing" OR "ribosomal bypassing" OR "ribosome hopping" OR "ribosomal sliding") AND (FIRST_PDATE:[2024-01-01 TO 2026-12-31])'),
    ]
    recent_rows: list[dict[str, Any]] = []
    recent_counts: dict[str, int] = {}
    for tag, q in recent_queries:
        hits = search_epmc_recent(q, tag, page_size=25)
        recent_rows.extend(hits)
        recent_counts[tag] = len(hits)
        print(f"Recent [{tag}]: {len(hits)} hits returned")

    # 6. Write TSVs
    def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    write_tsv(
        DATA_DIR / "p4_references_verified.tsv",
        verified_rows,
        ["ref_num", "status", "snapshot_author", "snapshot_year", "verified_year",
         "snapshot_journal", "verified_journal", "doi", "pmid", "pmcid", "oa_id",
         "title_overlap", "cited_by_openalex", "cited_by_epmc", "cited_by_crossref",
         "is_oa", "type_cr", "pub_date", "authors_first3", "verified_title"],
    )
    write_tsv(
        DATA_DIR / "p4_seligmann_citations_audit.tsv",
        all_cit_rows,
        ["target", "target_oa_id", "citing_oa_id", "citing_doi", "citing_year",
         "citing_journal", "citing_cited_by", "is_self_citation", "citing_authors",
         "citing_title", "citing_abstract_snippet"],
    )
    write_tsv(
        DATA_DIR / "p4_recent_literature_2024_2026.tsv",
        recent_rows,
        ["query_tag", "source", "id", "pmid", "doi", "pub_year", "pub_date",
         "journal", "cited_by", "authors", "title", "abstract_snippet"],
    )

    # Save structured summary for assembly
    summary = {
        "n_references_total": len(REFERENCES),
        "n_references_verified": sum(1 for r in verified_rows if r["status"] == "VERIFIED"),
        "n_references_check": sum(1 for r in verified_rows if r["status"] != "VERIFIED"),
        "references": ref_details,
        "manning_atkins_2022_pub_check": manning_check,
        "anderson_2002_top_citing": [
            f"{r['citing_year']} ({r['citing_journal']}): {r['citing_title']} [{r['citing_cited_by']} cites]"
            for r in ref10_cites[:15]
        ],
        "citation_audit_summary": cit_summary,
        "oa_fulltext_snippets": oa_snippets,
        "critique_and_followup_hits": critique_hits,
        "recent_literature_counts": recent_counts,
        "recent_literature_all_hits_top": {
            tag: [r for r in recent_rows if r["query_tag"] == tag][:10]
            for tag, _ in recent_queries
        },
    }
    out_json = CACHE_DIR.parent / "p4_literature_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(f"\nWrote p4_references_verified.tsv ({len(verified_rows)} rows), "
          f"p4_seligmann_citations_audit.tsv ({len(all_cit_rows)} rows), "
          f"p4_recent_literature_2024_2026.tsv ({len(recent_rows)} rows)")
    print(f"Summary JSON: {out_json}")


if __name__ == "__main__":
    main()
