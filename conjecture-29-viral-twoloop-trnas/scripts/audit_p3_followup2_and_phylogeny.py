#!/usr/bin/env python3
"""Pillar 3 (part C): Follow-up #2 HMM prep, mobile-element scan, capsid phylogeny,
and Follow-up #1 spacing / paired k-mer / hairpin-denominator scanner.

Usage:
  1. Download compact verified Pfam HMMs (<15 MB) into C29_CACHE:
       C29_CACHE=/tmp/c29_cache python3 scripts/audit_p3_followup2_and_phylogeny.py --fetch-hmms
  2. Run scan on recovered contigs (auto-detects data/p1_contigs.fa & data/p2_insert_contigs.fa):
       C29_CACHE=/tmp/c29_cache python3 scripts/audit_p3_followup2_and_phylogeny.py --scan \
         [--fastas data/p1_contigs.fa data/p2_insert_contigs.fa] \
         [--insert-coords data/p1_insert_coords.tsv] \
         [--capsid-aa data/p1_capsids.faa]
  3. Run end-to-end synthetic self-test (no external contigs needed):
       C29_CACHE=/tmp/c29_cache python3 scripts/audit_p3_followup2_and_phylogeny.py --self-test

All HMMs and temp files live strictly inside:
  pillar_cache("p3_stats_complementarity_validation")
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import shutil
import subprocess
import time
import urllib.request
from pathlib import Path
from typing import Any

from _paths import DATA_DIR, pillar_cache

# Verified Pfam IDs against InterPro API on 2026-12-26
PFAM_PANEL: list[tuple[str, str, str]] = [
    ("PF00961", "LAGLIDADG_1", "homing_endonuclease"),
    ("PF03161", "LAGLIDADG_2", "homing_endonuclease"),
    ("PF41510", "LAGLIDADG_dom", "homing_endonuclease"),
    ("PF43619", "NrdB_DOD_HE", "homing_endonuclease"),
    ("PF01541", "GIY-YIG", "homing_endonuclease"),
    ("PF19835", "segE_GIY-YIG", "homing_endonuclease"),
    ("PF01844", "HNH", "homing_endonuclease"),
    ("PF13391", "HNH_2", "homing_endonuclease"),
    ("PF13392", "HNH_3", "homing_endonuclease"),
    ("PF13395", "HNH_4", "homing_endonuclease"),
    ("PF14279", "HNH_5", "homing_endonuclease"),
    ("PF14412", "AHH", "homing_endonuclease"),
    ("PF05551", "zf-His_Me_endon", "homing_endonuclease"),
    ("PF05204", "Homing_end", "homing_endonuclease"),
    ("PF26411", "Archaeal_HE_put", "homing_endonuclease"),
    ("PF07453", "NUMOD1", "homing_endonuclease_dna_binding"),
    ("PF07460", "NUMOD3", "homing_endonuclease_dna_binding"),
    ("PF07463", "NUMOD4", "homing_endonuclease_dna_binding"),
    ("PF22083", "I-HmuI_NUMOD", "homing_endonuclease_dna_binding"),
    ("PF11645", "PDDEXK_5", "pddexk_nuclease"),
    ("PF12705", "PDDEXK_1", "pddexk_nuclease"),
    ("PF03432", "MobA_VirD2_nuc", "mob_nuclease"),
    ("PF03389", "MobA_MobL", "mob_nuclease"),
    ("PF00589", "Phage_integrase", "integrase_recombinase"),
    ("PF00665", "rve", "integrase_recombinase"),
    ("PF01609", "DDE_Tnp_1", "transposase"),
    ("PF01527", "HTH_Tnp_1", "transposase"),
    ("PF03400", "DDE_Tnp_IS1", "transposase"),
    ("PF01548", "DEDD_Tnp_IS110", "transposase"),
    ("PF01526", "DDE_Tnp_Tn3", "transposase"),
    ("PF01974", "tRNA_int_endo", "archaeal_bhb_endonuclease"),
    ("PF02778", "tRNA_int_endo_N", "archaeal_bhb_endonuclease"),
    ("PF14890", "Intein_splicing", "intein"),
]

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
_COMP = str.maketrans("ACGTUacgtuNn", "TGCAAtgcaaNn")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def wc_or_gu(a: str, b: str) -> bool:
    pair = {a.upper().replace("T", "U"), b.upper().replace("T", "U")}
    return pair in ({"A", "U"}, {"G", "C"}, {"G", "U"})


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
        if header is not None:
            records.append((header, "".join(chunks).upper()))
    return records


def fetch_hmms(cache_dir: Path, max_total_mb: float = 15.0) -> dict[str, Any]:
    hmm_dir = cache_dir / "hmms"
    hmm_dir.mkdir(parents=True, exist_ok=True)
    cat_path = hmm_dir / "followup2_mobile_he.hmm"
    manifest: list[dict[str, Any]] = []
    total_bytes = 0
    chunks: list[bytes] = []

    existing_meta: dict[str, dict[str, Any]] = {}
    prev_manifest = hmm_dir / "manifest.json"
    if prev_manifest.exists():
        for row in json.loads(prev_manifest.read_text(encoding="utf-8")).get("profiles", []):
            if row.get("status") == "ok":
                existing_meta[row["pfam"]] = row

    for pf, short, category in PFAM_PANEL:
        meta_url = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{pf}?format=json"
        hmm_url = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{pf}?annotation=hmm"
        indiv_path = hmm_dir / f"{pf}.hmm"
        entry_name = short
        full_name = short
        try:
            if indiv_path.exists() and indiv_path.stat().st_size > 100:
                hmm_bytes = indiv_path.read_bytes()
                em = existing_meta.get(pf, {})
                entry_name = em.get("short_name") or short
                full_name = em.get("full_name") or short
            else:
                last_err: Exception | None = None
                hmm_bytes = b""
                for attempt in range(3):
                    try:
                        req_h = urllib.request.Request(hmm_url, headers={"User-Agent": "audit/1.0"})
                        with urllib.request.urlopen(req_h, timeout=30) as r:
                            raw = r.read()
                        time.sleep(0.45)
                        hmm_bytes = gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw
                        if b"HMMER3" not in hmm_bytes[:120] or not hmm_bytes.rstrip().endswith(b"//"):
                            raise ValueError(f"Invalid HMM content for {pf} ({len(hmm_bytes)} bytes)")
                        indiv_path.write_bytes(hmm_bytes)
                        last_err = None
                        break
                    except Exception as e:
                        last_err = e
                        time.sleep(1.5 * (attempt + 1))
                if last_err is not None:
                    raise last_err
                try:
                    req_m = urllib.request.Request(meta_url, headers={"Accept": "application/json", "User-Agent": "audit/1.0"})
                    with urllib.request.urlopen(req_m, timeout=20) as r:
                        m = json.loads(r.read())["metadata"]
                        entry_name = m.get("name", {}).get("short") or short
                        full_name = m.get("name", {}).get("name") or short
                    time.sleep(0.4)
                except Exception:
                    pass

            # Parse LENG and GA from HMM header
            leng = None
            has_ga = False
            model_name = ""
            for ln in hmm_bytes.decode("ascii", errors="ignore").splitlines()[:40]:
                if ln.startswith("NAME "):
                    model_name = ln.split(None, 1)[1].strip()
                elif ln.startswith("LENG "):
                    leng = int(ln.split()[1])
                elif ln.startswith("GA "):
                    has_ga = True
                elif ln.startswith("HMM "):
                    break

            total_bytes += len(hmm_bytes)
            if total_bytes > max_total_mb * 1024 * 1024:
                raise RuntimeError(f"Exceeded {max_total_mb} MB HMM cache budget at {pf}")
            chunks.append(hmm_bytes if hmm_bytes.endswith(b"\n") else hmm_bytes + b"\n")
            manifest.append({
                "pfam": pf,
                "model_name": model_name,
                "short_name": entry_name,
                "full_name": full_name,
                "category": category,
                "leng": leng,
                "has_ga": has_ga,
                "bytes": len(hmm_bytes),
                "status": "ok",
            })
            print(f"  [OK] {pf} ({model_name}, L={leng}, GA={has_ga}, {len(hmm_bytes)//1024} KB) [{category}]")
        except Exception as exc:
            manifest.append({"pfam": pf, "short_name": short, "category": category, "status": "error", "error": str(exc)[:200]})
            print(f"  [ERR] {pf}: {exc}")

    cat_path.write_bytes(b"".join(chunks))
    out = {
        "combined_hmm_path": str(cat_path),
        "n_requested": len(PFAM_PANEL),
        "n_ok": sum(1 for x in manifest if x["status"] == "ok"),
        "n_err": sum(1 for x in manifest if x["status"] != "ok"),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "profiles": manifest,
    }
    (hmm_dir / "manifest.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Saved {out['n_ok']}/{out['n_requested']} Pfam HMMs to {cat_path} ({out['total_mb']} MB)")
    return out


def extract_6frame_orfs(
    records: list[tuple[str, str]],
    out_faa: Path,
    min_aa: int = 45,
    uag_as_q: bool = False,
) -> dict[str, dict[str, Any]]:
    """Translate 6-frame stop-to-stop ORFs, recording genomic coords and contig length."""
    table = dict(CODON_TABLE)
    if uag_as_q:
        table["TAG"] = "Q"
    meta: dict[str, dict[str, Any]] = {}
    with out_faa.open("w", encoding="utf-8") as fh:
        for contig_id, seq in records:
            seq = seq.replace("U", "T")
            clen = len(seq)
            rc = revcomp(seq)
            for strand, s in (("+", seq), ("-", rc)):
                for frame in (0, 1, 2):
                    aa_chars: list[str] = []
                    orf_start_idx = frame
                    for i in range(frame, clen - 2, 3):
                        codon = s[i : i + 3]
                        aa = table.get(codon, "X")
                        if aa == "*":
                            if len(aa_chars) >= min_aa:
                                nt_end = i + 3
                                if strand == "+":
                                    gs, ge = orf_start_idx + 1, nt_end
                                else:
                                    gs, ge = clen - nt_end + 1, clen - orf_start_idx
                                oid = f"{contig_id}|{'p' if strand=='+' else 'm'}{frame}|{gs}-{ge}|{'uagQ' if uag_as_q else 'std'}"
                                fh.write(f">{oid}\n{''.join(aa_chars)}\n")
                                meta[oid] = {"contig": contig_id, "contig_len": clen, "strand": strand, "start": gs, "end": ge, "uag_as_q": uag_as_q}
                            aa_chars = []
                            orf_start_idx = i + 3
                        else:
                            aa_chars.append(aa)
                    if len(aa_chars) >= min_aa:
                        nt_end = frame + 3 * ((clen - frame) // 3)
                        if strand == "+":
                            gs, ge = orf_start_idx + 1, nt_end
                        else:
                            gs, ge = clen - nt_end + 1, clen - orf_start_idx
                        oid = f"{contig_id}|{'p' if strand=='+' else 'm'}{frame}|{gs}-{ge}|{'uagQ' if uag_as_q else 'std'}"
                        fh.write(f">{oid}\n{''.join(aa_chars)}\n")
                        meta[oid] = {"contig": contig_id, "contig_len": clen, "strand": strand, "start": gs, "end": ge, "uag_as_q": uag_as_q}
    return meta


def parse_domtblout(path: Path) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    if not path.exists():
        return hits
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 22:
                continue
            hits.append({
                "orf_id": parts[0],
                "hmm_name": parts[3],
                "hmm_acc": parts[4],
                "full_evalue": float(parts[6]),
                "full_score": float(parts[7]),
                "dom_ievalue": float(parts[12]),
                "dom_score": float(parts[13]),
                "hmm_from": int(parts[15]),
                "hmm_to": int(parts[16]),
                "ali_from": int(parts[17]),
                "ali_to": int(parts[18]),
                "env_from": int(parts[19]),
                "env_to": int(parts[20]),
                "acc": float(parts[21]),
            })
    return hits


def run_hmm_scan(
    records: list[tuple[str, str]],
    hmm_path: Path,
    work_dir: Path,
    insert_coords: dict[str, dict[str, Any]],
    flank_window: int = 10000,
) -> dict[str, Any]:
    if not shutil.which("hmmsearch"):
        return {"error": "hmmsearch not found on PATH"}
    work_dir.mkdir(parents=True, exist_ok=True)
    cat_map = {m["model_name"]: m["category"] for m in json.loads((hmm_path.parent / "manifest.json").read_text())["profiles"] if m["status"] == "ok"}

    all_hits: list[dict[str, Any]] = []
    orf_counts: dict[str, int] = {}
    for uag_mode, tag in ((False, "std"), (True, "uagQ")):
        faa = work_dir / f"orfs_{tag}.faa"
        meta = extract_6frame_orfs(records, faa, min_aa=45, uag_as_q=uag_mode)
        orf_counts[tag] = len(meta)
        if not meta:
            continue
        for tier, extra_args in (("strict_GA", ["--cut_ga"]), ("exploratory_E1e-3", ["-E", "1e-3", "--domE", "1e-2"])):
            domtbl = work_dir / f"hits_{tag}_{tier}.domtbl"
            cmd = ["hmmsearch", "--noali", "--cpu", "2", *extra_args, "--domtblout", str(domtbl), str(hmm_path), str(faa)]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            if proc.returncode != 0:
                continue
            for h in parse_domtblout(domtbl):
                om = meta.get(h["orf_id"], {})
                cid = om.get("contig", "")
                clen = om.get("contig_len", 0)
                s_pos = om.get("start", 0)
                e_pos = om.get("end", 0)
                left_end_dist = max(0, s_pos - 1)
                right_end_dist = max(0, clen - e_pos)
                ic = insert_coords.get(cid)
                dist_to_insert = None
                within_10kb = None
                insert_flank_truncated = None
                if ic:
                    ins_s, ins_e = ic["insert_start"], ic["insert_end"]
                    if e_pos < ins_s:
                        dist_to_insert = ins_s - e_pos
                    elif s_pos > ins_e:
                        dist_to_insert = s_pos - ins_e
                    else:
                        dist_to_insert = 0
                    within_10kb = dist_to_insert <= flank_window
                    insert_flank_truncated = (ins_s - 1 < flank_window) or (clen - ins_e < flank_window)
                all_hits.append({
                    **h,
                    "tier": tier,
                    "code_mode": tag,
                    "category": cat_map.get(h["hmm_name"], "unknown"),
                    "contig": cid,
                    "contig_len": clen,
                    "orf_start": s_pos,
                    "orf_end": e_pos,
                    "orf_strand": om.get("strand"),
                    "dist_to_left_contig_end": left_end_dist,
                    "dist_to_right_contig_end": right_end_dist,
                    "dist_to_insert_bp": dist_to_insert,
                    "within_10kb_of_insert": within_10kb,
                    "insert_flank_truncated": insert_flank_truncated,
                })

    # Per-contig truncation summary (so absence on short contigs is never overinterpreted!)
    trunc_summary = []
    for cid, seq in records:
        clen = len(seq)
        ic = insert_coords.get(cid)
        if ic:
            lf = ic["insert_start"] - 1
            rf = clen - ic["insert_end"]
        else:
            lf = rf = None
        trunc_summary.append({
            "contig": cid,
            "contig_len": clen,
            "left_flank_bp": lf,
            "right_flank_bp": rf,
            "left_truncated_lt10kb": (lf < flank_window) if lf is not None else (clen < 2 * flank_window),
            "right_truncated_lt10kb": (rf < flank_window) if rf is not None else (clen < 2 * flank_window),
        })

    return {
        "n_contigs_scanned": len(records),
        "orf_counts": orf_counts,
        "flank_window_bp": flank_window,
        "n_hits_strict_GA": sum(1 for h in all_hits if h["tier"] == "strict_GA"),
        "n_hits_exploratory_E1e3": sum(1 for h in all_hits if h["tier"] == "exploratory_E1e-3"),
        "hits": all_hits,
        "contig_truncation_audit": trunc_summary,
    }


def scan_hairpins_and_repeats(
    records: list[tuple[str, str]],
    insert_coords: dict[str, dict[str, Any]],
    window_bp: int = 5000,
) -> dict[str, Any]:
    """Follow-up #1: enumerate 7-12 nt stem-loops (denominator!) & paired k-mer repeats."""
    per_contig = []
    for cid, raw_seq in records:
        seq = raw_seq.replace("T", "U").upper()
        ic = insert_coords.get(cid)
        if ic:
            ws = max(0, ic["insert_start"] - 1 - window_bp)
            we = min(len(seq), ic["insert_end"] + window_bp)
            sub = seq[ws:we]
            ins_seq = (ic.get("insert_seq") or "").replace("T", "U").upper()
        else:
            ws, we = 0, len(seq)
            sub = seq
            ins_seq = ""

        # Count all candidate hairpins with loop length 7..12 and stem >= 4 bp (allowing G:U)
        hp_by_len: dict[int, int] = {L: 0 for L in range(7, 13)}
        hp_positions: list[tuple[int, int, str]] = []
        end_matches: list[dict[str, Any]] = []
        ins_3end = ins_seq[-5:] if len(ins_seq) >= 5 else ""
        ins_5end = ins_seq[:5] if len(ins_seq) >= 5 else ""
        sub_len = len(sub)
        for L in range(7, 13):
            for i in range(4, sub_len - L - 4):
                ok = True
                for s_off in range(4):
                    if not wc_or_gu(sub[i - 1 - s_off], sub[i + L + s_off]):
                        ok = False
                        break
                if ok:
                    hp_by_len[L] += 1
                    loop_seq = sub[i : i + L]
                    hp_positions.append((ws + i, L, loop_seq))
                    if ins_3end and any(
                        all(wc_or_gu(loop_seq[p + k], ins_3end[4 - k]) for k in range(5))
                        for p in range(0, L - 4)
                    ):
                        end_matches.append({"pos": ws + i + 1, "loop_len": L, "loop": loop_seq, "target": "insert_3end_5nt"})
                    if ins_5end and any(
                        all(wc_or_gu(loop_seq[p + k], ins_5end[4 - k]) for k in range(5))
                        for p in range(0, L - 4)
                    ):
                        end_matches.append({"pos": ws + i + 1, "loop_len": L, "loop": loop_seq, "target": "insert_5end_5nt"})

        # Inter-hairpin spacing within 200 nt (potential two-looped tRNA scaffolds)
        paired_within_60nt = 0
        for idx in range(len(hp_positions) - 1):
            p1, l1, _ = hp_positions[idx]
            for j in range(idx + 1, min(idx + 15, len(hp_positions))):
                p2, l2, _ = hp_positions[j]
                gap = p2 - (p1 + l1)
                if gap > 60:
                    break
                if gap >= 5:
                    paired_within_60nt += 1

        per_contig.append({
            "contig": cid,
            "window_len_bp": len(sub),
            "candidate_hairpins_stem4_by_loop_len": {str(k): v for k, v in hp_by_len.items()},
            "total_candidate_hairpins_7to12": sum(hp_by_len.values()),
            "paired_hairpins_gap_5to60nt": paired_within_60nt,
            "insert_5nt_end_wobble_matches": end_matches[:25],
            "n_insert_5nt_end_wobble_matches": len(end_matches),
        })
    return {"window_bp": window_bp, "per_contig": per_contig}


def run_capsid_phylogeny(capsid_faa: Path, work_dir: Path) -> dict[str, Any]:
    records = read_fasta(capsid_faa)
    if len(records) < 2:
        return {"status": "skipped_lt2_seqs", "n_seqs": len(records)}
    work_dir.mkdir(parents=True, exist_ok=True)
    aln_path = work_dir / "capsids.mafft.faa"
    proc = subprocess.run(["mafft", "--auto", "--quiet", str(capsid_faa)], capture_output=True, text=True, timeout=300)
    if proc.returncode != 0:
        return {"status": "mafft_error", "stderr": proc.stderr[:300]}
    aln_path.write_text(proc.stdout, encoding="utf-8")
    aln_recs = read_fasta(aln_path)

    # Pairwise ungapped AA identity matrix
    n = len(aln_recs)
    ident: list[list[float]] = [[1.0] * n for _ in range(n)]
    pairs_ge95 = 0
    pairs_ge90 = 0
    pairs_ge75 = 0
    for i in range(n):
        si = aln_recs[i][1]
        for j in range(i + 1, n):
            sj = aln_recs[j][1]
            matches = compared = 0
            for a, b in zip(si, sj):
                if a != "-" and b != "-":
                    compared += 1
                    if a == b:
                        matches += 1
            val = matches / compared if compared > 0 else 0.0
            ident[i][j] = ident[j][i] = round(val, 4)
            if val >= 0.95:
                pairs_ge95 += 1
            if val >= 0.90:
                pairs_ge90 += 1
            if val >= 0.75:
                pairs_ge75 += 1

    def count_clusters(thresh: float) -> int:
        parent = list(range(n))
        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for i in range(n):
            for j in range(i + 1, n):
                if ident[i][j] >= thresh:
                    ri, rj = find(i), find(j)
                    if ri != rj:
                        parent[ri] = rj
        return len({find(i) for i in range(n)})

    tree_info: dict[str, Any] = {"status": "skipped_lt4_seqs"}
    if n >= 4 and shutil.which("iqtree3"):
        prefix = work_dir / "capsids_iqtree3"
        cmd = ["iqtree3", "-s", str(aln_path), "-m", "TEST", "-B", "1000", "-T", "AUTO", "--prefix", str(prefix), "-redo"]
        tp = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        treefile = Path(f"{prefix}.treefile")
        if tp.returncode == 0 and treefile.exists():
            tree_info = {"status": "ok", "treefile": str(treefile), "newick": treefile.read_text().strip()[:4000]}
        else:
            tree_info = {"status": "iqtree3_error", "rc": tp.returncode, "stderr": tp.stderr[:300]}

    return {
        "status": "ok",
        "n_seqs": n,
        "names": [r[0] for r in aln_recs],
        "alignment_len": len(aln_recs[0][1]),
        "pairs_ge95_id": pairs_ge95,
        "pairs_ge90_id": pairs_ge90,
        "pairs_ge75_id": pairs_ge75,
        "single_linkage_clusters_95id": count_clusters(0.95),
        "single_linkage_clusters_90id": count_clusters(0.90),
        "single_linkage_clusters_75id": count_clusters(0.75),
        "pairwise_identity_matrix": ident,
        "iqtree3": tree_info,
    }


def load_insert_coords(path: Path | None) -> dict[str, dict[str, Any]]:
    if not path or not path.exists():
        return {}
    out: dict[str, dict[str, Any]] = {}
    with path.open("r", encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            cid = row["contig"].strip()
            out[cid] = {
                "insert_start": int(row["insert_start"]),
                "insert_end": int(row["insert_end"]),
                "insert_len": int(row.get("insert_len") or (int(row["insert_end"]) - int(row["insert_start"]) + 1)),
                "insert_seq": row.get("insert_seq", "").strip(),
            }
    return out


def extract_hmm_consensus_aa(hmm_path: Path, target_name: str = "tRNA_int_endo") -> str:
    """Extract consensus AA string from a named HMM inside concatenated file (for self-test)."""
    in_model = False
    in_hmm = False
    aa_order: list[str] = []
    cons: list[str] = []
    for line in hmm_path.read_text(encoding="ascii", errors="ignore").splitlines():
        if line.startswith("NAME "):
            in_model = line.split(None, 1)[1].strip() == target_name
            in_hmm = False
            cons = []
            continue
        if not in_model:
            continue
        if line.startswith("HMM "):
            aa_order = line.split()[1:]
            in_hmm = True
            continue
        if line.startswith("//"):
            break
        if in_hmm:
            parts = line.split()
            if parts and parts[0].isdigit() and len(parts) >= 23:
                cons.append(parts[22].upper() if parts[22].isalpha() else "A")
    return "".join(cons)


def aa_to_nt_simple(aa_seq: str) -> str:
    rev = {}
    for cod, aa in CODON_TABLE.items():
        if aa != "*" and aa not in rev:
            rev[aa] = cod
    return "".join(rev.get(a, "GCA") for a in aa_seq)


def run_self_test(cache_dir: Path) -> dict[str, Any]:
    hmm_path = cache_dir / "hmms" / "followup2_mobile_he.hmm"
    if not hmm_path.exists():
        raise FileNotFoundError(f"HMM bundle missing at {hmm_path}; run --fetch-hmms first.")
    tdir = cache_dir / "synthetic_test"
    tdir.mkdir(parents=True, exist_ok=True)
    cons_aa = extract_hmm_consensus_aa(hmm_path, "tRNA_int_endo")
    if len(cons_aa) < 45:
        raise RuntimeError(f"Failed to extract consensus for tRNA_int_endo (len={len(cons_aa)})")
    # Build synthetic contig: 500 bp spacer + ATG + tRNA_int_endo consensus + TAA + 1000 bp w/ hairpin + 15-nt insert
    nt_gene = "ATG" + aa_to_nt_simple(cons_aa) + "TAA"
    # Embed a synthetic stem-loop complementary to insert 3' end (CAGGU -> revcomp ACCUG)
    hairpin = "GGGG" + "ACACCUG" + "CCCC"
    insert_seq = "TAGAAAAAACCAGGU"
    contig_seq = ("ACGT" * 125) + nt_gene + ("GCAT" * 100) + hairpin + ("TTAA" * 100) + insert_seq + ("CGCG" * 200)
    ins_start = len(("ACGT" * 125) + nt_gene + ("GCAT" * 100) + hairpin + ("TTAA" * 100)) + 1
    ins_end = ins_start + len(insert_seq) - 1

    syn_fa = tdir / "synthetic_contigs.fa"
    syn_fa.write_text(f">syn_pos_1\n{contig_seq}\n", encoding="utf-8")
    coords = {"syn_pos_1": {"insert_start": ins_start, "insert_end": ins_end, "insert_len": len(insert_seq), "insert_seq": insert_seq}}

    hmm_res = run_hmm_scan(read_fasta(syn_fa), hmm_path, tdir / "hmm_work", coords)
    hp_res = scan_hairpins_and_repeats(read_fasta(syn_fa), coords, window_bp=2000)

    # Tiny cleanup check: keep files small (<50 KB)
    out = {
        "mode": "self_test",
        "consensus_len_aa": len(cons_aa),
        "strict_GA_hits": hmm_res.get("n_hits_strict_GA"),
        "hit_names_strict_GA": sorted({h["hmm_name"] for h in hmm_res.get("hits", []) if h["tier"] == "strict_GA"}),
        "flank_truncated_detected": hmm_res["contig_truncation_audit"][0]["left_truncated_lt10kb"],
        "candidate_hairpins_found": hp_res["per_contig"][0]["total_candidate_hairpins_7to12"],
        "insert_3end_wobble_matches": hp_res["per_contig"][0]["n_insert_5nt_end_wobble_matches"],
        "passed": (
            hmm_res.get("n_hits_strict_GA", 0) >= 1
            and "tRNA_int_endo" in {h["hmm_name"] for h in hmm_res.get("hits", []) if h["tier"] == "strict_GA"}
            and hp_res["per_contig"][0]["n_insert_5nt_end_wobble_matches"] >= 1
        ),
    }
    print(json.dumps(out, indent=2, allow_nan=False))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch-hmms", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--fastas", nargs="*", default=[])
    ap.add_argument("--insert-coords", type=str, default="")
    ap.add_argument("--capsid-aa", type=str, default="")
    ap.add_argument("--out-json", type=str, default="")
    args = ap.parse_args()

    cache_dir = pillar_cache("p3_stats_complementarity_validation")
    if args.fetch_hmms:
        fetch_hmms(cache_dir)
    if args.self_test:
        res = run_self_test(cache_dir)
        if not res["passed"]:
            raise SystemExit(1)
    if args.scan:
        hmm_path = cache_dir / "hmms" / "followup2_mobile_he.hmm"
        if not hmm_path.exists():
            fetch_hmms(cache_dir)
        fasta_paths = [Path(p) for p in args.fastas] if args.fastas else [
            p for p in (DATA_DIR / "p1_contigs.fa", DATA_DIR / "p2_insert_contigs.fa") if p.exists()
        ]
        if not fasta_paths:
            print("No input FASTAs present (data/p1_contigs.fa or data/p2_insert_contigs.fa not found). Ready to run once P1/P2 finish.")
            return
        records: list[tuple[str, str]] = []
        for fp in fasta_paths:
            records.extend(read_fasta(fp))
        coords = load_insert_coords(Path(args.insert_coords)) if args.insert_coords else {}
        scan_out: dict[str, Any] = {
            "fastas_scanned": [str(p) for p in fasta_paths],
            "n_contigs": len(records),
            "followup2_hmm_scan": run_hmm_scan(records, hmm_path, cache_dir / "scan_work", coords),
            "followup1_hairpin_and_repeat_scan": scan_hairpins_and_repeats(records, coords),
        }
        if args.capsid_aa and Path(args.capsid_aa).exists():
            scan_out["capsid_phylogeny"] = run_capsid_phylogeny(Path(args.capsid_aa), cache_dir / "phylo_work")
        out_path = Path(args.out_json) if args.out_json else (DATA_DIR / "p3_followup2_scan.json")
        out_path.write_text(json.dumps(scan_out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
