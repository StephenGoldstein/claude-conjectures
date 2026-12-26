#!/usr/bin/env python3
"""Pillar 5 Step 3: Zero-disk parallel streaming scan of verified freshwater
groundwater, aquifer, spring, and lake/river metatranscriptomes on Logan S3.

Pipeline per run (4 workers, ZERO full .zst/.fa written to disk):
  aws s3 cp --no-sign-request s3://logan-pub/c/<RUN>/<RUN>.contigs.fa.zst -
    | zstd -dc
    | audit_p5_fast_filter (exact AA 6-mers, reduced-11 AA 8-mers, DNA 15-mers & 12-mers)
    -> tiny temporary survivor FASTA (deleted immediately after run completes!)
    -> diamond blastx (--sensitive, E <= 1e-5) against MCP+DEC+PORTAL DB
    -> blastn (task=blastn, word_size=7, E <= 1e-3) against 5 full-length two-looped RNAs
    -> nhmmer (--max, E <= 10) with RF00005.hmm on all diamond hits and extended blastn hits
    -> append JSONL telemetry & deduplicated hit contig sequences (deleted temp files immediately)

Usage:
  C29_CACHE=/tmp/c29_cache python3 scripts/audit_p5_stream_and_verify.py --group core --workers 4
  C29_CACHE=/tmp/c29_cache python3 scripts/audit_p5_stream_and_verify.py --group lake_river --workers 4 --max-runs 250
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

MAX_ZST_MB = 2048.0
FILTER_MAX_BYTES = 24 * 1024 * 1024  # 24 MB per-run cap on C survivors (deleted right after!)
MAX_HIT_FA_BYTES = 30 * 1024 * 1024  # safety ceiling on cumulative saved hit_contigs.fa

LOCK = threading.Lock()
RE_STATS = re.compile(
    r"STATS n=(\d+) bp=(\d+) p6=(\d+) r8=(\d+) d15=(\d+) d12=(\d+) wrote=(\d+) bytes=(\d+) capped=(\d+)"
)


def parse_fasta_dict(path: Path) -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    if not path.exists():
        return out
    hdr = ""
    buf: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr:
                    cid = hdr.split()[0]
                    out[cid] = (hdr, "".join(buf).upper())
                hdr = line[1:]
                buf = []
            else:
                buf.append(line)
    if hdr:
        cid = hdr.split()[0]
        out[cid] = (hdr, "".join(buf).upper())
    return out


def parse_nhmmer_tbl(path: Path) -> list[dict]:
    hits = []
    if not path.exists():
        return hits
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 15:
                continue
            hits.append({
                "target": parts[0],
                "hmmfrom": int(parts[4]),
                "hmmto": int(parts[5]),
                "alifrom": int(parts[6]),
                "ali_to": int(parts[7]),
                "sqlen": int(parts[10]),
                "strand": parts[11],
                "evalue": float(parts[12]),
                "score": float(parts[13]),
                "bias": float(parts[14]),
            })
    return hits


def scan_one_run(row: dict, cache: Path) -> dict:
    run = row["run_accession"]
    mb = float(row["contigs_mb"]) if row["contigs_mb"] else 0.0
    if mb > MAX_ZST_MB:
        return {
            "run_accession": run,
            "study_accession": row["study_accession"],
            "habitat_tag": row["habitat_tag"],
            "contigs_mb": mb,
            "status": "skipped",
            "skip_reason": f"gt_2gb_zst ({mb:.1f} MB)",
            "n_contigs": 0, "n_bp": 0, "n_surv": 0, "capped": 0,
            "n_dmnd_hits": 0, "n_bn_all": 0, "n_bn_ext": 0, "n_nhm_hits": 0,
            "elapsed_s": 0.0,
        }

    t0 = time.time()
    filt_bin = cache / "audit_p5_fast_filter"
    prot_faa = cache / "p5_query_proteins.faa"
    trna_ins_fa = cache / "p5_query_trnas_and_ins.fa"
    dmnd_db = cache / "p5_prots_db.dmnd"
    bn_db = cache / "p5_trnas_db"
    rf_hmm = cache / "RF00005.hmm"

    surv_fa = cache / f"_surv_{run}.fa"
    dmnd_tsv = cache / f"_dmnd_{run}.tsv"
    bn_tsv = cache / f"_bn_{run}.tsv"
    nhm_fa = cache / f"_nhm_{run}.fa"
    nhm_tbl = cache / f"_nhm_{run}.tbl"

    try:
        # 1. Stream S3 -> zstd -dc -> compiled C filter (strictly zero full-file disk write)
        pipe_cmd = (
            f"set -o pipefail; "
            f"aws s3 cp --no-sign-request s3://logan-pub/c/{run}/{run}.contigs.fa.zst - 2>/dev/null "
            f"| zstd -dc "
            f"| '{filt_bin}' '{prot_faa}' '{trna_ins_fa}' {FILTER_MAX_BYTES} 2 2 2"
        )
        with surv_fa.open("wb") as out_fh:
            proc = subprocess.run(
                ["bash", "-c", pipe_cmd],
                stdout=out_fh,
                stderr=subprocess.PIPE,
                timeout=360,
            )
        stderr_txt = proc.stderr.decode("utf-8", errors="replace")
        m = RE_STATS.search(stderr_txt)
        if proc.returncode != 0 or not m:
            return {
                "run_accession": run,
                "study_accession": row["study_accession"],
                "habitat_tag": row["habitat_tag"],
                "contigs_mb": mb,
                "status": "error",
                "skip_reason": f"stream_rc={proc.returncode}:{stderr_txt[-120:].replace(chr(10),' ')}",
                "n_contigs": 0, "n_bp": 0, "n_surv": 0, "capped": 0,
                "n_dmnd_hits": 0, "n_bn_all": 0, "n_bn_ext": 0, "n_nhm_hits": 0,
                "elapsed_s": round(time.time() - t0, 2),
            }

        n_contigs, n_bp, n_p6, n_r8, n_d15, n_d12, n_wrote, n_bytes, capped = (int(x) for x in m.groups())
        dmnd_hits: list[dict] = []
        bn_all_hits: list[dict] = []
        bn_ext_hits: list[dict] = []
        nhm_hits: list[dict] = []
        saved_seqs: dict[str, tuple[str, str]] = {}

        if n_wrote > 0 and surv_fa.stat().st_size > 0:
            # 2. diamond blastx (--sensitive, E <= 1e-5)
            subprocess.run([
                "diamond", "blastx",
                "-d", str(dmnd_db),
                "-q", str(surv_fa),
                "-o", str(dmnd_tsv),
                "--sensitive",
                "--evalue", "1e-5",
                "--max-target-seqs", "3",
                "--max-hsps", "0",
                "--threads", "1",
                "--block-size", "0.2",
                "--quiet",
                "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe", "qlen",
            ], check=True, timeout=180)
            if dmnd_tsv.exists():
                with dmnd_tsv.open("r", encoding="utf-8") as fh:
                    for line in fh:
                        p = line.rstrip("\n").split("\t")
                        if len(p) < 14:
                            continue
                        dmnd_hits.append({
                            "run_accession": run,
                            "study_accession": row["study_accession"],
                            "habitat_tag": row["habitat_tag"],
                            "qseqid": p[0],
                            "sseqid": p[1],
                            "pident": float(p[2]),
                            "length": int(p[3]),
                            "mismatch": int(p[4]),
                            "gapopen": int(p[5]),
                            "qstart": int(p[6]),
                            "qend": int(p[7]),
                            "sstart": int(p[8]),
                            "send": int(p[9]),
                            "evalue": float(p[10]),
                            "bitscore": float(p[11]),
                            "qframe": int(p[12]),
                            "qlen": int(p[13]),
                        })

            # 3. blastn (task=blastn, word_size=7, E <= 1e-3)
            subprocess.run([
                "blastn",
                "-task", "blastn",
                "-word_size", "7",
                "-evalue", "1e-3",
                "-db", str(bn_db),
                "-query", str(surv_fa),
                "-out", str(bn_tsv),
                "-num_threads", "1",
                "-max_target_seqs", "5",
                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen",
            ], check=True, timeout=180)
            if bn_tsv.exists():
                with bn_tsv.open("r", encoding="utf-8") as fh:
                    for line in fh:
                        p = line.rstrip("\n").split("\t")
                        if len(p) < 13:
                            continue
                        aln_len = int(p[3])
                        smin = min(int(p[8]), int(p[9]))
                        ev = float(p[10])
                        bs = float(p[11])
                        rec = {
                            "run_accession": run,
                            "study_accession": row["study_accession"],
                            "habitat_tag": row["habitat_tag"],
                            "qseqid": p[0],
                            "sseqid": p[1],
                            "pident": float(p[2]),
                            "length": aln_len,
                            "mismatch": int(p[4]),
                            "gapopen": int(p[5]),
                            "qstart": int(p[6]),
                            "qend": int(p[7]),
                            "sstart": int(p[8]),
                            "send": int(p[9]),
                            "evalue": ev,
                            "bitscore": bs,
                            "qlen": int(p[12]),
                            # Extended = hits beyond canonical 18-bp T-arm (positions ~70-100) OR strong E<=1e-4
                            "extended_non_tarm": bool(aln_len >= 25 or smin <= 65 or ev <= 1e-4 or bs >= 38.0),
                        }
                        bn_all_hits.append(rec)
                        if rec["extended_non_tarm"]:
                            bn_ext_hits.append(rec)

            # 4. Run nhmmer --max -E 10 on all diamond hits + extended blastn hits (and save their FASTA seqs!)
            want_ids = {h["qseqid"] for h in dmnd_hits} | {h["qseqid"] for h in bn_ext_hits}
            if want_ids:
                surv_map = parse_fasta_dict(surv_fa)
                with nhm_fa.open("w", encoding="utf-8") as fh:
                    for qid in sorted(want_ids):
                        if qid in surv_map:
                            hdr, seq = surv_map[qid]
                            saved_seqs[qid] = (hdr, seq)
                            fh.write(f">{qid}\n{seq}\n")
                if nhm_fa.stat().st_size > 0:
                    subprocess.run([
                        "nhmmer", "--max", "--noali", "--cpu", "1",
                        "-E", "10", "--tblout", str(nhm_tbl),
                        str(rf_hmm), str(nhm_fa),
                    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=180, check=False)
                    for h in parse_nhmmer_tbl(nhm_tbl):
                        h["run_accession"] = run
                        h["habitat_tag"] = row["habitat_tag"]
                        nhm_hits.append(h)

        # Persist hits thread-safely
        with LOCK:
            if dmnd_hits:
                with (cache / "hits_diamond.jsonl").open("a", encoding="utf-8") as fh:
                    for h in dmnd_hits:
                        fh.write(json.dumps(h) + "\n")
            if bn_all_hits:
                # Write extended hits in full, plus count short T-arm-only hits
                with (cache / "hits_blastn.jsonl").open("a", encoding="utf-8") as fh:
                    for h in bn_all_hits:
                        fh.write(json.dumps(h) + "\n")
            if nhm_hits:
                with (cache / "hits_nhmmer.jsonl").open("a", encoding="utf-8") as fh:
                    for h in nhm_hits:
                        fh.write(json.dumps(h) + "\n")
            if saved_seqs:
                hit_fa = cache / "hit_contigs.fa"
                cur_sz = hit_fa.stat().st_size if hit_fa.exists() else 0
                if cur_sz < MAX_HIT_FA_BYTES:
                    with hit_fa.open("a", encoding="utf-8") as fh:
                        for qid, (hdr, seq) in sorted(saved_seqs.items()):
                            fh.write(f">{qid} run={run} hab={row['habitat_tag']} {hdr[len(qid):].strip()}\n{seq}\n")

        return {
            "run_accession": run,
            "study_accession": row["study_accession"],
            "habitat_tag": row["habitat_tag"],
            "contigs_mb": mb,
            "status": "ok",
            "skip_reason": "",
            "n_contigs": n_contigs,
            "n_bp": n_bp,
            "n_p6": n_p6, "n_r8": n_r8, "n_d15": n_d15, "n_d12": n_d12,
            "n_surv": n_wrote,
            "surv_bytes": n_bytes,
            "capped": capped,
            "n_dmnd_hits": len(dmnd_hits),
            "n_dmnd_contigs": len({h["qseqid"] for h in dmnd_hits}),
            "n_bn_all": len(bn_all_hits),
            "n_bn_ext": len(bn_ext_hits),
            "n_bn_ext_contigs": len({h["qseqid"] for h in bn_ext_hits}),
            "n_nhm_hits": len(nhm_hits),
            "elapsed_s": round(time.time() - t0, 2),
        }
    except Exception as exc:
        return {
            "run_accession": run,
            "study_accession": row["study_accession"],
            "habitat_tag": row["habitat_tag"],
            "contigs_mb": mb,
            "status": "error",
            "skip_reason": f"{type(exc).__name__}:{str(exc)[:120]}",
            "n_contigs": 0, "n_bp": 0, "n_surv": 0, "capped": 0,
            "n_dmnd_hits": 0, "n_bn_all": 0, "n_bn_ext": 0, "n_nhm_hits": 0,
            "elapsed_s": round(time.time() - t0, 2),
        }
    finally:
        for p in (surv_fa, dmnd_tsv, bn_tsv, nhm_fa, nhm_tbl):
            p.unlink(missing_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", choices=["core", "lake_river", "all"], default="core")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--max-runs", type=int, default=0)
    args = ap.parse_args()

    cache = pillar_cache("p5_freshwater_metatranscriptomes")
    prog_path = cache / "scan_progress.jsonl"
    done_map: dict[str, dict] = {}
    if prog_path.exists():
        with prog_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                rec = json.loads(line)
                if rec.get("status") in ("ok", "skipped"):
                    done_map[rec["run_accession"]] = rec

    inv_path = DATA_DIR / "p5_metatranscriptome_inventory.tsv"
    rows = list(csv.DictReader(inv_path.open("r", encoding="utf-8"), delimiter="\t"))
    targets = []
    for r in rows:
        if r["s3_available"] != "true":
            continue
        if args.group == "core" and r["check_group"] != "core_gw_spring":
            continue
        if args.group == "lake_river" and r["check_group"] != "curated_lake_river":
            continue
        if r["run_accession"] in done_map:
            continue
        targets.append(r)

    # Sort smallest first? Wait: sort by habitat priority, then ascending size so fast runs finish early
    targets.sort(key=lambda r: (
        0 if r["habitat_tag"] == "groundwater_aquifer" else
        1 if r["habitat_tag"] == "freshwater_spring" else
        2 if r["habitat_tag"] == "geothermal_spring" else 3,
        float(r["contigs_mb"] or 0),
        r["run_accession"],
    ))
    if args.max_runs > 0:
        targets = targets[:args.max_runs]

    est_gb = sum(float(r["contigs_mb"] or 0) for r in targets if float(r["contigs_mb"] or 0) <= MAX_ZST_MB) / 1024.0
    print(f"[P5] group={args.group} already_done={len(done_map)} to_scan={len(targets)} est_zst={est_gb:.2f} GB workers={args.workers}", flush=True)

    t0 = time.time()
    n_ok = n_err = n_skip = n_cap = 0
    tot_bp = tot_contigs = tot_dmnd = tot_bn_ext = 0

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(scan_one_run, r, cache): r["run_accession"] for r in targets}
        for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            res = fut.result()
            with LOCK:
                with prog_path.open("a", encoding="utf-8") as fh:
                    fh.write(json.dumps(res) + "\n")
            if res["status"] == "ok":
                n_ok += 1
                tot_bp += res["n_bp"]
                tot_contigs += res["n_contigs"]
                tot_dmnd += res["n_dmnd_hits"]
                tot_bn_ext += res["n_bn_ext"]
                if res["capped"]:
                    n_cap += 1
                if res["n_dmnd_hits"] > 0 or res["n_bn_ext"] > 0 or res["capped"]:
                    print(f"  HIT/CAP {res['run_accession']} ({res['habitat_tag']}, {res['contigs_mb']:.1f}MB): "
                          f"dmnd={res['n_dmnd_hits']} bn_ext={res['n_bn_ext']} bn_all={res['n_bn_all']} "
                          f"nhm={res['n_nhm_hits']} cap={res['capped']} ({res['elapsed_s']}s)", flush=True)
            elif res["status"] == "skipped":
                n_skip += 1
                print(f"  SKIP {res['run_accession']}: {res['skip_reason']}", flush=True)
            else:
                n_err += 1
                print(f"  ERR  {res['run_accession']}: {res['skip_reason']}", flush=True)

            if i % 25 == 0 or i == len(targets):
                elapsed = time.time() - t0
                print(f"  PROGRESS {i}/{len(targets)} ok={n_ok} err={n_err} skip={n_skip} cap={n_cap} "
                      f"contigs={tot_contigs:,} bp={tot_bp/1e9:.2f}Gb dmnd={tot_dmnd} bn_ext={tot_bn_ext} "
                      f"elapsed={elapsed:.0f}s", flush=True)


if __name__ == "__main__":
    main()
