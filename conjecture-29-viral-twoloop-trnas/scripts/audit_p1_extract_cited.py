#!/usr/bin/env python3
"""Pass 1: Stream Logan S3 contigs for the 4 exact cited contigs and summary stats.

Streams directly from S3 via stdout -> zstd -dc -> stdin pipe.
Never writes full .zst or .fa files to disk.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, pillar_cache  # noqa: E402

CITED_TARGETS = {
    "SRR35384741": ["SRR35384741_214819"],
    "ERR3281027": ["ERR3281027_59508"],
    "SRR29948366": ["SRR29948366_660856"],
    "SRR39021949": ["SRR39021949_175216"],
}


def stream_run_extract(run: str, target_ids: list[str]) -> tuple[dict, dict[str, tuple[str, str]]]:
    t0 = time.time()
    target_set = set(target_ids)
    found: dict[str, tuple[str, str]] = {}
    stats = {
        "run": run,
        "target_ids": target_ids,
        "n_contigs": 0,
        "total_bp": 0,
        "max_len": 0,
        "n_ge_1kb": 0,
        "n_ge_5kb": 0,
        "found_ids": [],
        "elapsed_s": 0.0,
        "error": None,
    }
    cmd = f"aws s3 cp --no-sign-request s3://logan-pub/c/{run}/{run}.contigs.fa.zst - | zstd -dc"
    proc = subprocess.Popen(
        cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1024 * 1024
    )
    assert proc.stdout is not None
    cur_header = ""
    cur_id = ""
    cur_seq_parts: list[str] = []
    keep = False

    def flush() -> None:
        nonlocal cur_header, cur_id, cur_seq_parts, keep
        if not cur_id:
            return
        seq = "".join(cur_seq_parts)
        L = len(seq)
        stats["n_contigs"] += 1
        stats["total_bp"] += L
        if L > stats["max_len"]:
            stats["max_len"] = L
        if L >= 1000:
            stats["n_ge_1kb"] += 1
        if L >= 5000:
            stats["n_ge_5kb"] += 1
        if keep:
            found[cur_id] = (cur_header, seq)
            print(f"  [FOUND] {cur_id} len={L} bp header={cur_header[:100]}", flush=True)
        cur_header = ""
        cur_id = ""
        cur_seq_parts = []
        keep = False

    try:
        for line in proc.stdout:
            if line.startswith(">"):
                flush()
                cur_header = line[1:].strip()
                cur_id = cur_header.split()[0]
                keep = cur_id in target_set
            else:
                if keep:
                    cur_seq_parts.append(line.strip())
                else:
                    # avoid joining huge non-target strings; track length via lightweight stub
                    cur_seq_parts.append(line.strip())
        flush()
        proc.wait()
        stderr_txt = proc.stderr.read().strip() if proc.stderr else ""
        if proc.returncode != 0:
            stats["error"] = f"rc={proc.returncode}: {stderr_txt[:300]}"
    except Exception as exc:
        proc.kill()
        stats["error"] = str(exc)

    stats["found_ids"] = sorted(found.keys())
    stats["elapsed_s"] = round(time.time() - t0, 2)
    return stats, found


def main() -> None:
    cache_dir = pillar_cache("p1_contigs_trna_structure")
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    out_fa = DATA_DIR / "p1_cited_contigs.fa"
    out_stats = cache_dir / "pass1_stats.json"

    all_stats = []
    all_found: dict[str, tuple[str, str]] = {}
    for run, targets in CITED_TARGETS.items():
        print(f"Streaming {run} looking for {targets}...", flush=True)
        st, found = stream_run_extract(run, targets)
        all_stats.append(st)
        all_found.update(found)
        print(
            f"  Done {run}: n={st['n_contigs']} bp={st['total_bp']} max={st['max_len']} "
            f"found={st['found_ids']} err={st['error']} ({st['elapsed_s']}s)",
            flush=True,
        )

    with out_fa.open("w") as fh:
        for cid, (hdr, seq) in sorted(all_found.items()):
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    with out_stats.open("w") as fh:
        json.dump(all_stats, fh, indent=2, allow_nan=False)

    print(f"Wrote {len(all_found)} contigs to {out_fa.name} ({out_fa.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
