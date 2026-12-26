#!/usr/bin/env python3
"""Pillar 2 Step 2a: Fetch cited seed contigs from Logan S3 via stdin pipe.

Never writes .zst or full .fa files to disk. Terminates the stream as soon as
the target contig ID is recovered (except SRR39021949 where we record whether
the exact ID exists).
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

TARGETS = {
    "ERR3281027": "ERR3281027_59508",
    "SRR35384741": "SRR35384741_214819",
    "SRR29948366": "SRR29948366_660856",
    "SRR39021949": "SRR39021949_175216",
}


def fetch_contig(run: str, target_id: str) -> tuple[dict, tuple[str, str] | None]:
    t0 = time.time()
    cmd = [
        "bash", "-c",
        f"set -o pipefail; aws s3 cp --no-sign-request s3://logan-pub/c/{run}/{run}.contigs.fa.zst - | zstd -dc"
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=1024 * 1024)
    assert proc.stdout is not None
    found = None
    cur_hdr = b""
    cur_id = ""
    keep = False
    buf: list[bytes] = []
    n_seen = 0
    bytes_read = 0
    early_stop = False
    target_b = target_id.encode()

    try:
        for raw in proc.stdout:
            bytes_read += len(raw)
            if raw.startswith(b">"):
                if keep:
                    found = (cur_hdr.decode("utf-8", "replace").strip(), b"".join(buf).decode("ascii", "replace"))
                    early_stop = True
                    break
                n_seen += 1
                hdr = raw[1:]
                sp = hdr.find(b" ")
                cid = hdr[:sp] if sp != -1 else hdr.strip()
                if cid == target_b:
                    keep = True
                    cur_hdr = hdr
                    cur_id = target_id
                    buf = []
            elif keep:
                buf.append(raw.strip())
        if not early_stop and keep:
            found = (cur_hdr.decode("utf-8", "replace").strip(), b"".join(buf).decode("ascii", "replace"))
    finally:
        if early_stop:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
        else:
            proc.wait()

    info = {
        "run": run,
        "target_id": target_id,
        "found": found is not None,
        "length_bp": len(found[1]) if found else 0,
        "header": found[0] if found else None,
        "contigs_scanned": n_seen,
        "bytes_streamed_decompressed": bytes_read,
        "early_stop": early_stop,
        "elapsed_s": round(time.time() - t0, 2),
        "rc": proc.returncode,
    }
    return info, found


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    out_fa = DATA_DIR / "p2_seed_contigs.fa"
    out_meta = cache / "p2_seed_fetch_stats.json"

    # Reuse P1's extracted contigs if already present and complete
    p1_fa = DATA_DIR / "p1_cited_contigs.fa"
    existing: dict[str, tuple[str, str]] = {}
    if p1_fa.exists() and p1_fa.stat().st_size > 0:
        cur_h = ""
        cur_s: list[str] = []
        with p1_fa.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur_h:
                        existing[cur_h.split()[0]] = (cur_h, "".join(cur_s))
                    cur_h = line[1:].strip()
                    cur_s = []
                else:
                    cur_s.append(line.strip())
            if cur_h:
                existing[cur_h.split()[0]] = (cur_h, "".join(cur_s))
        print(f"Loaded {len(existing)} contigs from {p1_fa.name}: {sorted(existing.keys())}")

    stats = []
    recovered: dict[str, tuple[str, str]] = {}
    for run, tid in TARGETS.items():
        if tid in existing:
            hdr, seq = existing[tid]
            recovered[tid] = (hdr, seq)
            stats.append({"run": run, "target_id": tid, "found": True, "source": "p1_cited_contigs.fa", "length_bp": len(seq), "header": hdr})
            print(f"[REUSED] {tid} len={len(seq)} bp", flush=True)
            continue
        print(f"[STREAM] {run} -> {tid} ...", flush=True)
        info, rec = fetch_contig(run, tid)
        stats.append(info)
        if rec:
            recovered[tid] = rec
            print(f"  FOUND {tid} len={info['length_bp']} bp after {info['contigs_scanned']} contigs, {info['bytes_streamed_decompressed']/1e6:.1f} MB decomp, {info['elapsed_s']}s", flush=True)
        else:
            print(f"  NOT FOUND {tid} after {info['contigs_scanned']} contigs, {info['bytes_streamed_decompressed']/1e6:.1f} MB decomp, {info['elapsed_s']}s", flush=True)

    with out_fa.open("w", encoding="utf-8") as fh:
        for tid, (hdr, seq) in sorted(recovered.items()):
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i+80] + "\n")

    with out_meta.open("w", encoding="utf-8") as fh:
        json.dump(stats, fh, indent=2, allow_nan=False)
    print(f"Wrote {out_fa.name} ({out_fa.stat().st_size} B) with {len(recovered)} contigs")


if __name__ == "__main__":
    main()
