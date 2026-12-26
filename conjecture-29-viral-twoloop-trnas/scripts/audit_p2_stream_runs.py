#!/usr/bin/env python3
"""Pillar 2 Step 2b: Stream Logan S3 contigs one at a time via stdin pipe and
harvest capsid (~289 aa) and decoration (~141 aa) homolog contigs.

Strict disk/RAM controls:
- Streams `aws s3 cp --no-sign-request s3://logan-pub/c/<RUN>/<RUN>.contigs.fa.zst - | zstd -dc`.
- Processes in 15 MB temporary batches inside C29_CACHE/p2_inserts_splicing_bypass/
  and immediately deletes each batch after `diamond blastx`.
- Never writes full .zst or .fa files to disk.
- Supports resume (skips runs already recorded in cache/p2_stream_stats.json).
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

# Stage 1 runs build an expanded diverse protein DB for higher sensitivity in Stage 2
STAGE1_RUNS = [
    "ERR17500359",   # 10 MB (WGA Desulfamplus sp.)
    "ERR3281027",    # 324 MB (Saudi groundwater, cited 9-nt + tRNA)
    "SRR29948366",   # 242 MB (Jiangxi, cited 9-nt + tRNA)
    "SRR35384741",   # 433 MB (Lake Matano, cited 8-nt + tRNA)
    "SRR12852557",   # 417 MB (Manatee Springs)
]

STAGE2_RUNS = [
    # Remaining Manatee Springs (note: SRR12852572 has no contigs.fa.zst on Logan S3, only 2.06 GB unitigs)
    "SRR12852560",
    "SRR12852574",
    "SRR12852575",
    # Remaining 16 unique 8-nt runs
    "ERR3281021",
    "ERR3281029",
    "SRR12852579",
    "SRR10520207",
    "SRR15927530",
    "SRR23882320",
    "SRR35363256",
    "SRR35384393",
    "SRR22387764",
    "SRR35384459",
    "SRR35384740",
    "SRR7616076",
    "SRR7616090",
    "SRR7617176",
    "SRR7617220",
    "SRR8535442",
    # Other focal runs
    "SRR16110263",
    "SRR39021949",
]

BATCH_BYTES = 18 * 1024 * 1024  # 18 MB uncompressed batch
MAX_CAP_PER_RUN = 1500          # cap stored contigs per run to keep disk tiny
MIN_CONTIG_LEN = 300
MAX_CONTIG_LEN = 80000          # keep up to 80 kb contigs intact for flanking tRNA checks


def make_dmnd(faa_path: Path, dmnd_path: Path) -> None:
    subprocess.run(
        ["diamond", "makedb", "--in", str(faa_path), "-d", str(dmnd_path), "--quiet"],
        check=True,
    )


def run_diamond_batch(batch_fa: Path, dmnd_path: Path, out_tsv: Path, batch_seqs: dict[str, tuple[str, str]]) -> dict[str, list[str]]:
    cmd = [
        "diamond", "blastx",
        "-d", str(dmnd_path),
        "-q", str(batch_fa),
        "-o", str(out_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe",
        "--evalue", "1e-3",
        "--max-target-seqs", "1",
        "--sensitive",
        "--threads", "4",
        "--block-size", "0.4",
        "--index-chunks", "1",
        "--quiet",
    ]
    subprocess.run(cmd, check=True)
    hits: dict[str, list[str]] = {}
    if out_tsv.exists():
        with out_tsv.open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 13:
                    continue
                qid = parts[0]
                if qid not in hits:
                    hits[qid] = parts
        out_tsv.unlink(missing_ok=True)
    return hits


def stream_one_run(
    run: str,
    dmnd_path: Path,
    cache: Path,
    hit_fa_fh,
    hit_tsv_fh,
    s3_subpath: str = "c",
    filename_suffix: str = "contigs.fa.zst",
) -> dict:
    t0 = time.time()
    batch_fa = cache / "_batch.fa"
    out_tsv = cache / "_batch.tsv"
    cmd = [
        "bash", "-c",
        f"set -o pipefail; aws s3 cp --no-sign-request s3://logan-pub/{s3_subpath}/{run}/{run}.{filename_suffix} - | zstd -dc",
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=1024 * 1024)
    assert proc.stdout is not None

    n_contigs = 0
    total_bp = 0
    n_short_skipped = 0
    n_batches = 0
    n_hits = 0
    n_kept = 0
    bytes_in = 0
    kept_bytes = 0

    batch_seqs: dict[str, tuple[str, str]] = {}
    batch_size = 0
    cur_hdr = ""
    cur_id = ""
    cur_parts: list[str] = []

    def flush_batch() -> None:
        nonlocal n_batches, n_hits, n_kept, batch_size, kept_bytes
        if not batch_seqs:
            return
        n_batches += 1
        with batch_fa.open("w", encoding="utf-8") as bfh:
            for cid, (_, seq) in batch_seqs.items():
                bfh.write(f">{cid}\n{seq}\n")
        hits = run_diamond_batch(batch_fa, dmnd_path, out_tsv, batch_seqs)
        batch_fa.unlink(missing_ok=True)
        n_hits += len(hits)
        for qid, parts in hits.items():
            if n_kept >= MAX_CAP_PER_RUN:
                break
            hdr, seq = batch_seqs[qid]
            n_kept += 1
            hit_tsv_fh.write(run + "\t" + "\t".join(parts) + f"\t{len(seq)}\t{hdr}\n")
            hit_fa_fh.write(f">{qid} run={run} len={len(seq)} ref={parts[1]} e={parts[10]} bs={parts[11]}\n")
            for i in range(0, len(seq), 80):
                hit_fa_fh.write(seq[i:i+80] + "\n")
            kept_bytes += len(seq)
        batch_seqs.clear()
        batch_size = 0

    def finish_contig() -> None:
        nonlocal n_contigs, total_bp, n_short_skipped, batch_size
        if not cur_id:
            return
        seq = "".join(cur_parts)
        L = len(seq)
        n_contigs += 1
        total_bp += L
        if L < MIN_CONTIG_LEN or L > MAX_CONTIG_LEN:
            n_short_skipped += 1
            return
        batch_seqs[cur_id] = (cur_hdr, seq)
        batch_size += L + len(cur_id) + 4
        if batch_size >= BATCH_BYTES:
            flush_batch()

    err_msg = None
    try:
        for raw in proc.stdout:
            bytes_in += len(raw)
            if raw.startswith(b">"):
                finish_contig()
                cur_hdr = raw[1:].decode("utf-8", "replace").strip()
                cur_id = cur_hdr.split()[0]
                cur_parts = []
            else:
                cur_parts.append(raw.decode("ascii", "replace").strip())
        finish_contig()
        flush_batch()
        proc.wait()
        stderr_txt = proc.stderr.read().decode("utf-8", "replace").strip() if proc.stderr else ""
        if proc.returncode != 0:
            err_msg = f"rc={proc.returncode}: {stderr_txt[:300]}"
    except Exception as exc:
        proc.kill()
        proc.wait()
        err_msg = str(exc)
    finally:
        batch_fa.unlink(missing_ok=True)
        out_tsv.unlink(missing_ok=True)

    hit_fa_fh.flush()
    hit_tsv_fh.flush()
    return {
        "run": run,
        "s3_key": f"s3://logan-pub/{s3_subpath}/{run}/{run}.{filename_suffix}",
        "n_contigs": n_contigs,
        "n_short_or_huge_skipped": n_short_skipped,
        "total_bp": total_bp,
        "bytes_decompressed_streamed": bytes_in,
        "n_batches": n_batches,
        "n_hits": n_hits,
        "n_kept": n_kept,
        "kept_bp": kept_bytes,
        "elapsed_s": round(time.time() - t0, 2),
        "error": err_msg,
    }


def build_expanded_seeds(base_seeds_faa: Path, hit_tsv: Path, hit_fa: Path, expanded_faa: Path, max_per_family: int = 80) -> dict:
    """Extract diverse high-confidence translated segments from Stage 1 hits to boost Stage 2 recall."""
    # Start with all base seeds
    seqs: dict[str, str] = {}
    cur = ""
    buf: list[str] = []
    with base_seeds_faa.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur:
            seqs[cur] = "".join(buf)

    # Load hit contigs
    contigs: dict[str, str] = {}
    cur = ""
    buf = []
    with hit_fa.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    contigs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur:
            contigs[cur] = "".join(buf)

    # Pick diverse hits spanning pident 30-90%, bitscore >= 60
    cap_added = 0
    dec_added = 0
    seen_kmer: set[str] = set()
    rows = []
    with hit_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 14:
                continue
            run, qid, sid, pident, length, _, _, qs, qe, ss, se, ev, bs, qframe = p[:14]
            try:
                pid_f = float(pident)
                len_i = int(length)
                bs_f = float(bs)
                qs_i, qe_i = int(qs), int(qe)
            except ValueError:
                continue
            if bs_f < 60 or len_i < 80 or pid_f > 92:
                continue
            fam = "cap" if sid.startswith("cap_") else "dec"
            rows.append((fam, pid_f, bs_f, qid, qs_i, qe_i))

    # Sort to spread across identity range
    rows.sort(key=lambda x: (x[0], round(x[1] / 5), -x[2]))
    for fam, pid_f, bs_f, qid, qs_i, qe_i in rows:
        if fam == "cap" and cap_added >= max_per_family:
            continue
        if fam == "dec" and dec_added >= max_per_family:
            continue
        dna = contigs.get(qid)
        if not dna:
            continue
        if qs_i < qe_i:
            sub = dna[max(0, qs_i - 1):min(len(dna), qe_i)]
            aa = str(Seq(sub[:len(sub)//3*3]).translate())
        else:
            sub = str(Seq(dna[max(0, qe_i - 1):min(len(dna), qs_i)]).reverse_complement())
            aa = str(Seq(sub[:len(sub)//3*3]).translate())
        aa = aa.replace("*", "X")
        if len(aa) < 80:
            continue
        # Simple diversity dedup on 12-mers
        kmers = {aa[i:i+12] for i in range(0, len(aa) - 11, 6)}
        if len(kmers & seen_kmer) > max(2, len(kmers) // 3):
            continue
        seen_kmer.update(kmers)
        seqs[f"{fam}_exp_{qid}"] = aa
        if fam == "cap":
            cap_added += 1
        else:
            dec_added += 1

    with expanded_faa.open("w", encoding="utf-8") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n{v}\n")
    return {"base_seeds": 8, "cap_added": cap_added, "dec_added": dec_added, "total_seeds": len(seqs)}


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    base_faa = DATA_DIR / "p2_seed_proteins.faa"
    base_dmnd = cache / "p2_base_seeds"
    exp_faa = cache / "p2_expanded_seeds.faa"
    exp_dmnd = cache / "p2_expanded_seeds"
    hit_fa = cache / "p2_hit_contigs.fa"
    hit_tsv = cache / "p2_hit_table.tsv"
    stats_json = cache / "p2_stream_stats.json"

    stats: list[dict] = []
    done_runs: set[str] = set()
    if stats_json.exists():
        stats = json.loads(stats_json.read_text(encoding="utf-8"))
        done_runs = {s["run"] for s in stats if not s.get("error")}
        print(f"Resuming: {len(done_runs)} runs already done: {sorted(done_runs)}", flush=True)

    make_dmnd(base_faa, base_dmnd)

    mode = "a" if hit_fa.exists() and done_runs else "w"
    with hit_fa.open(mode, encoding="utf-8") as fa_fh, hit_tsv.open(mode, encoding="utf-8") as tsv_fh:
        print("=== STAGE 1: base 8 seeds ===", flush=True)
        for run in STAGE1_RUNS:
            if run in done_runs:
                continue
            print(f"[S1] Streaming {run} ...", flush=True)
            st = stream_one_run(run, base_dmnd.with_suffix(".dmnd"), cache, fa_fh, tsv_fh)
            st["stage"] = 1
            stats.append(st)
            stats_json.write_text(json.dumps(stats, indent=2, allow_nan=False), encoding="utf-8")
            print(f"  {run}: contigs={st['n_contigs']} hits={st['n_hits']} kept={st['n_kept']} bp_kept={st['kept_bp']} {st['elapsed_s']}s err={st['error']}", flush=True)

    exp_info = build_expanded_seeds(base_faa, hit_tsv, hit_fa, exp_faa, max_per_family=80)
    print(f"Expanded seed DB: {exp_info}", flush=True)
    make_dmnd(exp_faa, exp_dmnd)

    with hit_fa.open("a", encoding="utf-8") as fa_fh, hit_tsv.open("a", encoding="utf-8") as tsv_fh:
        print("=== STAGE 2: expanded seeds ===", flush=True)
        for run in STAGE2_RUNS:
            if run in done_runs:
                continue
            # Safety guard on cache size (keep < 140 MB)
            cur_mb = sum(p.stat().st_size for p in cache.rglob("*") if p.is_file()) / (1024 * 1024)
            if cur_mb > 135:
                print(f"  [STOP] cache reached {cur_mb:.1f} MB (>135 MB limit)!", flush=True)
                break
            print(f"[S2] Streaming {run} (cache={cur_mb:.1f} MB) ...", flush=True)
            st = stream_one_run(run, exp_dmnd.with_suffix(".dmnd"), cache, fa_fh, tsv_fh)
            st["stage"] = 2
            stats.append(st)
            stats_json.write_text(json.dumps(stats, indent=2, allow_nan=False), encoding="utf-8")
            print(f"  {run}: contigs={st['n_contigs']} hits={st['n_hits']} kept={st['n_kept']} bp_kept={st['kept_bp']} {st['elapsed_s']}s err={st['error']}", flush=True)

    cur_mb = sum(p.stat().st_size for p in cache.rglob("*") if p.is_file()) / (1024 * 1024)
    print(f"DONE! Total runs={len(stats)} total_hits={sum(s['n_hits'] for s in stats)} total_kept={sum(s['n_kept'] for s in stats)} cache={cur_mb:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
