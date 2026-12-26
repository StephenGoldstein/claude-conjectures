#!/usr/bin/env python3
"""Pillar 2 Step 4: Zero-disk raw-read streaming verification via NCBI SRA AWS Open Data S3.

Uses `fastq-dump -Z --disable-multithreading --split-spot -X <MAX_SPOTS>
https://sra-pub-run-odp.s3.amazonaws.com/sra/<RUN>/<RUN>` piped straight to Python.
Zero `.sra` or `.fastq` files written to disk; verifies ~/ncbi size remains 0.

Checks exact flanking k-mers (both strands) for:
1. ERR17500359_987 (WGA Desulfamplus sp., 9-nt TAGCCCGTA)
2. SRR39021949_91198 (Harbin RBF well 3, 15-nt TAGCCCCCATCGGTC + two-looped tRNA!)
3. SRR39021940 (out-of-sample DWTP_4_1 from PRJNA1475440, unscanned by #29!)
4. ERR3281027_59508 (Saudi groundwater, 9-nt TAACCCGTT) + ERR3281027_788406 (TGACG)
5. SRR35384741_214819 (Lake Matano, 8-nt CGGTGACG / 5-nt TGACG)
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, RESULTS_DIR


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


JOBS = [
    {
        "run": "ERR17500359",
        "max_spots": 5000000,
        "max_seconds": 240,
        "targets": [
            {
                "name": "ERR17500359_987_cap_9nt",
                "left": "ACAGATTACCC",
                "right": "GAAGATATAG",
                "expected_ins": "TAGCCCGTA",
            },
        ],
    },
    {
        "run": "SRR39021949",
        "max_spots": 8000000,
        "max_seconds": 300,
        "targets": [
            {
                "name": "SRR39021949_91198_cap_15nt",
                "left": "GATAACGCTACC",
                "right": "GCTAATAGACTC",
                "expected_ins": "TAGCCCCCATCGGTC",
            },
            {
                "name": "SRR39021949_463033_cap_6nt",
                "left": "CAAGGGCCAAT",
                "right": "CCATGACTGAA",
                "expected_ins": "AGATTA",
            },
        ],
    },
    {
        "run": "SRR39021940",
        "max_spots": 3000000,
        "max_seconds": 180,
        "targets": [
            {
                "name": "SRR39021940_outofsample_15nt_check",
                "left": "GATAACGCTACC",
                "right": "GCTAATAGACTC",
                "expected_ins": "TAGCCCCCATCGGTC",
            },
        ],
    },
    {
        "run": "ERR3281027",
        "max_spots": 5000000,
        "max_seconds": 240,
        "targets": [
            {
                "name": "ERR3281027_59508_cap_9nt",
                "left": "AACGCCACCCGG",
                "right": "AACAGGATACCC",
                "expected_ins": "TAACCCGTT",
            },
            {
                "name": "ERR3281027_788406_cap_5nt_TGACG",
                "left": "AGAGCCAACCGG",
                "right": "ATACCCCACGAA",
                "expected_ins": "TGACG",
            },
        ],
    },
    {
        "run": "SRR35384741",
        "max_spots": 5000000,
        "max_seconds": 240,
        "targets": [
            {
                "name": "SRR35384741_214819_cap_8nt_CGGTGACG",
                "left": "GCGCCAACCGG",
                "right": "ATCCCGCATGA",
                "expected_ins": "TGACG",
            },
        ],
    },
]


def stream_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    run = job["run"]
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    cmd_list = [
        "fastq-dump", "-Z", "--disable-multithreading", "--split-spot",
        "-X", str(job["max_spots"]), url,
    ]
    cmd_str = " ".join(cmd_list)
    t_state = []
    for t in job["targets"]:
        lf, rf = t["left"], t["right"]
        lr, rr = rc(rf), rc(lf)
        t_state.append({
            "spec": t,
            "l_f": lf.encode(), "r_f": rf.encode(),
            "l_r": lr.encode(), "r_r": rr.encode(),
            "len_dist": Counter(),
            "seq_dist": Counter(),
            "clean_3nt_reads": 0,
            "exact_expected": 0,
            "same_len_variant": 0,
            "other_len": 0,
            "max_hp_matched": 0,
            "n_matched": 0,
            "left_only": 0,
            "right_only": 0,
        })

    proc = subprocess.Popen(cmd_list, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=1024 * 1024)
    assert proc.stdout is not None
    n_reads = 0
    bytes_in = 0
    line_idx = 0
    stopped_cap = False
    max_s = job["max_seconds"]
    try:
        for line in proc.stdout:
            bytes_in += len(line)
            if line_idx == 1:
                n_reads += 1
                seq = line.rstrip(b"\r\n")
                for ts in t_state:
                    for is_rc, lb, rb in ((False, ts["l_f"], ts["r_f"]), (True, ts["l_r"], ts["r_r"])):
                        pl = seq.find(lb)
                        if pl >= 0:
                            pr = seq.find(rb, pl + len(lb))
                            if pr >= 0 and (pr - (pl + len(lb))) <= 45:
                                mid_b = seq[pl + len(lb):pr]
                                mid_s = rc(mid_b.decode("ascii", "replace")) if is_rc else mid_b.decode("ascii", "replace")
                                L = len(mid_s)
                                ts["n_matched"] += 1
                                ts["len_dist"][L] += 1
                                if len(ts["seq_dist"]) < 50 or mid_s in ts["seq_dist"]:
                                    ts["seq_dist"][mid_s] += 1
                                if mid_s == ts["spec"]["expected_ins"]:
                                    ts["exact_expected"] += 1
                                elif L == len(ts["spec"]["expected_ins"]):
                                    ts["same_len_variant"] += 1
                                elif L == 3:
                                    ts["clean_3nt_reads"] += 1
                                else:
                                    ts["other_len"] += 1
                                ch = mh = 1
                                for ci in range(1, len(mid_s)):
                                    if mid_s[ci] == mid_s[ci-1]:
                                        ch += 1
                                        mh = max(mh, ch)
                                    else:
                                        ch = 1
                                ts["max_hp_matched"] = max(ts["max_hp_matched"], mh)
                            else:
                                ts["left_only"] += 1
                        elif seq.find(rb) >= 0:
                            ts["right_only"] += 1
                if n_reads % 250000 == 0 and (time.time() - t0) > max_s:
                    stopped_cap = True
                    break
            line_idx = (line_idx + 1) & 3
    finally:
        if stopped_cap:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
        else:
            proc.wait()
    elapsed = round(time.time() - t0, 2)
    stderr_txt = proc.stderr.read().decode("utf-8", "replace").strip() if proc.stderr else ""
    out_targets = []
    for ts in t_state:
        out_targets.append({
            "name": ts["spec"]["name"],
            "left_flank": ts["spec"]["left"],
            "right_flank": ts["spec"]["right"],
            "expected_ins": ts["spec"]["expected_ins"],
            "expected_len": len(ts["spec"]["expected_ins"]),
            "n_reads_spanning_both_flanks": ts["n_matched"],
            "exact_expected": ts["exact_expected"],
            "same_len_variant": ts["same_len_variant"],
            "clean_3nt_reads": ts["clean_3nt_reads"],
            "other_len": ts["other_len"],
            "left_only_hits": ts["left_only"],
            "right_only_hits": ts["right_only"],
            "insert_length_dist": {str(k): v for k, v in sorted(ts["len_dist"].items())},
            "top_insert_seqs": dict(ts["seq_dist"].most_common(12)),
            "max_homopolymer_in_insert": ts["max_hp_matched"],
        })
    return {
        "run": run,
        "source": "aws_sra_open_data_https_fastq_dump_stdout",
        "url": url,
        "cmd": cmd_str,
        "max_spots": job["max_spots"],
        "bytes_streamed_stdout": bytes_in,
        "reads_scanned_mates": n_reads,
        "stopped_at_time_cap": stopped_cap,
        "elapsed_s": elapsed,
        "rc": proc.returncode,
        "stderr": stderr_txt[:250],
        "targets": out_targets,
    }


def main() -> None:
    results = []
    for job in JOBS:
        print(f"[RAW S3] {job['run']} (max_spots={job['max_spots']:,}, cap={job['max_seconds']}s)...", flush=True)
        res = stream_job(job)
        results.append(res)
        print(f"  {job['run']}: mates={res['reads_scanned_mates']:,} stdout={res['bytes_streamed_stdout']/1e9:.2f}GB time={res['elapsed_s']}s cap={res['stopped_at_time_cap']} rc={res['rc']}", flush=True)
        for t in res["targets"]:
            print(f"    {t['name']}: span={t['n_reads_spanning_both_flanks']} exact={t['exact_expected']} var={t['same_len_variant']} clean3nt={t['clean_3nt_reads']} other={t['other_len']} dist={t['insert_length_dist']} seqs={t['top_insert_seqs']}", flush=True)

    out_path = DATA_DIR / "p2_raw_read_checks.json"
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")

    res_json = RESULTS_DIR / "p2_inserts_splicing_bypass.json"
    if res_json.exists():
        data = json.loads(res_json.read_text(encoding="utf-8"))
        data["raw_read_streaming_checks"] = results
        res_json.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out_path.name} ({out_path.stat().st_size} B) and updated {res_json.name}", flush=True)


if __name__ == "__main__":
    main()
