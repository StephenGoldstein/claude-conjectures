#!/usr/bin/env python3
import concurrent.futures, subprocess, time, re

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import resolve_binary as _resolve_binary
U1498_BIN = _resolve_binary("u1498_scan")
runs = ["SRR12063542", "SRR12063566", "SRR12063567", "SRR12063576", "SRR12063599", "SRR12063619"]

def scan(acc):
    t0 = time.time()
    cmd = f"curl -sL --retry 2 https://logan-pub.s3.amazonaws.com/u/{acc}/{acc}.unitigs.fa.zst | zstd -dc | '{U1498_BIN}' '{acc}'"
    try:
        p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=180)
        return acc, [l for l in p.stdout.splitlines() if l], time.time() - t0, None
    except Exception as e:
        return acc, [], time.time() - t0, str(e)

with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    for acc, lines, dt, err in ex.map(scan, runs):
        if err:
            print(f"[{acc}] ERROR after {dt:.1f}s: {err}", flush=True)
            continue
        # Strictly filter to true phage h45 or clade 1450-1542 16S unitigs (skip TAGGGCTACT chloroplasts!)
        good = []
        for l in lines:
            p = l.split("\t")
            seq = p[4]
            if "TAGGGCTACT" in seq or "TAGGGGTACT" in seq or "TAGGGCCACT" in seq or "AAATAACTCC" in seq:
                continue
            if any(k in seq for k in ["TAGGGGTACCG", "TAGGGGTAGCG", "GGAAGGTGCCCCTGG", "GGAAGGTGTCCCTGG", "GGAAGCTGTCCCTGG", "GATGACTGGGGTAAAGTCG", "AGTGACTGGGGTAAAGTCG", "GGCGACTGGGGTAAAGTCG", "GGCGTTCACCACAGT", "GAAGTTCACCACAGT", "GCGCCGACCACAGTA", "CCATGGAAGTTGTT", "CCATGGAAGTTGTC"]):
                good.append(l)
        print(f"[{acc}] {dt:.1f}s | {len(good)} clade/phage unitigs (of {len(lines)} raw):", flush=True)
        for l in good[:20]:
            p = l.split("\t")
            print(f"   {p[2]:18s} | {p[3][:24]:24s} | {p[4]}", flush=True)
