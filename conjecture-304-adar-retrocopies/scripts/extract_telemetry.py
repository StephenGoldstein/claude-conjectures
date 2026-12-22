#!/usr/bin/env python3
"""
Extract reproducible session/swarm compute telemetry from Antigravity CLI transcripts
and code/data inventory for Conjecture #304 METHODS.md.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path

from _paths import ROOT


def parse_ts(s: str) -> datetime | None:
    if not s:
        return None
    try:
        return datetime.fromisoformat(s.replace("Z", "+00:00"))
    except ValueError:
        return None


def analyze_transcript(path: Path, start_pattern: str | None = None, idle_gap_sec: float = 300.0) -> dict:
    records = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                records.append(json.loads(line))

    start_idx = 0
    if start_pattern:
        for i, r in enumerate(records):
            if r.get("type") == "USER_INPUT" and start_pattern in str(r.get("content", "")):
                start_idx = i
                break
    sub = records[start_idx:]

    timestamps = [parse_ts(r.get("created_at", "")) for r in sub]
    timestamps = [t for t in timestamps if t is not None]
    t0, t1 = (min(timestamps), max(timestamps)) if timestamps else (None, None)
    wall_s = (t1 - t0).total_seconds() if (t0 and t1) else 0.0

    # Active time excludes user-idle pauses (> idle_gap_sec right before USER_INPUT)
    idle_s = 0.0
    prev_ts = None
    for r in sub:
        ts = parse_ts(r.get("created_at", ""))
        if ts is None:
            continue
        if prev_ts is not None and r.get("type") == "USER_INPUT":
            gap = (ts - prev_ts).total_seconds()
            if gap > idle_gap_sec:
                idle_s += gap
        prev_ts = ts
    active_s = max(0.0, wall_s - idle_s)

    by_model: dict[str, dict] = {}
    tool_counts: Counter = Counter()
    user_turns = 0
    planner_calls = 0
    checkpoints = 0

    for r in sub:
        rtype = r.get("type")
        if rtype == "USER_INPUT":
            user_turns += 1
        elif rtype == "PLANNER_RESPONSE":
            planner_calls += 1
            m = r.get("model", "unknown")
            bm = by_model.setdefault(m, {"calls": 0, "in": 0, "cache": 0, "out": 0})
            bm["calls"] += 1
            bm["in"] += int(r.get("input_tokens") or 0)
            bm["cache"] += int(r.get("cache_read_tokens") or 0)
            bm["out"] += int(r.get("output_tokens") or 0)
            for tc in r.get("tool_calls") or []:
                tool_counts[tc.get("name", "unknown")] += 1
        elif rtype == "CHECKPOINT":
            checkpoints += 1
            bm = by_model.setdefault("checkpoint", {"calls": 0, "in": 0, "cache": 0, "out": 0})
            bm["calls"] += 1
            bm["in"] += int(r.get("input_tokens") or 0)
            bm["cache"] += int(r.get("cache_read_tokens") or 0)
            bm["out"] += int(r.get("output_tokens") or 0)

    tot_in = sum(v["in"] for v in by_model.values())
    tot_cache = sum(v["cache"] for v in by_model.values())
    tot_out = sum(v["out"] for v in by_model.values())
    tot_prompt = tot_in + tot_cache
    hit_pct = (100.0 * tot_cache / tot_prompt) if tot_prompt else 0.0

    return {
        "t0": t0,
        "t1": t1,
        "wall_s": wall_s,
        "active_s": active_s,
        "idle_s": idle_s,
        "user_turns": user_turns,
        "planner_calls": planner_calls,
        "checkpoints": checkpoints,
        "by_model": by_model,
        "tot_in": tot_in,
        "tot_cache": tot_cache,
        "tot_prompt": tot_prompt,
        "tot_out": tot_out,
        "hit_pct": hit_pct,
        "tool_counts": dict(tool_counts.most_common()),
        "total_tools": sum(tool_counts.values()),
    }


def fmt_dur(sec: float) -> str:
    s = int(round(sec))
    h, rem = divmod(s, 3600)
    m, s = divmod(rem, 60)
    return f"{h}h {m:02d}m {s:02d}s" if h else f"{m}m {s:02d}s"


def print_report(label: str, d: dict) -> None:
    print(f"=== {label} ===")
    if d["t0"] and d["t1"]:
        pst = timedelta(hours=-8)
        print(f"  Window (UTC):  {d['t0'].strftime('%Y-%m-%d %H:%M:%S')} -> {d['t1'].strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"  Window (PST):  {(d['t0']+pst).strftime('%Y-%m-%d %H:%M:%S')} -> {(d['t1']+pst).strftime('%Y-%m-%d %H:%M:%S')}")
    print(
        f"  Wall-clock:    {fmt_dur(d['wall_s'])} ({d['wall_s']/60:.1f} min) | "
        f"Active: {fmt_dur(d['active_s'])} ({d['active_s']/60:.1f} min) | "
        f"User idle: {fmt_dur(d['idle_s'])} ({d['idle_s']/60:.1f} min)"
    )
    print(f"  User turns:    {d['user_turns']} | Planner calls: {d['planner_calls']} | Checkpoints: {d['checkpoints']}")
    for m, v in sorted(d["by_model"].items()):
        tp = v["in"] + v["cache"]
        hp = (100.0 * v["cache"] / tp) if tp else 0.0
        print(f"    {m:24s}: {v['calls']:3d} calls | uncached={v['in']:9,d} | cache_read={v['cache']:10,d} | out={v['out']:7,d} | hit={hp:.2f}%")
    print(
        f"  TOTAL TOKENS:  uncached={d['tot_in']:,d} | cache_read={d['tot_cache']:,d} | "
        f"total_prompt={d['tot_prompt']:,d} ({d['hit_pct']:.2f}% hit) | output={d['tot_out']:,d}"
    )
    print(f"  Tool calls:    {d['total_tools']} -> {d['tool_counts']}")


def code_inventory() -> None:
    print("\n=== Archived Code & Data Inventory ===")
    scripts_dir = ROOT / "scripts"
    py_n = c_n = sh_n = py_loc = c_loc = sh_loc = 0
    for p in sorted(scripts_dir.iterdir()):
        if not p.is_file() or p.suffix not in (".py", ".c", ".sh"):
            continue
        loc = sum(1 for _ in open(p))
        kind = {".py": "Py", ".c": "C", ".sh": "Bash"}[p.suffix]
        print(f"  scripts/{p.name:31s} : {kind:4s} ({loc:4d} LOC)")
        if p.suffix == ".py":
            py_n += 1
            py_loc += loc
        elif p.suffix == ".c":
            c_n += 1
            c_loc += loc
        elif p.suffix == ".sh":
            sh_n += 1
            sh_loc += loc
    print(f"  TOTAL: {c_n} C ({c_loc} LOC), {sh_n} Bash ({sh_loc} LOC), {py_n} Python ({py_loc} LOC)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("main_transcript", type=Path)
    ap.add_argument("--start-pattern", default="/swarm execute #304")
    ap.add_argument("--subagent", action="append", default=[], help="Label:path_to_transcript")
    args = ap.parse_args()

    all_d = []
    d_main = analyze_transcript(args.main_transcript, start_pattern=args.start_pattern)
    print_report("Main session (session-c304-main)", d_main)
    all_d.append(d_main)

    for spec in args.subagent:
        lbl, path = spec.split(":", 1)
        d_sub = analyze_transcript(Path(path))
        print_report(f"Subagent ({lbl})", d_sub)
        all_d.append(d_sub)

    if len(all_d) > 1:
        tot_calls = sum(x["planner_calls"] for x in all_d)
        tot_cp = sum(x["checkpoints"] for x in all_d)
        tot_tools = sum(x["total_tools"] for x in all_d)
        tot_in = sum(x["tot_in"] for x in all_d)
        tot_cache = sum(x["tot_cache"] for x in all_d)
        tot_out = sum(x["tot_out"] for x in all_d)
        hit = 100.0 * tot_cache / (tot_in + tot_cache) if (tot_in + tot_cache) else 0.0
        print(
            f"\n=== COMBINED TOTAL ===\n"
            f"  Calls={tot_calls} (+{tot_cp} cp) | Tools={tot_tools} | "
            f"Uncached={tot_in:,d} | CacheRead={tot_cache:,d} ({hit:.2f}% hit) | Output={tot_out:,d}"
        )

    code_inventory()


if __name__ == "__main__":
    main()
