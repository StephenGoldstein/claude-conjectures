#!/usr/bin/env python3
"""
Extract reproducible session/subagent compute telemetry from Antigravity CLI
transcripts and code/data inventory for Conjecture #278 METHODS.md.
"""
from __future__ import annotations

import json
import os
from collections import Counter
from datetime import datetime
from pathlib import Path

from _paths import CONJ_DIR

ROOT = Path(CONJ_DIR)


def parse_ts(s: str) -> datetime | None:
    if not s:
        return None
    try:
        return datetime.fromisoformat(s.replace("Z", "+00:00"))
    except ValueError:
        return None


def analyze_transcript(path: Path) -> dict:
    records = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                records.append(json.loads(line))
    timestamps = [parse_ts(r.get("created_at", "")) for r in records]
    timestamps = [t for t in timestamps if t is not None]
    t0, t1 = (min(timestamps), max(timestamps)) if timestamps else (None, None)
    wall_s = (t1 - t0).total_seconds() if (t0 and t1) else 0.0

    planner_calls = 0
    checkpoints = 0
    tot_in = tot_cache = tot_out = 0
    tools: Counter = Counter()
    models: Counter = Counter()
    for r in records:
        rt = r.get("type")
        if rt == "PLANNER_RESPONSE":
            planner_calls += 1
            models[r.get("model", "unknown")] += 1
            tot_in += int(r.get("input_tokens") or 0)
            tot_cache += int(r.get("cache_read_tokens") or 0)
            tot_out += int(r.get("output_tokens") or 0)
            for tc in r.get("tool_calls") or []:
                tools[tc.get("name", "unknown")] += 1
        elif rt == "CHECKPOINT":
            checkpoints += 1
            tot_in += int(r.get("input_tokens") or 0)
            tot_cache += int(r.get("cache_read_tokens") or 0)
            tot_out += int(r.get("output_tokens") or 0)
    tot_prompt = tot_in + tot_cache
    hit_pct = (100.0 * tot_cache / tot_prompt) if tot_prompt else 0.0
    return {
        "wall_min": wall_s / 60.0,
        "planner_calls": planner_calls,
        "checkpoints": checkpoints,
        "total_tools": sum(tools.values()),
        "tot_in": tot_in,
        "tot_cache": tot_cache,
        "tot_out": tot_out,
        "hit_pct": hit_pct,
        "models": dict(models),
    }


def main():
    brain = Path(os.path.expanduser("~/.gemini/antigravity-cli/brain"))
    sessions = [
        ("session-c278-main", "f4c751f8-c3e6-4417-ab43-16af1da1fdac"),
        ("worker-1-struct", "80cdc90d-0dc6-47f8-94c1-34c61ae9a5e6"),
        ("worker-2-hmm", "674786f7-21e5-4417-9b61-8f5da81c733a"),
        ("worker-3-defense", "15128cf4-e91a-43bf-8a4c-2de779ae82b6"),
        ("worker-4-followups", "52da05a3-97b5-4781-8dc4-0cb62a530e35"),
    ]
    print("=== ACTIVE RUN TELEMETRY ===")
    totals = [0, 0, 0, 0, 0, 0]
    for label, cid in sessions:
        p = brain / cid / ".system_generated/logs/transcript.jsonl"
        if not p.exists():
            print(f"{label}: missing")
            continue
        t = analyze_transcript(p)
        print(
            f"{label:20s} | {t['wall_min']:5.1f}m | {t['planner_calls']:3d} (+{t['checkpoints']} cp) | "
            f"{t['total_tools']:3d} tools | {t['tot_in']:,} in | {t['tot_cache']:,} cache ({t['hit_pct']:.2f}%) | "
            f"{t['tot_out']:,} out | models={t['models']}"
        )
        totals[0] += t["planner_calls"]
        totals[1] += t["checkpoints"]
        totals[2] += t["total_tools"]
        totals[3] += t["tot_in"]
        totals[4] += t["tot_cache"]
        totals[5] += t["tot_out"]
    tp = totals[3] + totals[4]
    print(f"TOTAL (5 agents)     | {totals[0]} (+{totals[1]} cp) | {totals[2]} tools | {totals[3]:,} in | {totals[4]:,} cache ({100*totals[4]/tp if tp else 0:.2f}%) | {totals[5]:,} out")

    print("\n=== CODE / LOC INVENTORY ===")
    scripts_dir = ROOT / "scripts"
    for p in sorted(scripts_dir.iterdir()):
        if p.is_file() and p.suffix in (".py", ".sh", ".c"):
            loc = sum(1 for _ in open(p, errors="ignore"))
            print(f"  {p.name:30s} {loc:5d} LOC  ({p.stat().st_size:,} B)")


if __name__ == "__main__":
    main()
