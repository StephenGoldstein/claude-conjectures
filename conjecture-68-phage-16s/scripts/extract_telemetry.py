#!/usr/bin/env python3
"""Extract reproducible session and computational telemetry for the Conjecture #68 audit.

Reads the local conversation transcript (JSONL) and workspace project directory to compute:
  1. Wall-clock span, active agent execution time (lower bound), and user review/idle time.
  2. Per-phase breakdown across the audit lifecycle.
  3. Model call counts, context-compaction checkpoints, and exact token accounting
     (uncached input, prompt-cache reads, total prompt tokens, cache hit rate, output tokens).
  4. Tool-call counts by tool name.
  5. Archived custom code (C and Python LOC) and data-file inventory.

Usage:
  python3 scripts/extract_telemetry.py [transcript_full.jsonl]
"""
import ast
import json
import os
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone, timedelta

DEFAULT_TRANSCRIPT = os.environ.get("C68_TRANSCRIPT", "")
PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PST = timezone(timedelta(hours=-8))


def parse_ts(s: str) -> datetime:
    return datetime.fromisoformat(s.replace("Z", "+00:00"))


def parse_tool_calls(tc):
    if not tc:
        return []
    if isinstance(tc, str):
        return ast.literal_eval(tc)
    return tc


def fmt_dur(sec: float) -> str:
    sec = int(round(sec))
    h, rem = divmod(sec, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h {m:02d}m {s:02d}s ({sec/60:.1f} min)"
    return f"{m}m {s:02d}s ({sec/60:.1f} min)"


def summarize_window(rows, user_indices, n_turns, label):
    """Summarize rows belonging to user turns 1..n_turns (inclusive)."""
    end_idx = user_indices[n_turns] if n_turns < len(user_indices) else len(rows)
    sl = rows[:end_idx]

    # Active vs idle time per turn
    active_s = 0.0
    idle_s = 0.0
    turn_stats = []
    for k in range(n_turns):
        ui = user_indices[k]
        nxt = user_indices[k + 1] if k + 1 < len(user_indices) else len(rows)
        seg = rows[ui:nxt]
        t_start = parse_ts(rows[ui]["created_at"])
        # Use max timestamp among PLANNER_RESPONSE and GENERIC events in this turn
        work_ts = [
            parse_ts(r["created_at"])
            for r in seg
            if r["type"] in ("PLANNER_RESPONSE", "GENERIC") and r.get("created_at")
        ]
        t_end = max(work_ts) if work_ts else t_start
        dur = max(0.0, (t_end - t_start).total_seconds())
        active_s += dur
        if k + 1 < n_turns:
            t_next = parse_ts(rows[nxt]["created_at"])
            # If user queued next message while previous turn was still executing, idle = 0
            gap = max(0.0, (t_next - t_end).total_seconds())
            idle_s += gap
        else:
            gap = 0.0
        pr_seg = [r for r in seg if r["type"] == "PLANNER_RESPONSE"]
        tc_seg = sum(len(parse_tool_calls(r.get("tool_calls"))) for r in pr_seg)
        turn_stats.append((k + 1, dur, gap, len(pr_seg), tc_seg))

    t0 = parse_ts(rows[0]["created_at"])
    last_work_ts = max(
        parse_ts(r["created_at"])
        for r in sl
        if r["type"] in ("PLANNER_RESPONSE", "GENERIC") and r.get("created_at")
    )
    wall_s = (last_work_ts - t0).total_seconds()

    pr_rows = [r for r in sl if r["type"] == "PLANNER_RESPONSE"]
    cp_rows = [r for r in sl if r["type"] == "CHECKPOINT"]

    by_model = defaultdict(Counter)
    tool_counts = Counter()
    for r in pr_rows:
        m = r.get("model") or "unknown"
        by_model[m]["calls"] += 1
        by_model[m]["input"] += int(r.get("input_tokens") or 0)
        by_model[m]["cache_read"] += int(r.get("cache_read_tokens") or 0)
        by_model[m]["output"] += int(r.get("output_tokens") or 0)
        for call in parse_tool_calls(r.get("tool_calls")):
            if isinstance(call, dict):
                tool_counts[call.get("name", "unknown")] += 1

    cp_in = sum(int(r.get("input_tokens") or 0) for r in cp_rows)
    cp_cache = sum(int(r.get("cache_read_tokens") or 0) for r in cp_rows)
    cp_out = sum(int(r.get("output_tokens") or 0) for r in cp_rows)

    tot_in = sum(v["input"] for v in by_model.values()) + cp_in
    tot_cache = sum(v["cache_read"] for v in by_model.values()) + cp_cache
    tot_out = sum(v["output"] for v in by_model.values()) + cp_out
    tot_prompt = tot_in + tot_cache
    hit_rate = 100.0 * tot_cache / tot_prompt if tot_prompt else 0.0

    print(f"=== {label} (Turns 1..{n_turns}) ===")
    print(f"  Window (UTC):  {t0.strftime('%Y-%m-%d %H:%M:%S')} -> {last_work_ts.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Window (PST):  {t0.astimezone(PST).strftime('%Y-%m-%d %H:%M:%S')} -> {last_work_ts.astimezone(PST).strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Wall-clock:    {fmt_dur(wall_s)}")
    print(f"  Active agent:  {fmt_dur(active_s)}  (lower bound; excludes final text-only generation tail)")
    print(f"  User review:   {fmt_dur(idle_s)}")
    print(f"  Planner calls: {len(pr_rows)}  |  Compaction checkpoints: {len(cp_rows)}")
    for m, v in sorted(by_model.items()):
        mp = v["input"] + v["cache_read"]
        print(
            f"    {m:22s}: {v['calls']:3d} calls | uncached_in={v['input']:>9,} | "
            f"cache_read={v['cache_read']:>10,} | out={v['output']:>7,} | hit={100*v['cache_read']/mp:.2f}%"
        )
    if cp_rows:
        print(
            f"    {'checkpoint':22s}: {len(cp_rows):3d} calls | uncached_in={cp_in:>9,} | "
            f"cache_read={cp_cache:>10,} | out={cp_out:>7,}"
        )
    print(
        f"  TOTAL TOKENS:  uncached_in={tot_in:,} | cache_read={tot_cache:,} | "
        f"total_prompt={tot_prompt:,} ({hit_rate:.2f}% cache hit) | output={tot_out:,}"
    )
    print(f"  Tool calls:    {sum(tool_counts.values())} -> {dict(tool_counts.most_common())}")
    return turn_stats


def print_phase_breakdown(turn_stats):
    phases = [
        ("1. Initial audit, 3D cryo-EM mapping & statistical modeling", range(1, 2)),
        ("2. Raritan River ENA operon extraction, polishing & core_nt BLAST", range(2, 7)),
        ("3. Workspace archiving & Texas/Elbe Logan bS21/promoter/RNase III recovery", range(7, 13)),
        ("4. 135-run Raritan + 94-pond c/ & 12-pond u/ U1498×h45 tie-breaker", range(13, 15)),
        ("5. Interpretation Q&A & Nature Methods manuscript drafting", range(15, 21)),
    ]
    by_t = {t[0]: t for t in turn_stats}
    print("\n=== Phase Breakdown (Turns 1..20) ===")
    for name, rng in phases:
        ts = [by_t[i] for i in rng if i in by_t]
        act = sum(x[1] for x in ts)
        steps = sum(x[3] for x in ts)
        tools = sum(x[4] for x in ts)
        print(f"  {name:74s} | turns={len(ts):2d} | active={act/60:5.1f}m | steps={steps:3d} | tools={tools:3d}")


def print_workspace_inventory():
    c_loc = py_loc = md_loc = 0
    c_n = py_n = md_n = data_n = data_bytes = fig_n = 0
    for root, dirs, files in os.walk(PROJECT_DIR):
        dirs[:] = [d for d in dirs if d not in ("cache", "__pycache__") and not d.startswith(".")]
        rel_root = os.path.relpath(root, PROJECT_DIR)
        for fn in sorted(files):
            if fn.startswith("."):
                continue
            p = os.path.join(root, fn)
            if fn.endswith(".c"):
                c_n += 1
                c_loc += sum(1 for _ in open(p))
            elif fn.endswith(".py"):
                py_n += 1
                py_loc += sum(1 for _ in open(p))
            elif fn.endswith(".md"):
                md_n += 1
                md_loc += sum(1 for _ in open(p))
            elif rel_root == "data":
                data_n += 1
                data_bytes += os.path.getsize(p)
            elif rel_root == "figures":
                fig_n += 1
    print(f"\n=== Workspace Inventory ({PROJECT_DIR}) ===")
    print(f"  C source files:      {c_n:2d} files, {c_loc:,} lines")
    print(f"  Python scripts:      {py_n:2d} files, {py_loc:,} lines")
    print(f"  Archived data files: {data_n:2d} files, {data_bytes:,} bytes ({data_bytes/1024:.1f} KB)")
    print(f"  Figure files:        {fig_n:2d} files")
    print(f"  Documentation (.md): {md_n:2d} files, {md_loc:,} lines")


def main():
    tpath = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_TRANSCRIPT
    if not tpath:
        print("Usage: python3 scripts/extract_telemetry.py <transcript_full.jsonl>", file=sys.stderr)
        print("  (or set C68_TRANSCRIPT=/path/to/transcript_full.jsonl)", file=sys.stderr)
        sys.exit(2)
    rows = [json.loads(line) for line in open(tpath) if line.strip()]
    user_indices = [i for i, r in enumerate(rows) if r["type"] == "USER_INPUT"]
    print(f"Transcript: {tpath} ({len(rows)} rows, {len(user_indices)} user turns)\n")
    summarize_window(rows, user_indices, 19, "Scientific Investigation Only")
    print()
    t20 = summarize_window(rows, user_indices, 20, "End-to-End Through METHODS.md Draft")
    print_phase_breakdown(t20)
    print_workspace_inventory()


if __name__ == "__main__":
    main()
