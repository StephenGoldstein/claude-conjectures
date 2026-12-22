#!/usr/bin/env python3
"""Extract reproducible session and computational telemetry for the Conjecture #4 audit.

Slices a local Antigravity CLI conversation transcript (JSONL) starting from the first
Conjecture #4 user turn (default match: "Yes and use a swarm for this"), plus any optional
QC subagent JSONL transcripts, and reports:
  1. Wall-clock span, active agent execution time (lower bound), and user review time.
  2. Model call counts, context-compaction checkpoints, and exact token accounting.
  3. Tool-call counts by tool name.
  4. Archived custom code (C and Python LOC) and data-file inventory.

Usage:
  python3 scripts/extract_telemetry.py /path/to/main_transcript.jsonl \
      [--start-pattern "/swarm execute #4"] \
      [--subagent worker-1-genomics:/path/to/worker_transcript.jsonl]
"""
import argparse
import ast
import json
import os
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone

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


def load_jsonl(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def summarize_rows(rows, label):
    user_indices = [i for i, r in enumerate(rows) if r.get("type") == "USER_INPUT"]
    active_s = 0.0
    idle_s = 0.0
    if user_indices:
        for k, ui in enumerate(user_indices):
            nxt = user_indices[k + 1] if k + 1 < len(user_indices) else len(rows)
            seg = rows[ui:nxt]
            t_start = parse_ts(rows[ui]["created_at"])
            work_ts = [
                parse_ts(r["created_at"])
                for r in seg
                if r.get("type") in ("PLANNER_RESPONSE", "GENERIC") and r.get("created_at")
            ]
            t_end = max(work_ts) if work_ts else t_start
            active_s += max(0.0, (t_end - t_start).total_seconds())
            if k + 1 < len(user_indices):
                t_next = parse_ts(rows[nxt]["created_at"])
                idle_s += max(0.0, (t_next - t_end).total_seconds())
        t0 = parse_ts(rows[user_indices[0]]["created_at"])
    else:
        t0 = parse_ts(rows[0]["created_at"])
        work_ts = [parse_ts(r["created_at"]) for r in rows if r.get("created_at")]
        active_s = (max(work_ts) - t0).total_seconds() if work_ts else 0.0

    work_all = [
        parse_ts(r["created_at"])
        for r in rows
        if r.get("type") in ("PLANNER_RESPONSE", "GENERIC") and r.get("created_at")
    ]
    last_work = max(work_all) if work_all else t0
    wall_s = max(0.0, (last_work - t0).total_seconds())

    pr_rows = [r for r in rows if r.get("type") == "PLANNER_RESPONSE"]
    cp_rows = [r for r in rows if r.get("type") == "CHECKPOINT"]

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

    print(f"=== {label} ===")
    print(f"  Window (UTC):  {t0.strftime('%Y-%m-%d %H:%M:%S')} -> {last_work.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Window (PST):  {t0.astimezone(PST).strftime('%Y-%m-%d %H:%M:%S')} -> {last_work.astimezone(PST).strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Wall-clock:    {fmt_dur(wall_s)} | Active: {fmt_dur(active_s)} | User idle: {fmt_dur(idle_s)}")
    print(f"  User turns:    {len(user_indices)} | Planner calls: {len(pr_rows)} | Checkpoints: {len(cp_rows)}")
    for m, v in sorted(by_model.items()):
        mp = v["input"] + v["cache_read"]
        print(f"    {m:24s}: {v['calls']:3d} calls | uncached={v['input']:>9,} | cache_read={v['cache_read']:>10,} | out={v['output']:>7,} | hit={100*v['cache_read']/max(1,mp):.2f}%")
    if cp_rows:
        print(f"    {'checkpoint':24s}: {len(cp_rows):3d} calls | uncached={cp_in:>9,} | cache_read={cp_cache:>10,} | out={cp_out:>7,}")
    print(f"  TOTAL TOKENS:  uncached={tot_in:,} | cache_read={tot_cache:,} | total_prompt={tot_prompt:,} ({hit_rate:.2f}% hit) | output={tot_out:,}")
    print(f"  Tool calls:    {sum(tool_counts.values())} -> {dict(tool_counts.most_common())}")
    return {
        "calls": len(pr_rows), "checkpoints": len(cp_rows), "tools": sum(tool_counts.values()),
        "uncached": tot_in, "cache_read": tot_cache, "output": tot_out, "active_s": active_s,
    }


def print_inventory():
    print("\n=== Archived Code & Data Inventory ===")
    c_n = c_loc = sh_n = sh_loc = py_n = py_loc = 0
    sdir = os.path.join(PROJECT_DIR, "scripts")
    for fn in sorted(os.listdir(sdir)):
        fp = os.path.join(sdir, fn)
        if not os.path.isfile(fp):
            continue
        if fn.endswith(".c"):
            n = sum(1 for _ in open(fp))
            c_n += 1; c_loc += n
            print(f"  scripts/{fn:32s}: C    ({n:4d} LOC)")
        elif fn.endswith(".sh"):
            n = sum(1 for _ in open(fp))
            sh_n += 1; sh_loc += n
            print(f"  scripts/{fn:32s}: Bash ({n:4d} LOC)")
        elif fn.endswith(".py"):
            n = sum(1 for _ in open(fp))
            py_n += 1; py_loc += n
            print(f"  scripts/{fn:32s}: Py   ({n:4d} LOC)")
    print(f"  TOTAL: {c_n} C ({c_loc} LOC), {sh_n} Bash ({sh_loc} LOC), {py_n} Python ({py_loc} LOC)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("main_transcript", help="Path to main conversation JSONL transcript")
    ap.add_argument("--start-pattern", default="/swarm execute #4", help="Substring identifying the first C4 user prompt")
    ap.add_argument("--subagent", action="append", default=[], help="Optional label:path for QC subagent transcripts")
    args = ap.parse_args()

    rows = load_jsonl(args.main_transcript)
    start_idx = 0
    for i, r in enumerate(rows):
        if r.get("type") == "USER_INPUT" and args.start_pattern.lower() in json.dumps(r).lower():
            start_idx = i
            break
    sl = rows[start_idx:]
    tot = Counter()
    s_main = summarize_rows(sl, "Main session (session-c4-main)")
    for k in ("calls", "checkpoints", "tools", "uncached", "cache_read", "output"):
        tot[k] += s_main[k]

    for spec in args.subagent:
        lbl, path = spec.split(":", 1)
        s_sub = summarize_rows(load_jsonl(path), f"Subagent ({lbl})")
        for k in ("calls", "checkpoints", "tools", "uncached", "cache_read", "output"):
            tot[k] += s_sub[k]

    if args.subagent:
        tp = tot["uncached"] + tot["cache_read"]
        print(f"\n=== COMBINED TOTAL ===\n  Calls={tot['calls']} (+{tot['checkpoints']} cp) | Tools={tot['tools']} | Uncached={tot['uncached']:,} | CacheRead={tot['cache_read']:,} ({100*tot['cache_read']/max(1,tp):.2f}% hit) | Output={tot['output']:,}")

    print_inventory()


if __name__ == "__main__":
    main()
