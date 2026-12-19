#!/usr/bin/env python3
"""Scan a Logan .contigs.fa.zst for seed contigs (by ID or k-mer/16S match) and BFS-walk graph links."""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import open_zstd_text

def load_target_nodes(zst_path, target_ids):
    """Stream zst once and extract specified node IDs (integer suffixes after '_')."""
    found = {}
    need = set(target_ids)
    with open_zstd_text(zst_path) as f:
        keep = False
        cur_id = None
        cur_hdr = None
        chunks = []
        for line in f:
            if line[0] == ">":
                if keep:
                    found[cur_id] = (cur_hdr, "".join(chunks))
                    if len(found) == len(need):
                        break
                m = re.match(r">[^_\s]+_(\d+)", line)
                nid = int(m.group(1)) if m else -1
                if nid in need:
                    keep = True
                    cur_id = nid
                    cur_hdr = line.strip()
                    chunks = []
                else:
                    keep = False
            elif keep:
                chunks.append(line.strip())
        if keep and cur_id not in found:
            found[cur_id] = (cur_hdr, "".join(chunks))
    return found

def parse_links(hdr):
    return [(s1, int(nid), s2) for s1, nid, s2 in re.findall(r"L:([+-]):(\d+):([+-])", hdr)]

def rc(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

if __name__ == "__main__":
    zst_path = sys.argv[1]
    depth = int(sys.argv[2])
    seeds = [int(x) for x in sys.argv[3].split(",")]
    visited = {}
    frontier = set(seeds)
    for d in range(depth + 1):
        to_fetch = frontier - set(visited.keys())
        if not to_fetch:
            break
        batch = load_target_nodes(zst_path, to_fetch)
        print(f"Depth {d}: fetched {len(batch)}/{len(to_fetch)} nodes", file=sys.stderr)
        nxt = set()
        for nid, (hdr, seq) in batch.items():
            visited[nid] = (hdr, seq)
            for s1, tgt, s2 in parse_links(hdr):
                if tgt not in visited:
                    nxt.add(tgt)
        frontier = nxt
    for nid, (hdr, seq) in sorted(visited.items()):
        print(f"{hdr} len={len(seq)}")
        print(seq)
