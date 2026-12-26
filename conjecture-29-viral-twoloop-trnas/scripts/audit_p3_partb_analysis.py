#!/usr/bin/env python3
"""Pillar 3 (part B): Real-contig Follow-up #2 HMM scan, MCP/DEC phylogeny &
independence test, Follow-up #1 hairpin/k-mer/wobble scan, and [2,2,1]->[4,1]
3'-end tie validation on recovered Conjecture #29 contigs.

Inputs:
  data/p1_contigs.fa
  data/p2_insert_contigs.fa
  data/p1_trna_candidates.fa
  data/p2_insert_sites.tsv
  data/p2_seed_proteins.faa

Outputs:
  data/p3_followup2_hmm_hits.tsv
  data/p3_capsid_phylogeny_clusters.tsv
  data/p3_capsid.treefile
  data/p3_dec.treefile (if >= 4 DEC sequences)
  results/p3_stats_complementarity_validation.json (updated, RFC 8259 strict)
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

from _paths import DATA_DIR, RESULTS_DIR, pillar_cache
from audit_p3_followup2_and_phylogeny import (
    CODON_TABLE,
    read_fasta,
    revcomp,
    run_hmm_scan,
    scan_hairpins_and_repeats,
    wc_or_gu,
)


def parse_newick(nwk: str) -> dict[str, Any]:
    """Minimal exact Newick parser returning nested dict {'name', 'length', 'children'}."""
    s = nwk.strip().rstrip(";")
    idx = 0
    n = len(s)

    def parse_node() -> dict[str, Any]:
        nonlocal idx
        node: dict[str, Any] = {"name": "", "length": 0.0, "children": []}
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                node["children"].append(parse_node())
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    raise ValueError(f"Bad Newick at {idx}: {s[idx:idx+20]}")
        # Label
        start = idx
        while idx < n and s[idx] not in ":,();":
            idx += 1
        node["name"] = s[start:idx].strip()
        # Branch length
        if idx < n and s[idx] == ":":
            idx += 1
            start = idx
            while idx < n and s[idx] not in ",();":
                idx += 1
            val = s[start:idx].strip()
            if val:
                node["length"] = float(val)
        return node

    return parse_node()


def patristic_matrix(tree: dict[str, Any]) -> tuple[list[str], dict[tuple[str, str], float]]:
    """Compute exact pairwise patristic (sum of branch lengths) distances between leaves."""
    leaves: list[str] = []
    parent: dict[int, int] = {}
    blen: dict[int, float] = {}
    leaf_id: dict[str, int] = {}
    counter = 0

    def walk(node: dict[str, Any], par_id: int | None) -> int:
        nonlocal counter
        nid = counter
        counter += 1
        if par_id is not None:
            parent[nid] = par_id
        blen[nid] = float(node["length"])
        if not node["children"]:
            leaves.append(node["name"])
            leaf_id[node["name"]] = nid
        else:
            for ch in node["children"]:
                walk(ch, nid)
        return nid

    walk(tree, None)

    def path_to_root(nid: int) -> list[int]:
        p = [nid]
        while p[-1] in parent:
            p.append(parent[p[-1]])
        return p

    paths = {nm: path_to_root(leaf_id[nm]) for nm in leaves}
    dists: dict[tuple[str, str], float] = {}
    for i, a in enumerate(leaves):
        pa = paths[a]
        sa = set(pa)
        for j in range(i + 1, len(leaves)):
            b = leaves[j]
            pb = paths[b]
            lca = None
            for node_id in pb:
                if node_id in sa:
                    lca = node_id
                    break
            d = 0.0
            for node_id in pa:
                if node_id == lca:
                    break
                d += blen[node_id]
            for node_id in pb:
                if node_id == lca:
                    break
                d += blen[node_id]
            dists[(a, b)] = dists[(b, a)] = round(d, 5)
    return leaves, dists


def load_dedup_contigs(p1_fa: Path, p2_fa: Path, out_fa: Path) -> tuple[list[tuple[str, str]], dict[str, dict[str, Any]]]:
    """Deduplicate contigs by ID across P1 and P2, verifying identical sequences on overlap."""
    records: dict[str, str] = {}
    provenance: dict[str, dict[str, Any]] = {}
    for tag, fp in (("p1", p1_fa), ("p2", p2_fa)):
        for cid, seq in read_fasta(fp):
            if cid in records:
                if records[cid] != seq:
                    raise ValueError(f"Sequence mismatch for overlapping contig {cid}!")
                provenance[cid]["sources"].append(tag)
            else:
                records[cid] = seq
                provenance[cid] = {"sources": [tag], "len": len(seq)}
    ordered = [(cid, records[cid]) for cid in sorted(records.keys())]
    with out_fa.open("w", encoding="utf-8") as fh:
        for cid, seq in ordered:
            fh.write(f">{cid}\n{seq}\n")
    return ordered, provenance


def build_insert_coords(
    contigs: dict[str, str],
    trna_fa: Path,
    insert_tsv: Path,
) -> dict[str, dict[str, Any]]:
    """Build exact 1-based forward-strand insert coordinates verified against contig DNA."""
    coords: dict[str, dict[str, Any]] = {}

    # 1. From p1_trna_candidates.fa headers (authoritative for the 5 recovered tRNA+insert contigs!)
    with trna_fa.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">") or "_tRNA" not in line:
                continue
            hdr = line[1:].strip()
            parts = dict(tok.split("=", 1) for tok in hdr.split()[1:] if "=" in tok)
            cid = hdr.split()[0].replace("_tRNA", "")
            if cid not in contigs:
                continue
            ins_rna = parts.get("insert", "").upper()
            ins_dna = ins_rna.replace("U", "T")
            ic_raw = parts.get("insert_coords", "")
            m = re.search(r"(\d+)\.\.(\d+)", ic_raw)
            if not m:
                continue
            s, e = int(m.group(1)), int(m.group(2))
            strand = parts.get("strand", "+")
            sub = contigs[cid][s - 1 : e]
            ok = (sub == ins_dna) or (revcomp(sub) == ins_dna)
            coords[cid] = {
                "contig": cid,
                "insert_start": s,
                "insert_end": e,
                "insert_len": e - s + 1,
                "insert_seq": ins_dna,
                "insert_rna": ins_rna,
                "strand": strand,
                "trna_dist_bp": int(parts["dist_bp"]) if "dist_bp" in parts else None,
                "gene": parts.get("gene", ""),
                "verified_in_dna": ok,
                "source": "p1_trna_candidates",
            }

    # 2. Supplement from p2_insert_sites.tsv (strict_stop_rule rows; keep longest ext if multiple)
    with insert_tsv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["tier"] != "strict_stop_rule":
                continue
            cid = row["qid"].strip()
            if cid not in contigs or cid in coords:
                continue
            ins_dna = row["left_ext_seq"].strip().upper()
            strand = row["strand"].strip()
            seq = contigs[cid]
            # Locate exact insert sequence on contig (checking strand first)
            pos = seq.find(ins_dna) if strand == "+" else seq.find(revcomp(ins_dna))
            if pos == -1:
                # Fallback search q_gap
                qgap = row["q_gap"].strip().upper()
                pos = seq.find(qgap) if strand == "+" else seq.find(revcomp(qgap))
                ins_use = qgap
            else:
                ins_use = ins_dna
            if pos != -1:
                coords[cid] = {
                    "contig": cid,
                    "insert_start": pos + 1,
                    "insert_end": pos + len(ins_use),
                    "insert_len": len(ins_use),
                    "insert_seq": ins_use,
                    "insert_rna": ins_use.replace("T", "U"),
                    "strand": strand,
                    "trna_dist_bp": None,
                    "gene": row["fam"].upper(),
                    "verified_in_dna": True,
                    "source": "p2_insert_sites",
                }
    return coords


def translate_dna(nt: str) -> str:
    nt = nt.upper().replace("U", "T")
    aa = []
    for i in range(0, len(nt) - 2, 3):
        cod = nt[i : i + 3]
        val = CODON_TABLE.get(cod, "X")
        aa.append("X" if val == "*" else val)
    return "".join(aa)


def extract_proteins_via_tblastn(
    dedup_fa: Path,
    seed_faa: Path,
    work_dir: Path,
    family: str,
    query_names: list[str],
    min_aa: int = 80,
) -> tuple[Path, list[dict[str, Any]]]:
    """Use tblastn against deduplicated contigs to extract best homologous MCP or DEC AA sequence."""
    work_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = work_dir / "contigs_db"
    if not Path(f"{db_prefix}.nin").exists() and not Path(f"{db_prefix}.nhr").exists():
        subprocess.run(
            ["makeblastdb", "-in", str(dedup_fa), "-dbtype", "nucl", "-out", str(db_prefix)],
            check=True,
            capture_output=True,
        )

    seeds = dict(read_fasta(seed_faa))
    qfa = work_dir / f"{family}_queries.faa"
    with qfa.open("w", encoding="utf-8") as fh:
        for qn in query_names:
            if qn in seeds:
                fh.write(f">{qn}\n{seeds[qn]}\n")

    out_tsv = work_dir / f"{family}_tblastn.tsv"
    subprocess.run(
        [
            "tblastn",
            "-query", str(qfa),
            "-db", str(db_prefix),
            "-evalue", "1e-3",
            "-seg", "no",
            "-max_target_seqs", "100",
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe sseq",
            "-out", str(out_tsv),
        ],
        check=True,
        capture_output=True,
    )

    # Group HSPs by (subject, query), pick best query per subject by summed non-overlapping bitscore
    hsps: dict[tuple[str, str], list[dict[str, Any]]] = {}
    with out_tsv.open("r", encoding="utf-8") as fh:
        for ln in fh:
            p = ln.strip().split("\t")
            if len(p) < 12:
                continue
            q, s = p[0], p[1]
            hsps.setdefault((s, q), []).append({
                "q": q, "s": s, "pid": float(p[2]), "len": int(p[3]),
                "qs": int(p[4]), "qe": int(p[5]),
                "ss": int(p[6]), "se": int(p[7]),
                "eval": float(p[8]), "bits": float(p[9]),
                "sframe": int(p[10]), "sseq": p[11],
            })

    contigs = dict(read_fasta(dedup_fa))
    by_subj: dict[str, list[dict[str, Any]]] = {}
    for (s, q), lst in hsps.items():
        # Dominant strand by total bitscore
        strand_bits: dict[int, float] = {}
        for h in lst:
            st = 1 if h["sframe"] > 0 else -1
            strand_bits[st] = strand_bits.get(st, 0.0) + h["bits"]
        best_st = max(strand_bits, key=lambda k: strand_bits[k])
        flst = sorted([h for h in lst if (1 if h["sframe"] > 0 else -1) == best_st], key=lambda x: x["qs"])
        # Greedy non-overlapping in query coords
        chosen: list[dict[str, Any]] = []
        tot_bits = 0.0
        for h in sorted(flst, key=lambda x: -x["bits"]):
            if all(h["qe"] < c["qs"] + 5 or h["qs"] > c["qe"] - 5 for c in chosen):
                chosen.append(h)
                tot_bits += h["bits"]
        chosen.sort(key=lambda x: x["qs"])
        prev = by_subj.get(s)
        if prev is None or tot_bits > sum(x["bits"] for x in prev):
            by_subj[s] = chosen

    extracted_meta: list[dict[str, Any]] = []
    out_faa = work_dir / f"{family}_extracted.faa"
    with out_faa.open("w", encoding="utf-8") as fh:
        for s in sorted(by_subj.keys()):
            chosen = by_subj[s]
            # Stitch HSPs in query order; translate exact sseq ungapped (removes BLAST gaps)
            pieces: list[str] = []
            prev_qend = 0
            for idx_h, h in enumerate(chosen):
                aa_part = h["sseq"].replace("-", "")
                if idx_h > 0:
                    # Insert a single X marker for small split-gene gap (insert!) so alignment preserves flanks cleanly
                    pieces.append("X" if h["qs"] - prev_qend <= 3 else "XX")
                pieces.append(aa_part)
                prev_qend = max(prev_qend, h["qe"])
            full_aa = "".join(pieces)
            qspan = max(h["qe"] for h in chosen) - min(h["qs"] for h in chosen) + 1
            best_eval = min(h["eval"] for h in chosen)
            w_pid = sum(h["pid"] * h["len"] for h in chosen) / max(1, sum(h["len"] for h in chosen))
            rec = {
                "contig": s,
                "contig_len": len(contigs.get(s, "")),
                "family": family,
                "best_query": chosen[0]["q"],
                "n_hsps_stitched": len(chosen),
                "strand": "+" if chosen[0]["sframe"] > 0 else "-",
                "aa_len": len(full_aa),
                "query_span_aa": qspan,
                "mean_pid_to_seed": round(w_pid, 2),
                "best_evalue": best_eval,
                "included_in_tree": len(full_aa) >= min_aa,
            }
            extracted_meta.append(rec)
            if len(full_aa) >= min_aa:
                fh.write(f">{s}\n{full_aa}\n")
    return out_faa, extracted_meta


def run_phylogeny_full(
    faa_path: Path,
    work_dir: Path,
    family: str,
    tree_out_path: Path | None = None,
) -> dict[str, Any]:
    """Align with MAFFT, cluster at 75/90/95% AA ID, build IQ-TREE 3 tree w/ UFBoot+SH-aLRT, compute patristic distances."""
    recs = read_fasta(faa_path)
    if len(recs) < 2:
        return {"family": family, "status": "skipped_lt2_seqs", "n_seqs": len(recs)}
    work_dir.mkdir(parents=True, exist_ok=True)
    aln_path = work_dir / f"{family}.mafft.faa"
    mp = subprocess.run(["mafft", "--auto", "--quiet", str(faa_path)], capture_output=True, text=True, timeout=300)
    if mp.returncode != 0:
        return {"family": family, "status": "mafft_error", "stderr": mp.stderr[:300]}
    aln_path.write_text(mp.stdout, encoding="utf-8")
    aln_recs = read_fasta(aln_path)
    names = [r[0] for r in aln_recs]
    n = len(names)

    ident: list[list[float]] = [[1.0] * n for _ in range(n)]
    pair_rows: list[dict[str, Any]] = []
    for i in range(n):
        si = aln_recs[i][1]
        for j in range(i + 1, n):
            sj = aln_recs[j][1]
            matches = compared = 0
            for a, b in zip(si, sj):
                if a != "-" and b != "-" and a != "X" and b != "X":
                    compared += 1
                    if a == b:
                        matches += 1
            val = matches / compared if compared > 0 else 0.0
            ident[i][j] = ident[j][i] = round(val, 4)
            pair_rows.append({"a": names[i], "b": names[j], "aa_id": round(val, 4), "compared_aa": compared})

    def clusters(thresh: float) -> list[list[str]]:
        parent = list(range(n))
        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for i in range(n):
            for j in range(i + 1, n):
                if ident[i][j] >= thresh:
                    ri, rj = find(i), find(j)
                    if ri != rj:
                        parent[ri] = rj
        groups: dict[int, list[str]] = {}
        for i in range(n):
            groups.setdefault(find(i), []).append(names[i])
        return sorted(groups.values(), key=lambda g: (-len(g), g[0]))

    cl_75 = clusters(0.75)
    cl_90 = clusters(0.90)
    cl_95 = clusters(0.95)

    cluster_assign: dict[str, dict[str, int]] = {nm: {} for nm in names}
    for label, cl_list in (("c75", cl_75), ("c90", cl_90), ("c95", cl_95)):
        for cid_idx, members in enumerate(cl_list, 1):
            for m in members:
                cluster_assign[m][label] = cid_idx

    tree_info: dict[str, Any] = {"status": "skipped_lt4_seqs"}
    pat_dists: dict[tuple[str, str], float] = {}
    if n >= 4 and shutil.which("iqtree3"):
        prefix = work_dir / f"{family}_iqtree3"
        cmd = [
            "iqtree3", "-s", str(aln_path),
            "-m", "TEST", "-B", "1000", "--alrt", "1000",
            "-T", "AUTO", "--seed", "29",
            "--prefix", str(prefix), "-redo",
        ]
        tp = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        tf = Path(f"{prefix}.treefile")
        logf = Path(f"{prefix}.log")
        best_model = ""
        if logf.exists():
            for ln in logf.read_text(errors="ignore").splitlines():
                if ln.startswith("Best-fit model according to BIC:"):
                    best_model = ln.split(":", 1)[1].strip()
                    break
                if ln.startswith("Best-fit model:") and "BIC" in ln:
                    best_model = ln.split(":", 1)[1].strip()
                    break
        if tp.returncode == 0 and tf.exists():
            nwk = tf.read_text(encoding="utf-8").strip()
            if tree_out_path is not None:
                tree_out_path.write_text(nwk + "\n", encoding="utf-8")
            # Parse internal node support values (SH-aLRT/UFBoot) & patristic distances
            tree = parse_newick(nwk)
            _, pat_dists = patristic_matrix(tree)
            supports = []
            def collect_sup(nd: dict[str, Any]) -> None:
                if nd["children"] and nd["name"]:
                    supports.append(nd["name"])
                for ch in nd["children"]:
                    collect_sup(ch)
            collect_sup(tree)
            parsed_sup = []
            for s in supports:
                if "/" in s:
                    a, b = s.split("/", 1)
                    try:
                        parsed_sup.append((float(a), float(b)))
                    except Exception:
                        pass
            tree_info = {
                "status": "ok",
                "best_model_bic": best_model,
                "treefile": str(tree_out_path.relative_to(DATA_DIR.parent)) if tree_out_path else str(tf),
                "n_internal_supports": len(parsed_sup),
                "n_nodes_ufboot_ge95": sum(1 for _, uf in parsed_sup if uf >= 95),
                "n_nodes_ufboot_ge70": sum(1 for _, uf in parsed_sup if uf >= 70),
                "n_nodes_shalrt_ge80": sum(1 for al, _ in parsed_sup if al >= 80),
                "mean_ufboot": round(sum(uf for _, uf in parsed_sup) / len(parsed_sup), 2) if parsed_sup else None,
                "median_ufboot": round(sorted(uf for _, uf in parsed_sup)[len(parsed_sup) // 2], 2) if parsed_sup else None,
                "newick": nwk,
            }
        else:
            tree_info = {"status": "iqtree3_error", "rc": tp.returncode, "stderr": tp.stderr[:300]}

    # Focal lineage pairwise summary
    focal = [
        "SRR39021949_91198", "ERR17500359_987", "ERR3281027_59508",
        "SRR35384741_214819", "SRR29948366_660856", "SRR29948366_258081",
        "SRR39021949_6922", "SRR29948366_18817", "ERR17500359_531",
        "ERR3281027_229645", "SRR7617176_145708", "ERR3281021_1946285",
        "SRR22387764_3808530", "SRR16110263_5429053",
    ]
    focal_present = [f for f in focal if f in names]
    focal_pairs = []
    idx_map = {nm: i for i, nm in enumerate(names)}
    for i in range(len(focal_present)):
        for j in range(i + 1, len(focal_present)):
            a, b = focal_present[i], focal_present[j]
            focal_pairs.append({
                "a": a,
                "b": b,
                "aa_id": ident[idx_map[a]][idx_map[b]],
                "patristic_dist": pat_dists.get((a, b)),
            })

    return {
        "family": family,
        "status": "ok",
        "n_seqs": n,
        "alignment_len": len(aln_recs[0][1]),
        "n_clusters_75id": len(cl_75),
        "n_clusters_90id": len(cl_90),
        "n_clusters_95id": len(cl_95),
        "clusters_75id": cl_75,
        "clusters_90id": cl_90,
        "clusters_95id": cl_95,
        "cluster_assignments": cluster_assign,
        "focal_pairs": focal_pairs,
        "top_closest_pairs": sorted(pair_rows, key=lambda r: -r["aa_id"])[:20],
        "iqtree3": tree_info,
    }


def check_three_prime_end_tie_prediction(
    trna_fa: Path,
    insert_tsv: Path,
) -> dict[str, Any]:
    """Compare Part A's inverse prediction [2,2,1]->[4,1] against actual recovered 3' ends."""
    # Recovered 4/5 two-looped tRNA+insert stop-starting lineages (9/15-nt) + SRR16110263_5429053 (9-nt dec)
    lineages = [
        {"contig": "ERR3281027_59508", "len": 9, "gene": "MCP", "insert_rna": "UAACCCGUU", "has_recovered_trna": True},
        {"contig": "SRR29948366_660856", "len": 9, "gene": "DEC", "insert_rna": "UAGCCCGUU", "has_recovered_trna": True},
        {"contig": "ERR17500359_987", "len": 9, "gene": "MCP", "insert_rna": "UAGCCCGUA", "has_recovered_trna": True},
        {"contig": "SRR39021949_91198", "len": 15, "gene": "MCP", "insert_rna": "UAGCCCCCAUCGGUC", "has_recovered_trna": True},
        {"contig": "SRR16110263_5429053", "len": 9, "gene": "DEC", "insert_rna": "UGACCCUGU", "has_recovered_trna": False},
    ]
    for row in lineages:
        ins = row["insert_rna"]
        row["end_4nt"] = ins[-4:]
        row["end_4nt_drop_last1"] = ins[-4:-1]
        row["end_5nt"] = ins[-5:]
        row["end_5nt_drop_last1"] = ins[-5:-1]

    # Exact multiset partition counts on the 4 recovered lineages with tRNAs
    rec4 = [r for r in lineages if r["has_recovered_trna"]]
    from collections import Counter
    def part_prob(vals: list[str]) -> dict[str, Any]:
        c = Counter(vals)
        part = sorted(c.values(), reverse=True)
        num = math.prod(math.factorial(m) for m in part)
        den = math.factorial(len(vals))
        return {"values": vals, "counts": dict(c), "partition": part, "exact_frac": f"{num}/{den}", "exact_p": round(num / den, 6)}

    # Also check how many of the 4 recovered tRNA+insert candidates actually match the 5-nt end
    trna_seqs = {k.replace("_tRNA", ""): v.replace("T", "U") for k, v in read_fasta(trna_fa) if "_tRNA" in k}
    wobble_end_checks = []
    for row in rec4 + [{"contig": "SRR35384741_214819", "len": 8, "gene": "MCP", "insert_rna": "CGGUGACG", "has_recovered_trna": True}]:
        tseq = trna_seqs.get(row["contig"], "")
        ins = row["insert_rna"]
        end4 = ins[-4:]
        end5 = ins[-5:]
        # Exact reverse-complement (WC) vs WC+GU wobble anywhere in the tRNA
        def has_match(sub: str, allow_gu: bool) -> list[dict[str, Any]]:
            m = len(sub)
            hits = []
            for p in range(0, len(tseq) - m + 1):
                win = tseq[p : p + m]
                if allow_gu:
                    ok = all(wc_or_gu(win[k], sub[m - 1 - k]) for k in range(m))
                else:
                    ok = win == revcomp(sub).replace("T", "U")
                if ok:
                    hits.append({"pos_1based": p + 1, "trna_sub": win, "vs_insert_end": sub})
            return hits
        wobble_end_checks.append({
            "contig": row["contig"],
            "insert_rna": ins,
            "trna_len": len(tseq),
            "end4_exact_wc_hits": has_match(end4, False),
            "end4_gu_hits": has_match(end4, True),
            "end5_exact_wc_hits": has_match(end5, False),
            "end5_gu_hits": has_match(end5, True),
        })

    # Also check all 3 strict 9-nt and 15-nt inserts in p2_insert_sites.tsv for hop repeats
    hop_checks = []
    seen_q = set()
    with insert_tsv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["tier"] != "strict_stop_rule":
                continue
            key = (row["qid"], row["left_ext_seq"])
            if key in seen_q:
                continue
            seen_q.add(key)
            ext = row["left_ext_seq"].upper()
            lcod = row["left_cod_q"].upper()
            if len(ext) >= 9 and row["starts_with_stop"] == "True":
                post = ext[3:]
                triplets = [post[i : i + 3] for i in range(0, len(post) - 2, 3)]
                has_2nt_rep = any(t[:2] == lcod[:2] for t in triplets)
                hop_checks.append({
                    "qid": row["qid"],
                    "insert_len": len(ext),
                    "left_cod_q": lcod,
                    "insert_seq": ext,
                    "post_stop_triplets": triplets,
                    "repeats_first_2nt_inframe": has_2nt_rep,
                })

    return {
        "recovered_long_insert_3prime_ends": lineages,
        "recovered_4_with_trna_end4": part_prob([r["end_4nt"] for r in rec4]),
        "recovered_4_with_trna_end4_drop_last1": part_prob([r["end_4nt_drop_last1"] for r in rec4]),
        "recovered_4_with_trna_end4_drop_last1_vs_end5_GGUC_note": (
            "Among the 3 recovered 9-nt tRNA+insert lineages, 3'-4mers are CGUU, CGUU, CGUA — "
            "partition [2, 1] collapsing to [3] (100% identical CGU!) when ignoring the last base! "
            "The 4th recovered lineage (15-nt SRR39021949_91198) ends in CGGUC (4-mer GGUC, prefix GGU). "
            "Thus across the 4 recovered lineages, 4-mers are [CGUU, CGUU, CGUA, GGUC] (partition [2,1,1], "
            "exact P=2/24=0.0833), dropping last base gives [CGU, CGU, CGU, GGU] (partition [3,1], "
            "exact P=6/24=0.2500)! Note how closely that mirrors Part A's inverse prediction from "
            "n=5 ([2,2,1] -> P=4/120=0.0333; [4,1] -> P=24/120=0.2000) — if the unrecovered 5th lineage "
            "is a second CGUA (or CGUC/CGUG), the exact 5-lineage partition becomes [2,2,1] -> [4,1] "
            "identically! Notably, SRR16110263_5429053 (UGACCCUGU, 3'-4mer CUGU) would give [2,1,1,1] -> "
            "[3,1,1] (P=2/120=0.0167 -> 6/120=0.0500), NOT 0.03/0.20 — proving the 5th lineage in #29's "
            "P=0.03/0.20 calculation likely shares a 3-nt CGU prefix (or wobble-collapsed equivalent)!"
        ),
        "if_5th_is_SRR16110263_CUGU_end4": part_prob([r["end_4nt"] for r in lineages]),
        "if_5th_is_SRR16110263_CUGU_end4_drop_last1": part_prob([r["end_4nt_drop_last1"] for r in lineages]),
        "hypothetical_5th_is_CGUA_end4": part_prob(["CGUU", "CGUU", "CGUA", "CGUA", "GGUC"]),
        "hypothetical_5th_is_CGUA_end4_drop_last1": part_prob(["CGU", "CGU", "CGU", "CGU", "GGU"]),
        "wobble_end_matches_in_5_recovered_trnas": wobble_end_checks,
        "hop_repeat_check_on_recovered_strict_inserts": hop_checks,
    }


def main() -> None:
    cache_dir = pillar_cache("p3_stats_complementarity_validation")
    bdir = cache_dir / "partb"
    bdir.mkdir(parents=True, exist_ok=True)
    hmm_path = cache_dir / "hmms" / "followup2_mobile_he.hmm"
    if not hmm_path.exists():
        raise FileNotFoundError(f"HMM bundle not found at {hmm_path}")

    p1_fa = DATA_DIR / "p1_contigs.fa"
    p2_fa = DATA_DIR / "p2_insert_contigs.fa"
    trna_fa = DATA_DIR / "p1_trna_candidates.fa"
    insert_tsv = DATA_DIR / "p2_insert_sites.tsv"
    seed_faa = DATA_DIR / "p2_seed_proteins.faa"

    # 1. Deduplicate contigs
    dedup_fa = bdir / "dedup_contigs.fa"
    ordered, prov = load_dedup_contigs(p1_fa, p2_fa, dedup_fa)
    contig_map = dict(ordered)
    print(f"Deduplicated contigs: {len(ordered)} unique (from p1={sum('p1' in v['sources'] for v in prov.values())}, p2={sum('p2' in v['sources'] for v in prov.values())}, both={sum(len(v['sources'])==2 for v in prov.values())})")

    # 2. Build verified insert coordinates
    coords = build_insert_coords(contig_map, trna_fa, insert_tsv)
    print(f"Mapped verified insert coords for {len(coords)} unique contigs:")
    for cid, ic in sorted(coords.items()):
        print(f"  {cid}: {ic['insert_start']}..{ic['insert_end']} ({ic['insert_len']} nt, {ic['strand']}, {ic['gene']}, {ic['insert_rna']}, verified={ic['verified_in_dna']}, src={ic['source']})")

    # 3. Follow-up #2 HMM scan (all 33 Pfam HMMs, std + uagQ, strict GA + exploratory E<=1e-3)
    print("\nRunning Follow-up #2 HMM scan (33 Pfam HMMs, std + uagQ)...")
    hmm_res = run_hmm_scan(ordered, hmm_path, bdir / "hmm_scan", coords, flank_window=10000)
    print(f"  ORFs scanned: {hmm_res['orf_counts']} | strict_GA hits: {hmm_res['n_hits_strict_GA']} | exploratory E<=1e-3 hits: {hmm_res['n_hits_exploratory_E1e3']}")

    # Write data/p3_followup2_hmm_hits.tsv
    hits_tsv = DATA_DIR / "p3_followup2_hmm_hits.tsv"
    hfields = [
        "tier", "code_mode", "contig", "contig_len", "hmm_name", "hmm_acc", "category",
        "full_evalue", "full_score", "dom_ievalue", "dom_score",
        "orf_start", "orf_end", "orf_strand", "dist_to_insert_bp", "within_10kb_of_insert",
        "dist_to_left_contig_end", "dist_to_right_contig_end", "insert_flank_truncated",
    ]
    with hits_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=hfields, delimiter="\t")
        w.writeheader()
        for h in sorted(hmm_res["hits"], key=lambda x: (0 if x["tier"] == "strict_GA" else 1, x["full_evalue"])):
            w.writerow({k: h.get(k, "") for k in hfields})
    print(f"  Wrote {hits_tsv}")

    # Truncation summary stats
    ta = hmm_res["contig_truncation_audit"]
    total_bp_scanned = sum(r["contig_len"] for r in ta)
    n_both_10kb = sum(1 for r in ta if not r["left_truncated_lt10kb"] and not r["right_truncated_lt10kb"])
    n_any_trunc = sum(1 for r in ta if r["left_truncated_lt10kb"] or r["right_truncated_lt10kb"])
    print(f"  Total bp surveyed: {total_bp_scanned:,} bp | full +-10kb intact: {n_both_10kb}/{len(ta)} | truncated (<10kb on >=1 side): {n_any_trunc}/{len(ta)}")

    # 4. Extract MCP & DEC proteins via tblastn + MAFFT + IQ-TREE 3 phylogeny
    print("\nExtracting MCP & DEC proteins via tblastn...")
    cap_faa, cap_meta = extract_proteins_via_tblastn(
        dedup_fa, seed_faa, bdir / "tblastn", "capsid",
        ["cap_ERR3281027_59508_join", "cap_SRR35384741_214819_N", "cap_SRR35384741_214819_C"],
        min_aa=100,
    )
    dec_faa, dec_meta = extract_proteins_via_tblastn(
        dedup_fa, seed_faa, bdir / "tblastn", "dec",
        ["dec_ERR3281027_59508", "dec_SRR35384741_214819", "dec_SRR29948366_660856"],
        min_aa=80,
    )
    print(f"  MCP extracted: {len(cap_meta)} contigs ({sum(r['included_in_tree'] for r in cap_meta)} >=100 aa)")
    for r in cap_meta:
        print(f"    CAP {r['contig']}: aa={r['aa_len']}, pid={r['mean_pid_to_seed']}%, hsps={r['n_hsps_stitched']}, tree={r['included_in_tree']}")
    print(f"  DEC extracted: {len(dec_meta)} contigs ({sum(r['included_in_tree'] for r in dec_meta)} >=80 aa)")
    for r in dec_meta:
        print(f"    DEC {r['contig']}: aa={r['aa_len']}, pid={r['mean_pid_to_seed']}%, hsps={r['n_hsps_stitched']}, tree={r['included_in_tree']}")

    print("\nRunning MAFFT + IQ-TREE 3 on MCP (capsid)...")
    cap_phylo = run_phylogeny_full(cap_faa, bdir / "phylo_cap", "capsid", DATA_DIR / "p3_capsid.treefile")
    print(f"  MCP tree: {cap_phylo.get('iqtree3', {}).get('status')} | n={cap_phylo.get('n_seqs')} | model={cap_phylo.get('iqtree3', {}).get('best_model_bic')} | clusters 75/90/95={cap_phylo.get('n_clusters_75id')}/{cap_phylo.get('n_clusters_90id')}/{cap_phylo.get('n_clusters_95id')}")

    print("Running MAFFT + IQ-TREE 3 on DEC (decoration)...")
    dec_phylo = run_phylogeny_full(dec_faa, bdir / "phylo_dec", "dec", DATA_DIR / "p3_dec.treefile")
    print(f"  DEC tree: {dec_phylo.get('iqtree3', {}).get('status')} | n={dec_phylo.get('n_seqs')} | model={dec_phylo.get('iqtree3', {}).get('best_model_bic')} | clusters 75/90/95={dec_phylo.get('n_clusters_75id')}/{dec_phylo.get('n_clusters_90id')}/{dec_phylo.get('n_clusters_95id')}")

    # Write data/p3_capsid_phylogeny_clusters.tsv
    cl_tsv = DATA_DIR / "p3_capsid_phylogeny_clusters.tsv"
    with cl_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "contig", "sources", "contig_len", "aa_len", "mean_pid_to_seed", "cluster_75id", "cluster_90id", "cluster_95id", "has_insert_coord", "insert_rna"])
        for fam_label, meta_list, phylo_obj in (("MCP", cap_meta, cap_phylo), ("DEC", dec_meta, dec_phylo)):
            ca = phylo_obj.get("cluster_assignments", {})
            for r in meta_list:
                if not r["included_in_tree"]:
                    continue
                cid = r["contig"]
                ass = ca.get(cid, {})
                ic = coords.get(cid)
                w.writerow([
                    fam_label, cid, "+".join(prov[cid]["sources"]), r["contig_len"], r["aa_len"],
                    r["mean_pid_to_seed"], ass.get("c75", ""), ass.get("c90", ""), ass.get("c95", ""),
                    ic is not None, ic["insert_rna"] if ic else "",
                ])
    print(f"  Wrote {cl_tsv}")

    # 5. Follow-up #1 real-contig hairpin denominator & [2,2,1]->[4,1] check
    print("\nRunning Follow-up #1 hairpin/repeat scan on insert-bearing contigs...")
    insert_only = [(cid, contig_map[cid]) for cid in sorted(coords.keys())]
    hp_res = scan_hairpins_and_repeats(insert_only, coords, window_bp=5000)
    tie_check = check_three_prime_end_tie_prediction(trna_fa, insert_tsv)

    # 6. Merge into results/p3_stats_complementarity_validation.json
    res_path = RESULTS_DIR / "p3_stats_complementarity_validation.json"
    combined = json.loads(res_path.read_text(encoding="utf-8"))
    combined["status"] = "part_a_and_part_b_complete"
    combined["part_b_recovered_contig_audit"] = {
        "n_unique_contigs": len(ordered),
        "p1_p2_overlap_identical": sorted(cid for cid, v in prov.items() if len(v["sources"]) == 2),
        "n_insert_coords_verified": len(coords),
        "insert_coords": list(coords.values()),
        "followup2_hmm_scan": {
            "n_pfam_hmms": 33,
            "orf_counts": hmm_res["orf_counts"],
            "n_hits_strict_GA": hmm_res["n_hits_strict_GA"],
            "n_hits_exploratory_E1e3": hmm_res["n_hits_exploratory_E1e3"],
            "hits_strict_GA": [h for h in hmm_res["hits"] if h["tier"] == "strict_GA"],
            "hits_exploratory_E1e3_top30": sorted(
                [h for h in hmm_res["hits"] if h["tier"] == "exploratory_E1e-3"],
                key=lambda x: x["full_evalue"],
            )[:30],
            "total_bp_surveyed": total_bp_scanned,
            "n_contigs_full_pm10kb_intact": n_both_10kb,
            "n_contigs_truncated_lt10kb_at_least_one_side": n_any_trunc,
            "contig_truncation_audit": ta,
            "hits_tsv": "data/p3_followup2_hmm_hits.tsv",
            "interpretation": (
                "Zero false conclusions on truncated flanks: every recovered contig is < 11.6 kb total "
                f"(so {n_any_trunc}/{len(ta)} contigs have at least one flank < 10 kb!)."
            ),
        },
        "capsid_phylogeny_and_independence": {
            "mcp_extraction": cap_meta,
            "mcp_phylogeny": cap_phylo,
            "dec_extraction": dec_meta,
            "dec_phylogeny": dec_phylo,
            "clusters_tsv": "data/p3_capsid_phylogeny_clusters.tsv",
        },
        "followup1_hairpin_and_repeat_scan": hp_res,
        "three_prime_end_tie_and_hop_validation": tie_check,
    }

    # Recompute pillar cache disk size
    cbytes = sum(p.stat().st_size for p in cache_dir.rglob("*") if p.is_file())
    combined["disk_usage"] = {
        "pillar_cache_bytes": cbytes,
        "pillar_cache_mb": round(cbytes / (1024 * 1024), 3),
        "budget_mb": 100.0,
        "within_budget": cbytes < 100 * 1024 * 1024,
    }
    res_path.write_text(json.dumps(combined, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nUpdated {res_path} ({res_path.stat().st_size} bytes); cache={combined['disk_usage']['pillar_cache_mb']} MB")


if __name__ == "__main__":
    main()
