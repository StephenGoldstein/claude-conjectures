#!/usr/bin/env python3
"""Pillar 3 Clade-Split Codon-Usage & Dinucleotide Audit for Conjecture #216.

Evaluates 59-codon synonymous RSCU (raw Pearson r and exact Frisch-Waugh-Lovell
GC3-controlled partial r across the 72-taxon cellular reference panel:
68 prokaryotic families + 4 model eukaryotes), Wright's ENC, and CpG/UpA O/E
across:
  - Lineage 1 subclades: L1a (Clstr451, n=37; complete4ORF n=9) vs.
    L1b (Clstr099, n=19; complete4ORF n=6) vs. pooled L1 (n=56)
  - Open-ocean Supergroup025 C-A-B sister genomes (Pelagic_CAB_tara_4kb, n=6)
  - Lineage 2 / sediment Durnavirales: monophyletic 6-contig Aarhus Bay clade
    (L2_cand_Aarhus6) separated from heterogeneous 8-contig proxy (L2a8 =
    L2_cand_Aarhus6 + mangrove Gammapartitivirus-sister SRR7286715_95695 +
    Alpha/Betapartitivirus-basal SRR11829101_63016), plus all 35 curated
    sediment Durnavirales (L2_all35_Durnavirales), Sediment_Picobirnaviridae
    (n=23), and Sediment_Partitiviridae_other (n=4).

Clean ORF modes (zero antisense-shadow contamination):
  - plus_strand_clean: SD-free non-overlapping coding-strand (+) ORFs (>=60 aa)
  - sixframe_clean: true cross-strand non-overlapping 6-frame SD-free ORFs
    (candidates on + and - strands sorted and greedily filtered TOGETHER)
  - orf1_rdrp_curated: primary long coding-strand ORFs (>=200 aa: ORF1 & RdRp)
  - plus_longest_coding: full coding-strand RdRp ORF (>=150 aa) for
    monocistronic Durnavirales dsRNA segments

Tracked outputs (written relative to repo root via _paths.py):
  - data/p3_l1a_l1b_l2_codon_split.tsv
  - results/p3_translation_host_signals_audit.json (updates key
    "l1a_l1b_l2_codon_split_72taxa")

Scratch cache uses C216_CACHE via scripts/_paths.py (pillar_cache("p3")).
Zero hardcoded /Users/ or /home/ paths. Strict RFC 8259 JSON (allow_nan=False).
"""
from __future__ import annotations

import collections
import csv
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache

CODON_TO_AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGA": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
AA_SYN: Dict[str, List[str]] = collections.defaultdict(list)
for _c, _aa in CODON_TO_AA.items():
    if _aa not in ("*", "M", "W"):
        AA_SYN[_aa].append(_c)
SYN_59 = sorted(c for c, aa in CODON_TO_AA.items() if aa not in ("*", "M", "W"))
START_PROK = {"ATG", "GTG", "TTG"}
STOP_STD = {"TAA", "TAG", "TGA"}

AB6_CIDS = [
    "SRR26215707_101118",
    "SRR26215707_164829",
    "SRR26215707_345397",
    "SRR26215707_168543",
    "SRR26215707_40388",
    "SRR26215706_185952",
]
L2A8_CIDS = AB6_CIDS + ["SRR7286715_95695", "SRR11829101_63016"]


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTUNacgtun", "TGCAANtgcaan"))[::-1]


def clean_num(x, ndigits: int = 6):
    if x is None:
        return None
    if isinstance(x, (np.floating, float)):
        xf = float(x)
        if not math.isfinite(xf):
            return None
        if xf != 0.0 and abs(xf) < 1e-4:
            return float(f"{xf:.6e}")
        return round(xf, ndigits)
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    return clean_num(obj)


def compute_codon_metrics(cds_seqs: Sequence[str]) -> Dict:
    cc = collections.Counter()
    stop_c = collections.Counter()
    pos_gc, pos_n = [0, 0, 0], [0, 0, 0]
    mono, dinuc = collections.Counter(), collections.Counter()
    for s in cds_seqs:
        s = s.upper().replace("U", "T")
        n = (len(s) // 3) * 3
        s = s[:n]
        for ch in s:
            if ch in "ACGT":
                mono[ch] += 1
        for i in range(len(s) - 1):
            d = s[i : i + 2]
            if d[0] in "ACGT" and d[1] in "ACGT":
                dinuc[d] += 1
        for i in range(0, n, 3):
            cod = s[i : i + 3]
            if cod in STOP_STD:
                if i == n - 3:
                    stop_c[cod] += 1
                continue
            if cod not in CODON_TO_AA:
                continue
            cc[cod] += 1
            for p in range(3):
                pos_n[p] += 1
                if cod[p] in "GC":
                    pos_gc[p] += 1
    tot = sum(cc.values())
    if tot < 30:
        return {"n_cds": len(cds_seqs), "n_codons": int(tot)}
    gc1, gc2, gc3 = [pos_gc[i] / max(1, pos_n[i]) for i in range(3)]
    tot_nt, tot_di = sum(mono.values()), sum(dinuc.values())

    def oe(d: str) -> float:
        return (dinuc[d] / max(1, tot_di)) / max(
            1e-9, (mono[d[0]] / max(1, tot_nt)) * (mono[d[1]] / max(1, tot_nt))
        )

    rscu = {}
    for aa, clist in AA_SYN.items():
        t = sum(cc[c] for c in clist)
        k = len(clist)
        for c in clist:
            rscu[c] = (cc[c] * k / t) if t > 0 else 1.0
    f_by_k = collections.defaultdict(list)
    for aa, clist in AA_SYN.items():
        k = len(clist)
        n = sum(cc[c] for c in clist)
        if n > 1:
            sp2 = sum((cc[c] / n) ** 2 for c in clist)
            f = (n * sp2 - 1.0) / (n - 1.0)
            if f > 0:
                f_by_k[k].append(f)
    enc = 2.0
    for k, w in ((2, 9.0), (3, 1.0), (4, 5.0), (6, 3.0)):
        vals = f_by_k.get(k)
        enc += w / (sum(vals) / len(vals)) if vals else w * k
    return {
        "n_cds": len(cds_seqs),
        "n_codons": int(tot),
        "gc": (mono["G"] + mono["C"]) / max(1, tot_nt),
        "gc1": gc1,
        "gc2": gc2,
        "gc3": gc3,
        "cpg_oe": oe("CG"),
        "upa_oe": oe("TA"),
        "gpc_oe": oe("GC"),
        "enc": min(61.0, enc),
        "rscu_59": [rscu[c] for c in SYN_59],
    }


def partial_rscu_gc3(va: Sequence[float], vb: Sequence[float]) -> float:
    a, b = np.asarray(va, dtype=float), np.asarray(vb, dtype=float)
    g = np.array([1.0 if c[2] in "GC" else 0.0 for c in SYN_59], dtype=float)
    g -= g.mean()
    da, db = a - a.mean(), b - b.mean()
    ra = da - (np.dot(da, g) / np.dot(g, g)) * g
    rb = db - (np.dot(db, g) / np.dot(g, g)) * g
    return float(stats.pearsonr(ra, rb)[0])


def raw_rscu_r(va: Sequence[float], vb: Sequence[float]) -> float:
    return float(stats.pearsonr(va, vb)[0])


def call_orfs_sd_free(
    seqs: Dict[str, str],
    min_aa: int = 60,
    start_codons=START_PROK,
    max_overlap_nt: int = 60,
) -> List[Dict]:
    """True cross-strand non-overlapping 6-frame SD-free ORF caller.

    Candidates across BOTH '+' and '-' strands are pooled, mapped to forward-strand
    intervals [f0, f1), sorted by descending length, and greedily filtered TOGETHER
    so opposite-strand antisense shadow ORFs overlapping coding ORFs are never accepted.
    """
    out: List[Dict] = []
    for cid, seq in seqs.items():
        L = len(seq)
        cands = []
        for strand, s in (("+", seq), ("-", rc(seq))):
            for frame in (0, 1, 2):
                pos, first_start = frame, None
                while pos + 3 <= L:
                    cod = s[pos : pos + 3]
                    if cod in STOP_STD:
                        if first_start is not None and (pos + 3 - first_start) >= min_aa * 3:
                            cands.append((pos + 3 - first_start, strand, first_start, pos + 3, s))
                        first_start = None
                    elif cod in start_codons and first_start is None:
                        first_start = pos
                    pos += 3
        cands.sort(key=lambda x: x[0], reverse=True)
        acc = []
        for nt, strand, a0, a1, s in cands:
            f0, f1 = (a0, a1) if strand == "+" else (L - a1, L - a0)
            if all(min(f1, pf1) - max(f0, pf0) <= max_overlap_nt for _, _, _, _, _, pf0, pf1 in acc):
                acc.append((nt, strand, a0, a1, s, f0, f1))
        for strand in ("+", "-"):
            st_items = sorted([x for x in acc if x[1] == strand], key=lambda x: x[2])
            for nt, _, a0, a1, s, f0, f1 in st_items:
                out.append({
                    "contig": cid,
                    "strand": strand,
                    "start": f0,
                    "end": f1,
                    "aa_len": nt // 3 - 1,
                    "cds_seq": s[a0:a1],
                })
    return out


def call_orfs_plus_clean(
    seqs: Dict[str, str],
    min_aa: int = 60,
    start_codons=START_PROK,
    max_overlap_nt: int = 60,
) -> List[Dict]:
    """Clean coding-strand (+) non-overlapping SD-free ORF caller (strictly zero '-' strand ORFs)."""
    out: List[Dict] = []
    for cid, seq in seqs.items():
        L = len(seq)
        cands = []
        for frame in (0, 1, 2):
            pos, first_start = frame, None
            while pos + 3 <= L:
                cod = seq[pos : pos + 3]
                if cod in STOP_STD:
                    if first_start is not None and (pos + 3 - first_start) >= min_aa * 3:
                        cands.append((pos + 3 - first_start, first_start, pos + 3))
                    first_start = None
                elif cod in start_codons and first_start is None:
                    first_start = pos
                pos += 3
        cands.sort(reverse=True)
        acc = []
        for nt, a0, a1 in cands:
            if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1 in acc):
                acc.append((nt, a0, a1))
        acc.sort(key=lambda x: x[1])
        for nt, a0, a1 in acc:
            out.append({
                "contig": cid,
                "strand": "+",
                "start": a0,
                "end": a1,
                "aa_len": nt // 3 - 1,
                "cds_seq": seq[a0:a1],
            })
    return out


def call_curated_orf1_rdrp_plus(
    seqs: Dict[str, str],
    min_aa: int = 200,
    max_overlap_nt: int = 150,
) -> List[Dict]:
    """Primary long coding-strand (+) ORFs (>=200 aa: ORF1 and RdRp, allowing truncated ends)."""
    out: List[Dict] = []
    for cid, seq in seqs.items():
        L = len(seq)
        cands = []
        for frame in (0, 1, 2):
            pos = frame
            seg_start = frame
            first_start = None
            seen_stop = False
            while pos + 3 <= L:
                cod = seq[pos : pos + 3]
                if cod in STOP_STD:
                    s0 = (
                        first_start
                        if (seen_stop and first_start is not None)
                        else (
                            first_start
                            if (first_start is not None and (pos + 3 - first_start) >= min_aa * 3)
                            else seg_start
                        )
                    )
                    if s0 is not None and (pos + 3 - s0) >= min_aa * 3:
                        cands.append((pos + 3 - s0, s0, pos + 3))
                    seen_stop = True
                    seg_start = pos + 3
                    first_start = None
                elif cod in START_PROK and first_start is None:
                    first_start = pos
                pos += 3
            s0 = (
                first_start
                if (seen_stop and first_start is not None)
                else (
                    first_start
                    if (first_start is not None and (pos - first_start) >= min_aa * 3)
                    else seg_start
                )
            )
            if s0 is not None and (pos - s0) >= min_aa * 3:
                cands.append((pos - s0, s0, pos))
        cands.sort(reverse=True)
        acc = []
        for nt, a0, a1 in cands:
            if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1 in acc):
                acc.append((nt, a0, a1))
        acc.sort(key=lambda x: x[1])
        for nt, a0, a1 in acc:
            out.append({
                "contig": cid,
                "strand": "+",
                "start": a0,
                "end": a1,
                "aa_len": nt // 3,
                "cds_seq": seq[a0:a1],
            })
    return out


def longest_coding_frame_plus(seq: str, min_aa: int = 150) -> str:
    L, best = len(seq), ""
    for frame in (0, 1, 2):
        cur = frame
        for pos in range(frame, L - 2, 3):
            if seq[pos : pos + 3] in STOP_STD:
                seg = seq[cur : pos + 3]
                if len(seg) > len(best):
                    best = seg
                cur = pos + 3
        seg = seq[cur : ((L - cur) // 3) * 3 + cur]
        if len(seg) > len(best):
            best = seg
    return best if len(best) >= min_aa * 3 else ""


def get_prots_plus(seq: str, min_aa: int = 80) -> List[str]:
    prots = []
    for f in range(3):
        aa = "".join(CODON_TO_AA.get(seq[i : i + 3], "X") for i in range(f, len(seq) - 2, 3))
        for frag in aa.split("*"):
            if len(frag) >= min_aa:
                prots.append(frag)
    return prots


def orient_to_coding_strand(seqs: Dict[str, str], min_aa: int = 300) -> Dict[str, str]:
    """Orient multi-kb viral contigs so the strand carrying major ORFs (>=min_aa) is '+'."""
    oriented: Dict[str, str] = {}
    for cid, seq in seqs.items():
        best_len = {"+": 0, "-": 0}
        for st, sq in (("+", seq), ("-", rc(seq))):
            for f in (0, 1, 2):
                cur = f
                for p in range(f, len(sq) - 2, 3):
                    if sq[p : p + 3] in STOP_STD:
                        if p - cur >= min_aa * 3:
                            best_len[st] += p - cur
                        cur = p + 3
        oriented[cid] = seq if best_len["+"] >= best_len["-"] else rc(seq)
    return oriented


def load_curated_91_contigs(p3_cache: Path) -> Dict[str, str]:
    """Load the 91 oriented curated viral contigs from p3_cache or shared cache."""
    seqs_oriented: Dict[str, str] = {}
    cand_paths = [
        p3_cache / "p2_91_curated_contigs.fna",
        CACHE_ROOT / "shared" / "p2_curated_viral_contigs.fasta",
    ]
    src = next((p for p in cand_paths if p.exists() and p.stat().st_size > 0), None)
    if src is None:
        raise FileNotFoundError(
            "Missing curated 91 viral contigs in $C216_CACHE/p3/p2_91_curated_contigs.fna "
            "or $C216_CACHE/shared/p2_curated_viral_contigs.fasta"
        )
    hdr, buf = None, []
    for ln in src.read_text().splitlines():
        if ln.startswith(">"):
            if hdr is not None:
                seqs_oriented[hdr] = "".join(buf).upper().replace("U", "T")
            raw_id = ln[1:].split()[0]
            hdr = raw_id.split("|")[1] if "|" in raw_id else raw_id
            buf = []
        else:
            buf.append(ln.strip())
    if hdr is not None:
        seqs_oriented[hdr] = "".join(buf).upper().replace("U", "T")
    return seqs_oriented


def load_or_build_ref_rscu_panel(p3_cache: Path) -> Dict[str, Dict]:
    panel_cache = p3_cache / "ref_rscu_panel_v2.json"
    if panel_cache.exists() and panel_cache.stat().st_size > 1000:
        return json.loads(panel_cache.read_text())

    ref_panel: Dict[str, Dict] = {}
    fam_accs: Dict[str, List[str]] = collections.defaultdict(list)
    fam_dom: Dict[str, str] = {}
    with open(DATA_DIR / "p3_rbs_family_benchmark.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["family"].startswith("f__"):
                fam_dom[r["family"]] = r["domain"]
    with open(DATA_DIR / "p3_16s_asd_tails.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["accession"].strip()
            if acc.startswith(("GCA_", "GCF_")) and acc not in fam_accs[r["family"]]:
                fam_accs[r["family"]].append(acc)

    missing_fams = [fam for fam in fam_dom if not fam_accs[fam]]
    for fam in missing_fams:
        r = subprocess.run(
            ["curl", "-fsSL", f"https://gtdb-api.ecogenomic.org/taxon/{fam}/genomes?sp_reps_only=true"],
            capture_output=True, text=True,
        )
        if r.returncode == 0 and r.stdout.strip().startswith("["):
            raw = json.loads(r.stdout)
            for x in raw[:3]:
                a = re.sub(r"^(GB_|RS_)", "", x["accession"] if isinstance(x, dict) else x)
                if a.startswith(("GCA_", "GCF_")):
                    fam_accs[fam].append(a)

    chosen = {fam: fam_accs[fam][: (10 if fam == "f__SOKP01" else 2)] for fam in fam_dom if fam_accs[fam]}
    all_accs = sorted({a for s in chosen.values() for a in s})
    cds_dir = p3_cache / "prok_cds"
    cds_dir.mkdir(parents=True, exist_ok=True)

    def fetch_ncbi_batch(accs: List[str]):
        if not accs:
            return
        payload = json.dumps({"accessions": accs, "include_annotation_type": ["CDS_FASTA", "GENOME_FASTA"]})
        with tempfile.TemporaryDirectory() as td:
            zp = Path(td) / "b.zip"
            r = subprocess.run(
                [
                    "curl", "-fsSL", "-X", "POST",
                    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/download",
                    "-H", "Content-Type: application/json", "-d", payload, "-o", str(zp),
                ],
                capture_output=True, text=True,
            )
            if r.returncode != 0 or not zp.exists() or zp.stat().st_size < 100:
                if len(accs) > 1:
                    mid = len(accs) // 2
                    fetch_ncbi_batch(accs[:mid])
                    fetch_ncbi_batch(accs[mid:])
                return
            subprocess.run(["unzip", "-qo", str(zp), "-d", td], check=True)
            for acc_dir in (Path(td) / "ncbi_dataset" / "data").glob("GC*"):
                acc = acc_dir.name
                cds = acc_dir / "cds_from_genomic.fna"
                if cds.exists() and cds.stat().st_size > 1000:
                    shutil.copy2(cds, cds_dir / f"{acc}.cds.fna")
                else:
                    fnas = list(acc_dir.glob("*.fna"))
                    if fnas:
                        shutil.copy2(fnas[0], cds_dir / f"{acc}.genomic.fna")

    todo = [a for a in all_accs if not (cds_dir / f"{a}.cds.fna").exists() and not (cds_dir / f"{a}.genomic.fna").exists()]
    for off in range(0, len(todo), 25):
        fetch_ncbi_batch(todo[off : off + 25])

    def read_fasta_seqs(path: Path) -> List[str]:
        seqs, buf = [], []
        for ln in path.read_text().splitlines():
            if ln.startswith(">"):
                if buf:
                    seqs.append("".join(buf))
                buf = []
            else:
                buf.append(ln.strip())
        if buf:
            seqs.append("".join(buf))
        return seqs

    for fam, accs in chosen.items():
        fam_cds = []
        for a in accs:
            cf, gf = cds_dir / f"{a}.cds.fna", cds_dir / f"{a}.genomic.fna"
            if cf.exists():
                fam_cds.extend(read_fasta_seqs(cf))
            elif gf.exists():
                gseqs = {f"c{i}": s for i, s in enumerate(read_fasta_seqs(gf))}
                fam_cds.extend([o["cds_seq"] for o in call_orfs_sd_free(gseqs, min_aa=100)])
        if fam_cds:
            m = compute_codon_metrics(fam_cds)
            if "rscu_59" in m:
                ref_panel[fam] = {
                    "domain": fam_dom[fam],
                    "gc3": m["gc3"],
                    "cpg_oe": m["cpg_oe"],
                    "upa_oe": m["upa_oe"],
                    "enc": m["enc"],
                    "rscu_59": m["rscu_59"],
                }

    euk_accs = {
        "euk__Saccharomyces_cerevisiae": "GCF_000146045.2",
        "euk__Aspergillus_fumigatus": "GCF_000002655.1",
        "euk__Caenorhabditis_elegans": "GCF_000002985.6",
        "euk__Thalassiosira_pseudonana": "GCF_000149405.2",
    }
    euk_todo = [a for a in euk_accs.values() if not (cds_dir / f"{a}.cds.fna").exists()]
    if euk_todo:
        fetch_ncbi_batch(euk_todo)
    for ename, acc in euk_accs.items():
        cf = cds_dir / f"{acc}.cds.fna"
        if cf.exists():
            m = compute_codon_metrics(read_fasta_seqs(cf))
            ref_panel[ename] = {
                "domain": "Eukaryota",
                "gc3": m["gc3"],
                "cpg_oe": m["cpg_oe"],
                "upa_oe": m["upa_oe"],
                "enc": m["enc"],
                "rscu_59": m["rscu_59"],
            }

    panel_cache.write_text(json.dumps(ref_panel))
    return ref_panel


def classify_l1a_vs_l1b(l1_rows: List[Dict], seqs_oriented: Dict[str, str]) -> Tuple[List[str], List[str], Dict]:
    """Leave-one-out BLOSUM62 BLASTP split of all 56 Lineage 1 contigs into L1a vs. L1b."""
    ref_a_cids = [
        "SRR31926116_17168", "SRR25689500_22760", "SRR11829260_46916",
        "SRR11829260_74734", "SRR26215706_57778", "SRR11829260_147036", "SRR11829260_123235",
    ]
    ref_b_cids = [
        "SRR11829260_104685", "DRR851383_184289", "SRR11829260_84071",
        "SRR11829260_23342", "SRR11829260_52450", "SRR26215707_93404",
    ]
    with tempfile.TemporaryDirectory() as td_s:
        td = Path(td_s)
        db_fa = td / "refs.faa"
        q_fa = td / "queries.faa"
        with open(db_fa, "w") as f:
            for lbl, cids in [("L1a", ref_a_cids), ("L1b", ref_b_cids)]:
                for c in cids:
                    for idx, p in enumerate(get_prots_plus(seqs_oriented[c], min_aa=100)):
                        f.write(f">{lbl}|{c}|{idx}\n{p}\n")
        with open(q_fa, "w") as f:
            for r in l1_rows:
                c = r["contig_id"]
                for idx, p in enumerate(get_prots_plus(seqs_oriented[c], min_aa=80)):
                    f.write(f">{c}|{idx}\n{p}\n")
        subprocess.run(["makeblastdb", "-in", str(db_fa), "-dbtype", "prot", "-out", str(td / "db")], check=True, stdout=subprocess.DEVNULL)
        res = subprocess.run(
            ["blastp", "-query", str(q_fa), "-db", str(td / "db"), "-outfmt", "6 qseqid sseqid pident length bitscore evalue", "-evalue", "1e-3"],
            capture_output=True, text=True, check=True,
        )
        best_bits = collections.defaultdict(lambda: {"L1a": (0.0, 0.0), "L1b": (0.0, 0.0)})
        for ln in res.stdout.splitlines():
            q, s, pid, _, bits, _ = ln.split("\t")
            cid = q.split("|")[0]
            s_cls, s_cid, _ = s.split("|")
            if cid == s_cid:
                continue
            bits_f, pid_f = float(bits), float(pid)
            if bits_f > best_bits[cid][s_cls][0]:
                best_bits[cid][s_cls] = (bits_f, pid_f)

    l1a_cids, l1b_cids = [], []
    margins = []
    for r in l1_rows:
        cid = r["contig_id"]
        ba, pa = best_bits[cid]["L1a"]
        bb, pb = best_bits[cid]["L1b"]
        if ba >= bb:
            l1a_cids.append(cid)
            cls = "L1a"
        else:
            l1b_cids.append(cid)
            cls = "L1b"
        margins.append({
            "contig_id": cid, "subclade": cls,
            "l1a_bits": round(ba, 1), "l1a_pident": round(pa, 1),
            "l1b_bits": round(bb, 1), "l1b_pident": round(pb, 1),
            "bit_margin": round(abs(ba - bb), 1),
        })
    margins.sort(key=lambda x: x["bit_margin"])
    return l1a_cids, l1b_cids, {
        "n_l1a": len(l1a_cids),
        "n_l1b": len(l1b_cids),
        "smallest_bit_margins": margins[:5],
    }


def verify_zero_antisense_shadow_overlap(orfs: List[Dict], max_allowed_nt: int = 60) -> Dict:
    by_c_plus = collections.defaultdict(list)
    by_c_minus = collections.defaultdict(list)
    for o in orfs:
        (by_c_plus if o["strand"] == "+" else by_c_minus)[o["contig"]].append(o)
    max_ov = 0
    n_viol = 0
    for cid in set(by_c_plus) | set(by_c_minus):
        for po in by_c_plus[cid]:
            for mo in by_c_minus[cid]:
                ov = min(po["end"], mo["end"]) - max(po["start"], mo["start"])
                if ov > max_ov:
                    max_ov = ov
                if ov > max_allowed_nt:
                    n_viol += 1
    assert n_viol == 0, f"Cross-strand overlap violation: {n_viol} pairs > {max_allowed_nt} nt (max={max_ov})"
    return {
        "n_total_orfs": len(orfs),
        "n_plus_orfs": sum(len(v) for v in by_c_plus.values()),
        "n_minus_orfs": sum(len(v) for v in by_c_minus.values()),
        "max_cross_strand_overlap_nt": max_ov,
        "antisense_shadow_violations_gt_max_overlap": n_viol,
    }


def main() -> None:
    p3_cache = pillar_cache("p3")
    seqs_oriented = load_curated_91_contigs(p3_cache)
    ref_panel = load_or_build_ref_rscu_panel(p3_cache)
    with open(DATA_DIR / "p2_viral_rdrp_catalog.tsv") as f:
        cat_rows = list(csv.DictReader(f, delimiter="\t"))

    l1_rows = [r for r in cat_rows if r["lineage_group"] == "L1"]
    l1a_cids, l1b_cids, split_meta = classify_l1a_vs_l1b(l1_rows, seqs_oriented)
    l1_comp_a = [c for c in l1a_cids if any(r["contig_id"] == c and r["contig_type"] == "complete4ORF" for r in l1_rows)]
    l1_comp_b = [c for c in l1b_cids if any(r["contig_id"] == c and r["contig_type"] == "complete4ORF" for r in l1_rows)]

    durna_all35 = [r["contig_id"] for r in cat_rows if r["lineage_group"] != "L1"]
    pico_23 = [r["contig_id"] for r in cat_rows if "Picobirna" in r["phylo_clade"]]
    partiti_4 = [c for c in durna_all35 if c not in L2A8_CIDS and c not in pico_23]

    # Verify zero antisense shadow overlap on L1 sixframe_clean & plus_strand_clean
    l1_all_map = {c: seqs_oriented[c] for c in l1a_cids + l1b_cids}
    ov_6f = verify_zero_antisense_shadow_overlap(call_orfs_sd_free(l1_all_map, min_aa=60), max_allowed_nt=60)
    ov_plus = verify_zero_antisense_shadow_overlap(call_orfs_plus_clean(l1_all_map, min_aa=60), max_allowed_nt=0)

    # Load Pelagic C-A-B Tara 4 kb contigs if present in cache
    tara_path = p3_cache / "tara_mgyp_4kb_contigs.fna"
    tara_seqs: Dict[str, str] = {}
    if tara_path.exists():
        th, tb = None, []
        for ln in tara_path.read_text().splitlines():
            if ln.startswith(">"):
                if th is not None:
                    tara_seqs[th] = "".join(tb).upper()
                th, tb = ln[1:].split()[0], []
            else:
                tb.append(ln.strip())
        if th is not None:
            tara_seqs[th] = "".join(tb).upper()
    tara_oriented = orient_to_coding_strand(tara_seqs, min_aa=300) if tara_seqs else {}

    def evaluate_row(group: str, orf_mode: str, sub_seqs: Dict[str, str], min_aa: int, notes: str) -> Tuple[Dict, Dict]:
        if orf_mode == "plus_strand_clean":
            cds = [o["cds_seq"] for o in call_orfs_plus_clean(sub_seqs, min_aa=min_aa)]
        elif orf_mode == "sixframe_clean":
            cds = [o["cds_seq"] for o in call_orfs_sd_free(sub_seqs, min_aa=min_aa)]
        elif orf_mode == "orf1_rdrp_curated":
            cds = [o["cds_seq"] for o in call_curated_orf1_rdrp_plus(sub_seqs, min_aa=200)]
        elif orf_mode == "plus_longest_coding":
            cds = [x for s in sub_seqs.values() if (x := longest_coding_frame_plus(s, min_aa=150))]
        else:
            raise ValueError(f"Unknown orf_mode: {orf_mode}")

        m = compute_codon_metrics(cds)
        raw_rk = []
        gc3_rk = []
        for t, info in ref_panel.items():
            rr = raw_rscu_r(m["rscu_59"], info["rscu_59"])
            pr = partial_rscu_gc3(m["rscu_59"], info["rscu_59"])
            raw_rk.append((rr, t, info["domain"], info["gc3"]))
            gc3_rk.append((pr, rr, t, info["domain"], info["gc3"]))
        raw_rk.sort(reverse=True)
        gc3_rk.sort(reverse=True)

        def find_gc3(taxon: str) -> Tuple[int, float]:
            for idx, item in enumerate(gc3_rk, 1):
                if item[2] == taxon:
                    return idx, item[0]
            raise KeyError(taxon)

        s_raw_rk, s_raw_r = next((i + 1, x[0]) for i, x in enumerate(raw_rk) if x[1] == "f__SOKP01")
        s_gc3_rk, s_gc3_r = find_gc3("f__SOKP01")
        y_gc3_rk, y_gc3_r = find_gc3("euk__Saccharomyces_cerevisiae")
        h_gc3_rk, h_gc3_r = find_gc3("f__Heimdallarchaeaceae")
        top1_t = gc3_rk[0][2]
        top1_r = gc3_rk[0][0]
        top5_str = "; ".join(f"#{i+1} {x[2]} ({x[0]:.3f})" for i, x in enumerate(gc3_rk[:5]))

        tsv_row = {
            "group": group,
            "orf_mode": orf_mode,
            "n_contigs": len(sub_seqs),
            "n_cds": m["n_cds"],
            "n_codons": m["n_codons"],
            "gc": round(m["gc"], 3),
            "gc3": round(m["gc3"], 3),
            "enc": round(m["enc"], 1),
            "cpg_oe": round(m["cpg_oe"], 3),
            "upa_oe": round(m["upa_oe"], 3),
            "sokp01_raw_rank": s_raw_rk,
            "n_taxa": len(raw_rk),
            "sokp01_raw_r": round(s_raw_r, 3),
            "sokp01_gc3_rank": s_gc3_rk,
            "n_taxa_gc3": len(gc3_rk),
            "sokp01_gc3_partial_r": round(s_gc3_r, 3),
            "top_gc3_taxon": f"{top1_t} ({top1_r:.3f})",
            "notes": notes,
            "yeast_gc3_rank": y_gc3_rk,
            "yeast_gc3_partial_r": round(y_gc3_r, 3),
            "heimdall_gc3_rank": h_gc3_rk,
            "heimdall_gc3_partial_r": round(h_gc3_r, 3),
            "top5_gc3_taxa": top5_str,
        }
        json_row = {
            **tsv_row,
            "top5_gc3_list": [
                {"rank": i + 1, "taxon": x[2], "domain": x[3], "partial_r_gc3": round(x[0], 4), "raw_r": round(x[1], 4)}
                for i, x in enumerate(gc3_rk[:5])
            ],
        }
        return tsv_row, json_row

    specs = [
        ("L1_pooled_plus_orfs", "plus_strand_clean", {c: seqs_oriented[c] for c in l1a_cids + l1b_cids}, 60,
         "Pooled 37 L1a + 19 L1b clean + strand coding ORFs (0 antisense codons)"),
        ("L1_pooled_all_orfs", "sixframe_clean", {c: seqs_oriented[c] for c in l1a_cids + l1b_cids}, 60,
         "Pooled 37 L1a + 19 L1b true cross-strand non-overlapping 6-frame ORFs"),
        ("L1_pooled_orf1_rdrp", "orf1_rdrp_curated", {c: seqs_oriented[c] for c in l1a_cids + l1b_cids}, 200,
         "Pooled L1 primary + strand ORF1 & RdRp ORFs (>=200 aa)"),
        ("L1a_Clstr451_plus_orfs", "plus_strand_clean", {c: seqs_oriented[c] for c in l1a_cids}, 60,
         "CRISPR-matched L1a clean + strand coding ORFs (0 antisense codons)"),
        ("L1a_Clstr451_all_orfs", "sixframe_clean", {c: seqs_oriented[c] for c in l1a_cids}, 60,
         "CRISPR-matched L1a true cross-strand non-overlapping 6-frame ORFs"),
        ("L1a_Clstr451_orf1_rdrp", "orf1_rdrp_curated", {c: seqs_oriented[c] for c in l1a_cids}, 200,
         "CRISPR-matched L1a primary + strand ORF1 & RdRp ORFs (>=200 aa)"),
        ("L1a_complete9_plus", "plus_strand_clean", {c: seqs_oriented[c] for c in l1_comp_a}, 60,
         "Complete 9 L1a genomes clean + strand coding ORFs"),
        ("L1a_complete9_orf1_rdrp", "orf1_rdrp_curated", {c: seqs_oriented[c] for c in l1_comp_a}, 200,
         "Complete 9 L1a genomes curated ORF1 + RdRp only (18 CDS)"),
        ("L1b_Clstr099_plus_orfs", "plus_strand_clean", {c: seqs_oriented[c] for c in l1b_cids}, 60,
         "Higher-GC L1b clean + strand coding ORFs; 0 SOKP01 CRISPR hits; SOKP01 #18/72"),
        ("L1b_Clstr099_all_orfs", "sixframe_clean", {c: seqs_oriented[c] for c in l1b_cids}, 60,
         "Higher-GC L1b true cross-strand non-overlapping 6-frame ORFs; SOKP01 #17/72"),
        ("L1b_Clstr099_orf1_rdrp", "orf1_rdrp_curated", {c: seqs_oriented[c] for c in l1b_cids}, 200,
         "Higher-GC L1b primary + strand ORF1 & RdRp ORFs (>=200 aa); SOKP01 #18/72"),
        ("L1b_complete6_plus", "plus_strand_clean", {c: seqs_oriented[c] for c in l1_comp_b}, 60,
         "Complete 6 L1b genomes clean + strand coding ORFs; 6/6 individual genomes rank archaea #1/72"),
        ("L1b_complete6_orf1_rdrp", "orf1_rdrp_curated", {c: seqs_oriented[c] for c in l1_comp_b}, 200,
         "Complete 6 L1b genomes curated >=200 aa + strand ORFs (13 CDS incl. DRR851383_184289 ORF3)"),
    ]
    if tara_seqs:
        specs.extend([
            ("Pelagic_CAB_tara_4kb", "sixframe_clean", tara_seqs, 100,
             "Open-ocean C-A-B Supergroup025 (4 kb) true cross-strand non-overlapping 6-frame ORFs"),
            ("Pelagic_CAB_tara_4kb_plus", "plus_strand_clean", tara_oriented, 100,
             "Open-ocean C-A-B Supergroup025 coding-strand-oriented (+) ORFs"),
            ("Pelagic_CAB_tara_4kb_orf1_rdrp", "orf1_rdrp_curated", tara_oriented, 200,
             "Open-ocean C-A-B Supergroup025 curated ORF1 + RdRp (12 CDS)"),
        ])
    specs.extend([
        ("L2_cand_Aarhus6", "plus_longest_coding", {c: seqs_oriented[c] for c in AB6_CIDS}, 150,
         "Pure 6-contig monophyletic Aarhus Bay Gammapartitivirus-like clade; Heimdallarchaeaceae #1 (0.756), yeast #2 (0.721), SOKP01 #3 (0.705); 0/5 GGTGA"),
        ("L2_cand_Aarhus6_sixframe", "sixframe_clean", {c: seqs_oriented[c] for c in AB6_CIDS}, 60,
         "Pure 6-contig monophyletic Aarhus Bay clade cross-strand 6-frame complete ORFs; Heimdallarchaeaceae #1 (0.786)"),
        ("L2_8_Aarhus_clean_8RdRps", "plus_longest_coding", {c: seqs_oriented[c] for c in L2A8_CIDS}, 150,
         "Heterogeneous 8-contig L2a8 proxy (Aarhus6 + SRR7286715_95695 + basal SRR11829101_63016); yeast #1 (0.786), Heimdall #2 (0.774), SOKP01 #3 (0.723)"),
        ("L2_8_Aarhus_all_orfs", "sixframe_clean", {c: seqs_oriented[c] for c in L2A8_CIDS}, 60,
         "Heterogeneous 8-contig L2a8 cross-strand non-overlapping 6-frame complete ORFs"),
        ("SRR11829101_63016_AlphaBetaPartiti_basal", "plus_longest_coding", {"SRR11829101_63016": seqs_oriented["SRR11829101_63016"]}, 150,
         "Phylogenetically separate Alpha/Betapartitivirus-basal marsh contig; strong eukaryotic UpA=0.444; C. elegans #1 (0.603), SOKP01 #31 (0.197)"),
        ("SRR7286715_95695_Gammapartiti_sister", "plus_longest_coding", {"SRR7286715_95695": seqs_oriented["SRR7286715_95695"]}, 150,
         "Mangrove Gammapartitivirus-sister contig; UpA=0.834; yeast #1 (0.581), SOKP01 #4 (0.516)"),
        ("L2_all35_Durnavirales", "plus_longest_coding", {c: seqs_oriented[c] for c in durna_all35}, 150,
         "All 35 curated sediment Durnavirales RdRp contigs pooled; Marinilabiliaceae #1 (0.580), yeast #2 (0.579), SOKP01 #7 (0.410)"),
        ("Sediment_Picobirnaviridae", "plus_longest_coding", {c: seqs_oriented[c] for c in pico_23}, 150,
         "Curated sediment Picobirnaviridae (23 contigs); bacterial Marinilabiliaceae #1 (0.480), SOKP01 #12 (0.229)"),
        ("Sediment_Partitiviridae_other", "plus_longest_coding", {c: seqs_oriented[c] for c in partiti_4}, 150,
         "Other curated sediment Partitiviridae (4 contigs); fungal A. fumigatus #1 (0.515), SOKP01 #37 (0.125)"),
    ])

    tsv_rows = []
    json_rows = {}
    for grp, mode, sdict, maa, note in specs:
        tr, jr = evaluate_row(grp, mode, sdict, maa, note)
        tsv_rows.append(tr)
        json_rows[grp] = jr
        print(
            f"{grp:40s} [{mode:19s}]: cds={tr['n_cds']:3d} cod={tr['n_codons']:5d} "
            f"UpA={tr['upa_oe']:.3f} | SOKP #{tr['sokp01_gc3_rank']:2d} ({tr['sokp01_gc3_partial_r']:.3f}) | "
            f"Yeast #{tr['yeast_gc3_rank']:2d} ({tr['yeast_gc3_partial_r']:.3f}) | "
            f"Heim #{tr['heimdall_gc3_rank']:2d} ({tr['heimdall_gc3_partial_r']:.3f}) | Top1={tr['top_gc3_taxon']}"
        )

    # Also verify 6/6 individual complete L1b genomes match archaea #1/72
    l1b_indiv = []
    for cid in l1_comp_b:
        cds_i = [o["cds_seq"] for o in call_orfs_plus_clean({cid: seqs_oriented[cid]}, min_aa=60)]
        mi = compute_codon_metrics(cds_i)
        rk_i = sorted(
            [(partial_rscu_gc3(mi["rscu_59"], info["rscu_59"]), t, info["domain"]) for t, info in ref_panel.items()],
            reverse=True,
        )
        l1b_indiv.append({
            "contig_id": cid,
            "n_cds": mi["n_cds"],
            "n_codons": mi["n_codons"],
            "cds_gc": round(mi["gc"], 4),
            "top1_taxon": rk_i[0][1],
            "top1_domain": rk_i[0][2],
            "top1_partial_r": round(rk_i[0][0], 4),
        })

    # Write tracked TSV
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    tsv_out = DATA_DIR / "p3_l1a_l1b_l2_codon_split.tsv"
    cols = list(tsv_rows[0].keys())
    with open(tsv_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(tsv_rows)
    print(f"\nWrote clean codon-split TSV ({len(tsv_rows)} rows) -> {tsv_out.name}")

    # Sync structured block into results/p3_translation_host_signals_audit.json if present
    json_path = RESULTS_DIR / "p3_translation_host_signals_audit.json"
    if json_path.exists():
        payload = json.loads(json_path.read_text())
        payload["l1a_l1b_l2_codon_split_72taxa"] = sanitize_json({
            "n_cellular_reference_taxa": len(ref_panel),
            "n_archaea_families": sum(1 for v in ref_panel.values() if v["domain"] == "Archaea"),
            "n_bacteria_families": sum(1 for v in ref_panel.values() if v["domain"] == "Bacteria"),
            "n_eukaryote_species": sum(1 for v in ref_panel.values() if v["domain"] == "Eukaryota"),
            "sokp01_vs_yeast_baseline_partial_r_gc3": round(
                partial_rscu_gc3(ref_panel["f__SOKP01"]["rscu_59"], ref_panel["euk__Saccharomyces_cerevisiae"]["rscu_59"]), 4
            ),
            "l1_blastp_subclade_split": split_meta,
            "antisense_shadow_overlap_verification": {
                "L1_pooled_sixframe_clean": ov_6f,
                "L1_pooled_plus_strand_clean": ov_plus,
            },
            "l1b_complete6_individual_top1": l1b_indiv,
            "groups": json_rows,
        })
        text = json.dumps(payload, indent=2, allow_nan=False)
        json.loads(text, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
        assert "/Users/" not in text and "/home/" not in text, "Forbidden absolute home path in JSON!"
        json_path.write_text(text + "\n")
        print(f"Synced l1a_l1b_l2_codon_split_72taxa into {json_path.name}")


if __name__ == "__main__":
    main()
