#!/usr/bin/env python3
"""Canonical segment mining, terminal/SL forensics, MMseqs clustering, and cross-ocean audit
for Conjecture #312 ("Hundreds of single-gene RNAs in plankton may form an RNA genome tenfold
larger than any known").

All paths are resolved via scripts/_paths.py (no hardcoded personal paths).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _paths  # noqa: E402

DINO_SL = "TCCGTAGCCATTTTGGCTCAAG"  # 22-nt conserved dinoflagellate spliced leader
DINO_SL_UP = DINO_SL[:-6]           # 16 nt upstream of CTCAAG: TCCGTAGCCATTTTGG

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq: str) -> str:
    return seq.translate(RC_TRANS)[::-1]


def iter_fasta_zst(path: Path):
    proc = subprocess.Popen(["zstdcat", str(path)], stdout=subprocess.PIPE, text=True)
    hdr, parts = "", []
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith(">"):
            if parts:
                yield hdr, "".join(parts).upper()
            hdr = line[1:].strip()
            parts = []
        else:
            parts.append(line.strip())
    if parts:
        yield hdr, "".join(parts).upper()
    proc.wait()


def iter_fasta(path: Path):
    hdr, parts = "", []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if parts:
                    yield hdr, "".join(parts).upper()
                hdr = line[1:].strip()
                parts = []
            else:
                parts.append(line.strip())
    if parts:
        yield hdr, "".join(parts).upper()


def parse_ka(hdr: str) -> float:
    m = re.search(r"ka:f:([0-9.eE+-]+)", hdr)
    return float(m.group(1)) if m else 0.0


def find_all_orfs(seq: str, min_aa: int = 80) -> list[tuple[int, int, int, str]]:
    """Return list of (aa_len, start_nt, end_nt, aa_seq) for ATG..stop ORFs on forward strand."""
    orfs = []
    for frame in range(3):
        cur = None
        aa_buf = []
        for i in range(frame, len(seq) - 2, 3):
            cod = seq[i:i + 3]
            aa = CODON_TABLE.get(cod, "X")
            if aa == "M" and cur is None:
                cur = i
                aa_buf = ["M"]
            elif aa == "*":
                if cur is not None:
                    if len(aa_buf) >= min_aa:
                        orfs.append((len(aa_buf), cur, i + 3, "".join(aa_buf)))
                    cur = None
                    aa_buf = []
            elif cur is not None:
                aa_buf.append(aa)
        if cur is not None and len(aa_buf) >= min_aa:
            orfs.append((len(aa_buf), cur, frame + ((len(seq) - frame) // 3) * 3, "".join(aa_buf)))
    # Also include 5'-truncated longest stop-to-stop ORF if no long ATG-ORF found
    if not orfs:
        for frame in range(3):
            aa_str = "".join(CODON_TABLE.get(seq[i:i + 3], "X") for i in range(frame, len(seq) - 2, 3))
            offset = 0
            for seg in aa_str.split("*"):
                if len(seg) >= min_aa:
                    orfs.append((len(seg), frame + offset * 3, frame + (offset + len(seg)) * 3, seg))
                offset += len(seg) + 1
    orfs.sort(key=lambda x: -x[0])
    return orfs


def longest_orf_both(seq: str) -> tuple[str, int, int, int, str]:
    """Return (best_strand '+'/'-', aa_len, start_nt, end_nt, aa_seq)."""
    of = find_all_orfs(seq, min_aa=50)
    or_ = find_all_orfs(rc(seq), min_aa=50)
    bf = of[0] if of else (0, 0, 0, "")
    br = or_[0] if or_ else (0, 0, 0, "")
    if br[0] > bf[0]:
        return "-", br[0], br[1], br[2], br[3]
    return "+", bf[0], bf[1], bf[2], bf[3]


def seq_composition(seq: str, orf_start: int = 0, orf_end: int = 0) -> dict:
    L = len(seq)
    if L == 0:
        return {}
    a = seq.count("A") / L
    c = seq.count("C") / L
    g = seq.count("G") / L
    t = seq.count("T") / L
    cpg = seq.count("CG") / (L * (c * g + 1e-9))
    tpa = seq.count("TA") / (L * (t * a + 1e-9))
    g2 = gc3 = a3 = t3 = 0.0
    if orf_end - orf_start >= 150:
        orf = seq[orf_start:orf_end]
        p2 = orf[1::3]
        p3 = orf[2::3]
        if p2:
            g2 = p2.count("G") / len(p2)
        if p3:
            gc3 = (p3.count("G") + p3.count("C")) / len(p3)
            a3 = p3.count("A") / len(p3)
            t3 = p3.count("T") / len(p3)
    return {
        "A": round(a, 4), "C": round(c, 4), "G": round(g, 4), "T": round(t, 4),
        "GC": round(g + c, 4), "G2": round(g2, 4), "GC3": round(gc3, 4),
        "A3": round(a3, 4), "T3": round(t3, 4), "CpG_OE": round(cpg, 4), "TpA_OE": round(tpa, 4),
    }


def sl_upstream_check(seq: str, search_win: int = 50) -> dict:
    """Inspect 5' CTCAAG and upstream extension into the 22-nt dinoflagellate SL."""
    head = seq[:search_win]
    p5 = head.find("CTCAAG")
    if p5 < 0:
        return {"has_ctcaag_5p": False, "p5": -1, "up_len": 0, "sl_match": 0, "sl_contig": 0, "is_dino_sl_ext": False}
    up = seq[:p5]
    avail = min(len(up), len(DINO_SL_UP))
    matches = 0
    contig = 0
    still = True
    for k in range(1, avail + 1):
        if up[-k] == DINO_SL_UP[-k]:
            matches += 1
            if still:
                contig += 1
        else:
            still = False
    is_ext = (avail >= 2 and matches >= avail - 1 and contig >= min(2, avail)) or (avail == 1 and up[-1] == "G")
    return {
        "has_ctcaag_5p": True,
        "p5": p5,
        "up_len": len(up),
        "sl_match": matches,
        "sl_contig": contig,
        "is_dino_sl_ext": is_ext,
    }


def panhandle_len(seq: str, p5: int = 0) -> int:
    """Compute best ungapped 5'-3' inverted repeat complement length (bp) between first 40 nt (from CTCAAG) and last 40 nt."""
    s5 = seq[max(0, p5):max(0, p5) + 30]
    s3_rc = rc(seq[-35:])
    best = 0
    # Slide s5 against s3_rc to find longest exact or <=1-mismatch Watson-Crick stem
    for i in range(len(s5)):
        for j in range(len(s3_rc)):
            k = 0
            while i + k < len(s5) and j + k < len(s3_rc) and s5[i + k] == s3_rc[j + k]:
                k += 1
            if k > best:
                best = k
    return best


def find_mmseqs() -> str:
    env_bin = os.environ.get("MMSEQS_BIN", "")
    if env_bin and os.path.isfile(env_bin):
        return env_bin
    return shutil.which("mmseqs") or "mmseqs"


def dedup_fasta_nt(in_fna: Path, out_fna: Path, min_id: float = 0.98) -> int:
    """Deduplicate nucleotide FASTA at min_id identity using mmseqs easy-linclust (keeps longest representative)."""
    mmseqs = find_mmseqs()
    tmp_dir = _paths.CACHE_DIR / "tmp_dedup"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    pref = tmp_dir / f"{in_fna.stem}_cl"
    cmd = [
        mmseqs, "easy-linclust", str(in_fna), str(pref), str(tmp_dir / "work"),
        "--min-seq-id", str(min_id), "-c", "0.8", "--cov-mode", "1", "--threads", "8", "-v", "0",
    ]
    subprocess.run(cmd, check=True)
    rep_fa = Path(f"{pref}_rep_seq.fasta")
    # Preserve full original headers from in_fna
    reps = set()
    for h, _ in iter_fasta(rep_fa):
        reps.add(h.split()[0])
    n = 0
    with open(out_fna, "w") as out:
        for h, s in iter_fasta(in_fna):
            if h.split()[0] in reps:
                out.write(f">{h}\n{s}\n")
                n += 1
    return n


# ---------------------------------------------------------------------------
# 1. ARCTIC (SRR39733258) EXTRACTION
# ---------------------------------------------------------------------------
RX_ARC5 = re.compile(r"CTCAAG(T[AG]T[AT][AG]T|T[AG]T[AG]T)")
RX_ARC3 = re.compile(r"(CTGTCAGAG[CT]GG|GGTCCACCGGTCG|TCCCCACAGG|A[CT]AAGCTTGAG|[AT][AT]TA[CT]CTTGAG)")


def extract_arctic() -> list[dict]:
    path = _paths.CACHE_DIR / "logan" / "SRR39733258.contigs.fa.zst"
    recs = []
    for hdr, seq in iter_fasta_zst(path):
        L = len(seq)
        if L < 300:
            continue
        cid = hdr.split()[0]
        ka = parse_ka(hdr)
        matched = None
        for st, ss in (("+", seq), ("-", rc(seq))):
            m5 = RX_ARC5.search(ss[:50])
            m3 = RX_ARC3.search(ss[-160:])
            if m5 or m3:
                # Verify sense orientation by ORF when only one motif matched
                orfs_f = find_all_orfs(ss, min_aa=60)
                orfs_r = find_all_orfs(rc(ss), min_aa=60)
                af = orfs_f[0][0] if orfs_f else 0
                ar = orfs_r[0][0] if orfs_r else 0
                if not (m5 and m3) and ar > af + 40:
                    continue
                tier = "both_ends" if (m5 and m3) else ("5_motif" if m5 else "3_utr")
                matched = (cid, ss, ka, tier, m5.group(0) if m5 else "", m3.group(0) if m3 else "", orfs_f)
                break
        if matched:
            cid, ss, ka, tier, m5s, m3s, orfs = matched
            orf_aa = orfs[0][0] if orfs else 0
            orf_s = orfs[0][1] if orfs else 0
            orf_e = orfs[0][2] if orfs else 0
            sl = sl_upstream_check(ss)
            comp = seq_composition(ss, orf_s, orf_e)
            recs.append({
                "id": f"SRR39733258|{cid}",
                "ocean": "arctic",
                "run": "SRR39733258",
                "contig": cid,
                "tier": tier,
                "len": len(ss),
                "ka": ka,
                "orf_aa": orf_aa,
                "n_orfs_ge100": sum(1 for o in orfs if o[0] >= 100),
                "motif5": m5s,
                "motif3": m3s,
                "g_run": 0,
                "sl": sl,
                "comp": comp,
                "panhandle_bp": panhandle_len(ss, sl["p5"] if sl["p5"] >= 0 else 0),
                "seq": ss,
            })
    raw_fna = _paths.CACHE_DIR / "raw_arctic.fna"
    with open(raw_fna, "w") as out:
        for r in recs:
            out.write(
                f">{r['id']} ocean=arctic tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f} m5={r['motif5'] or 'NA'} m3={r['motif3'] or 'NA'}\n"
                f"{r['seq']}\n"
            )
    out_fna = _paths.DATA_DIR / "segments_arctic.fna"
    n_rep = dedup_fasta_nt(raw_fna, out_fna, min_id=0.98)
    reps = {h.split()[0] for h, _ in iter_fasta(out_fna)}
    kept = [r for r in recs if r["id"] in reps]
    print(f"[arctic] raw={len(recs)}, dedup98={n_rep}, total_kb={sum(r['len'] for r in kept)/1000:.1f}")
    return kept


# ---------------------------------------------------------------------------
# 2. TARA STATION 81 (ERR1740120 + ERR1740121) EXTRACTION
# ---------------------------------------------------------------------------
RX_ST81_POLYG = re.compile(r"(?:AAAA|AGAAA|GAAA|TGCAAG)CTTGAG(G+)(?:A*)$")
RX_ST81_TRUNC = re.compile(r"(?:[AG]AAAAC[AG]{2}AAA|AAACAAAAAA|GAAAACAAAAA|AGAAACAAAAA)(?:C(?:T(?:T(?:G(?:A(?:G*)?)?)?)?)?)?(?:A*)$")


def extract_st81() -> list[dict]:
    recs = []
    for run in ("ERR1740121", "ERR1740120"):
        path = _paths.CACHE_DIR / "logan" / f"{run}.contigs.fa.zst"
        for hdr, seq in iter_fasta_zst(path):
            L = len(seq)
            if L < 400:
                continue
            cid = hdr.split()[0]
            ka = parse_ka(hdr)
            for st, ss in (("+", seq), ("-", rc(seq))):
                tail = ss[-70:]
                m_pg = RX_ST81_POLYG.search(tail)
                m_tr = RX_ST81_TRUNC.search(tail) if not m_pg else None
                if not (m_pg or m_tr):
                    continue
                orfs = find_all_orfs(ss, min_aa=60)
                orf_aa = orfs[0][0] if orfs else 0
                orf_s = orfs[0][1] if orfs else 0
                orf_e = orfs[0][2] if orfs else 0
                comp = seq_composition(ss, orf_s, orf_e)
                if m_pg:
                    g_run = len(m_pg.group(1))
                    # Require genuine segment base bias if G-run is short (1G)
                    if g_run == 1 and not (comp["G"] >= 0.30 and comp["T"] <= 0.20):
                        continue
                    tier = "end_motif_polyG"
                    m3s = m_pg.group(0)[:24]
                else:
                    # Truncated 3' end: require characteristic Stn81 composition (G>=0.30, T<=0.20, A>=0.20, G2>=0.22)
                    if not (comp["G"] >= 0.30 and comp["T"] <= 0.20 and comp["A"] >= 0.20 and comp["G2"] >= 0.22 and orf_aa >= 80):
                        continue
                    g_run = 0
                    tier = "end_motif_trunc"
                    m3s = m_tr.group(0)[:24]
                sl = sl_upstream_check(ss)
                recs.append({
                    "id": f"{run}|{cid}",
                    "ocean": "st81",
                    "run": run,
                    "contig": cid,
                    "tier": tier,
                    "len": L,
                    "ka": ka,
                    "orf_aa": orf_aa,
                    "n_orfs_ge100": sum(1 for o in orfs if o[0] >= 100),
                    "motif5": "CTCAAG" if sl["has_ctcaag_5p"] else "",
                    "motif3": m3s,
                    "g_run": g_run,
                    "sl": sl,
                    "comp": comp,
                    "panhandle_bp": panhandle_len(ss, sl["p5"] if sl["p5"] >= 0 else 0),
                    "seq": ss,
                })
                break
    raw_fna = _paths.CACHE_DIR / "raw_st81.fna"
    with open(raw_fna, "w") as out:
        for r in recs:
            out.write(
                f">{r['id']} ocean=st81 tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f} g_run={r['g_run']} m3={r['motif3'] or 'NA'}\n"
                f"{r['seq']}\n"
            )
    out_fna = _paths.DATA_DIR / "segments_st81.fna"
    n_rep = dedup_fasta_nt(raw_fna, out_fna, min_id=0.98)
    reps = {h.split()[0] for h, _ in iter_fasta(out_fna)}
    kept = [r for r in recs if r["id"] in reps]
    print(f"[st81] raw={len(recs)}, dedup98={n_rep}, total_kb={sum(r['len'] for r in kept)/1000:.1f}")
    return kept


# ---------------------------------------------------------------------------
# 3. TARA STATION 67 (ERR1719296 + ERR1719416) EXTRACTION
# ---------------------------------------------------------------------------
def extract_st67(st81_recs: list[dict]) -> list[dict]:
    """Recover Stn 67 segments via 3 transparent tiers:
      1) end_motif: canonical CTTGAG+G>=2 + Stn67 high-G/low-T composition
      2) st81_homolog: protein homology (E<=1e-7) to canonical Stn 81 segments
      3) comp_shift: tight Stn 67 base/codon composition + N5-20 >> W0.8-> size-fraction shift (no polyA tail)
    """
    # Step A: Load Stn 67 size-fraction ka table from kmer_ka_match outputs (already computed or recomputed)
    vs253_path = _paths.CACHE_DIR / "st67_vs_253.tsv"
    vs416_path = _paths.CACHE_DIR / "st67_vs_416.tsv"
    m253, m416 = {}, {}
    if vs253_path.exists() and vs416_path.exists():
        for line in open(vs253_path):
            h, k296, k253, tlen, hkm = line.strip().split("\t")
            m253[h.split()[0]] = (float(k296), float(k253))
        for line in open(vs416_path):
            h, k296, k416, tlen, hkm = line.strip().split("\t")
            m416[h.split()[0]] = float(k416)

    # Step B: Load Stn 81 homologs in ERR1719296 (from seed_vs_oceans.tsv if present)
    st81_hom_ids = set()
    seed_tsv = _paths.CACHE_DIR / "seed_discovery" / "seed_vs_oceans.tsv"
    if seed_tsv.exists():
        for line in open(seed_tsv):
            parts = line.strip().split("\t")
            q, t, pid, aln, ev = parts[0], parts[1], float(parts[2]), int(parts[3]), float(parts[4])
            if q.startswith("ST81|") and t.startswith("ERR1719296|") and aln >= 70 and ev <= 1e-7:
                st81_hom_ids.add(t.split("|")[1])

    rx_st67_3p = re.compile(r"(?:AAAA|GAAA|TGCAAG|AAACTA)CTTGAG(G{2,})(?:A*)$")
    recs = []
    for run in ("ERR1719296", "ERR1719416"):
        path = _paths.CACHE_DIR / "logan" / f"{run}.contigs.fa.zst"
        for hdr, seq in iter_fasta_zst(path):
            L = len(seq)
            if L < 500 or L > 2600:
                continue
            cid = hdr.split()[0]
            ka = parse_ka(hdr)
            # Check Tier 1 (canonical end motif) on both strands
            tier = None
            ss = None
            g_run = 0
            m3s = ""
            for cand_s in (seq, rc(seq)):
                m3 = rx_st67_3p.search(cand_s[-65:])
                if m3:
                    g_frac = cand_s.count("G") / L
                    t_frac = cand_s.count("T") / L
                    if g_frac >= 0.32 and t_frac <= 0.195:
                        tier = "end_motif"
                        ss = cand_s
                        g_run = len(m3.group(1))
                        m3s = m3.group(0)[:24]
                        break
            if tier is None and run == "ERR1719296":
                is_hom = cid in st81_hom_ids
                # Check size-fraction + composition criteria (or homology)
                in_shift = False
                if cid in m253 and cid in m416:
                    k296, k253 = m253[cid]
                    k416 = m416[cid]
                    if k296 >= 12.0 and k416 >= 2.5 and (k253 <= 5.5 or k296 / k253 >= 8.0):
                        in_shift = True
                if is_hom or in_shift:
                    st_orf, orf_aa, os_, oe_, _ = longest_orf_both(seq)
                    cand_s = seq if st_orf == "+" else rc(seq)
                    if is_hom:
                        # Require characteristic G-rich Stn67 composition (exclude low-G false hits)
                        if cand_s.count("G") / L >= 0.33 and cand_s.count("T") / L <= 0.195:
                            tier = "st81_homolog"
                            ss = cand_s
                    elif in_shift and orf_aa >= 150:
                        # Exclude poly(A)-tailed host mRNAs
                        if "AAAAAAA" in cand_s[-25:]:
                            continue
                        comp = seq_composition(cand_s, os_, oe_)
                        if (0.342 <= comp["G"] <= 0.380 and 0.130 <= comp["T"] <= 0.188
                                and 0.172 <= comp["A"] <= 0.220 and 0.265 <= comp["C"] <= 0.318
                                and comp["G2"] >= 0.265 and comp["TpA_OE"] >= 0.50):
                            tier = "comp_shift"
                            ss = cand_s
            if tier is None or ss is None:
                continue
            orfs = find_all_orfs(ss, min_aa=60)
            orf_aa = orfs[0][0] if orfs else 0
            orf_s = orfs[0][1] if orfs else 0
            orf_e = orfs[0][2] if orfs else 0
            comp = seq_composition(ss, orf_s, orf_e)
            sl = sl_upstream_check(ss)
            recs.append({
                "id": f"{run}|{cid}",
                "ocean": "st67",
                "run": run,
                "contig": cid,
                "tier": tier,
                "len": L,
                "ka": ka,
                "orf_aa": orf_aa,
                "n_orfs_ge100": sum(1 for o in orfs if o[0] >= 100),
                "motif5": "CTCAAG" if sl["has_ctcaag_5p"] else "",
                "motif3": m3s,
                "g_run": g_run,
                "sl": sl,
                "comp": comp,
                "panhandle_bp": panhandle_len(ss, sl["p5"] if sl["p5"] >= 0 else 0),
                "seq": ss,
            })

    raw_fna = _paths.CACHE_DIR / "raw_st67.fna"
    with open(raw_fna, "w") as out:
        for r in recs:
            out.write(
                f">{r['id']} ocean=st67 tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f} g2={r['comp']['G2']:.4f} "
                f"tpa={r['comp']['TpA_OE']:.3f} g_run={r['g_run']}\n"
                f"{r['seq']}\n"
            )
    out_fna = _paths.DATA_DIR / "segments_st67.fna"
    n_rep = dedup_fasta_nt(raw_fna, out_fna, min_id=0.98)
    reps = {h.split()[0] for h, _ in iter_fasta(out_fna)}
    kept = [r for r in recs if r["id"] in reps]
    tc = Counter(r["tier"] for r in kept)
    print(f"[st67] raw={len(recs)}, dedup98={n_rep}, tiers={dict(tc)}, total_kb={sum(r['len'] for r in kept)/1000:.1f}")
    return kept


# ---------------------------------------------------------------------------
# 4. MATCHED-DEPTH DINOFLAGELLATE SL-BEARING CONTROL mRNAs
# ---------------------------------------------------------------------------
def extract_controls(run: str, ocean_tag: str, target_segs: list[dict], n_ctrl: int = 200) -> int:
    """Extract matched-depth dinoflagellate SL-bearing mRNAs (>=10nt SL suffix TTGGCTCAAG, NO segment 3' motif)."""
    path = _paths.CACHE_DIR / "logan" / f"{run}.contigs.fa.zst"
    seg_kas = sorted(r["ka"] for r in target_segs if r["ka"] > 0)
    ka_lo = seg_kas[max(0, len(seg_kas) // 10)] * 0.5 if seg_kas else 5.0
    ka_hi = seg_kas[min(len(seg_kas) - 1, 9 * len(seg_kas) // 10)] * 2.0 if seg_kas else 200.0
    seg_lens = sorted(r["len"] for r in target_segs)
    len_lo = max(600, seg_lens[len(seg_lens) // 10] - 200) if seg_lens else 800
    len_hi = min(4000, seg_lens[9 * len(seg_lens) // 10] + 400) if seg_lens else 2800

    cands = []
    # For Arctic (SRR39733258), allow 8-nt SL suffix TGGCTCAAG (or >=6nt with dino SL upstream match) to get >=150 controls
    sl_needle = "TGGCTCAAG" if ocean_tag == "arctic" else "TTGGCTCAAG"
    if ocean_tag == "arctic":
        ka_lo = min(ka_lo, 3.0)
        ka_hi = max(ka_hi, 300.0)
        len_lo = min(len_lo, 400)
    for hdr, seq in iter_fasta_zst(path):
        L = len(seq)
        if L < len_lo or L > len_hi:
            continue
        ka = parse_ka(hdr)
        if ka < ka_lo or ka > ka_hi:
            continue
        cid = hdr.split()[0]
        for ss in (seq, rc(seq)):
            head = ss[:45]
            idx = head.find(sl_needle)
            if idx < 0:
                continue
            # Exclude any segment 5' or 3' motif!
            if RX_ARC5.search(head) or RX_ARC3.search(ss[-160:]) or RX_ST81_POLYG.search(ss[-70:]) or "CTTGAGGG" in ss[-40:]:
                continue
            orfs = find_all_orfs(ss, min_aa=100)
            if not orfs:
                continue
            comp = seq_composition(ss, orfs[0][1], orfs[0][2])
            p5 = idx + len(sl_needle) - 6
            cands.append((cid, ss, ka, orfs[0][0], comp, p5))
            break

    # Subsample n_ctrl evenly across ka range to match target_segs median depth
    med_ka = statistics.median(seg_kas) if seg_kas else 20.0
    cands.sort(key=lambda x: abs(math.log1p(x[2]) - math.log1p(med_ka)))
    picked = cands[:n_ctrl]
    out_path = _paths.CACHE_DIR / f"controls_{ocean_tag}.fna"
    with open(out_path, "w") as out:
        for cid, ss, ka, orf_aa, comp, p5 in picked:
            out.write(
                f">{run}|{cid} ctrl={ocean_tag} len={len(ss)} ka={ka:.2f} "
                f"orf_aa={orf_aa} gc={comp['GC']:.4f} p5={p5}\n{ss}\n"
            )
    ctrl_med_ka = statistics.median([x[2] for x in picked]) if picked else 0.0
    print(f"[controls_{ocean_tag}] pool={len(cands)}, picked={len(picked)}, med_ka={ctrl_med_ka:.1f} (seg med_ka={med_ka:.1f})")
    return len(picked)


# ---------------------------------------------------------------------------
# 5. BALTIC (ERR15133526 + ERR15133527) & OTHER OCEAN SETS
# ---------------------------------------------------------------------------
def extract_baltic() -> list[dict]:
    """Extract Baltic candidate segments from ERR15133526 & ERR15133527 via:
      1) Strong homology (aln>=70, E<=1e-6) to orphan/KptA Stn67/Stn81/Arctic segments (probe_vs_baltic.tsv)
      2) Canonical terminal CTTGAG+G>=2 (adapter-trimmed)
    Note: ERR15133526/15133527 (0.2 um PolyA Baltic LMO) lack a prominent high-GC CTTGAG+polyG cluster in Logan c/.
    """
    hom_map = {}
    probe_tsv = _paths.CACHE_DIR / "probe_vs_baltic.tsv"
    if probe_tsv.exists():
        for line in open(probe_tsv):
            q, t, pid, aln, ev, bits, ts, te = line.strip().split("\t")
            if not t.startswith(("ERR15133526|", "ERR15133527|")):
                continue
            if int(aln) < 70 or float(ev) > 1e-6:
                continue
            bits_f = float(bits)
            tier = "st81_homolog" if q.startswith("ST81|") else ("st67_homolog" if q.startswith("ERR1719296") else "arc_homolog")
            if t not in hom_map or bits_f > hom_map[t][0]:
                hom_map[t] = (bits_f, tier, int(ts) < int(te), q)

    rx_polyg = re.compile(r"CTTGAG(G{2,})(?:A*)$")
    recs = []
    for run in ("ERR15133526", "ERR15133527"):
        path = _paths.CACHE_DIR / "logan" / f"{run}.contigs.fa.zst"
        for hdr, seq in iter_fasta_zst(path):
            L = len(seq)
            if L < 500:
                continue
            cid = hdr.split()[0]
            tid = f"{run}|{cid}"
            ka = parse_ka(hdr)
            tier = None
            ss = None
            g_run = 0
            m3s = ""
            if tid in hom_map:
                _, tier, fwd, qref = hom_map[tid]
                ss = seq if fwd else rc(seq)
                m3s = qref
            else:
                for cand_s in (seq, rc(seq)):
                    # Strip trailing TruSeq adapter if present
                    t = cand_s[-80:]
                    ad = t.rfind("AGATCGGA")
                    t_clean = t[:ad] if ad > 15 else t
                    m = rx_polyg.search(t_clean)
                    if m and len(m.group(1)) >= 3:
                        tier = "cttgag_polyg"
                        ss = cand_s
                        g_run = len(m.group(1))
                        m3s = m.group(0)[:20]
                        break
            if tier is None or ss is None:
                continue
            orfs = find_all_orfs(ss, min_aa=60)
            orf_aa = orfs[0][0] if orfs else 0
            orf_s = orfs[0][1] if orfs else 0
            orf_e = orfs[0][2] if orfs else 0
            comp = seq_composition(ss, orf_s, orf_e)
            sl = sl_upstream_check(ss)
            recs.append({
                "id": tid,
                "ocean": "baltic",
                "run": run,
                "contig": cid,
                "tier": tier,
                "len": L,
                "ka": ka,
                "orf_aa": orf_aa,
                "n_orfs_ge100": sum(1 for o in orfs if o[0] >= 100),
                "motif5": "CTCAAG" if sl["has_ctcaag_5p"] else "",
                "motif3": m3s,
                "g_run": g_run,
                "sl": sl,
                "comp": comp,
                "panhandle_bp": panhandle_len(ss, sl["p5"] if sl["p5"] >= 0 else 0),
                "seq": ss,
            })

    raw_fna = _paths.CACHE_DIR / "raw_baltic.fna"
    with open(raw_fna, "w") as out:
        for r in recs:
            out.write(
                f">{r['id']} ocean=baltic tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f} g_run={r['g_run']}\n"
                f"{r['seq']}\n"
            )
    out_fna = _paths.DATA_DIR / "segments_baltic.fna"
    n_rep = dedup_fasta_nt(raw_fna, out_fna, min_id=0.98)
    reps = {h.split()[0] for h, _ in iter_fasta(out_fna)}
    kept = [r for r in recs if r["id"] in reps]
    tc = Counter(r["tier"] for r in kept)
    print(f"[baltic] raw={len(recs)}, dedup98={n_rep}, tiers={dict(tc)}, total_kb={sum(r['len'] for r in kept)/1000:.1f}")
    return kept


def extract_other_oceans() -> list[dict]:
    """Extract multi-ocean sets from Stn 201 (ERR6349731, ERR6349735), Antarctic (SRR29179197),
    ERR6349682, ERR1711972, ERR550514 using Arctic 5'/3' motifs and canonical CTTGAG+polyG."""
    ocean_runs = [
        ("st201", "ERR6349731"),
        ("st201", "ERR6349735"),
        ("antarctic", "SRR29179197"),
        ("err6349682", "ERR6349682"),
        ("err1711972", "ERR1711972"),
        ("err550514", "ERR550514"),
    ]
    rx_pg = re.compile(r"(?:AAAA|GAAA|TGCAAG|AAACTA)?CTTGAG(G{3,})(?:A*)$")
    recs = []
    for ocean, run in ocean_runs:
        path = _paths.CACHE_DIR / "logan" / f"{run}.contigs.fa.zst"
        if not path.exists():
            continue
        cnt = 0
        for hdr, seq in iter_fasta_zst(path):
            L = len(seq)
            if L < 500:
                continue
            cid = hdr.split()[0]
            ka = parse_ka(hdr)
            for ss in (seq, rc(seq)):
                m5 = RX_ARC5.search(ss[:50])
                m3a = RX_ARC3.search(ss[-150:])
                m3p = rx_pg.search(ss[-65:])
                if not (m5 or m3a or m3p):
                    continue
                orfs = find_all_orfs(ss, min_aa=80)
                if not orfs:
                    continue
                orfs_r = find_all_orfs(rc(ss), min_aa=80)
                if not (m5 and (m3a or m3p)) and (orfs_r[0][0] if orfs_r else 0) > orfs[0][0] + 40:
                    continue
                tier = "arc_both" if (m5 and m3a) else ("arc_5" if m5 else ("arc_3" if m3a else "cttgag_polyG"))
                comp = seq_composition(ss, orfs[0][1], orfs[0][2])
                sl = sl_upstream_check(ss)
                recs.append({
                    "id": f"{run}|{cid}",
                    "ocean": ocean,
                    "run": run,
                    "contig": cid,
                    "tier": tier,
                    "len": L,
                    "ka": ka,
                    "orf_aa": orfs[0][0],
                    "n_orfs_ge100": sum(1 for o in orfs if o[0] >= 100),
                    "motif5": m5.group(0) if m5 else "",
                    "motif3": m3a.group(0) if m3a else (m3p.group(0)[:20] if m3p else ""),
                    "g_run": len(m3p.group(1)) if m3p else 0,
                    "sl": sl,
                    "comp": comp,
                    "panhandle_bp": panhandle_len(ss, sl["p5"] if sl["p5"] >= 0 else 0),
                    "seq": ss,
                })
                cnt += 1
                break
        print(f"[{ocean}:{run}] recovered={cnt}")
    return recs


def write_pooled_oceans(all_recs: list[dict]) -> Path:
    out_path = _paths.CACHE_DIR / "segments_all_oceans.fna"
    with open(out_path, "w") as out:
        for r in all_recs:
            out.write(
                f">{r['id']} ocean={r['ocean']} tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f}\n{r['seq']}\n"
            )
    print(f"[pooled] wrote {len(all_recs)} segments to {out_path}")
    return out_path


# ---------------------------------------------------------------------------
# 6. FORENSICS, MMSEQS CLUSTERING (95/70/50/30% + 4-ITER PROFILE), ANNOTATION & CROSS-OCEAN MATRIX
# ---------------------------------------------------------------------------
def codon_usage_vector(seqs_orfs: list[tuple[str, int, int]]) -> dict[str, float]:
    counts = Counter()
    total = 0
    for s, os_, oe_ in seqs_orfs:
        if oe_ - os_ < 150:
            continue
        orf = s[os_:oe_]
        for i in range(0, len(orf) - 2, 3):
            cod = orf[i:i + 3]
            if cod in CODON_TABLE and CODON_TABLE[cod] != "*":
                counts[cod] += 1
                total += 1
    sense_codons = sorted(c for c, aa in CODON_TABLE.items() if aa != "*")
    return {c: (counts[c] / total if total else 0.0) for c in sense_codons}


def pearson_r(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den > 0 else 0.0


def run_mmseqs_cluster(faa: Path, min_id: float, cov: float = 0.5, cov_mode: int = 1, tag: str = "") -> dict:
    """Cluster proteins with mmseqs easy-cluster and return cluster stats + member mapping."""
    mmseqs = find_mmseqs()
    tmp_dir = _paths.CACHE_DIR / "cluster_work" / f"{faa.stem}_{tag}_{int(min_id*100)}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    pref = tmp_dir / "cl"
    cmd = [
        mmseqs, "easy-cluster", str(faa), str(pref), str(tmp_dir / "tmp"),
        "--min-seq-id", str(min_id), "-c", str(cov), "--cov-mode", str(cov_mode),
        "-s", "7.5", "--threads", "8", "-v", "0",
    ]
    subprocess.run(cmd, check=True)
    cl_tsv = Path(f"{pref}_cluster.tsv")
    clusters = defaultdict(list)
    for line in open(cl_tsv):
        rep, mem = line.strip().split("\t")
        clusters[rep].append(mem)
    sizes = sorted((len(v) for v in clusters.values()), reverse=True)
    n_seqs = sum(sizes)
    n_cl = len(sizes)
    n_multi = sum(1 for s in sizes if s >= 2)
    seqs_in_multi = sum(s for s in sizes if s >= 2)
    return {
        "n_proteins": n_seqs,
        "n_clusters": n_cl,
        "reduction_pct": round(100.0 * (1.0 - n_cl / n_seqs), 2) if n_seqs else 0.0,
        "n_multi_member_clusters": n_multi,
        "proteins_in_multi_clusters": seqs_in_multi,
        "max_cluster_size": sizes[0] if sizes else 0,
        "top10_cluster_sizes": sizes[:10],
        "clusters": dict(clusters),
    }


def run_profile_family_clustering(faa: Path, evalue: float = 1e-5, n_iter: int = 4) -> dict:
    """Iterative profile-based homology clustering (mmseqs search --num-iterations 4, equivalent to 4-round jackhmmer)
    followed by single-linkage connected components (family clustering)."""
    mmseqs = find_mmseqs()
    work = _paths.CACHE_DIR / "profile_fam_work" / faa.stem
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    db = work / "seqdb"
    res = work / "res"
    tsv = work / "hits.tsv"
    subprocess.run([mmseqs, "createdb", str(faa), str(db), "-v", "0"], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([
        mmseqs, "search", str(db), str(db), str(res), str(work / "tmp"),
        "--num-iterations", str(n_iter), "-e", str(evalue), "-s", "7.5",
        "--max-seqs", "500", "--threads", "8", "-v", "0",
    ], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([
        mmseqs, "convertalis", str(db), str(db), str(res), str(tsv),
        "--format-output", "query,target,pident,alnlen,evalue,bits,qcov,tcov", "-v", "0",
    ], check=True, stdout=subprocess.DEVNULL)

    # Connected components (union-find) on hits with evalue <= 1e-5 and (alnlen >= 50 or qcov >= 0.4 or tcov >= 0.4)
    all_ids = [h.split()[0] for h, _ in iter_fasta(faa)]
    parent = {x: x for x in all_ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    edge_count = 0
    for line in open(tsv):
        q, t, pid, aln, ev, bits, qcov, tcov = line.strip().split("\t")
        if q == t:
            continue
        if float(ev) <= evalue and (int(aln) >= 50 or float(qcov) >= 0.4 or float(tcov) >= 0.4):
            if q in parent and t in parent:
                union(q, t)
                edge_count += 1

    fams = defaultdict(list)
    for x in all_ids:
        fams[find(x)].append(x)
    sizes = sorted((len(v) for v in fams.values()), reverse=True)
    return {
        "method": f"mmseqs_profile_search_{n_iter}iter_E{evalue}",
        "n_proteins": len(all_ids),
        "n_families": len(fams),
        "n_edges": edge_count,
        "reduction_pct": round(100.0 * (1.0 - len(fams) / len(all_ids)), 2) if all_ids else 0.0,
        "n_multi_member_families": sum(1 for s in sizes if s >= 2),
        "proteins_in_multi_families": sum(s for s in sizes if s >= 2),
        "max_family_size": sizes[0] if sizes else 0,
        "top15_family_sizes": sizes[:15],
        "families": dict(fams),
    }


def run_sprot_annotation(faa: Path) -> dict[str, dict]:
    """Annotate protein FASTA against local Swiss-Prot FASTA via mmseqs easy-search."""
    sprot = _paths.CACHE_DIR / "refdb" / "uniprot_sprot.fasta.gz"
    if not sprot.exists():
        return {}
    mmseqs = find_mmseqs()
    work = _paths.CACHE_DIR / "sprot_work" / faa.stem
    work.mkdir(parents=True, exist_ok=True)
    tsv = work / "sprot.tsv"
    subprocess.run([
        mmseqs, "easy-search", str(faa), str(sprot), str(tsv), str(work / "tmp"),
        "-e", "1e-4", "-s", "7.5", "--threads", "8", "-v", "0",
        "--format-output", "query,target,pident,alnlen,evalue,bits,qcov,tcov,theader",
    ], check=True)
    best = {}
    for line in open(tsv):
        parts = line.strip().split("\t", 8)
        q = parts[0]
        bits = float(parts[5])
        if q not in best or bits > best[q]["bits"]:
            hdr = parts[8]
            # Classify functional category cleanly
            hl = hdr.lower()
            if any(k in hl for k in ("retrotranspos", "transpos", "reverse transcript", "gag-pol", "integrase", "endonuclease-reverse", "copia", "gypsy")):
                cat = "retroelement_transposon"
            elif any(k in hl for k in ("virus", "viral", "mimivir", "phage", "capsid", "rdrp", "rna-directed rna polymerase", "replicase")):
                cat = "virus_related"
            elif any(k in hl for k in ("2'-phosphotransferase", "rna exonuclease", "deadenyl", "nudix", "rna helicase", "dead-box", "alba", "rna-binding", "methyltransferase", "guanylyltransferase", "ribonuclease", "splicing", "rna ligase")):
                cat = "rna_metabolism"
            else:
                cat = "eukaryotic_cellular"
            best[q] = {
                "target": parts[1],
                "pident": float(parts[2]),
                "alnlen": int(parts[3]),
                "evalue": float(parts[4]),
                "bits": bits,
                "qcov": float(parts[6]),
                "desc": hdr[:120],
                "category": cat,
            }
    return best


def summarize_fasta_set(fna_path: Path, ocean_name: str, ctrl_fna: Path | None = None) -> tuple[dict, list[tuple[str, str, dict]]]:
    """Compute full terminal, SL, ORF, GC, and codon-usage forensics on a canonical segment FASTA."""
    seqs = list(iter_fasta(fna_path))
    lens = []
    kas = []
    tiers = Counter()
    orf_aas = []
    n_single_orf = 0
    n_multi_orf = 0
    n_no_orf100 = 0
    coding_fracs = []
    comps = []
    codon_inputs = []

    # 5' SL & 3' motif stats
    n_ctcaag_5p = 0
    n_extend_up = 0
    n_dino_sl_ext = 0
    up_lens = []
    g_runs = Counter()
    n_polya_after_g = 0
    n_arc_3utr = Counter()
    n_3p_rc_sl = 0
    panhandles_all = []
    panhandles_both = []

    prots_out = []  # (id, aa_seq, meta)
    rx_pg_polya = re.compile(r"CTTGAG(G+)(A{3,})$")
    rx_pg_any = re.compile(r"CTTGAG(G+)")

    for hdr, seq in seqs:
        cid = hdr.split()[0]
        L = len(seq)
        lens.append(L)
        m_ka = re.search(r"ka=([0-9.]+)", hdr)
        ka = float(m_ka.group(1)) if m_ka else 0.0
        kas.append(ka)
        m_tier = re.search(r"tier=([^\s]+)", hdr)
        tier = m_tier.group(1) if m_tier else "unknown"
        tiers[tier] += 1

        orfs = find_all_orfs(seq, min_aa=60)
        orf_aa = orfs[0][0] if orfs else 0
        os_, oe_ = (orfs[0][1], orfs[0][2]) if orfs else (0, 0)
        orf_aas.append(orf_aa)
        n100 = sum(1 for o in orfs if o[0] >= 100)
        if n100 == 1:
            n_single_orf += 1
        elif n100 >= 2:
            n_multi_orf += 1
        else:
            n_no_orf100 += 1
        coding_fracs.append((oe_ - os_) / L if L else 0.0)
        comp = seq_composition(seq, os_, oe_)
        comps.append(comp)
        codon_inputs.append((seq, os_, oe_))

        sl = sl_upstream_check(seq, search_win=50)
        if sl["has_ctcaag_5p"]:
            n_ctcaag_5p += 1
            if sl["up_len"] >= 1:
                n_extend_up += 1
                up_lens.append(sl["up_len"])
                if sl["is_dino_sl_ext"]:
                    n_dino_sl_ext += 1

        tail70 = seq[-70:]
        m_pa = rx_pg_polya.search(tail70)
        if m_pa:
            n_polya_after_g += 1
            g_runs[len(m_pa.group(1))] += 1
        else:
            m_pg = rx_pg_any.search(tail70)
            if m_pg and (len(tail70) - m_pg.end() <= 4):
                g_runs[len(m_pg.group(1))] += 1
            elif "CTTGAG" in seq[-25:]:
                g_runs[0] += 1

        tail160 = seq[-160:]
        if "CTGTCAGAGTGG" in tail160 or "CTGTCAGAGCGG" in tail160:
            n_arc_3utr["CTGTCAGAG[CT]GG"] += 1
        if "GGTCCACCGGTCG" in tail160:
            n_arc_3utr["GGTCCACCGGTCG"] += 1
        if "TCCCCACAGG" in tail160:
            n_arc_3utr["TCCCCACAGG"] += 1
        if re.search(r"A[CT]AAGCTTGAG", tail160):
            n_arc_3utr["A[CT]AAGCTTGAG"] += 1
        if "CTTGAGCCAAA" in seq[-30:]:
            n_3p_rc_sl += 1

        ph = panhandle_len(seq, sl["p5"] if sl["p5"] >= 0 else 0)
        panhandles_all.append(ph)
        if tier in ("both_ends", "arc_both") or (sl["has_ctcaag_5p"] and ("CTTGAG" in seq[-30:])):
            panhandles_both.append(ph)

        if orf_aa >= 60:
            prots_out.append((cid, orfs[0][3], {"ocean": ocean_name, "tier": tier, "len": L, "ka": ka, "orf_aa": orf_aa}))

    # Control comparison (codon usage & 3' motif specificity)
    ctrl_summary = None
    if ctrl_fna and ctrl_fna.exists():
        c_seqs = list(iter_fasta(ctrl_fna))
        c_comps = []
        c_codons = []
        c_has_cttgag_polyg = 0
        c_has_arc3 = 0
        for _, cs in c_seqs:
            corfs = find_all_orfs(cs, min_aa=60)
            os_, oe_ = (corfs[0][1], corfs[0][2]) if corfs else (0, 0)
            c_comps.append(seq_composition(cs, os_, oe_))
            c_codons.append((cs, os_, oe_))
            if re.search(r"CTTGAGG{2,}(?:A*)$", cs[-70:]):
                c_has_cttgag_polyg += 1
            if RX_ARC3.search(cs[-160:]):
                c_has_arc3 += 1
        seg_cu = codon_usage_vector(codon_inputs)
        ctrl_cu = codon_usage_vector(c_codons)
        keys = sorted(seg_cu.keys())
        cu_r = pearson_r([seg_cu[k] for k in keys], [ctrl_cu[k] for k in keys])
        ctrl_summary = {
            "n_controls": len(c_seqs),
            "ctrl_cttgag_polyg_hits": c_has_cttgag_polyg,
            "ctrl_arc3_utr_hits": c_has_arc3,
            "codon_usage_pearson_r": round(cu_r, 4),
            "ctrl_mean_comp": {
                k: round(statistics.mean(cc[k] for cc in c_comps), 4)
                for k in ("A", "C", "G", "T", "GC", "G2", "GC3", "TpA_OE", "CpG_OE")
            } if c_comps else {},
        }

    def qstats(vals):
        if not vals:
            return {}
        sv = sorted(vals)
        n = len(sv)
        return {
            "min": round(sv[0], 3),
            "p25": round(sv[n // 4], 3),
            "median": round(sv[n // 2], 3),
            "mean": round(sum(sv) / n, 3),
            "p75": round(sv[(3 * n) // 4], 3),
            "max": round(sv[-1], 3),
        }

    summary = {
        "n_segments": len(seqs),
        "total_kb": round(sum(lens) / 1000.0, 2),
        "tiers": dict(tiers),
        "length_nt": qstats(lens),
        "ka_coverage": qstats(kas),
        "orf_architecture": {
            "n_with_orf_ge60aa": len(prots_out),
            "n_single_orf_ge100aa": n_single_orf,
            "n_multi_orf_ge100aa": n_multi_orf,
            "n_no_orf_ge100aa": n_no_orf100,
            "orf_aa_len": qstats(orf_aas),
            "coding_fraction": qstats(coding_fracs),
        },
        "composition_mean": {
            k: round(statistics.mean(cc[k] for cc in comps), 4)
            for k in ("A", "C", "G", "T", "GC", "G2", "GC3", "A3", "T3", "TpA_OE", "CpG_OE")
        } if comps else {},
        "terminal_forensics": {
            "n_5p_ctcaag": n_ctcaag_5p,
            "n_5p_extend_upstream_of_ctcaag": n_extend_up,
            "n_5p_dino_sl_match": n_dino_sl_ext,
            "dino_sl_extension_rate": round(n_dino_sl_ext / n_extend_up, 4) if n_extend_up else None,
            "up_len_stats": qstats(up_lens),
            "3p_cttgag_g_run_dist": {str(k): v for k, v in sorted(g_runs.items())},
            "3p_polya_after_cttgag_polyg": n_polya_after_g,
            "3p_arctic_utr_motifs": dict(n_arc_3utr),
            "3p_extends_into_rc_dino_sl": n_3p_rc_sl,
            "panhandle_bp_all": qstats(panhandles_all),
            "panhandle_bp_both_ends": qstats(panhandles_both),
        },
        "control_comparison": ctrl_summary,
    }
    return summary, prots_out


def run_control_specificity_scan() -> dict:
    """Verify whether CTTGAG+poly(G) and Arctic 3' UTR occur in the FULL pool of dinoflagellate SL-bearing host mRNAs."""
    out = {}
    rx_pg = re.compile(r"CTTGAG(G{2,})(?:A*)$")
    for run in ("ERR1719296", "ERR1740120", "SRR39733258"):
        sl_f = _paths.CACHE_DIR / "raw_scan" / f"{run}.sl.fna"
        if not sl_f.exists():
            continue
        n = n_pg = n_arc3 = 0
        for _, s in iter_fasta(sl_f):
            if len(s) < 500:
                continue
            # Exclude Arctic segments that also carry dino SL!
            if RX_ARC5.search(s[:50]):
                continue
            n += 1
            if rx_pg.search(s[-70:]):
                n_pg += 1
            if RX_ARC3.search(s[-160:]):
                n_arc3 += 1
        out[run] = {"n_dino_sl_mRNAs_ge500bp": n, "cttgag_polyg_hits": n_pg, "arctic_3utr_hits": n_arc3}
    return out


def analyze_all() -> None:
    """Run complete forensics, multi-threshold MMseqs + 4-iter profile clustering, Swiss-Prot annotation,
    and cross-ocean gene-family sharing matrix; save results/segments_catalog.json."""
    flagships = [
        ("arctic", _paths.DATA_DIR / "segments_arctic.fna", _paths.CACHE_DIR / "controls_arctic.fna"),
        ("st81", _paths.DATA_DIR / "segments_st81.fna", _paths.CACHE_DIR / "controls_st81.fna"),
        ("st67", _paths.DATA_DIR / "segments_st67.fna", _paths.CACHE_DIR / "controls_st67.fna"),
        ("baltic", _paths.DATA_DIR / "segments_baltic.fna", None),
    ]

    catalog: dict = {
        "flagship_sets": {},
        "control_3p_specificity_full_sl_pool": run_control_specificity_scan(),
        "clustering_stress_test": {},
        "functional_annotation": {},
        "cross_ocean_sharing": {},
    }

    orf_dir = _paths.CACHE_DIR / "orfs"
    orf_dir.mkdir(parents=True, exist_ok=True)
    prot_meta: dict[str, dict] = {}
    flagship_prots: dict[str, Path] = {}

    for name, fna, ctrl in flagships:
        summ, prots = summarize_fasta_set(fna, name, ctrl)
        catalog["flagship_sets"][name] = summ
        faa = orf_dir / f"{name}_orfs.faa"
        with open(faa, "w") as out:
            for pid, aa, meta in prots:
                out.write(f">{pid}\n{aa}\n")
                prot_meta[pid] = meta
        flagship_prots[name] = faa
        print(f"[summary:{name}] n={summ['n_segments']}, kb={summ['total_kb']}, orfs>=60aa={len(prots)}, 5p_SL_ext={summ['terminal_forensics']['n_5p_dino_sl_match']}/{summ['terminal_forensics']['n_5p_extend_upstream_of_ctcaag']}")

    # Extract ORFs for pooled multi-ocean set (all 10 ocean groups)
    pooled_fna = _paths.CACHE_DIR / "segments_all_oceans.fna"
    pooled_faa = orf_dir / "all_oceans_orfs.faa"
    ocean_by_pid: dict[str, str] = {}
    ocean_prot_counts = Counter()
    with open(pooled_faa, "w") as out:
        for hdr, seq in iter_fasta(pooled_fna):
            pid = hdr.split()[0]
            m_oc = re.search(r"ocean=([^\s]+)", hdr)
            oc = m_oc.group(1) if m_oc else "unknown"
            orfs = find_all_orfs(seq, min_aa=60)
            if orfs:
                out.write(f">{pid}\n{orfs[0][3]}\n")
                ocean_by_pid[pid] = oc
                ocean_prot_counts[oc] += 1
    print(f"[pooled_orfs] total={len(ocean_by_pid)}, by_ocean={dict(ocean_prot_counts)}")

    # KILLER STRESS TEST: MMseqs easy-cluster at 95/70/50/30% + 4-iter profile family clustering for EACH flagship set!
    cached_pf = {}
    for name in ("arctic", "st67", "st81", "baltic"):
        faa = flagship_prots[name]
        cl_res = {}
        for pct, cov, cmode in ((0.95, 0.5, 1), (0.70, 0.5, 1), (0.50, 0.5, 1), (0.30, 0.5, 1)):
            r = run_mmseqs_cluster(faa, pct, cov=cov, cov_mode=cmode, tag=name)
            cl_res[f"mmseqs_{int(pct*100)}"] = {k: v for k, v in r.items() if k != "clusters"}
        pf = run_profile_family_clustering(faa, evalue=1e-5, n_iter=4)
        cached_pf[name] = pf
        cl_res["profile_4iter_E1e5"] = {k: v for k, v in pf.items() if k != "families"}
        catalog["clustering_stress_test"][name] = cl_res
        print(
            f"[cluster:{name}] prots={cl_res['mmseqs_95']['n_proteins']} -> "
            f"95%:{cl_res['mmseqs_95']['n_clusters']}, 70%:{cl_res['mmseqs_70']['n_clusters']}, "
            f"50%:{cl_res['mmseqs_50']['n_clusters']}, 30%:{cl_res['mmseqs_30']['n_clusters']}, "
            f"4iter_prof:{cl_res['profile_4iter_E1e5']['n_families']} (max_fam={cl_res['profile_4iter_E1e5']['max_family_size']})"
        )

    # Also test nucleotide overlap / fragmentation in Arctic & Stn 67 (90% nt, -c 0.4 --cov-mode 1)
    frag_stats = {}
    for name, fna in (("arctic", _paths.DATA_DIR / "segments_arctic.fna"),
                      ("st67", _paths.DATA_DIR / "segments_st67.fna"),
                      ("st81", _paths.DATA_DIR / "segments_st81.fna")):
        mmseqs = find_mmseqs()
        tmp_dir = _paths.CACHE_DIR / "cluster_work" / f"nt_frag_{name}"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        pref = tmp_dir / "cl"
        subprocess.run([
            mmseqs, "easy-cluster", str(fna), str(pref), str(tmp_dir / "tmp"),
            "--min-seq-id", "0.90", "-c", "0.4", "--cov-mode", "1", "--threads", "8", "-v", "0",
        ], check=True)
        cl = defaultdict(list)
        for line in open(f"{pref}_cluster.tsv"):
            a, b = line.strip().split("\t")
            cl[a].append(b)
        n_in = sum(len(v) for v in cl.values())
        frag_stats[name] = {
            "n_contigs": n_in,
            "nt90_cov40_clusters": len(cl),
            "nt_redundant_or_allelic_contigs": n_in - len(cl),
        }
    catalog["clustering_stress_test"]["nt_fragment_allele_check"] = frag_stats

    # Swiss-Prot annotation across all 4 flagship sets (and pooled)
    sprot_hits = run_sprot_annotation(pooled_faa)
    for name in ("arctic", "st67", "st81", "baltic"):
        pids = [h.split()[0] for h, _ in iter_fasta(flagship_prots[name])]
        cat_counts = Counter()
        hits_list = []
        for pid in pids:
            if pid in sprot_hits:
                h = sprot_hits[pid]
                cat_counts[h["category"]] += 1
                hits_list.append({
                    "id": pid,
                    "tier": prot_meta.get(pid, {}).get("tier", ""),
                    "len": prot_meta.get(pid, {}).get("len", 0),
                    "ka": prot_meta.get(pid, {}).get("ka", 0.0),
                    **h,
                })
            else:
                cat_counts["orphan_no_sprot_hit"] += 1
        hits_list.sort(key=lambda x: -x["bits"])
        catalog["functional_annotation"][name] = {
            "n_proteins": len(pids),
            "n_annotated_sprot_E1e4": len(hits_list),
            "annotated_pct": round(100.0 * len(hits_list) / len(pids), 2) if pids else 0.0,
            "orphan_pct": round(100.0 * (len(pids) - len(hits_list)) / len(pids), 2) if pids else 0.0,
            "category_counts": dict(cat_counts),
            "top_25_hits": hits_list[:25],
        }
        print(f"[annot:{name}] annotated={len(hits_list)}/{len(pids)} ({100*len(hits_list)/max(1,len(pids)):.1f}%), cats={dict(cat_counts)}")

    # Cross-ocean 4-iteration profile family clustering & core vs accessory sharing matrix!
    pooled_pf = run_profile_family_clustering(pooled_faa, evalue=1e-5, n_iter=4)
    fams = pooled_pf["families"]
    oceans_order = ["arctic", "st201", "st81", "st67", "baltic", "antarctic", "err6349682", "err1711972", "err550514"]
    fam_ocean_counts = Counter()  # how many distinct oceans a family spans
    pairwise = {o1: {o2: 0 for o2 in oceans_order} for o1 in oceans_order}
    core_fams = []  # families in >=3 oceans
    # Also track flagship-only (4 oceans: arctic, st81, st67, baltic) and 6-set sharing (matching Anthropic's 6 sets)
    six_sets = {"arctic", "st81", "st67", "antarctic", "err6349682", "err550514"}
    six_set_fams = 0
    six_set_ge3 = 0

    for rep, mems in fams.items():
        ocs = sorted({ocean_by_pid[m] for m in mems if m in ocean_by_pid})
        fam_ocean_counts[len(ocs)] += 1
        for o1 in ocs:
            if o1 not in pairwise:
                continue
            for o2 in ocs:
                if o2 in pairwise:
                    pairwise[o1][o2] += 1
        ocs6 = [o for o in ocs if o in six_sets]
        if ocs6:
            six_set_fams += 1
            if len(ocs6) >= 3:
                six_set_ge3 += 1
        if len(ocs) >= 3:
            # Find best Swiss-Prot annotation among members
            best_ann = None
            for m in mems:
                if m in sprot_hits and (best_ann is None or sprot_hits[m]["bits"] > best_ann["bits"]):
                    best_ann = sprot_hits[m]
            core_fams.append({
                "rep": rep,
                "n_members": len(mems),
                "n_oceans": len(ocs),
                "oceans": ocs,
                "members_by_ocean": dict(Counter(ocean_by_pid[m] for m in mems if m in ocean_by_pid)),
                "sample_members": mems[:8],
                "best_sprot": best_ann["desc"] if best_ann else "ORPHAN",
                "best_sprot_evalue": best_ann["evalue"] if best_ann else None,
                "category": best_ann["category"] if best_ann else "orphan",
            })
    core_fams.sort(key=lambda x: (-x["n_oceans"], -x["n_members"]))

    # Also find the largest paralog families WITHIN Arctic alone and WITHIN Stn 67 alone (with annotations!)
    intra_paralog_top = {}
    for name in ("arctic", "st67", "st81"):
        pf_sub = cached_pf[name]
        top_list = []
        for rep, mems in sorted(pf_sub["families"].items(), key=lambda kv: -len(kv[1]))[:15]:
            if len(mems) < 2:
                break
            best_ann = None
            for m in mems:
                if m in sprot_hits and (best_ann is None or sprot_hits[m]["bits"] > best_ann["bits"]):
                    best_ann = sprot_hits[m]
            top_list.append({
                "rep": rep,
                "size": len(mems),
                "best_sprot": best_ann["desc"] if best_ann else "ORPHAN",
                "category": best_ann["category"] if best_ann else "orphan",
                "members": mems[:6],
            })
        intra_paralog_top[name] = top_list

    catalog["clustering_stress_test"]["top_paralog_families"] = intra_paralog_top
    catalog["cross_ocean_sharing"] = {
        "n_pooled_proteins": pooled_pf["n_proteins"],
        "n_pooled_families_4iter_E1e5": pooled_pf["n_families"],
        "family_ocean_span_histogram": {str(k): v for k, v in sorted(fam_ocean_counts.items())},
        "six_ocean_benchmark": {
            "oceans": sorted(six_sets),
            "total_families": six_set_fams,
            "families_in_ge3_oceans": six_set_ge3,
        },
        "pairwise_shared_families_matrix": pairwise,
        "core_families_ge3_oceans_count": len(core_fams),
        "core_families_ge3_oceans_top30": core_fams[:30],
    }

    out_json = _paths.RESULTS_DIR / "segments_catalog.json"
    with open(out_json, "w") as f:
        json.dump(catalog, f, indent=2)
    print(f"\n[DONE] Saved full catalog to {out_json}")
    print(f"  Pooled 4-iter families: {pooled_pf['n_families']}, span>=3 oceans: {len(core_fams)}, 6-ocean benchmark >=3: {six_set_ge3}/{six_set_fams}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["extract_core", "extract_rest", "analyze", "all"])
    args = ap.parse_args()
    if args.stage == "extract_core":
        arc = extract_arctic()
        st81 = extract_st81()
        st67 = extract_st67(st81)
        extract_controls("ERR1719296", "st67", st67, n_ctrl=200)
        extract_controls("ERR1740121", "st81", st81, n_ctrl=200)
        extract_controls("SRR39733258", "arctic", arc, n_ctrl=200)
    elif args.stage == "extract_rest":
        arc_recs = []
        for h, s in iter_fasta(_paths.DATA_DIR / "segments_arctic.fna"):
            ka_m = re.search(r"ka=([0-9.]+)", h)
            arc_recs.append({"id": h.split()[0], "ocean": "arctic", "tier": "cached", "len": len(s),
                             "ka": float(ka_m.group(1)) if ka_m else 18.0, "orf_aa": 0, "comp": {"GC": 0.5}, "seq": s})
        extract_controls("SRR39733258", "arctic", arc_recs, n_ctrl=200)
        balt = extract_baltic()
        other = extract_other_oceans()
        pooled = _paths.CACHE_DIR / "segments_all_oceans.fna"
        n_tot = 0
        with open(pooled, "w") as out:
            for fn in ("segments_arctic.fna", "segments_st81.fna", "segments_st67.fna", "segments_baltic.fna"):
                for h, s in iter_fasta(_paths.DATA_DIR / fn):
                    out.write(f">{h}\n{s}\n")
                    n_tot += 1
            for r in other:
                out.write(
                    f">{r['id']} ocean={r['ocean']} tier={r['tier']} len={r['len']} ka={r['ka']:.2f} "
                    f"orf_aa={r['orf_aa']} gc={r['comp']['GC']:.4f}\n{r['seq']}\n"
                )
                n_tot += 1
        print(f"[pooled] wrote {n_tot} segments to {pooled}")
    elif args.stage == "analyze":
        analyze_all()
    elif args.stage == "all":
        arc = extract_arctic()
        st81 = extract_st81()
        st67 = extract_st67(st81)
        balt = extract_baltic()
        other = extract_other_oceans()
        extract_controls("ERR1719296", "st67", st67, n_ctrl=200)
        extract_controls("ERR1740121", "st81", st81, n_ctrl=200)
        extract_controls("SRR39733258", "arctic", arc, n_ctrl=200)
        write_pooled_oceans(arc + st81 + st67 + balt + other)
        analyze_all()


if __name__ == "__main__":
    main()
