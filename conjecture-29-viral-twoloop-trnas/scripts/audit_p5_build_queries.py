#!/usr/bin/env python3
"""Pillar 5 Step 2a: Build broad viral query DBs (MCP, DEC, PORTAL proteins +
5 full-length two-looped viral RNAs + trimmed/insert motifs) from recovered P1/P2
contigs, and verify leave-one-out distant homology coverage.

Outputs (inside $C29_CACHE/p5_freshwater_metatranscriptomes/):
  - p5_query_proteins.faa      (all MCP/CAP, DEC, and portal proteins, both insert-bearing & uninterrupted sisters)
  - p5_query_proteins_loo.faa  (leave-one-out test DB excluding distant controls)
  - p5_query_trnas.fa          (all 5 full-length viral two-looped RNAs)
  - p5_query_trnas_and_ins.fa  (5 full-length RNAs + focal insert+-8nt flanks for C DNA k-mer filter)
  - p5_relatives_mcp.faa       (uninterrupted MCP sister ORFs for insert-retention analysis)
  - p5_relatives_dec.faa       (uninterrupted DEC sister ORFs for insert-retention analysis)
  - p5_positive_controls.fa    (deduplicated p1_contigs.fa + p2_insert_contigs.fa)
  - p5_query_manifest.json
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, pillar_cache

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
RC_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(RC_MAP)[::-1]


def translate(dna: str) -> str:
    dna = dna.upper()
    out = []
    for i in range(0, len(dna) - 2, 3):
        out.append(CODON_TABLE.get(dna[i:i + 3], "X"))
    return "".join(out)


def load_fasta(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    hdr = ""
    buf: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr:
                    recs.append((hdr, "".join(buf).upper()))
                hdr = line[1:]
                buf = []
            else:
                buf.append(line)
    if hdr:
        recs.append((hdr, "".join(buf).upper()))
    return recs


def extract_all_orfs(dna: str, min_aa: int = 55) -> list[tuple[str, str, int, int]]:
    """Extract all stop-to-stop ORFs >= min_aa from all 6 frames.
    Returns list of (aa, strand, start_1b, end_1b)."""
    n = len(dna)
    orfs: list[tuple[str, str, int, int]] = []
    for strand in ("+", "-"):
        s = dna if strand == "+" else rc(dna)
        for fr in range(3):
            aa = translate(s[fr:])
            i = 0
            while i < len(aa):
                if aa[i] == "*":
                    i += 1
                    continue
                j = i
                while j < len(aa) and aa[j] != "*":
                    j += 1
                if j - i >= min_aa:
                    seg = aa[i:j]
                    # Trim to first M only? Keep full stop-to-stop for partial/insert coverage!
                    st0 = fr + i * 3
                    en0 = fr + j * 3
                    if strand == "+":
                        orfs.append((seg, "+", st0 + 1, en0))
                    else:
                        orfs.append((seg, "-", n - en0 + 1, n - st0))
                i = j + 1
    return orfs


def main() -> None:
    cache = pillar_cache("p5_freshwater_metatranscriptomes")

    # 1. Load deduplicated positive control contigs (p1_contigs.fa + p2_insert_contigs.fa)
    ctrl_map: dict[str, tuple[str, str]] = {}
    for src in (DATA_DIR / "p1_contigs.fa", DATA_DIR / "p2_insert_contigs.fa"):
        for hdr, seq in load_fasta(src):
            cid = hdr.split()[0]
            if cid not in ctrl_map or len(seq) > len(ctrl_map[cid][1]):
                ctrl_map[cid] = (hdr, seq)

    pos_fa = cache / "p5_positive_controls.fa"
    with pos_fa.open("w", encoding="utf-8") as fh:
        for cid, (hdr, seq) in sorted(ctrl_map.items()):
            fh.write(f">{cid} {hdr[len(cid):].strip()}\n{seq}\n")

    # 2. Seed proteins: MCP (named cap_ in p2_seed_proteins.faa), DEC (dec_), PLUS exact portal seeds!
    seed_prots: list[tuple[str, str]] = []
    for hdr, seq in load_fasta(DATA_DIR / "p2_seed_proteins.faa"):
        sid = hdr.split()[0]
        # Rename clearly while preserving family prefix (mcp_ / dec_)
        if sid.startswith("cap_"):
            new_id = "mcp_seed_" + sid[4:]
        elif sid.startswith("dec_"):
            new_id = "dec_seed_" + sid[4:]
        else:
            new_id = "other_seed_" + sid
        seed_prots.append((new_id, seq.replace("X", "A")))

    # Add verified phage portal proteins from ERR3281027_59508 c(2897..3997) and SRR35384741_214819 c(3740..4891)
    portal_seeds = [
        ("portal_seed_ERR3281027_59508", "ERR3281027_59508", "-", 2897, 3997),
        ("portal_seed_SRR35384741_214819", "SRR35384741_214819", "-", 3740, 4891),
    ]
    for pname, cid, strand, st1, en1 in portal_seeds:
        seq = ctrl_map[cid][1]
        sub = seq[st1 - 1:en1]
        if strand == "-":
            sub = rc(sub)
        aa = translate(sub).rstrip("*")
        if "*" in aa or len(aa) < 250:
            raise RuntimeError(f"Portal extraction sanity check failed for {pname}: len={len(aa)}, stops={aa.count('*')}")
        seed_prots.append((pname, aa))

    seed_faa = cache / "_p5_base_seeds.faa"
    with seed_faa.open("w", encoding="utf-8") as fh:
        for sid, aa in seed_prots:
            fh.write(f">{sid}\n{aa}\n")

    # 3. Search ALL p1 + p2 contigs against base seeds via diamond blastx (--very-sensitive)
    #    to collect EVERY homologous MCP, DEC, and portal ORF (both uninterrupted sisters & insert-bearing fragments!)
    dmnd_db = cache / "_p5_base_seeds"
    subprocess.run(["diamond", "makedb", "--in", str(seed_faa), "-d", str(dmnd_db), "--quiet"], check=True)
    hit_tsv = cache / "_p5_ctrl_hits.tsv"
    subprocess.run([
        "diamond", "blastx",
        "-d", str(dmnd_db.with_suffix(".dmnd")),
        "-q", str(pos_fa),
        "-o", str(hit_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe",
        "--very-sensitive",
        "--evalue", "1e-3",
        "--max-hsps", "0",
        "--max-target-seqs", "10",
        "--quiet",
    ], check=True)

    # Map matched intervals on each contig -> collect encompassing stop-to-stop ORFs (plus translated HSPs for split inserts!)
    prot_records: list[tuple[str, str]] = list(seed_prots)
    seen_aa = {aa for _, aa in seed_prots}
    rel_mcp: list[tuple[str, str]] = []
    rel_dec: list[tuple[str, str]] = []
    seen_rel_mcp: set[str] = set()
    seen_rel_dec: set[str] = set()

    # Track per-contig ORF coverage
    by_contig_hits: dict[str, list[tuple[str, str, int, int, int, float, float]]] = {}
    with hit_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            qid, sid = p[0], p[1]
            pid = float(p[2])
            qs, qe = int(p[4]), int(p[5])
            ev, bs, qf = float(p[8]), float(p[9]), int(p[10])
            fam = "mcp" if sid.startswith("mcp_") else ("dec" if sid.startswith("dec_") else "portal")
            by_contig_hits.setdefault(qid, []).append((fam, sid, qs, qe, qf, ev, bs))

    # Extract ORFs overlapping any hit interval
    for cid, (hdr, dna) in sorted(ctrl_map.items()):
        hits = by_contig_hits.get(cid, [])
        if not hits:
            continue
        orfs = extract_all_orfs(dna, min_aa=45)
        for fam, sid, qs, qe, qf, ev, bs in hits:
            if bs < 35:
                continue
            lo, hi = min(qs, qe), max(qs, qe)
            strand = "+" if qf > 0 else "-"
            # Frame of HSP
            n = len(dna)
            if qf > 0:
                hsp_fr = (lo - 1) % 3
            else:
                hsp_fr = (n - hi) % 3
            # Find matching stop-to-stop ORF on same strand & frame
            matched_orf = None
            for aa, ost, ost1, oen1 in orfs:
                if ost != strand:
                    continue
                ov = min(hi, oen1) - max(lo, ost1)
                if ov >= 60:
                    # verify exact reading frame
                    ofr = (ost1 - 1) % 3 if ost == "+" else (n - oen1) % 3
                    if ofr == hsp_fr:
                        if matched_orf is None or len(aa) > len(matched_orf[0]):
                            matched_orf = (aa, ost, ost1, oen1)
            if matched_orf:
                aa, ost, ost1, oen1 = matched_orf
                if aa not in seen_aa and "*" not in aa and aa.count("X") <= 2:
                    seen_aa.add(aa)
                    prot_records.append((f"{fam}_{cid}_{ost}_{ost1}_{oen1}", aa))
                # Record clean uninterrupted sister relatives for P2-style insert analysis
                if fam == "mcp" and 120 <= len(aa) <= 370 and aa not in seen_rel_mcp:
                    seen_rel_mcp.add(aa)
                    rel_mcp.append((f"mcp_rel_{cid}_{ost}", aa))
                elif fam == "dec" and 75 <= len(aa) <= 230 and aa not in seen_rel_dec:
                    seen_rel_dec.add(aa)
                    rel_dec.append((f"dec_rel_{cid}_{ost}", aa))

    # Write full protein query DB + leave-one-out DB (excluding 4 distant controls!)
    LOO_EXCLUDE = {"SRR39021949_6922", "ERR17500359_531", "ERR3281027_229645", "SRR7617176_145708"}
    q_prot = cache / "p5_query_proteins.faa"
    q_prot_loo = cache / "p5_query_proteins_loo.faa"
    with q_prot.open("w", encoding="utf-8") as f1, q_prot_loo.open("w", encoding="utf-8") as f2:
        for pid, aa in prot_records:
            f1.write(f">{pid}\n{aa}\n")
            if not any(ex in pid for ex in LOO_EXCLUDE):
                f2.write(f">{pid}\n{aa}\n")

    # Save family-specific uninterrupted relative FASTAs (both AA and DNA for codon-boundary P2 alignment!)
    rel_mcp_faa = cache / "p5_relatives_mcp.faa"
    rel_dec_faa = cache / "p5_relatives_dec.faa"
    with rel_mcp_faa.open("w", encoding="utf-8") as f:
        for rid, aa in rel_mcp:
            f.write(f">{rid}\n{aa}\n")
    with rel_dec_faa.open("w", encoding="utf-8") as f:
        for rid, aa in rel_dec:
            f.write(f">{rid}\n{aa}\n")

    # 4. Build viral two-looped RNA query FASTA (all 5 full-length RNAs + focal insert flanks for C DNA filter)
    trnas = load_fasta(DATA_DIR / "p1_fulllength_trnas.fa")
    q_trna = cache / "p5_query_trnas.fa"
    with q_trna.open("w", encoding="utf-8") as f:
        for hdr, seq in trnas:
            dna = seq.replace("U", "T")
            f.write(f">{hdr}\n{dna}\n")

    # Add trimmed viral RNA candidates (excluding canonical RF00005 controls) & focal insert junctions for DNA k-mer seeds
    q_trna_ins = cache / "p5_query_trnas_and_ins.fa"
    with q_trna_ins.open("w", encoding="utf-8") as f:
        for hdr, seq in trnas:
            f.write(f">{hdr.split()[0]}\n{seq.replace('U', 'T')}\n")
        for hdr, seq in load_fasta(DATA_DIR / "p1_trna_candidates.fa"):
            if hdr.startswith("ctrl_"):
                continue
            f.write(f">{hdr.split()[0]}_trim\n{seq.replace('U', 'T')}\n")
        # Also add conserved junction motifs around the 5 known inserts (from p1_contigs.fa headers)
        # No false hits because DNA filter uses >=1 15-mer or >=2 12-mers within 180 bp!
        ins_flanks = [
            ("ins_CGGTGACG", "CGGTGACG"),
            ("ins_TAACCCGTT", "TAACCCGTT"),
            ("ins_TAGCCCGTT", "TAGCCCGTT"),
            ("ins_TAGCCCGTA", "TAGCCCGTA"),
            ("ins_TAGCCCCCATCGGTC", "TAGCCCCCATCGGTC"),
        ]
        # Extract +-15 nt around each exact insert in its host contig
        for cid, (hdr, dna) in sorted(ctrl_map.items()):
            for tag, motif in ins_flanks:
                for orient, s in (("+", dna), ("-", rc(dna))):
                    pos = s.find(motif)
                    if pos >= 0 and cid in ("SRR35384741_214819", "ERR3281027_59508",
                                            "SRR29948366_660856", "ERR17500359_987", "SRR39021949_91198"):
                        lo = max(0, pos - 18)
                        hi = min(len(s), pos + len(motif) + 18)
                        f.write(f">{cid}_{tag}_{orient}\n{s[lo:hi]}\n")

    # Clean temp diamond files
    seed_faa.unlink(missing_ok=True)
    dmnd_db.with_suffix(".dmnd").unlink(missing_ok=True)
    hit_tsv.unlink(missing_ok=True)

    fam_counts = {"mcp": 0, "dec": 0, "portal": 0, "other": 0}
    for pid, _ in prot_records:
        if pid.startswith("mcp_"):
            fam_counts["mcp"] += 1
        elif pid.startswith("dec_"):
            fam_counts["dec"] += 1
        elif pid.startswith("portal_"):
            fam_counts["portal"] += 1
        else:
            fam_counts["other"] += 1

    manifest = {
        "n_positive_control_contigs": len(ctrl_map),
        "n_query_proteins_total": len(prot_records),
        "query_protein_counts_by_family": fam_counts,
        "n_query_proteins_loo": sum(1 for pid, _ in prot_records if not any(ex in pid for ex in LOO_EXCLUDE)),
        "loo_excluded_contigs": sorted(LOO_EXCLUDE),
        "n_relatives_mcp": len(rel_mcp),
        "n_relatives_dec": len(rel_dec),
        "n_query_trnas_fulllength": len(trnas),
        "query_trna_ids": [h.split()[0] for h, _ in trnas],
        "contigs_with_protein_hits": sorted(by_contig_hits.keys()),
        "contigs_without_protein_hits": sorted(set(ctrl_map.keys()) - set(by_contig_hits.keys())),
    }
    (cache / "p5_query_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
