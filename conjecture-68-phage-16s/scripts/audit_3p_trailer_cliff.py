#!/usr/bin/env python3
"""Profile 3'-end 16S rRNA trailer processing across German pond Logan unitigs.

Compares exact 31-mer k-mer abundance (ka:f) across positions -12..+26 nt relative
to the mature 3' anti-SD end (ATCACCTCCTTT) of Polynucleobacter hahnii ZE-4
(OZ248351.1) against phage TAGGG +24 nt pre-rRNA trailers and intergenic spacer
reads in German kettle-hole ponds SRR12063611 and SRR12063583.

Usage:
  python3 scripts/audit_3p_trailer_cliff.py [--cache-dir DIR]
"""
import argparse
import compression.zstd as zstd
import os
import re
import subprocess
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(CONJ_DIR, "data")
DEFAULT_CACHE = os.environ.get("C68_CACHE", os.path.join(CONJ_DIR, "cache"))

# Verified P. hahnii ZE-4 (OZ248351.1) 16S 3' end + RNase III trailer:
#   h45(1506..1530) + anti-SD(ATCACCTCCTTT, end at idx 42 -> off=0) + 3' trailer(+1..+45)
POLYNUC_3P = (
    "TAGCCGTATCGGAAGGTGCGGCTGGATCACCTCCTTT"
    "CTAGAGAATGATGCTGGAACTTTAGTGCCCACACTTATCGATTG"
)
# Index of the final T of ATCACCTCCTTT (0-based):
MATURE_END_IDX = POLYNUC_3P.index("ATCACCTCCTTT") + len("ATCACCTCCTTT") - 1  # 36

# Phage 16S->DnaK intergenic spacer probes from pond DNA SRR33770517_860146
# (positions +35..+160 past ATCACCTCCTTT, downstream of the +24 nt RNase III cleavage site)
PHAGE_SPACER_PROBES = [
    "TTGTCAATTTTTATCGAATATATTTGTAGT",
    "TAATGATTTTGTAGTATAATAAATACTAGT",
    "TACGAATGCCGTAGTTTGGGTTCGTATGAA",
    "GTTACTTGCTTAATTTAAGGAGAAAATATG",
]


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def build_target_31mers():
    """Return list of (offset, kmer_31) where offset is 3'-most base relative to ATCACCTCCTTT end."""
    targets = []
    # For each offset from -12 to +26, take the 31-mer ending at MATURE_END_IDX + offset
    # Need at least 31 bases upstream, so prepend P. hahnii 1485..1505 ('GACTGGGGTAAAGTCGTAACAAGG')
    prefix = "GACTGGGGTAAAGTCGTAACAAGG"
    full = prefix + POLYNUC_3P
    end0 = len(prefix) + MATURE_END_IDX
    for off in range(-12, 27):
        hi = end0 + off + 1
        lo = hi - 31
        if lo >= 0 and hi <= len(full):
            targets.append((off, full[lo:hi]))
    return targets


def scan_unitig_stream(acc: str, local_path: str | None, targets: list[tuple[int, str]]):
    """Stream Logan u/ unitigs and compute max/sum ka:f covering each 31-mer offset."""
    k_to_off = {}
    for off, km in targets:
        k_to_off[km] = off
        k_to_off[rc(km)] = off
    spacer_set = set()
    for sp in PHAGE_SPACER_PROBES:
        spacer_set.add(sp[:25])
        spacer_set.add(rc(sp[:25]))

    # Fast prefilter substring (12-mers inside the conserved anti-SD/h45/trailer window)
    anchors = {km[9:21] for _, km in targets} | {rc(km[9:21]) for _, km in targets}
    sp_anchors = {s[:12] for s in spacer_set}

    max_ka = {off: 0.0 for off, _ in targets}
    sum_ka = {off: 0.0 for off, _ in targets}
    spacer_hits = 0
    phage_body_max = 0.0
    phage_tr24_max = 0.0
    n_unitigs = 0

    def process_lines(fh):
        nonlocal spacer_hits, phage_body_max, phage_tr24_max, n_unitigs
        hdr = ""
        seq_parts = []

        def flush():
            nonlocal spacer_hits, phage_body_max, phage_tr24_max, n_unitigs
            if not hdr:
                return
            n_unitigs += 1
            seq = "".join(seq_parts)
            L = len(seq)
            if L < 31:
                return
            m = re.search(r"ka:f:([0-9.]+)", hdr)
            ka = float(m.group(1)) if m else 0.0

            # Check phage TAGGG +24 nt trailer vs upstream phage body
            if "TAGGGGTACCGGAAGGTGCCCCTGG" in seq or "CCAGGGGCACCTTCCGGTACCCCTA" in seq or \
               "TAGGGGTAGCGGAAGCTGTCCCTGG" in seq or "CCAGGGACAGCTTCCGCTACCCCTA" in seq:
                phage_body_max = max(phage_body_max, ka)
                if "CTAGAAGATGATGCCTTGCTGAAG" in seq or "CTTCAGCAAGGCATCATCTTCTAG" in seq or \
                   "CTAGAGAATGATGCCTAACCGTAG" in seq or "CTACGGTTAGGCATCATTCTCTAG" in seq:
                    phage_tr24_max = max(phage_tr24_max, ka)

            # Check spacer probes
            for sa in sp_anchors:
                if sa in seq:
                    for sp in spacer_set:
                        if sp in seq:
                            spacer_hits += 1
                            break

            # Quick check for P. hahnii 3' region
            if "ATCACCTCCTTT" in seq or "AAAGGAGGTGAT" in seq or \
               "CTAGAGAATGAT" in seq or "ATCATTCTCTAG" in seq or \
               "GTGCGGCTGGAT" in seq or "ATCCAGCCGCAC" in seq:
                for i in range(L - 30):
                    km = seq[i:i + 31]
                    off = k_to_off.get(km)
                    if off is not None:
                        if ka > max_ka[off]:
                            max_ka[off] = ka
                        sum_ka[off] += ka

        for line in fh:
            if line.startswith(">"):
                flush()
                hdr = line.strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        flush()

    if local_path and os.path.exists(local_path):
        with zstd.open(local_path, "rt") as fh:
            process_lines(fh)
    else:
        url = f"https://logan-pub.s3.amazonaws.com/u/{acc}/{acc}.unitigs.fa.zst"
        cmd = f"curl -sL --retry 2 {url} | zstd -dc"
        proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        assert proc.stdout is not None
        process_lines(proc.stdout)
        proc.wait()

    return {
        "acc": acc,
        "n_unitigs": n_unitigs,
        "max_ka": max_ka,
        "sum_ka": sum_ka,
        "phage_body_max": phage_body_max,
        "phage_tr24_max": phage_tr24_max,
        "spacer_hits": spacer_hits,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default=DEFAULT_CACHE)
    ap.add_argument("--out", default=os.path.join(DATA_DIR, "trailer_maturation_cliff.tsv"))
    args = ap.parse_args()

    targets = build_target_31mers()
    local_611 = os.path.join(args.cache_dir, "SRR12063611.unitigs.fa.zst")
    local_583 = os.path.join(args.cache_dir, "SRR12063583.unitigs.fa.zst")

    r611 = scan_unitig_stream("SRR12063611", local_611 if os.path.exists(local_611) else None, targets)
    r583 = scan_unitig_stream("SRR12063583", local_583 if os.path.exists(local_583) else None, targets)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as out:
        out.write("offset_nt\tkmer_end_base\tSRR12063611_max_ka\tSRR12063611_sum_ka\tSRR12063583_max_ka\tSRR12063583_sum_ka\n")
        for off, km in targets:
            out.write(
                f"{off}\t{km[-1]}\t{r611['max_ka'][off]:.2f}\t{r611['sum_ka'][off]:.2f}\t"
                f"{r583['max_ka'][off]:.2f}\t{r583['sum_ka'][off]:.2f}\n"
            )

    print(f"Wrote {args.out}")
    for r in (r611, r583):
        m0 = r["max_ka"][0]
        print(
            f"{r['acc']}: n_unitigs={r['n_unitigs']:,} | P.hahnii off=0 max_ka={m0:.1f}, "
            f"off=+8={r['max_ka'][8]:.1f}, off=+9={r['max_ka'][9]:.1f}, off=+15={r['max_ka'][15]:.1f}, "
            f"off=+24={r['max_ka'][24]:.1f} | phage_body={r['phage_body_max']:.1f}, "
            f"phage_tr24={r['phage_tr24_max']:.1f}, phage_spacer_hits={r['spacer_hits']}"
        )


if __name__ == "__main__":
    main()
