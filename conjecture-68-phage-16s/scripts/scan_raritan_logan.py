#!/usr/bin/env python3
"""Scan all 135 Raritan River rRNA operon amplicon runs (PRJNA780327) on Logan
for phage h45 (TAGGGGTACCGGAAGGT) vs cellular operon h45 (TAGCCGTAGCGGAAGCT) + clade 16S."""
import concurrent.futures, os, sys, time, urllib.request
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import open_zstd_text

def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

# Get all PRJNA780327 run accessions from ENA
u = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA780327&result=read_run&fields=run_accession&format=tsv"
runs = [l.strip() for l in urllib.request.urlopen(u, timeout=15).read().decode().splitlines()[1:] if l.strip()]

PROBES = [
    ("PHAGE_H45", "TAGGGGTACCGGAAGGT"),
    ("PHAGE_H45_E", "GGAAGGTGCCCCTGG"),
    ("PHAGE_H45_T", "GGAAGGTGTCCCTGG"),
    ("OP_H45_A", "TAGCCGTAGCGGAAGCT"),
    ("OP_H45_B", "TAGCCGTACCGGAAGGT"),
    ("CLADE_1450_E", "AGGAAGTTCACCACA"),
    ("CLADE_1450_T", "AGTGCGCCGACCACA"),
    ("CLADE_1410_E", "GAAGTTGTTATCATT"),
    ("CLADE_1410_T", "GAAGTTGTTATTATT"),
    ("CLADE_V1", "TAACATCGGAACATACC"),
    ("CLADE_V4", "CTGACGCTGAGAAATGAA"),
]
ALLP = [(name, p, False) for name, p in PROBES] + [(name, rc(p), True) for name, p in PROBES]

def scan(acc):
    url = f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst"
    hits = []
    try:
        data = urllib.request.urlopen(url, timeout=20).read()
        with open_zstd_text(data) as f:
            hdr = ""; chunks = []
            def proc(h, s):
                found = [f"{nm}({'-' if is_rc else '+'})" for nm, p, is_rc in ALLP if p in s]
                if found:
                    hits.append((acc, h, len(s), found, s))
            for line in f:
                if line[0] == ">":
                    if hdr: proc(hdr, "".join(chunks))
                    hdr = line.strip(); chunks = []
                else:
                    chunks.append(line.strip())
            if hdr: proc(hdr, "".join(chunks))
        return acc, len(data), hits, None
    except Exception as e:
        return acc, 0, [], str(e)

t0 = time.time()
all_hits = []
errs = 0
mb = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
    for acc, sz, hits, err in ex.map(scan, runs):
        mb += sz / 1e6
        if err: errs += 1
        elif hits: all_hits.extend(hits)

print(f"Raritan PRJNA780327: {len(runs)} runs ({errs} err), {mb:.1f} MB in {time.time()-t0:.1f}s -> {len(all_hits)} hits")
ph_h45 = [h for h in all_hits if any("PHAGE_H45" in t for t in h[3])]
op_h45 = [h for h in all_hits if any("OP_H45" in t for t in h[3])]
clade_other = [h for h in all_hits if any("CLADE_" in t for t in h[3])]
print(f"  PHAGE_H45 hits: {len(ph_h45)} | OP_H45 hits: {len(op_h45)} | CLADE_V1/V4/1410/1450 hits: {len(clade_other)}")
for h in ph_h45[:20]:
    print("  PHAGE_H45:", h[0], h[1], h[2], h[3])
    print("    ", h[4][:200])
for h in clade_other[:15]:
    if not any("PHAGE_H45" in t for t in h[3]):
        print("  CLADE:", h[0], h[1], h[2], h[3])
        if "AACAAGGTA" in h[4] or "TACCTTGTT" in h[4]:
            s = rc(h[4]) if "TACCTTGTT" in h[4] else h[4]
            i = s.find("AACAAGGTA")
            print("    3'h45:", s[max(0,i-30):i+50])
