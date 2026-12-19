import collections, sys, urllib.request, urllib.parse, re, time

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()
sys.path.insert(0, base)
from align_clade import align_to_ecoli

def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
ecoli = "".join(l.strip().upper() for l in open(_resolve_file("ecoli_16S_rrsA.fna")) if not l.startswith(">"))
ph16 = "".join(l.strip().upper() for l in open(_resolve_file("phage_16S_CBBGJA.fna")) if not l.startswith(">"))
oz16 = rc("".join(l.strip().upper() for l in open(_resolve_file("OZ248351.fna")) if not l.startswith(">")))[1500765:1502305]
clones = {}
h, buf = None, []
for l in open(_resolve_file("genbank_clones_16S.fna")):
    if l.startswith(">"):
        if h: clones[h] = "".join(buf).upper()
        h = l[1:].split()[0]; buf = []
    else: buf.append(l.strip())
if h: clones[h] = "".join(buf).upper()

# Load the 10 divergent operon reads (ph11 - oz11 >= 50)
k = 11
kph = set(ph16[i:i+k] for i in range(len(ph16)-k+1))
koz = set(oz16[i:i+k] for i in range(len(oz16)-k+1))
h, buf, recs = None, [], []
for l in open(_resolve_file("PRJNA780327_true_operons.fna")):
    if l.startswith(">"):
        if h: recs.append((h, "".join(buf).upper()))
        h = l[1:].strip(); buf = []
    else: buf.append(l.strip())
if h: recs.append((h, "".join(buf).upper()))

# Separate into the Site2 cluster (7 reads from SRR16943505/504 + SRR16943583) and build column-by-column majority consensus in E. coli 16S coordinates!
m_ph = align_to_ecoli(ecoli, ph16)
m_oz = align_to_ecoli(ecoli, oz16)
m_ef = align_to_ecoli(ecoli, clones["EF520461.1"])
m_jn = align_to_ecoli(ecoli, clones["JN656783.1"])

op_maps = []
for h, s in recs:
    s_ori = s if h.endswith("+") else rc(s)
    ov_ph = sum(1 for i in range(len(s_ori)-k+1) if s_ori[i:i+k] in kph)
    ov_oz = sum(1 for i in range(len(s_ori)-k+1) if s_ori[i:i+k] in koz)
    if ov_ph - ov_oz >= 50:
        st = s_ori.find("AGAGTTTGATC")
        if st == -1: st = s_ori.find("GTTTGATC")
        if st == -1: st = 20
        op_maps.append((h, align_to_ecoli(ecoli, s_ori[st:st+1560]), s_ori))

# Build majority consensus across all 10 divergent operon reads in E. coli coordinates!
cons = {}
for p in range(1, len(ecoli)+1):
    votes = [m.get(p, "-") for _, m, _ in op_maps]
    ng = [v for v in votes if v != "-"]
    if len(ng) >= 4:
        cons[p] = collections.Counter(ng).most_common(1)[0][0]
    else:
        cons[p] = "-"

cons_seq = "".join(cons[p] for p in range(1, len(ecoli)+1) if cons[p] != "-")
print(f"Polished 10-read cellular operon 16S consensus len = {len(cons_seq)}, GC = {100*(cons_seq.count('G')+cons_seq.count('C'))/len(cons_seq):.2f}%")

for name, ref in [("CBBGJA_phage", m_ph), ("JN656783 (subarctic)", m_jn), ("EF520461 (Adirondack)", m_ef), ("Polynuc_ZE4", m_oz)]:
    cov = [p for p in range(30, 1480) if cons.get(p,"-") != "-" and ref.get(p,"-") != "-"]
    iden = sum(1 for p in cov if cons[p] == ref[p])
    print(f"  Polished operon consensus vs {name:24s}: {iden}/{len(cov)} ({100*iden/len(cov):.2f}%)")

# Compare the polished cellular operon consensus at ALL key regions (h18, h24, h28, h31, h44, h45, 3' anti-SD)!
print("\n=== POLISHED CELLULAR OPERON CONSENSUS vs PHAGE CBBGJA vs POLYNUCLEOBACTER ===")
for lab, s, e in [("h24 790-loop", 783, 800), ("h28", 921, 938), ("h28 partner", 1380, 1395), ("1440-1490", 1440, 1490), ("1491-1542 (U1498+h45+aSD)", 1491, 1542)]:
    print(f"  {lab:26s}:")
    print(f"    Polynuc_ZE4  : {''.join(m_oz.get(p,'-') for p in range(s,e+1))}")
    print(f"    Operon_Cons10: {''.join(cons.get(p,'-') for p in range(s,e+1))}")
    print(f"    PHAGE_CBBGJA : {''.join(m_ph.get(p,'-') for p in range(s,e+1))}")

# Inspect full ITS of SRR16943583.636 (divergent 23S = 78%!) and SRR16943505.25 (best ph11=446!)
print("\n=== FULL ITS OF TOP 2 DIVERGENT OPERONS ===")
for h, m, s_ori in op_maps:
    if "3583.636" in h or "3505.25" in h:
        p1 = s_ori.find("ATCACCTC")
        p2 = s_ori.find("GGTTAAGC", p1) if p1 != -1 else -1
        if p2 == -1 and p1 != -1: p2 = s_ori.find("GTTAAGC", p1)
        print(f"  {h[:45]}: ITS ({p1}..{p2}, len={p2-p1 if p2>p1 else -1}):")
        if p1 != -1: print("   ", s_ori[p1:p1+320])
