import sys

def read_single_fasta(path):
    seq = []
    with open(path) as f:
        for l in f:
            if not l.startswith(">"):
                seq.append(l.strip().upper())
    return "".join(seq)

# Global Needleman-Wunsch with affine/linear gap for 1542 bp (fast in Python? 1542^2 = 2.3M cells -> ~0.8s!)
def nw_align(a, b, match=2, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    # Banded NW with band=80 for speed
    band = 80
    NEG = -10**9
    # store in dict or banded array
    W = 2*band + 1
    dp = [[NEG]*W for _ in range(n+1)]
    bt = [[0]*W for _ in range(n+1)] # 1=diag, 2=up(gap in b), 3=left(gap in a)
    dp[0][band] = 0
    for j in range(1, min(m, band)+1):
        dp[0][j+band] = j*gap
        bt[0][j+band] = 3
    for i in range(1, n+1):
        j_lo = max(0, i - band)
        j_hi = min(m, i + band)
        ai = a[i-1]
        for j in range(j_lo, j_hi+1):
            k = j - i + band
            best = NEG
            bdir = 0
            if j > 0:
                sc = dp[i-1][k] + (match if ai == b[j-1] else mismatch)
                if sc > best: best, bdir = sc, 1
            if k + 1 < W:
                sc = dp[i-1][k+1] + gap
                if sc > best: best, bdir = sc, 2
            if j > 0 and k - 1 >= 0:
                sc = dp[i][k-1] + gap
                if sc > best: best, bdir = sc, 3
            dp[i][k] = best
            bt[i][k] = bdir
    # backtrack
    i, j = n, m
    aa, bb = [], []
    while i > 0 or j > 0:
        k = j - i + band
        d = bt[i][k]
        if d == 1:
            aa.append(a[i-1]); bb.append(b[j-1]); i -= 1; j -= 1
        elif d == 2:
            aa.append(a[i-1]); bb.append("-"); i -= 1
        else:
            aa.append("-"); bb.append(b[j-1]); j -= 1
    return "".join(reversed(aa)), "".join(reversed(bb))

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()
ecoli = read_single_fasta(_resolve_file("ecoli_16S_rrsA.fna"))
phage = read_single_fasta(_resolve_file("phage_16S_CBBGJA.fna"))
print(f"E. coli 16S len={len(ecoli)}, CBBGJA 16S len={len(phage)}")

ae, ap = nw_align(ecoli, phage)
# Map E. coli 1-based numbering to phage base
emap = {}
epos = 0
matches = 0
aligned_cols = 0
for ce, cp in zip(ae, ap):
    if ce != "-":
        epos += 1
        emap[epos] = (ce, cp)
    if ce != "-" and cp != "-":
        aligned_cols += 1
        if ce == cp: matches += 1

print(f"Pairwise identity to E. coli rrsA: {matches}/{aligned_cols} ({100*matches/aligned_cols:.2f}%)")

# Check critical functional sites in E. coli 16S rRNA (1-based E. coli numbering!)
def show_region(label, s, e):
    es = "".join(emap[p][0] for p in range(s, e+1))
    ps = "".join(emap[p][1] for p in range(s, e+1))
    diffs = [(p, emap[p][0], emap[p][1]) for p in range(s, e+1) if emap[p][0] != emap[p][1]]
    print(f"  {label:32s} ({s:4d}-{e:4d}): E.coli={es} | Phage={ps} | diffs={diffs}")

print("\n=== CRITICAL FUNCTIONAL & STRUCTURAL SITES (E. coli 16S numbering) ===")
show_region("5' end / h1", 1, 20)
show_region("530 loop (decoding G530)", 515, 538)
show_region("h23 / 690 loop (P-site/IF3)", 685, 705)
show_region("h24 / 790 loop (B2b/IF3)", 783, 800)
show_region("h27 switch (912-915)", 885, 920)
show_region("926-933 (P-site mRNA)", 921, 938)
show_region("966 loop (P-site tRNA m2G966)", 960, 975)
show_region("h34 / C1054 (A-site decoding)", 1048, 1062)
show_region("1200-1208 (neck)", 1195, 1212)
show_region("h44 top / C1400-U1406 (P/A)", 1392, 1412)
show_region("h44 decoding A1492-A1493-U1498", 1488, 1506)
show_region("h45 GGAA tetraloop (m62A1518/19)", 1508, 1530)
show_region("3' tail / anti-SD (1531-1542)", 1531, 1542)

# Check key single universally conserved nucleotides in bacteria
key_sites = [
    (518, "C", "530-loop"), (529, "G", "530-loop"), (530, "G", "Decoding A-site"),
    (531, "U", "530-loop"), (693, "G", "P-site"), (790, "A", "IF3/B2b"),
    (791, "G", "IF3/B2b"), (926, "G", "P-site mRNA"), (966, "G", "P-site tRNA (m2G)"),
    (967, "C", "P-site (m5C)"), (1054, "C", "A-site decoding"), (1207, "G", "h34"),
    (1338, "G", "P-site tRNA minor groove"), (1339, "A", "P-site tRNA minor groove"),
    (1399, "C", "h44"), (1400, "C", "P-site wobble"), (1401, "G", "Decoding"),
    (1402, "C", "m4Cm1402"), (1407, "C", "m5C1407"), (1408, "A", "Aminoglycoside/decoding"),
    (1409, "C", "B2a basepair"), (1491, "G", "B2a basepair"),
    (1492, "A", "Decoding monitor"), (1493, "A", "Decoding monitor"),
    (1494, "G", "h44"), (1495, "U", "h44"), (1497, "G", "h44"),
    (1498, "T", "RsmE m3U1498 target!"), (1516, "G", "m2G1516"),
    (1518, "A", "KsgA m62A1518"), (1519, "A", "KsgA m62A1519"),
]
print("\n=== SINGLE UNIVERSALLY CONSERVED NUCLEOTIDES ===")
for pos, exp, note in key_sites:
    ce, cp = emap[pos]
    flag = "OK" if ce == cp else "DIFF!!!"
    print(f"  pos {pos:4d} ({note:26s}): E.coli={ce} Phage={cp}  [{flag}]")

# Check RNase III processing stem around 16S in CBBGJA010000009.1!
c9_path = _resolve_file("CBBGJA010000009.1.fna")
if not _os.path.exists(c9_path):
    legacy = f"{base}/mags/ncbi_dataset/data/GCA_964879565.1/GCA_964879565.1_PELAGICS-MAG-mu-bin027411-TSKOH-SM-02sep20_genomic.fna"
    if _os.path.exists(legacy):
        c9_path = legacy
    else:
        raise FileNotFoundError(
            f"CBBGJA010000009.1.fna not found at {c9_path}. "
            "Run `python3 conjecture-68-phage-16s/scripts/fetch_cache.py` first."
        )
with open(c9_path) as f:
    s, on = [], False
    for l in f:
        if l.startswith(">"): on = l[1:].split()[0].startswith("CBBGJA010000009.1")
        elif on: s.append(l.strip().upper())
    c9 = "".join(s)

st = c9.find("AGAGTTTGATCCTGGCTCAG")
en = c9.find("ACCTCCTTT") + 9
up = c9[st-200:st]
dn = c9[en:en+200]
print(f"\n=== 5' LEADER (-150..0) & 3' TRAILER (0..+150) IN CBBGJA010000009.1 ===")
print("5' leader:", up[-150:])
print("3' trailer:", dn[:150])

# Check reverse-complement / GU-wobble base-pairing between 5' leader (-150..0) and 3' trailer (0..+150)
wc = {("A","T"),("T","A"),("G","C"),("C","G"),("G","T"),("T","G")}
best_stem = (0, 0, 0, "", "")
for i in range(len(up)-20):
    for j in range(len(dn)-20):
        # compare up[i:i+L] with reversed dn[j:j+L]
        for L in range(15, 45):
            if i+L > len(up) or j+L > len(dn): break
            u = up[i:i+L]
            d = dn[j:j+L][::-1]
            pairs = sum((a,b) in wc for a,b in zip(u,d))
            if pairs >= 0.85 * L and pairs > best_stem[0]:
                best_stem = (pairs, L, -(len(up)-i), j, u, d)
print(f"\nBest RNase III-like stem between 5' leader and 3' trailer (allowing G-U):")
print(f"  pairs={best_stem[0]}/{best_stem[1]} at up={best_stem[2]} dn=+{best_stem[3]}")
if best_stem[0] > 0:
    print("  5':", best_stem[4])
    print("  3':", best_stem[5])
