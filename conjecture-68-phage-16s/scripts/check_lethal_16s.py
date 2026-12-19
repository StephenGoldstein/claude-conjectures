import os
# Check all 61 fixed divergent positions and 101 clade-polymorphic positions in CBBGJA/JN656783/AY947960/EF520461
# against Yassin et al. 2005 PNAS deleterious 16S mutations & conserved bacterial helices!
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from align_clade import align_to_ecoli, read_multi, rc

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()
ecoli = read_multi(_resolve_file("ecoli_16S_rrsA.fna"))[0][1]
ph = read_multi(_resolve_file("phage_16S_CBBGJA.fna"))[0][1]
clones = read_multi(_resolve_file("genbank_clones_16S.fna"))
oz16 = rc(read_multi(_resolve_file("OZ248351.fna"))[0][1])[1500765:1502305]

maps = {"CBBGJA": align_to_ecoli(ecoli, ph), "Polynuc": align_to_ecoli(ecoli, oz16)}
for n, s in clones:
    maps[n] = align_to_ecoli(ecoli, s)

# Also check key antibiotic / universally conserved / lethal sites from Yassin et al. 2005 PNAS (dominant-negative lethal mutations in E. coli 16S!)
# Famous strongly deleterious/lethal single-base sites in E. coli 16S (Yassin et al. 2005 PNAS Table 1 & Fig 2):
# A55, G299, G521, C525, G529, G530, U531, A532, A535, G566, C570, G791, A792, A794, C795,
# G885, G926, G966, C967, A969, C1054, C1195, G1207, C1208, G1338, A1339, C1399, C1400, G1401, C1402,
# C1407, A1408, C1409, G1491, A1492, A1493, G1494, U1495, G1497, U1498, G1516, G1517, A1518, A1519, U1522
lethal_sites = [
    55, 299, 518, 521, 525, 529, 530, 531, 532, 535, 566, 570,
    693, 787, 790, 791, 792, 794, 795, 885, 926, 966, 967, 969,
    1054, 1195, 1207, 1208, 1338, 1339, 1399, 1400, 1401, 1402,
    1407, 1408, 1409, 1491, 1492, 1493, 1494, 1495, 1497, 1498,
    1516, 1517, 1518, 1519, 1522
]
print("=== AUDIT OF 49 CLASSIC LETHAL / UNIVERSALLY CONSERVED E. COLI 16S POSITIONS ===")
diffs_found = []
for p in lethal_sites:
    eb = ecoli[p-1]
    pb = maps["Polynuc"].get(p, "-")
    c_bases = [maps[n].get(p, "-") for n in ["CBBGJA","JN656783.1","JN656790.1","AY947960.1","AY948046.1","EF520461.1","EF520477.1"]]
    if any(b != eb and b != "-" for b in c_bases):
        diffs_found.append((p, eb, pb, c_bases))
        print(f"  pos {p:4d}: Ec={eb} Pn={pb} | Clade(CBB,JN1,JN2,AY1,AY2,EF1,EF2)={''.join(c_bases)}")
print(f"Total lethal/universal sites differing from E. coli: {len(diffs_found)} / {len(lethal_sites)}")

# Print ALL 61 fixed clade-specific differences (where E. coli == Polynuc, all 7 clade copies agree on a DIFFERENT base!)
# grouped by 16S domain (5' domain 1-560, central 561-915, 3' major 916-1396, 3' minor 1397-1542)
div_names = ["CBBGJA","JN656783.1","JN656790.1","AY947960.1","AY948046.1","EF520461.1","EF520477.1"]
domains = {"5'_domain (1-560)": [], "Central (561-915)": [], "3'_major (916-1396)": [], "3'_minor/h44-45 (1397-1542)": []}
for p in range(30, 1480):
    eb = ecoli[p-1]
    pb = maps["Polynuc"].get(p, "-")
    if eb != pb or eb == "-": continue
    bases = [maps[n].get(p, "-") for n in div_names]
    ng = [b for b in bases if b != "-"]
    if len(ng) >= 5 and len(set(ng)) == 1 and ng[0] != eb:
        dom = "5'_domain (1-560)" if p <= 560 else ("Central (561-915)" if p <= 915 else ("3'_major (916-1396)" if p <= 1396 else "3'_minor/h44-45 (1397-1542)"))
        domains[dom].append((p, eb, ng[0]))

print("\n=== 61 FIXED CLADE-SPECIFIC MUTATIONS AT E. COLI == POLYNUC CONSERVED POSITIONS ===")
for d, lst in domains.items():
    print(f"  {d}: {len(lst)} sites -> " + ", ".join(f"{eb}{p}{nb}" for p, eb, nb in lst))
