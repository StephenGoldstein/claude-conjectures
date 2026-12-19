import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()

def read_multi(p):
    res, name, buf = [], None, []
    with open(p) as f:
        for l in f:
            if l.startswith(">"):
                if name: res.append((name.split()[0], "".join(buf).upper()))
                name = l[1:].strip(); buf = []
            else: buf.append(l.strip())
        if name: res.append((name.split()[0], "".join(buf).upper()))
    return res

def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]

# Banded NW against E. coli 16S to put ALL sequences into E. coli 1-based coordinate frame!
def align_to_ecoli(ecoli, seq, band=90):
    n, m = len(ecoli), len(seq)
    NEG = -10**9
    W = 2*band + 1
    dp = [[NEG]*W for _ in range(n+1)]
    bt = [[0]*W for _ in range(n+1)]
    dp[0][band] = 0
    # free leading gaps in seq (since clones are partial 8F-1492R!)
    for i in range(1, min(n, band)+1):
        dp[i][band-i] = 0
        bt[i][band-i] = 2
    for j in range(1, min(m, band)+1):
        dp[0][band+j] = -2*j
        bt[0][band+j] = 3
    for i in range(1, n+1):
        j_lo = max(0, i - band)
        j_hi = min(m, i + band)
        ai = ecoli[i-1]
        for j in range(j_lo, j_hi+1):
            k = j - i + band
            best = NEG; bdir = 0
            if j > 0:
                sc = dp[i-1][k] + (2 if ai == seq[j-1] else -1)
                if sc > best: best, bdir = sc, 1
            if k + 1 < W:
                # free trailing gap if j == m
                gp = 0 if (j == 0 or j == m) else -2
                sc = dp[i-1][k+1] + gp
                if sc > best: best, bdir = sc, 2
            if j > 0 and k - 1 >= 0:
                sc = dp[i][k-1] + -2
                if sc > best: best, bdir = sc, 3
            dp[i][k] = best; bt[i][k] = bdir
    i, j = n, m
    emap = {}
    while i > 0 or j > 0:
        k = j - i + band
        d = bt[i][k]
        if d == 1:
            emap[i] = seq[j-1]; i -= 1; j -= 1
        elif d == 2:
            emap[i] = "-"; i -= 1
        else:
            j -= 1
    return emap

def main():
    ecoli = read_multi(_resolve_file("ecoli_16S_rrsA.fna"))[0][1]
    ph = read_multi(_resolve_file("phage_16S_CBBGJA.fna"))[0]
    clones = read_multi(_resolve_file("genbank_clones_16S.fna"))
    oz_full = read_multi(_resolve_file("OZ248351.fna"))[0][1]
    oz16 = rc(oz_full)[1500765:1502305]

    seqs = [("CBBGJA_phage", ph[1])] + clones + [("Polynuc_ZE4", oz16)]
    maps = {}
    for name, s in seqs:
        maps[name] = align_to_ecoli(ecoli, s)
        # compute identity to CBBGJA_phage over covered sites
        if name != "CBBGJA_phage":
            m0 = maps["CBBGJA_phage"]
            m1 = maps[name]
            cov = [p for p in range(30, 1480) if m0.get(p,"-") != "-" and m1.get(p,"-") != "-"]
            iden = sum(1 for p in cov if m0[p] == m1[p])
            print(f"  {name:16s} (len={len(s):4d}): id to CBBGJA = {iden}/{len(cov)} ({100*iden/len(cov):.2f}%)")
        else:
            print(f"  {name:16s} (len={len(s):4d}): reference")

    # Print key functional regions across ALL 7 divergent copies + Polynucleobacter + E. coli!
    def show(label, s, e):
        print(f"\n--- {label} (E. coli {s}-{e}) ---")
        print(f"  {'E.coli_rrsA':16s}: {''.join(ecoli[p-1] for p in range(s, e+1))}")
        for name, _ in seqs:
            m = maps[name]
            print(f"  {name:16s}: {''.join(m.get(p,'-') for p in range(s, e+1))}")

    show("h18 / 530-loop (decoding)", 515, 538)
    show("h24 / 790-loop (IF3/B2b)", 783, 800)
    show("h28 / 926-933 + 1384-1392", 921, 938)
    show("h28 partner (1380-1395)", 1380, 1395)
    show("h31 / 966-loop (m2G966)", 960, 975)
    show("h44 top (C1400-C1409)", 1392, 1412)
    show("h44 decoding (A1491-U1498)", 1488, 1506)
    show("h45 GGAA tetraloop (1506-1532)", 1506, 1532)

    # Find ALL positions conserved between E. coli and Polynucleobacter (both Gammaproteo & Betaproteo!)
    # that are MUTATED in CBBGJA_phage AND check whether those mutations are FIXED across the clade or VARIABLE among the 7 copies!
    div_names = ["CBBGJA_phage"] + [n for n, _ in clones]
    fixed_diffs = []
    var_in_clade = []
    for p in range(30, 1480):
        eb = ecoli[p-1]
        pb = maps["Polynuc_ZE4"].get(p, "-")
        if eb != pb or eb == "-": continue # only sites conserved between E. coli and Polynucleobacter
        bases = [maps[n].get(p, "-") for n in div_names]
        non_gap = [b for b in bases if b != "-"]
        if len(non_gap) < 5: continue
        uniq = set(non_gap)
        if len(uniq) == 1 and non_gap[0] != eb:
            fixed_diffs.append((p, eb, non_gap[0]))
        elif len(uniq) > 1:
            var_in_clade.append((p, eb, "".join(bases)))

    print(f"\nSites conserved in E. coli + Polynucleobacter (30..1479):")
    print(f"  Fixed divergent substitutions across all 7 clade copies: {len(fixed_diffs)}")
    print(f"  Polymorphic WITHIN the 7 clade copies:                   {len(var_in_clade)}")

    # Check well-known LETHAL / ESSENTIAL >99%-conserved bacterial 16S sites (from Yassin et al. 2005 PNAS & Kitahara/Miyazaki & Cannone et al.)!
    # Specifically check h44 bridge B2a (1408-1495), B3 (1483-1486), B5 (1418-1420, 1474-1476), B6 (1429-1431, 1470),
    # B2b (784-794), B2c (770-771), B7a (702), B7b (712-713, 773-776), B8 (339-349), and decoding/P-site!
    print("\n=== INTERSUBUNIT BRIDGES (30S-50S contacts!) & CATALYTIC/DECODING CORES ===")
    bridges = [
        ("B2a (h44 top 1408-1413)", 1408, 1413),
        ("B2a (h44 bot 1488-1495)", 1488, 1495),
        ("B3  (h44 1482-1487)", 1482, 1487),
        ("B5  (h44 1417-1423)", 1417, 1423),
        ("B5  (h44 1472-1478)", 1472, 1478),
        ("B6  (h44 1428-1433)", 1428, 1433),
        ("B7a (h23 700-706)", 700, 706),
        ("B7b (h23/h24 770-778)", 770, 778),
        ("B8  (h14 338-350)", 338, 350),
        ("uS4 binding (h16/h18 404-438)", 404, 438),
        ("bS21 contact (h23/h26/3' 718-728)", 718, 728),
    ]
    for label, s, e in bridges:
        ec = "".join(ecoli[p-1] for p in range(s, e+1))
        pn = "".join(maps["Polynuc_ZE4"].get(p,"-") for p in range(s, e+1))
        c0 = "".join(maps["CBBGJA_phage"].get(p,"-") for p in range(s, e+1))
        jn = "".join(maps["JN656783.1"].get(p,"-") for p in range(s, e+1))
        ef = "".join(maps["EF520461.1"].get(p,"-") for p in range(s, e+1))
        ndiff = sum(1 for a,b,c in zip(ec, pn, c0) if a == b and c != a)
        print(f"  {label:34s} | Ec={ec} | Pn={pn} | Ph={c0} | JN={jn} | EF={ef} | cons_diffs={ndiff}")


if __name__ == "__main__":
    main()
