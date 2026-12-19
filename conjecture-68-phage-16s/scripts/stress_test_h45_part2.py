import urllib.request, gzip, math, collections, os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import resolve_file
from align_clade import align_to_ecoli
def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]

# 1. Check bS21 (rpsU) presence in Deinococcus, Meiothermus, Chloroplast, AND check Burkholderiales endosymbiont h45!
print("=== STRESS TEST A/B: bS21 PRESENCE IN ORGANISMS WITH C1526/C1527 h45 STEMS ===")
for acc, name in [
    ("CP002536.1", "Deinococcus proteolyticus"),
    ("CP002042.1", "Meiothermus silvanus"),
    ("NC_065389.1", "Symbiochloris chloroplast"),
    ("CP003156.1", "Ca. Tremblaya princeps (Betaproteo endosymbiont)"),
]:
    time.sleep(0.5)
    try:
        ft = urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=ft&retmode=text", timeout=20).read().decode()
        s21 = [l.strip() for l in ft.splitlines() if ("S21" in l or "rpsU" in l or "bS21" in l)]
        print(f"  {name:50s} ({acc}): bS21 = {s21[:2] if s21 else 'ABSENT!!'}")
    except Exception as e:
        print(f"  {name:50s} ({acc}): err {e}")

# Fetch Tremblaya princeps (CP003156.1) + Kinetoplastibacterium crithidii (CP003978.1) 16S 3' h45 & bS21!
print("\n=== CHECKING BURKHOLDERIALES ENDOSYMBIONTS (Tremblaya, Kinetoplastibacterium) ===")
for acc, name in [("CP003156.1", "Ca. Tremblaya princeps"), ("CP003978.1", "Ca. Kinetoplastibacterium")]:
    time.sleep(0.6)
    try:
        fa = urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text", timeout=25).read().decode()
        seq = "".join(l.strip().upper() for l in fa.splitlines() if not l.startswith(">"))
        for st, s in [("+", seq), ("-", rc(seq))]:
            p = s.find("GTAACAAGG")
            if p != -1:
                print(f"  {name:30s} ({st}): {s[p-12:p+55]}")
                break
    except Exception as e:
        print(f"  {name}: err {e}")

# Also check WHICH bacterial phyla in PDB (or Rfam) have C1525-C1526-C1527 vs G1525-G1526-U1527!
# Wait: check LC099498.1 and NC_065389.1 exact h45 sequence!
time.sleep(0.5)
for acc, lab in [("LC099498.1", "Uncultured Seq18"), ("NC_065389.1", "Symbiochloris chloroplast")]:
    time.sleep(0.5)
    fa = urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text", timeout=20).read().decode()
    seq = "".join(l.strip().upper() for l in fa.splitlines() if not l.startswith(">"))
    for st, s in [("+", seq), ("-", rc(seq))]:
        p = s.find("GTAACAAGG")
        if p != -1:
            print(f"  {lab:30s} ({acc}, {st}): {s[p-12:p+55]}")
            break

# 2. STRESS TEST D: EXACT 3D NUCLEOBASE-CONTACT DEPLETION CONTROL (ORDINARY CELLULAR EVOLUTION vs PHAGE CLADE)!
print("\n=== STRESS TEST D: 3D NUCLEOBASE-CONTACT DEPLETION CONTROL (PDB 7K00, <= 4.0 A) ===")
bb = {"P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'"}
ssu_map = {"B":"uS2","C":"uS3","D":"uS4","E":"uS5","F":"bS6","G":"uS7","H":"uS8","I":"uS9","J":"uS10","K":"uS11","L":"uS12","M":"uS13","N":"uS14","O":"uS15","P":"bS16","Q":"uS17","R":"bS18","S":"uS19","T":"bS20","U":"bS21","a":"23S_rRNA"}
atoms = collections.defaultdict(lambda: collections.defaultdict(list))
a16_het = collections.defaultdict(list)
with gzip.open(resolve_file("7K00.cif.gz"), "rt") as f:
    in_atom, cols = False, []
    for l in f:
        if l.startswith("_atom_site."): cols.append(l.strip()); in_atom = True; continue
        if in_atom and (l.startswith("ATOM ") or l.startswith("HETATM ")):
            t = l.split(); ch = t[cols.index("_atom_site.auth_asym_id")]
            is_het = l.startswith("HETATM ")
            if ch == "A" or ch in ssu_map:
                comp = t[cols.index("_atom_site.auth_comp_id")]
                if is_het and (ch != "A" or comp in {"MG","ZN","K","NA","HOH"}):
                    continue
                rnum = int(t[cols.index("_atom_site.auth_seq_id")])
                x,y,z = float(t[cols.index("_atom_site.Cartn_x")]), float(t[cols.index("_atom_site.Cartn_y")]), float(t[cols.index("_atom_site.Cartn_z")])
                aname = t[cols.index("_atom_site.auth_atom_id")].strip('"')
                if is_het:
                    a16_het[rnum].append((x,y,z,comp,aname))
                else:
                    atoms[ch][rnum].append((x,y,z,comp,aname))
        elif in_atom and (l.startswith("#") or l.startswith("loop_")): in_atom = False

grid = collections.defaultdict(list)
for ch, label in ssu_map.items():
    for rnum, alist in atoms[ch].items():
        for x,y,z,comp,aname in alist:
            grid[(int(math.floor(x/5)),int(math.floor(y/5)),int(math.floor(z/5)))].append((x,y,z,label,rnum,comp,aname))

base_contact = {}
base_partner = {}
for nt in atoms["A"]:
    best = (99.0, "")
    for x,y,z,comp,aname in atoms["A"][nt]:
        if aname in bb: continue
        gx,gy,gz = int(math.floor(x/5)),int(math.floor(y/5)),int(math.floor(z/5))
        for dx in (-1,0,1):
            for dy in (-1,0,1):
                for dz in (-1,0,1):
                    for px,py,pz,plab,pr,pcomp,paname in grid.get((gx+dx,gy+dy,gz+dz), ()):
                        d2 = (x-px)**2+(y-py)**2+(z-pz)**2
                        if d2 <= 16.0:
                            d = math.sqrt(d2)
                            if d < best[0]: best = (d, f"{comp}{nt}.{aname}<->{plab} {pcomp}{pr}.{paname}")
    base_contact[nt] = best[0] <= 4.0
    if best[0] <= 4.0: base_partner[nt] = (best[0], best[1])

ecoli = "".join(l.strip().upper() for l in open(resolve_file("ecoli_16S_rrsA.fna")) if not l.startswith(">"))
oz16 = rc("".join(l.strip().upper() for l in open(resolve_file("OZ248351.fna")) if not l.startswith(">")))[1500765:1502305]
ph16 = "".join(l.strip().upper() for l in open(resolve_file("phage_16S_CBBGJA.fna")) if not l.startswith(">"))
m_oz = align_to_ecoli(ecoli, oz16)
m_ph = align_to_ecoli(ecoli, ph16)

clones = {}
h, buf = None, []
for l in open(resolve_file("genbank_clones_16S.fna")):
    if l.startswith(">"):
        if h: clones[h] = "".join(buf).upper()
        h = l[1:].split()[0]; buf = []
    else: buf.append(l.strip())
if h: clones[h] = "".join(buf).upper()
cmaps = [m_ph] + [align_to_ecoli(ecoli, s) for s in clones.values()]

bg_all = [p for p in range(30, 1480) if p in base_contact]
bg_cons = [p for p in bg_all if m_oz.get(p,"-") == ecoli[p-1]]
oz_diffs = [p for p in bg_all if m_oz.get(p,"-") != "-" and m_oz[p] != ecoli[p-1]]
ph_vs_oz = [p for p in bg_all if m_ph.get(p,"-") != "-" and m_oz.get(p,"-") != "-" and m_ph[p] != m_oz[p]]
muts_61 = [int(m[1:-1]) for m in "G86A, C87A, T123A, G134A, A139G, C156A, C163G, G165T, G184A, T209A, G220A, T224C, C233G, G278T, T291A, A309T, T317C, A336G, G378A, C385T, C443T, G491A, C576A, G577A, C580T, C582T, G587T, C599T, A600G, G601A, C614T, G626A, A673G, A681T, T709A, T717C, C758G, G761A, C764T, A784G, T798C, G824A, G833T, T870A, T904C, C940T, C1137A, G1138A, C1149T, A1246G, T1291A, G1292C, G1343A, G1417A, G1421T, T1425A, C1443T, G1459A, G1475T, T1477G, C1479G".split(", ")]
poly_101 = [p for p in bg_cons if len([m.get(p,"-") for m in cmaps if m.get(p,"-") != "-"]) >= 5 and len(set(m.get(p,"-") for m in cmaps if m.get(p,"-") != "-")) > 1]

# Also check CBBGJA-UNIQUE mutations (where CBBGJA differs from ALL 4 crown clones JN656783, JN656790, AY947960, AY948046!)
crown_maps = [align_to_ecoli(ecoli, clones[k]) for k in ["JN656783.1","JN656790.1","AY947960.1","AY948046.1"]]
cbb_priv = []
for p in bg_all:
    cb = m_ph.get(p, "-")
    cr = [m.get(p, "-") for m in crown_maps if m.get(p, "-") != "-"]
    if cb != "-" and len(cr) == 4 and len(set(cr)) == 1 and cr[0] != cb:
        cbb_priv.append(p)

def fisher_two_sided(a, b, c, d):
    r1, r2, c1, N = a + b, c + d, a + c, a + b + c + d
    def pmf(x): return math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(N, c1)
    p_obs = pmf(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p_obs * (1.0 + 1e-12))

nb_cons = sum(1 for p in bg_cons if base_contact.get(p, False))
for lab, lst, test_disjoint in [
    ("Background: ALL 16S (30..1479)", bg_all, False),
    ("Background: conserved E.coli==Polynuc", bg_cons, False),
    ("CONTROL: Ordinary CELLULAR diffs (Polynuc vs E.coli)", oz_diffs, False),
    ("ALL Phage vs Polynuc diffs", ph_vs_oz, False),
    ("61 FIXED clade mutations (ancestral branch)", muts_61, True),
    ("101 POLYMORPHIC clade sites (within-clade)", poly_101, True),
    ("CBBGJA-PRIVATE mutations (vs all 4 crown clones)", cbb_priv, True),
]:
    nb = sum(1 for p in lst if base_contact.get(p, False))
    p_str = ""
    if test_disjoint:
        sub = set(lst) & set(bg_cons)
        a = sum(1 for p in sub if base_contact.get(p, False))
        b = len(sub) - a
        rest = set(bg_cons) - sub
        c = sum(1 for p in rest if base_contact.get(p, False))
        d = len(rest) - c
        p_str = f" | disjoint Fisher P={fisher_two_sided(a, b, c, d):.4g} ({a}/{a+b} vs {c}/{c+d})"
    print(f"  {lab:55s}: {nb:3d}/{len(lst):4d} ({100*nb/max(1,len(lst)):5.1f}%) nucleobase contacts{p_str}")

print("\n=== FIXED CLADE MUTATIONS HITTING DIRECT NUCLEOBASE CONTACTS ===")
for p in muts_61:
    if base_contact.get(p, False):
        d, desc = base_partner[p]
        print(f"  pos {p:4d} (Ec=Pn={ecoli[p-1]} -> Ph={m_ph.get(p,'-')}): {d:.2f}A {desc}")

print("\n=== HETATM MODIFIED-NUCLEOTIDE SENSITIVITY CHECK (7K00, 30..1479) ===")
het_contacts = {}
for nt, alist in a16_het.items():
    if 30 <= nt < 1480 and nt not in base_contact:
        best = 99.0
        for x,y,z,comp,aname in alist:
            if aname in bb: continue
            gx,gy,gz = int(math.floor(x/5)),int(math.floor(y/5)),int(math.floor(z/5))
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    for dz in (-1,0,1):
                        for px,py,pz,plab,pr,pcomp,paname in grid.get((gx+dx,gy+dy,gz+dz), ()):
                            d2 = (x-px)**2+(y-py)**2+(z-pz)**2
                            if d2 <= 16.0: best = min(best, math.sqrt(d2))
        het_contacts[nt] = best <= 4.0
het_cons = [p for p in het_contacts if m_oz.get(p,"-") == ecoli[p-1]]
comb_nb = nb_cons + sum(het_contacts[p] for p in het_cons)
comb_n = len(bg_cons) + len(het_cons)
print(f"  Added modified HETATM sites in 30..1479: {len(het_contacts)} (conserved: {len(het_cons)}, contacts: {sum(het_contacts.values())})")
print(f"  Combined conserved baseline: {comb_nb}/{comb_n} ({100*comb_nb/comb_n:.2f}%)")

print("\n=== POLYMORPHIC CLADE SITES HITTING DIRECT NUCLEOBASE CONTACTS ===")
for p in poly_101:
    if base_contact.get(p, False):
        bs = "".join(m.get(p,"-") for m in cmaps)
        d, desc = base_partner[p]
        print(f"  pos {p:4d} (Ec=Pn={ecoli[p-1]}, clade={bs}): {d:.2f}A {desc}")

print("\n=== CBBGJA-PRIVATE MUTATIONS HITTING DIRECT NUCLEOBASE CONTACTS ===")
for p in cbb_priv:
    if base_contact.get(p, False):
        d, desc = base_partner[p]
        print(f"  pos {p:4d} (crown={crown_maps[0][p]} -> CBBGJA={m_ph[p]}): {d:.2f}A {desc}")
