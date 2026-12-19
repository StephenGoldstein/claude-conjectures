import gzip, math, collections

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()
backbone_atoms = {"P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'"}

# Parse ALL chains of 7K00, stripping quotes from atom names!
atoms = collections.defaultdict(lambda: collections.defaultdict(list))
chain_desc = {}
ent_desc = {}
with gzip.open(_resolve_file("7K00.cif.gz"), "rt") as f:
    lines = f.read().splitlines()

# quick entity desc map
i, n = 0, len(lines)
while i < n:
    if lines[i].strip() == "_entity.pdbx_description":
        pass
    i += 1
# reuse exact chain labels we already verified from map_3d_ribosome.py:
# A=16S, a=23S, B=S2..U=S21
ssu_map = {"B":"uS2","C":"uS3","D":"uS4","E":"uS5","F":"bS6","G":"uS7","H":"uS8","I":"uS9","J":"uS10","K":"uS11","L":"uS12","M":"uS13","N":"uS14","O":"uS15","P":"bS16","Q":"uS17","R":"bS18","S":"uS19","T":"bS20","U":"bS21","a":"23S_rRNA"}

in_atom, cols = False, []
for l in lines:
    if l.startswith("_atom_site."):
        cols.append(l.strip()); in_atom = True; continue
    if in_atom and l.startswith("ATOM "):
        t = l.split()
        ch = t[cols.index("_atom_site.auth_asym_id")]
        if ch == "A" or ch in ssu_map:
            rnum = int(t[cols.index("_atom_site.auth_seq_id")])
            x, y, z = float(t[cols.index("_atom_site.Cartn_x")]), float(t[cols.index("_atom_site.Cartn_y")]), float(t[cols.index("_atom_site.Cartn_z")])
            aname = t[cols.index("_atom_site.auth_atom_id")].strip('"').strip("'")
            atoms[ch][rnum].append((x, y, z, t[cols.index("_atom_site.auth_comp_id")], aname))
    elif in_atom and (l.startswith("#") or l.startswith("loop_")):
        in_atom = False

# Build 5A spatial grid of all partner atoms
grid = collections.defaultdict(list)
for ch, label in ssu_map.items():
    for rnum, alist in atoms[ch].items():
        for x, y, z, comp, aname in alist:
            grid[(int(math.floor(x/5)), int(math.floor(y/5)), int(math.floor(z/5)))].append((x, y, z, label, rnum, comp, aname))

muts_61 = [int(m[1:-1]) for m in "G86A, C87A, T123A, G134A, A139G, C156A, C163G, G165T, G184A, T209A, G220A, T224C, C233G, G278T, T291A, A309T, T317C, A336G, G378A, C385T, C443T, G491A, C576A, G577A, C580T, C582T, G587T, C599T, A600G, G601A, C614T, G626A, A673G, A681T, T709A, T717C, C758G, G761A, C764T, A784G, T798C, G824A, G833T, T870A, T904C, C940T, C1137A, G1138A, C1149T, A1246G, T1291A, G1292C, G1343A, G1417A, G1421T, T1425A, C1443T, G1459A, G1475T, T1477G, C1479G".split(", ")]
h45_muts = [1508, 1509, 1510, 1514, 1515, 1520, 1521, 1525, 1526, 1527]

def check_set(name, nt_list):
    n_bb, n_base = 0, 0
    base_hits = []
    for nt in nt_list:
        if nt not in atoms["A"]: continue
        min_bb = 99.0
        min_base = (99.0, "")
        for x, y, z, comp, aname in atoms["A"][nt]:
            is_bb = aname in backbone_atoms
            gx, gy, gz = int(math.floor(x/5)), int(math.floor(y/5)), int(math.floor(z/5))
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    for dz in (-1,0,1):
                        for px, py, pz, plab, pr, pcomp, paname in grid.get((gx+dx,gy+dy,gz+dz), ()):
                            d2 = (x-px)**2 + (y-py)**2 + (z-pz)**2
                            if d2 <= 16.0: # <= 4.0 A!
                                d = math.sqrt(d2)
                                if is_bb:
                                    if d < min_bb: min_bb = d
                                else:
                                    if d < min_base[0]:
                                        min_base = (d, f"{comp}{nt}.{aname} <-> {plab} {pcomp}{pr}.{paname}")
        if min_bb <= 4.0: n_bb += 1
        if min_base[0] <= 4.0:
            n_base += 1
            base_hits.append((nt, min_base[0], min_base[1]))
    print(f"\n=== {name} (n={len(nt_list)}) <= 4.0 A ===")
    print(f"  Backbone-atom contacts: {n_bb}/{len(nt_list)} ({100*n_bb/len(nt_list):.1f}%)")
    print(f"  NUCLEOBASE-atom contacts: {n_base}/{len(nt_list)} ({100*n_base/len(nt_list):.1f}%)")
    for nt, d, desc in base_hits:
        print(f"    BASE HIT: {d:.2f}A  {desc}")
    return n_bb, n_base

all_bg = [nt for nt in sorted(atoms["A"]) if 30 <= nt <= 1479]
bb_bg, base_bg = check_set("Background 16S (30..1479)", all_bg)
bb_61, base_61 = check_set("61 Fixed Clade Mutations", muts_61)
bb_h45, base_h45 = check_set("10 Remodeled h45 Stem Mutations", h45_muts)

# Exact Fisher test on NUCLEOBASE-specific contacts!
def fisher(a,b,c,d):
    n=a+b+c+d; r1,r2=a+b,c+d; c1=a+c
    h=lambda x: math.comb(r1,x)*math.comb(r2,c1-x)/math.comb(n,c1)
    po=h(a); lo=max(0,c1-r2); hi=min(r1,c1)
    return sum(h(x) for x in range(lo,hi+1) if h(x)<=po+1e-12)
p_base = fisher(base_61, len(muts_61)-base_61, base_bg-base_61, (len(all_bg)-len(muts_61))-(base_bg-base_61))
print(f"\nFisher exact p (NUCLEOBASE contact depletion in 61 fixed mutations vs background): p = {p_base:.4f}")
