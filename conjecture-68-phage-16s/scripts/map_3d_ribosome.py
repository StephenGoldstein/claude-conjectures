import gzip, math, collections, sys

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()

# First parse entity descriptions + chain mapping + ATOM coordinates from 7K00.cif.gz
entity_desc = {}
chain_to_entity = {}
atoms_by_chain_res = collections.defaultdict(lambda: collections.defaultdict(list))

# Parse mmCIF tables cleanly
with gzip.open(_resolve_file("7K00.cif.gz"), "rt") as f:
    lines = f.read().splitlines()

# 1. Parse _entity.id and _entity.pdbx_description
i = 0
n = len(lines)
def tokenize_cif(line):
    toks, cur, q = [], [], None
    for ch in line:
        if q:
            if ch == q: toks.append("".join(cur)); cur = []; q = None
            else: cur.append(ch)
        else:
            if ch in ("'", '"') and not cur: q = ch
            elif ch.isspace():
                if cur: toks.append("".join(cur)); cur = []
            else: cur.append(ch)
    if cur: toks.append("".join(cur))
    return toks

while i < n:
    l = lines[i].strip()
    if l == "loop_":
        cols = []
        i += 1
        while i < n and lines[i].strip().startswith("_"):
            cols.append(lines[i].strip())
            i += 1
        if "_entity.id" in cols and "_entity.pdbx_description" in cols:
            ci = cols.index("_entity.id")
            cd = cols.index("_entity.pdbx_description")
            while i < n and lines[i].strip() and not lines[i].startswith("#") and not lines[i].startswith("loop_") and not lines[i].startswith("_"):
                toks = tokenize_cif(lines[i])
                if len(toks) > max(ci, cd):
                    entity_desc[toks[ci]] = toks[cd]
                i += 1
            continue
        elif "_entity_poly.entity_id" in cols and "_entity_poly.pdbx_strand_id" in cols:
            ci = cols.index("_entity_poly.entity_id")
            cs = cols.index("_entity_poly.pdbx_strand_id")
            # multiline possible; simple scan
            buf = []
            while i < n and not lines[i].startswith("#") and not lines[i].startswith("loop_") and not lines[i].startswith("_"):
                # collect per entity using simple heuristic
                toks = tokenize_cif(lines[i])
                if len(toks) >= len(cols):
                    for ch in toks[cs].split(","):
                        chain_to_entity[ch] = toks[ci]
                i += 1
            continue
        elif "_atom_site.group_PDB" in cols:
            c_grp = cols.index("_atom_site.group_PDB")
            c_ch  = cols.index("_atom_site.auth_asym_id")
            c_seq = cols.index("_atom_site.auth_seq_id")
            c_ent = cols.index("_atom_site.label_entity_id")
            c_x   = cols.index("_atom_site.Cartn_x")
            c_y   = cols.index("_atom_site.Cartn_y")
            c_z   = cols.index("_atom_site.Cartn_z")
            c_comp = cols.index("_atom_site.auth_comp_id")
            c_atom = cols.index("_atom_site.auth_atom_id")
            while i < n and not lines[i].startswith("#") and not lines[i].startswith("loop_"):
                line = lines[i]
                if line.startswith("ATOM "):
                    toks = line.split()
                    ch = toks[c_ch]
                    ent = toks[c_ent]
                    if ch not in chain_to_entity:
                        chain_to_entity[ch] = ent
                    try:
                        rnum = int(toks[c_seq])
                        x, y, z = float(toks[c_x]), float(toks[c_y]), float(toks[c_z])
                        atoms_by_chain_res[ch][rnum].append((x, y, z, toks[c_comp], toks[c_atom]))
                    except:
                        pass
                i += 1
            continue
    i += 1

print("=== 7K00 CHAINS IDENTIFIED ===")
ch_16s = None
ch_23s = None
ssu_prots = {}
other_chains = {}
for ch, ent in sorted(chain_to_entity.items()):
    desc = entity_desc.get(ent, "?")
    nres = len(atoms_by_chain_res[ch])
    if nres == 0: continue
    if "16S" in desc:
        ch_16s = ch
        print(f"  16S rRNA: chain {ch} (nres={nres}) -> {desc}")
    elif "23S" in desc:
        ch_23s = ch
        print(f"  23S rRNA: chain {ch} (nres={nres}) -> {desc}")
    elif "30S" in desc or "Small ribosomal" in desc or "uS" in desc or "bS" in desc:
        ssu_prots[ch] = desc
    elif "tRNA" in desc or "mRNA" in desc:
        other_chains[ch] = desc
print(f"Found {len(ssu_prots)} SSU r-proteins, {len(other_chains)} tRNA/mRNA chains")
for ch, desc in sorted(ssu_prots.items()):
    print(f"  SSU {ch}: {desc} (nres={len(atoms_by_chain_res[ch])})")

# Build fast 3D spatial grid (cell size = 5.0 A) for ALL partner atoms (23S rRNA, SSU r-proteins, tRNA/mRNA)!
grid = collections.defaultdict(list)
partner_chains = list(ssu_prots.keys()) + ([ch_23s] if ch_23s else []) + list(other_chains.keys())
for ch in partner_chains:
    label = "23S_rRNA" if ch == ch_23s else (ssu_prots.get(ch) or other_chains.get(ch))
    # shorten label
    short = label.replace("30S ribosomal protein ", "").replace("Small ribosomal subunit protein ", "")
    for rnum, alist in atoms_by_chain_res[ch].items():
        for x, y, z, comp, aname in alist:
            gx, gy, gz = int(math.floor(x/5.0)), int(math.floor(y/5.0)), int(math.floor(z/5.0))
            grid[(gx, gy, gz)].append((x, y, z, ch, short, rnum))

# For EVERY 16S nucleotide in 7K00, find all partner chains within 4.5 A!
contacts_by_nt = {}
for nt, alist in sorted(atoms_by_chain_res[ch_16s].items()):
    partners = {} # (ch, short) -> min_dist
    for x, y, z, comp, aname in alist:
        gx, gy, gz = int(math.floor(x/5.0)), int(math.floor(y/5.0)), int(math.floor(z/5.0))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for px, py, pz, pch, pshort, prnum in grid.get((gx+dx, gy+dy, gz+dz), ()):
                        d2 = (x-px)**2 + (y-py)**2 + (z-pz)**2
                        if d2 <= 20.25: # 4.5 A
                            d = math.sqrt(d2)
                            key = (pch, pshort)
                            if key not in partners or d < partners[key]:
                                partners[key] = d
    contacts_by_nt[nt] = partners

# Now analyze our 61 fixed clade-specific mutations + 10 h45 mutations!
muts_61 = [int(m[1:-1]) for m in "G86A, C87A, T123A, G134A, A139G, C156A, C163G, G165T, G184A, T209A, G220A, T224C, C233G, G278T, T291A, A309T, T317C, A336G, G378A, C385T, C443T, G491A, C576A, G577A, C580T, C582T, G587T, C599T, A600G, G601A, C614T, G626A, A673G, A681T, T709A, T717C, C758G, G761A, C764T, A784G, T798C, G824A, G833T, T870A, T904C, C940T, C1137A, G1138A, C1149T, A1246G, T1291A, G1292C, G1343A, G1417A, G1421T, T1425A, C1443T, G1459A, G1475T, T1477G, C1479G".split(", ")]
h45_muts = [1508, 1509, 1510, 1514, 1515, 1520, 1521, 1525, 1526, 1527]

# Compare contact rates: ALL 16S nts (30..1479) vs 61 fixed clade mutations!
all_nts = [nt for nt in contacts_by_nt if 30 <= nt <= 1479]
all_prot = sum(1 for nt in all_nts if any(pch in ssu_prots for pch, _ in contacts_by_nt[nt]))
all_23s  = sum(1 for nt in all_nts if any(pch == ch_23s for pch, _ in contacts_by_nt[nt]))
mut_prot = [nt for nt in muts_61 if nt in contacts_by_nt and any(pch in ssu_prots for pch, _ in contacts_by_nt[nt])]
mut_23s  = [nt for nt in muts_61 if nt in contacts_by_nt and any(pch == ch_23s for pch, _ in contacts_by_nt[nt])]

print(f"\n=== 3D ATOMIC CONTACT AUDIT (< 4.5 A in PDB 7K00, 2.0 A E. coli 70S) ===")
print(f"Background 16S (30..1479, n={len(all_nts)}): {all_prot} ({100*all_prot/len(all_nts):.1f}%) contact SSU r-protein; {all_23s} ({100*all_23s/len(all_nts):.1f}%) contact 23S rRNA")
print(f"61 fixed clade mutations:       {len(mut_prot)} ({100*len(mut_prot)/len(muts_61):.1f}%) contact SSU r-protein; {len(mut_23s)} ({100*len(mut_23s)/len(muts_61):.1f}%) contact 23S rRNA")

# Exact Fisher test for SSU protein contact depletion/enrichment
def fisher(a,b,c,d):
    n=a+b+c+d; r1,r2=a+b,c+d; c1=a+c
    h=lambda x: math.comb(r1,x)*math.comb(r2,c1-x)/math.comb(n,c1)
    po=h(a); lo=max(0,c1-r2); hi=min(r1,c1)
    return sum(h(x) for x in range(lo,hi+1) if h(x)<=po+1e-12)
p_prot = fisher(len(mut_prot), len(muts_61)-len(mut_prot), all_prot-len(mut_prot), (len(all_nts)-len(muts_61))-(all_prot-len(mut_prot)))
print(f"Fisher exact p (SSU protein contact rate vs background): p = {p_prot:.4f}")

print("\n=== FIXED CLADE MUTATIONS IN DIRECT 3D CONTACT (<4.5 A) WITH 23S rRNA OR SSU r-PROTEINS ===")
for nt in muts_61:
    pts = contacts_by_nt.get(nt, {})
    if pts:
        s = ", ".join(f"{sh}({d:.1f}A)" for (_, sh), d in sorted(pts.items(), key=lambda kv: kv[1]))
        print(f"  16S pos {nt:4d}: {s}")

print("\n=== REMODELED h45 STEM (10 CO-VARIED BASES) 3D CONTACTS (<4.5 A) ===")
for nt in h45_muts:
    pts = contacts_by_nt.get(nt, {})
    s = ", ".join(f"{sh}({d:.1f}A)" for (_, sh), d in sorted(pts.items(), key=lambda kv: kv[1])) if pts else "none (solvent/RNA-only)"
    print(f"  h45 pos {nt:4d}: {s}")

# Also list ALL 16S nts contacting bS21 in 7K00, and check if ANY of them are mutated in CBBGJA!
bs21_ch = [ch for ch, desc in ssu_prots.items() if "S21" in desc or "21" in desc.split()[-1]]
print(f"\n=== bS21 CHAIN IN 7K00: {bs21_ch} ===")
if bs21_ch:
    bch = bs21_ch[0]
    bs21_nts = sorted(nt for nt, pts in contacts_by_nt.items() if any(pch == bch for pch, _ in pts))
    print(f"  16S nucleotides contacting bS21 (<4.5 A, n={len(bs21_nts)}): {bs21_nts}")
    # Also map which bS21 residues contact 16S rRNA!
    bs21_res_contacts = collections.defaultdict(list)
    for rnum, alist in sorted(atoms_by_chain_res[bch].items()):
        comp = alist[0][3]
        hit_nts = set()
        for x, y, z, _, _ in alist:
            for nt in bs21_nts:
                for nx, ny, nz, _, _ in atoms_by_chain_res[ch_16s][nt]:
                    if (x-nx)**2 + (y-ny)**2 + (z-nz)**2 <= 20.25:
                        hit_nts.add(nt); break
        if hit_nts:
            bs21_res_contacts[(rnum, comp)] = sorted(hit_nts)
    print(f"  bS21 residues contacting 16S ({len(bs21_res_contacts)} residues):")
    for (rnum, comp), nts in sorted(bs21_res_contacts.items()):
        print(f"    bS21 {comp}{rnum:2d} -> 16S {nts}")
