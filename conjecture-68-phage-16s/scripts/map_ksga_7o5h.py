import gzip, math, collections

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_file as _resolve_file
base = _get_cache_dir()
bb = {"P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'"}

with gzip.open(_resolve_file("7O5H.cif.gz"), "rt") as f:
    lines = f.read().splitlines()

# Find entity IDs for 16S and KsgA/RsmA
ent_desc = {}
ch_ent = {}
atoms = collections.defaultdict(lambda: collections.defaultdict(list))

def tok(line):
    t, cur, q = [], [], None
    for c in line:
        if q:
            if c == q: t.append("".join(cur)); cur = []; q = None
            else: cur.append(c)
        else:
            if c in ("'", '"') and not cur: q = c
            elif c.isspace():
                if cur: t.append("".join(cur)); cur = []
            else: cur.append(c)
    if cur: t.append("".join(cur))
    return t

i, n = 0, len(lines)
while i < n:
    if lines[i].strip() == "loop_":
        cols = []
        i += 1
        while i < n and lines[i].strip().startswith("_"):
            cols.append(lines[i].strip()); i += 1
        if "_entity.id" in cols and "_entity.pdbx_description" in cols:
            ci, cd = cols.index("_entity.id"), cols.index("_entity.pdbx_description")
            while i < n and lines[i].strip() and not lines[i].startswith(("#","loop_","_")):
                t = tok(lines[i])
                if len(t) > max(ci, cd): ent_desc[t[ci]] = t[cd]
                i += 1
            continue
        if "_atom_site.group_PDB" in cols:
            c_ch = cols.index("_atom_site.auth_asym_id")
            c_seq = cols.index("_atom_site.auth_seq_id")
            c_ent = cols.index("_atom_site.label_entity_id")
            c_x, c_y, c_z = cols.index("_atom_site.Cartn_x"), cols.index("_atom_site.Cartn_y"), cols.index("_atom_site.Cartn_z")
            c_comp = cols.index("_atom_site.auth_comp_id")
            c_atom = cols.index("_atom_site.auth_atom_id")
            while i < n and not lines[i].startswith(("#","loop_")):
                if lines[i].startswith("ATOM "):
                    t = lines[i].split()
                    ch = t[c_ch]; ch_ent[ch] = t[c_ent]
                    atoms[ch][int(t[c_seq])].append((float(t[c_x]), float(t[c_y]), float(t[c_z]), t[c_comp], t[c_atom].strip('"')))
                i += 1
            continue
    i += 1

ch_16s, ch_ksga = None, None
for ch, ent in sorted(ch_ent.items()):
    d = ent_desc.get(ent, "?")
    if "16S" in d: ch_16s = ch; print("16S chain:", ch, d)
    if "KsgA" in d or "RsmA" in d or "methyltransferase" in d.lower() or "dimethyladenosine" in d.lower():
        ch_ksga = ch; print("KsgA chain:", ch, d)

if ch_16s and ch_ksga:
    print(f"\n=== 16S CONTACTS WITH KsgA (<= 4.5 A in 7O5H) ===")
    h45_muts = {1508,1509,1510,1514,1515,1520,1521,1525,1526,1527}
    for nt in sorted(atoms[ch_16s]):
        min_bb, min_base = (99.0,""), (99.0,"")
        for x,y,z,comp,aname in atoms[ch_16s][nt]:
            is_bb = aname in bb
            for kr, klist in atoms[ch_ksga].items():
                for kx,ky,kz,kcomp,kaname in klist:
                    d2 = (x-kx)**2+(y-ky)**2+(z-kz)**2
                    if d2 <= 20.25:
                        d = math.sqrt(d2)
                        if is_bb and d < min_bb[0]: min_bb = (d, f"{comp}{nt}.{aname}<->{kcomp}{kr}.{kaname}")
                        if not is_bb and d < min_base[0]: min_base = (d, f"{comp}{nt}.{aname}<->{kcomp}{kr}.{kaname}")
        if min(min_bb[0], min_base[0]) <= 4.5:
            tag = " [REMODELED h45!!]" if nt in h45_muts else (" [h45 GGAA loop]" if 1516<=nt<=1519 else "")
            print(f"  16S {nt:4d}{tag:18s}: bb={min_bb[0]:4.1f}A ({min_bb[1]}) | BASE={min_base[0]:4.1f}A ({min_base[1]})")
