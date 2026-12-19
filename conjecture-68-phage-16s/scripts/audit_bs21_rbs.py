import urllib.request, re, gzip, math, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import resolve_file
codon = {"TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L","ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V","TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P","ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A","TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E","TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R","AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G"}
def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
def tr(s): return "".join(codon.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
def read_fa(p): return "".join(l.strip().upper() for l in open(p) if not l.startswith(">"))

# 1. Check BASE vs BACKBONE atomic contacts in 7K00 for bS21 (h45 1525-1527), uS8 (587,599-601,824), and 23S (784,1475)!
backbone_atoms = {"P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'"}
atoms = collections.defaultdict(lambda: collections.defaultdict(list))
with gzip.open(resolve_file("7K00.cif.gz"), "rt") as f:
    in_atom = False
    cols = []
    for l in f:
        if l.startswith("_atom_site."):
            cols.append(l.strip()); in_atom = True; continue
        if in_atom and l.startswith("ATOM "):
            t = l.split()
            ch = t[cols.index("_atom_site.auth_asym_id")]
            if ch in ("A", "a", "H", "U", "K"): # 16S=A, 23S=a, S8=H, S21=U, S11=K
                rnum = int(t[cols.index("_atom_site.auth_seq_id")])
                x, y, z = float(t[cols.index("_atom_site.Cartn_x")]), float(t[cols.index("_atom_site.Cartn_y")]), float(t[cols.index("_atom_site.Cartn_z")])
                aname = t[cols.index("_atom_site.auth_atom_id")].strip('"')
                atoms[ch][rnum].append((x, y, z, t[cols.index("_atom_site.auth_comp_id")], aname))
        elif in_atom and (l.startswith("#") or l.startswith("loop_")):
            in_atom = False

print("=== BASE vs BACKBONE ATOMIC CONTACT AUDIT IN 7K00 (<= 4.0 A) ===")
checks = [
    ("bS21 vs h45", "U", [1507, 1525, 1526, 1527, 1528, 1530, 1533]),
    ("S11 vs h45",  "K", [1525, 1526, 1527]),
    ("uS8 vs h20/h21/h25", "H", [587, 599, 600, 601, 824]),
    ("23S rRNA bridges", "a", [784, 798, 1417, 1421, 1475, 1477, 1479]),
]
for label, pch, nts in checks:
    print(f"--- {label} (partner chain {pch}) ---")
    for nt in nts:
        bb_min, base_min = (99.0, ""), (99.0, "")
        for x, y, z, comp, aname in atoms["A"].get(nt, []):
            is_bb = aname in backbone_atoms
            for pr, plist in atoms[pch].items():
                for px, py, pz, pcomp, paname in plist:
                    d = math.sqrt((x-px)**2 + (y-py)**2 + (z-pz)**2)
                    if is_bb and d < bb_min[0]: bb_min = (d, f"{comp}{nt}.{aname} <-> {pcomp}{pr}.{paname}")
                    if not is_bb and d < base_min[0]: base_min = (d, f"{comp}{nt}.{aname} <-> {pcomp}{pr}.{paname}")
        if min(bb_min[0], base_min[0]) <= 4.5:
            print(f"  16S {nt:4d}: backbone={bb_min[0]:4.1f}A ({bb_min[1]}) | BASE={base_min[0]:4.1f}A ({base_min[1]})")

# 2. Extract bS21 protein sequences: E. coli (from 7K00 chain U), Phage LR796341.1 (CAB4138180.1), and Polynucleobacter ZE-4 (OZ248351.1)!
aa3to1 = {"ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H","ILE":"I","LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q","ARG":"R","SER":"S","THR":"T","VAL":"V","TRP":"W","TYR":"Y"}
ec_bs21 = "".join(aa3to1.get(atoms["U"][r][0][3], "X") for r in sorted(atoms["U"]))
lr = read_fa(resolve_file("LR796341.fna"))
ph_bs21 = tr(lr[294031:294256]).rstrip("*")

# Find bS21 in Polynucleobacter ZE-4 (OZ248351.1) via GenBank feature table or scanning ORFs!
ft_oz = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OZ248351.1&rettype=ft&retmode=text", timeout=25).read().decode()
oz = read_fa(resolve_file("OZ248351.fna"))
# Find rpsU / S21 in OZ248351.1
pn_bs21 = ""
lines_oz = ft_oz.splitlines()
for idx, l in enumerate(lines_oz):
    if "S21" in l or "rpsU" in l or "bS21" in l:
        # look backwards for coordinates
        for j in range(max(0, idx-6), idx):
            m = re.match(r"^(\d+)\t(\d+)\tCDS", lines_oz[j])
            if m:
                s, e = int(m.group(1)), int(m.group(2))
                dna = oz[s-1:e] if s < e else rc(oz[e-1:s])
                pn_bs21 = tr(dna).rstrip("*")
                print(f"\nFound Polynucleobacter ZE-4 bS21 at {s}..{e} ({l.strip()})")
                break
        if pn_bs21: break

print("\n=== bS21 ALIGNMENT (E. coli 7K00 vs Polynucleobacter ZE-4 vs Phage LR796341.1) ===")
print(f"E.coli (len={len(ec_bs21)}):  M{ec_bs21}") # 7K00 starts at pos 2 (P2) because M1 cleaved
print(f"Polynuc(len={len(pn_bs21)}):  {pn_bs21}")
print(f"Phage  (len={len(ph_bs21)}):  {ph_bs21}")
# Highlight the exact 16S-contacting residues (1-based E. coli numbering, including M1):
# TYR38, LYS40, PRO41, THR42, ARG45, LYS46 contact h45 (1525-1530)!
# K54 contacts 1533 (anti-SD neck)! R69, L70, Y71 contact 1087-1100!
ec_full = "M" + ec_bs21
for label, seq in [("E.coli ", ec_full), ("Polynuc", pn_bs21), ("Phage  ", ph_bs21)]:
    if len(seq) >= 60:
        print(f"  {label} h45-contact patch (36-48): {seq[35:48]} | tail (60-end): {seq[59:]}")

# 3. Audit Shine-Dalgarno / RBS motifs across ALL CDSs of Phage LR796341.1 (virion vs non-virion) vs Polynucleobacter OZ248351.1!
ft_lr = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=LR796341.1&rettype=ft&retmode=text", timeout=25).read().decode()

def parse_cds_ups(ft_text, genome):
    cds = []
    cur_coord = None
    cur_prod = ""
    for l in ft_text.splitlines():
        m = re.match(r"^<?(\d+)\t>?(\d+)\tCDS", l)
        if m:
            if cur_coord: cds.append((cur_coord[0], cur_coord[1], cur_prod))
            cur_coord = (int(m.group(1)), int(m.group(2)))
            cur_prod = ""
        elif cur_coord and "\tproduct\t" in l:
            cur_prod = l.split("\tproduct\t")[-1].strip()
    if cur_coord: cds.append((cur_coord[0], cur_coord[1], cur_prod))
    res = []
    for s, e, prod in cds:
        if s < e:
            up = genome[max(0, s-21):s-1]
        else:
            up = rc(genome[s:min(len(genome), s+20)])
        if len(up) == 20:
            res.append((prod, up))
    return res

# Score Shine-Dalgarno complementarity to canonical 16S anti-SD 3'-UUUCCUCCACU-5' (mRNA core: AGGAGG / GGAG / GAGG / AGGA)
sd_cores = ["AGGAGG", "GGAGG", "AGGAG", "GGAG", "GAGG", "AGGA", "GGTG", "AAGG"]
def has_strong_sd(up):
    w = up[2:17] # -18 to -4
    return any(m in w for m in ["AGGAG", "GGAGG", "GGAG", "GAGG", "AGGA"])
def has_any_sd(up):
    w = up[2:17]
    return any(m in w for m in ["AGG", "GGA", "GAG"])

lr_cds = parse_cds_ups(ft_lr, lr)
oz_cds = parse_cds_ups(ft_oz, oz)

virion_kw = ("capsid", "tail", "sheath", "portal", "baseplate", "terminase", "head", "neck", "wedge", "fiber", "virion", "tube", "collar", "tape", "prohead", "scaffold")
lr_vir = [(p, u) for p, u in lr_cds if any(k in p.lower() for k in virion_kw)]
lr_non = [(p, u) for p, u in lr_cds if not any(k in p.lower() for k in virion_kw)]

print("\n=== SHINE-DALGARNO (RBS) USAGE AUDIT: PHAGE LR796341.1 vs HOST POLYNUCLEOBACTER ZE-4 ===")
for name, grp in [("Polynucleobacter ZE-4 (all CDS)", oz_cds), ("Phage LR796341 (all CDS)", lr_cds), ("Phage LR796341 (virion/late)", lr_vir), ("Phage LR796341 (other/early)", lr_non)]:
    n = len(grp)
    if n == 0: continue
    s4 = sum(1 for _, u in grp if has_strong_sd(u))
    s3 = sum(1 for _, u in grp if has_any_sd(u))
    # top 5-mers in -16..-5 (12-nt window -> 8 overlapping 5-mers)
    km = collections.Counter(u[4:16][i:i+5] for _, u in grp for i in range(8))
    top5 = ", ".join(f"{k}({v})" for k, v in km.most_common(6))
    print(f"  {name:34s} (n={n:4d}): 4-5nt SD={100*s4/n:5.1f}% | 3nt SD={100*s3/n:5.1f}% | top 5-mers: {top5}")
