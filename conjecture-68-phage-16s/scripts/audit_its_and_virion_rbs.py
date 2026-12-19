import urllib.request, re, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import resolve_file
def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
def read_fa(p): return "".join(l.strip().upper() for l in open(p) if not l.startswith(">"))

ph16 = read_fa(resolve_file("phage_16S_CBBGJA.fna"))
oz = read_fa(resolve_file("OZ248351.fna"))
oz_rc = rc(oz)
oz16 = oz_rc[1500765:1502305]

# 1. Inspect ITS (between 16S end and 23S start) in OZ248351 (Polynucleobacter) vs our 10 divergent PRJNA780327 operon reads!
print("=== POLYNUCLEOBACTER ZE-4 rRNA OPERON ITS ===")
oz_its = oz_rc[1502300:1503100]
print("Polynuc 3' trailer (100 bp after ACCTCCTTT):", oz_its[:100])
# Check tRNA-Ile (AGCTCAGCTGG / CTCAGCTGG) and tRNA-Ala (GGGGCTATAGCTC / GCATAGCTC)
print("  tRNA-Ile motif (GCTTAGCTC / CTCAGCTGG):", "GCTTAGCTC" in oz_its, "CTCAGCTGG" in oz_its)
print("  tRNA-Ala motif (GCATAGCTC / GGGCTATAGC):", "GCATAGCTC" in oz_its or "GGGCTATAGC" in oz_its)

k = 11
kph = set(ph16[i:i+k] for i in range(len(ph16)-k+1))
koz = set(oz16[i:i+k] for i in range(len(oz16)-k+1))
h, buf, recs = None, [], []
for l in open(resolve_file("PRJNA780327_true_operons.fna")):
    if l.startswith(">"):
        if h: recs.append((h, "".join(buf).upper()))
        h = l[1:].strip(); buf = []
    else: buf.append(l.strip())
if h: recs.append((h, "".join(buf).upper()))

print("\n=== DIVERGENT OPERON READS (ph11 - oz11 >= 50): 3' TRAILER & ITS LENGTH ===")
for h, s in recs:
    s_ori = s if h.endswith("+") else rc(s)
    ov_ph = sum(1 for i in range(len(s_ori)-k+1) if s_ori[i:i+k] in kph)
    ov_oz = sum(1 for i in range(len(s_ori)-k+1) if s_ori[i:i+k] in koz)
    if ov_ph - ov_oz < 50: continue
    p_end = s_ori.find("ATCACCTC")
    if p_end == -1:
        g_idx = s_ori.find("GTAACAAGG")
        if g_idx != -1:
            p_end = g_idx + 36  # offset from GTAACAAGG (1499) to ATCACCTC (1535)
    # Find 23S conserved start motif (~GGTTAAG / TCAAGTA / GGTGGATGCCTTGG / AGTTAAGCGACT)
    p23 = -1
    for m23 in ["GGTGGATGCCTT", "GGATGCCTTGG", "GGTTAAGCGACT", "AGCGACTAAGCG", "GTTAAGCGACT"]:
        x = s_ori.find(m23, max(0, p_end))
        if x != -1: p23 = x; break
    its = s_ori[p_end+12:p23] if (p_end != -1 and p23 != -1 and p23 > p_end + 12) else ""
    tr = s_ori[p_end:p_end+55] if p_end != -1 else "?"
    has_ile = ("CTTAGCTCAG" in its or "CTCAGCTGG" in its or "GGTTCGAGTC" in its)
    print(f"  {h[:38]:38s} ph={ov_ph:3d} oz={ov_oz:3d} ITS_len={len(its):4d} tRNA_Ile={has_ile} | {tr}")

# 2. Properly stratify LR796341.1 virion structural gene cluster (around portal/capsid/sheath/baseplate/terminase) for RBS usage!
lr = read_fa(resolve_file("LR796341.fna"))
ft_lr = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=LR796341.1&rettype=ft&retmode=text", timeout=20).read().decode()
cds = []
cur, prod = None, ""
for l in ft_lr.splitlines():
    m = re.match(r"^<?(\d+)\t>?(\d+)\tCDS", l)
    if m:
        if cur: cds.append((cur[0], cur[1], prod))
        cur = (int(m.group(1)), int(m.group(2))); prod = ""
    elif cur and "\tproduct\t" in l:
        prod = l.split("\tproduct\t")[-1].strip()
if cur: cds.append((cur[0], cur[1], prod))

# Print coordinates of ALL named virion/structural proteins in LR796341.1!
print("\n=== VIRION STRUCTURAL MODULE COORDINATES IN PHAGE LR796341.1 ===")
vir_kws = ("capsid","sheath","portal","baseplate","terminase","prohead","head completion","tail","holin","rpsu","ibpa","grol","gros","infa")
for s, e, p in cds:
    if any(k in p.lower() for k in vir_kws):
        up = lr[max(0, s-21):s-1] if s < e else rc(lr[s:min(len(lr), s+20)])
        print(f"  {s:6d}..{e:6d} ({'+' if s<e else '-'}) | RBS(-20..-1)={up} | {p}")
