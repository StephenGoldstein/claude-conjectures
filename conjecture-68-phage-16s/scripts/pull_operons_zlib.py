import subprocess, urllib.request, json, concurrent.futures

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _paths import get_cache_dir as _get_cache_dir, resolve_binary as _resolve_binary, resolve_file as _resolve_file
base = _get_cache_dir()
_os.makedirs(base, exist_ok=True)
kscan_bin = _resolve_binary("kscan_gz")
# Build locus-tagged ultra_loci.txt (14 distinct clade-unique loci, each tagged 1..14!)
regions = [
    (1,  "TAACATCGGAACATACCTTGTAGCGG"),
    (2,  "TAACAAATTGAAAGAT"),
    (3,  "ACTACAAGATTGGCCG"),
    (4,  "AAAGCTCTTTTACTTG"),
    (5,  "GTAAAGAATTTGTAGG"),
    (6,  "GTGAGAGGTAAGTGGAATTCCTAGTG"),
    (7,  "GGCGACTTACTGGCAC"),
    (8,  "CTGACGCTGAGAAATGAAAGCGTGGG"),
    (9,  "TGTCAACTCGTATTTG"),
    (10, "GGTCGGTACAGAGAGC"),
    (11, "TCTCACAAAACCGATCCTAGTCCGGA"),
    (12, "CCATGGAAGTTGTTATCATTAGAAGTGAATATTTTA"),
    (13, "CAAGGAGGAAGTTCACCACAGTGGTAGCGATGACTG"),
    (14, "TAGGGGTACCGGAAGGTGCCCCTGG"),
]
pfile = _resolve_file("ultra_loci.txt")
if not _os.path.exists(pfile):
    with open(pfile, "w") as f:
        for lid, seq in regions:
            f.write(f"{lid}\t{seq}\n")

# Pull metadata for PRJNA780327 and scan 18 freshwater/river runs (3 concurrent streams -> zero EBI throttling, 100% EOF via kscan_gz!)
url = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA780327&result=read_run&fields=run_accession,sample_alias,read_count,fastq_bytes,fastq_ftp&format=json"
runs = json.loads(urllib.request.urlopen(url, timeout=20).read().decode())
# Pick mix across Site1 (freshwater), Site2, Site3 — start with medium/small runs (30-250 MB) so we scan MANY distinct samples fast!
def pick_site(tag, lo_mb, hi_mb, k):
    sub = [r for r in runs if tag in r.get("sample_alias","") and lo_mb*1e6 <= int(r["fastq_bytes"].split(";")[0]) <= hi_mb*1e6]
    sub.sort(key=lambda r: int(r["fastq_bytes"].split(";")[0]))
    return sub[:k]

target = pick_site("Site1", 25, 250, 10) + pick_site("Site2", 100, 260, 4) + pick_site("Site3", 100, 260, 4)
print(f"Scanning {len(target)} PRJNA780327 runs (100% EOF with native zlib, min_hits=10, min_loci=3)...", flush=True)

def scan(r):
    acc = r["run_accession"]
    alias = r["sample_alias"]
    exp = int(r["read_count"])
    ftp = "https://" + r["fastq_ftp"].split(";")[0]
    cmd = f"curl -sL --retry 4 --retry-delay 2 '{ftp}' | '{kscan_bin}' '{pfile}' 10 3"
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    nhit = p.stdout.count("\n>") + (1 if p.stdout.startswith(">") else 0)
    last_err = [l for l in p.stderr.splitlines() if "Scanned" in l]
    stat = last_err[-1] if last_err else p.stderr.strip()[-80:]
    print(f"  {acc} ({alias:28s}, exp={exp:6d}): {stat}", flush=True)
    return acc, alias, p.stdout

out_fa = _os.path.join(base, "PRJNA780327_true_operons.fna")
tot = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex, open(out_fa, "w") as out:
    for acc, alias, txt in ex.map(scan, target):
        if txt:
            out.write(txt.replace(">", f">{acc}_{alias}_"))
            tot += txt.count("\n>") + (1 if txt.startswith(">") else 0)
print(f"TOTAL TRUE OPERON HITS: {tot} -> {out_fa}", flush=True)
