#!/usr/bin/env python3
"""Check and audit NCBI QBlast RIDs submitted during the Conjecture #68 stress test.

Audit outcome (verified 2026-12-18 21:38 PT, >10 h post-submission):
  - env_nt (JB0R5V6R016): READY with 112 hits (max 83.06% identity, OZ377637.1;
    0 phage/clade 16S hits; saved to results/blast_env_nt_JB0R5V6R016.tsv).
  - The 7 SRA/WGS QBlast submissions failed server-side because standard Blast.cgi
    PUT endpoints require web SRA-BLAST / WGS database routing rather than raw
    SRP/SRR/wgs DATABASE values. Those datasets were instead audited directly via
    Logan S3 assemblies (c/ contigs and u/ unitigs) and ENA raw streams.

Usage:
    python3 check_ncbi_jobs.py               # check status & surface server errors honestly
    python3 check_ncbi_jobs.py --resubmit-env # resubmit only valid env_nt query if expired
"""
import argparse
import os
import re
import urllib.parse
import urllib.request

BASE = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE, "results")
os.makedirs(RES_DIR, exist_ok=True)

JOBS = [
    ("env_nt",             "JB0R5V6R016", "env_nt",                            "full16S",     "GenBank environmental metagenomes (valid QBlast DB; 112 hits, max 83.06% id)"),
    ("SRP346033_operons",  "JB0916BJ016", "SRP346033",                         "3prime300",   "PRJNA780327 Raritan operons (QBlast DB unsupported; audited via Logan c/ + ENA)"),
    ("SRP268202_PondsRNA", "JB093JTY016", "SRP268202",                         "3prime300",   "PRJNA640812 German pond RNA (QBlast DB unsupported; audited via Logan c/ + u/)"),
    ("SRR37483954_RNA",    "JB08386D016", "SRR37483954",                       "full16S",     "PRJNA1418084 Luxembourg RNA (QBlast SRA unsupported; audited via Logan c/ + u/)"),
    ("Texas3_closed",      "JB09KTXZ016", "SRR29492104 SRR29492108 SRR29492075", "3prime300", "PRJNA1126728 Texas Nanopore (QBlast SRA unsupported; audited via Logan c/)"),
    ("SRR29492117_Tx",     "JB092BA9016", "SRR29492117",                       "3prime300",   "PRJNA1126728 Texas spanning reads (QBlast SRA unsupported)"),
    ("LakeMAGs_WGS",       "JB24ZAJS016", "wgs",                               "full16S_wgs", "European lake MAGs (QBlast WGS DB unsupported; MAGs audited directly)"),
    ("PondRNA_adhoc",      "JB5PDJX9014", "SRR12063583",                       "3prime300",   "Ad-hoc German pond RNA SRA query (QBlast SRA unsupported; audited via Logan u/)"),
]

PHAGE_H45 = "TACCGGAAGGTGCCC"
PHAGE_H45_COV = "TAGCGGAAGCTGTCC"
PHAGE_1450 = "AGGAAGTTCACCACA"
OPERON_H45_A = "TAGCCGTAGCGGAAGC"
OPERON_H45_B = "TAGCCGTACCGGAAGG"


def check_status(rid: str) -> tuple[str, bool, str]:
    url = f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}"
    txt = urllib.request.urlopen(url, timeout=20).read().decode("utf-8", "ignore")
    m = re.search(r"Status=(\w+)", txt)
    status = m.group(1) if m else "UNKNOWN"
    has_hits = "ThereAreHits=yes" in txt
    err_msg = ""
    if status == "READY" and not has_hits:
        # Check text result body so server-side database errors are never masked as 0 hits
        turl = f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Tabular&RID={rid}"
        body = urllib.request.urlopen(turl, timeout=20).read().decode("utf-8", "ignore")
        em = re.search(r"(Error:[^\n<]+|No alias or index file[^\n<]+|SRA database and non-SRA[^\n<]+)", body)
        if em:
            status = "ERROR"
            err_msg = em.group(1).strip()
    return status, has_hits, err_msg


def download_and_summarize(label: str, rid: str) -> None:
    tab_url = f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Tabular&HITLIST_SIZE=250&RID={rid}"
    aln_url = f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Pairwise&DESCRIPTIONS=250&ALIGNMENTS=250&RID={rid}"
    tab = urllib.request.urlopen(tab_url, timeout=60).read().decode("utf-8", "ignore")
    aln = urllib.request.urlopen(aln_url, timeout=60).read().decode("utf-8", "ignore")

    tab_path = os.path.join(RES_DIR, f"blast_{label}_{rid}.tsv")
    with open(tab_path, "w") as f:
        f.write(tab)

    # Strict 12-column tabular hit parser (excludes HTML/QBlast header lines like "\tStatus=READY")
    rows = []
    for line in tab.splitlines():
        if not line or line.startswith(("#", "<", "\t")):
            continue
        cols = line.split("\t")
        if len(cols) >= 12:
            rows.append(cols)
    top_id = max((float(r[2]) for r in rows), default=0.0)
    top_acc = rows[0][1] if rows else "none"
    print(f"    Saved {len(rows)} tabular hits (top: {top_acc}, {top_id:.2f}% id) -> {os.path.relpath(tab_path, BASE)}")

    sbjct_blocks, cur = [], []
    for line in aln.splitlines():
        if line.startswith(">"):
            if cur:
                sbjct_blocks.append("".join(cur))
            cur = []
        elif line.startswith("Sbjct"):
            parts = line.split()
            if len(parts) >= 3:
                cur.append(parts[2].replace("-", "").upper())
    if cur:
        sbjct_blocks.append("".join(cur))

    n_ph_h45 = sum(1 for s in sbjct_blocks if (PHAGE_H45 in s or PHAGE_H45_COV in s))
    n_ph_1450 = sum(1 for s in sbjct_blocks if PHAGE_1450 in s)
    n_op_h45 = sum(1 for s in sbjct_blocks if (OPERON_H45_A in s or OPERON_H45_B in s))
    print(f"    Allele scan ({len(sbjct_blocks)} alignments): "
          f"phage_h45={n_ph_h45}, phage_1450={n_ph_1450}, operon_h45={n_op_h45}")


def resubmit_env_nt() -> None:
    fa_path = os.path.join(BASE, "data", "phage_16S_CBBGJA.fna")
    seq = "".join(l.strip().upper() for l in open(fa_path) if not l.startswith(">"))
    params = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "DATABASE": "env_nt",
        "QUERY": f">CBBGJA_16S_full\n{seq}\n",
        "HITLIST_SIZE": 250,
        "EXPECT": "1e-20",
    }
    resp = urllib.request.urlopen(
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
        data=urllib.parse.urlencode(params).encode(),
        timeout=25,
    ).read().decode("utf-8", "ignore")
    m = re.search(r"RID = (\S+)", resp)
    print(f"  Resubmitted env_nt -> RID={m.group(1) if m else 'FAILED'}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--resubmit-env", action="store_true", help="Resubmit valid env_nt blastn query if RID expired")
    args = ap.parse_args()
    if args.resubmit_env:
        resubmit_env_nt()
        return

    print("Checking NCBI QBlast RIDs for Conjecture #68:")
    for label, rid, _db, _qmode, desc in JOBS:
        try:
            st, hits, err = check_status(rid)
            extra = f" ({err})" if err else ""
            print(f"  {label:20s} | RID={rid} | Status={st:8s} | Hits={hits}{extra}")
            if st == "READY" and hits:
                download_and_summarize(label, rid)
        except Exception as e:
            print(f"  {label:20s} | RID={rid} | EXCEPTION: {e}")


if __name__ == "__main__":
    main()
