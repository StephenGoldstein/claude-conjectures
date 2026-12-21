#!/usr/bin/env python3
"""Audit germline VH FR2 (37/44/45/47) across 6 Artiodactyla/Cetacea species and
summarize 5-genome uncollapsed WGS copy-number depth (Logan contigs).

Inputs:
  - data/germline_vh_comparative.fna
  - data/wgs_5genome_logan_audit.txt

Outputs:
  - results/comparative_vh_wgs_audit.json
"""
import json
import os
import re
from collections import Counter, defaultdict
from scipy.stats import fisher_exact
from _paths import DATA_DIR, RESULTS_DIR, resolve_file

COD = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
RE_FR2 = re.compile(r"W([A-Z])RQ[A-Z][PGAS][GRW][KQREN]([A-Z])([A-Z])[EQDKH]([A-Z])")


def trans_best_frame(s):
    """Translate in the frame with the fewest stop codons (handles frame-1 partial VH records)."""
    frames = ["".join(COD.get(s[i:i+3], "X") for i in range(f, len(s) - 2, 3)) for f in range(3)]
    return min(frames, key=lambda a: (a.count("*"), 0 if RE_FR2.search(a) else 1))


def parse_wgs_audit(path):
    """Parse data/wgs_5genome_logan_audit.txt into structured per-animal metrics."""
    rows = []
    cur = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            m_hdr = re.match(r"===\s+(\S+)\s+===", line)
            if m_hdr:
                if cur:
                    rows.append(cur)
                tag = m_hdr.group(1)
                parts = tag.rsplit("_", 1)
                cur = {"run": parts[-1], "label": tag, "markers": {}}
            elif cur and "\t" in line:
                p = [x.strip() for x in line.split("\t")]
                if len(p) >= 3:
                    cur["markers"][p[0]] = {"hits": int(p[1]), "sum_ka": float(p[2])}
    if cur:
        rows.append(cur)
    for r in rows:
        tmem = r["markers"].get("TMEM121_CTRL", {}).get("sum_ka", 0.0)
        r["tmem121_ka"] = tmem
        ratios = {}
        for k, v in r["markers"].items():
            ratios[k] = round(v["sum_ka"] / tmem, 2) if tmem > 0 else None
        r["ratios_vs_tmem121"] = ratios
    return rows


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    fa_path = os.path.join(DATA_DIR, "germline_vh_comparative.fna")
    by_sp = defaultdict(list)
    h, buf = None, []
    with open(fa_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if h:
                    sp = h.split("_")[0]
                    by_sp[sp].append((h, "".join(buf).upper()))
                h = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
    if h:
        by_sp[h.split("_")[0]].append((h, "".join(buf).upper()))

    species_summary = {}
    for sp, recs in by_sp.items():
        n = len(recs)
        c47 = ed44 = r45 = g47 = f37 = ed44_c47 = f37_g47 = f37_e44_r45_g47 = 0
        r47_dist = Counter()
        r44_dist = Counter()
        motifs = Counter()
        for hdr, seq in recs:
            aa = trans_best_frame(seq)
            m = RE_FR2.search(aa)
            if not m:
                continue
            r37, r44, r45_v, r47 = m.groups()
            motifs[m.group(0)] += 1
            r47_dist[r47] += 1
            r44_dist[r44] += 1
            if r47 == "C":
                c47 += 1
            if r44 in ("E", "D"):
                ed44 += 1
            if r45_v == "R":
                r45 += 1
            if r47 == "G":
                g47 += 1
            if r37 == "F":
                f37 += 1
            if r44 in ("E", "D") and r47 == "C":
                ed44_c47 += 1
            if r37 == "F" and r47 == "G":
                f37_g47 += 1
            if r37 == "F" and r44 in ("E", "D") and r45_v == "R" and r47 == "G":
                f37_e44_r45_g47 += 1
        species_summary[sp] = {
            "n_functional_vh": n,
            "cys47": c47,
            "cys47_pct": round(100.0 * c47 / n, 1) if n else 0.0,
            "ed44": ed44,
            "r45": r45,
            "g47": g47,
            "f37": f37,
            "ed44_c47": ed44_c47,
            "f37_g47": f37_g47,
            "camelid_ferg": f37_e44_r45_g47,
            "r47_counts": dict(r47_dist),
            "r44_counts": dict(r44_dist),
            "top_fr2_motifs": motifs.most_common(8),
        }

    # Exact two-sided Fisher tests: CommonHippo Cys47 vs every other species & pooled non-hippo
    ch = species_summary["CommonHippo"]
    fisher_vs_common = {}
    pool_c47 = pool_n = 0
    for sp, d in species_summary.items():
        if sp == "CommonHippo":
            continue
        p = fisher_exact([[ch["cys47"], ch["n_functional_vh"] - ch["cys47"]],
                          [d["cys47"], d["n_functional_vh"] - d["cys47"]]])[1]
        fisher_vs_common[sp] = p
        pool_c47 += d["cys47"]
        pool_n += d["n_functional_vh"]
    fisher_vs_common["Pooled_5_outgroups"] = fisher_exact(
        [[ch["cys47"], ch["n_functional_vh"] - ch["cys47"]],
         [pool_c47, pool_n - pool_c47]]
    )[1]

    # Direct 3' CACAGTG RSS verification for all 20 Common Hippo Cys47 VH genes
    # (germline_vh_comparative.fna includes 3' flank; also falls back to hap2_s3_start.fna if trimmed)
    hap2_path = resolve_file("hap2_s3_start.fna")
    hap2_seq = hap2_rc = ""
    if os.path.exists(hap2_path):
        hap2_seq = "".join(l.strip().upper() for l in open(hap2_path) if not l.startswith(">"))
        hap2_rc = hap2_seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
    rss_ok = rss_tot = 0
    for hdr, seq in by_sp["CommonHippo"]:
        aa = trans_best_frame(seq)
        m = RE_FR2.search(aa)
        if m and m.group(4) == "C":
            rss_tot += 1
            if "CACAGTG" in seq[-35:]:
                rss_ok += 1
            elif hap2_seq:
                tail = seq[-45:]
                for st_seq in (hap2_seq, hap2_rc):
                    p = st_seq.find(tail)
                    if p >= 0 and "CACAGTG" in st_seq[p : p + len(tail) + 35]:
                        rss_ok += 1
                        break
    c47_rss_intact = {"intact_cacagtg": rss_ok, "total_cys47": rss_tot}

    wgs_rows = parse_wgs_audit(os.path.join(DATA_DIR, "wgs_5genome_logan_audit.txt"))

    out = {
        "germline_vh_by_species": species_summary,
        "common_hippo_cys47_rss": c47_rss_intact,
        "fisher_cys47_common_hippo_vs": fisher_vs_common,
        "pooled_outgroup_cys47": {"cys47": pool_c47, "n": pool_n, "pct": round(100.0 * pool_c47 / pool_n, 1)},
        "wgs_5genome_logan": wgs_rows,
    }
    out_path = os.path.join(RESULTS_DIR, "comparative_vh_wgs_audit.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)

    print(f"Wrote {out_path}")
    for sp in ("CommonHippo", "PygmyHippo", "Dolphin", "BactrianCamel", "Cattle", "Pig"):
        d = species_summary[sp]
        p = fisher_vs_common.get(sp)
        p_s = f" (vs Common P={p:.2e})" if p is not None else ""
        print(f"  {sp:15s}: n={d['n_functional_vh']:2d} | Cys47={d['cys47']:2d} ({d['cys47_pct']:4.1f}%){p_s} | E/D44={d['ed44']} | F37+G47={d['f37_g47']} | FERG={d['camelid_ferg']}")
    print(f"  Pooled 5 outgroups Cys47: {pool_c47}/{pool_n} ({100*pool_c47/pool_n:.1f}%), Fisher P={fisher_vs_common['Pooled_5_outgroups']:.2e}")
    print("  WGS 5-genome VH_C47 / TMEM121 ratios:")
    for r in wgs_rows:
        print(f"    {r['run']} ({r['label']}): TMEM121={r['tmem121_ka']:.1f} | ratios={r['ratios_vs_tmem121']}")


if __name__ == "__main__":
    main()
