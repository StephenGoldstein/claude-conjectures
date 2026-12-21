#!/usr/bin/env python3
"""Audit Hippopotamidae and Artiodactyla IGH loci, IGHG paralogs, EU-numbered Fc motifs,
G3 (H1) CH1 deletion breakpoint, G1 (H2) ancestral CH1-less tandem-hinge gene, dN/dS, and exon GC%.

Inputs (resolved via C111_CACHE or data/):
  - hippo_primary_IGH.fna  (GCF_030028045.1, NC_080189.1:187580000-188313745)
  - hap2_s3_start.fna      (GCA_030028035.1, JASFZM010000003.1:1-1500000)
  - pygmy_chr4_end.fna     (GCA_023065765.1, CM041152.1:184000000-185585493)
  - hippo_ighg_fc_cds.fna  (17 Common + Pygmy Hippo IGHG Fc CDSs)
  - dolphin_IGH.fna, camel_IGH.fna, cattle_IGH_start.fna, pig_IGH_right.fna

Outputs:
  - results/igh_loci_audit.json
  - results/ighg_eu_fc_matrix.tsv
"""
import json
import os
import re
from collections import Counter
from _paths import DATA_DIR, RESULTS_DIR, resolve_file

RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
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


def rc(s):
    return s.translate(RC)[::-1]


def trans(s, f=0):
    return "".join(COD.get(s[i:i+3], "X") for i in range(f, len(s) - 2, 3))


def gc_pct(s):
    s = s.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    return 100.0 * (s.count("G") + s.count("C")) / acgt if acgt else 0.0


def load_fasta_dict(path):
    out = {}
    h, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if h is not None:
                    out[h] = "".join(buf).upper()
                h = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if h is not None:
        out[h] = "".join(buf).upper()
    return out


def load_single_fasta(path):
    parts = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                parts.append(line.strip().upper())
    return "".join(parts)


def nei_gojobori(cds1, cds2):
    """Exact Nei-Gojobori (1986) unweighted dN, dS, and dN/dS on ungapped codon-aligned CDSs."""
    L = min(len(cds1), len(cds2))
    L = (L // 3) * 3
    S_sites = N_sites = 0.0
    Sd = Nd = 0.0
    for i in range(0, L, 3):
        c1, c2 = cds1[i:i+3], cds2[i:i+3]
        if "N" in c1 or "N" in c2 or COD.get(c1, "*") == "*" or COD.get(c2, "*") == "*":
            continue
        # Synonymous/nonsynonymous site fractions averaged over c1 and c2
        for c in (c1, c2):
            aa0 = COD[c]
            s_c = 0.0
            for pos in range(3):
                syn = non = 0
                for b in "ACGT":
                    if b == c[pos]:
                        continue
                    alt = c[:pos] + b + c[pos+1:]
                    if COD[alt] == "*":
                        continue
                    if COD[alt] == aa0:
                        syn += 1
                    else:
                        non += 1
                tot = syn + non
                if tot:
                    s_c += syn / tot
            S_sites += 0.5 * s_c
            N_sites += 0.5 * (3.0 - s_c)
        diffs = [p for p in range(3) if c1[p] != c2[p]]
        if len(diffs) == 1:
            if COD[c1] == COD[c2]:
                Sd += 1.0
            else:
                Nd += 1.0
        elif len(diffs) == 2:
            # Average over the 2 mutational paths
            sd_p = nd_p = 0.0
            valid = 0
            for p_first in diffs:
                mid = list(c1)
                mid[p_first] = c2[p_first]
                mid = "".join(mid)
                if COD[mid] == "*":
                    continue
                valid += 1
                sd_p += (COD[c1] == COD[mid]) + (COD[mid] == COD[c2])
                nd_p += (COD[c1] != COD[mid]) + (COD[mid] != COD[c2])
            if valid:
                Sd += sd_p / valid
                Nd += nd_p / valid
        elif len(diffs) == 3:
            # Average over all 6 mutational paths
            import itertools
            sd_p = nd_p = 0.0
            valid = 0
            for perm in itertools.permutations(diffs):
                m1 = list(c1); m1[perm[0]] = c2[perm[0]]; m1 = "".join(m1)
                m2 = list(m1); m2[perm[1]] = c2[perm[1]]; m2 = "".join(m2)
                if COD[m1] == "*" or COD[m2] == "*":
                    continue
                valid += 1
                sd_p += (COD[c1] == COD[m1]) + (COD[m1] == COD[m2]) + (COD[m2] == COD[c2])
                nd_p += (COD[c1] != COD[m1]) + (COD[m1] != COD[m2]) + (COD[m2] != COD[c2])
            if valid:
                Sd += sd_p / valid
                Nd += nd_p / valid
    pS = Sd / S_sites if S_sites else 0.0
    pN = Nd / N_sites if N_sites else 0.0
    import math
    dS = 0.0 if pS == 0.0 else (-0.75 * math.log(1.0 - 4.0 * pS / 3.0) if pS < 0.75 else float("inf"))
    dN = 0.0 if pN == 0.0 else (-0.75 * math.log(1.0 - 4.0 * pN / 3.0) if pN < 0.75 else float("inf"))
    omega = (dN / dS) if dS > 0 else float("inf")
    return {
        "codons": L // 3, "S_sites": round(S_sites, 2), "N_sites": round(N_sites, 2),
        "Sd": round(Sd, 2), "Nd": round(Nd, 2),
        "dS": round(dS, 4), "dN": round(dN, 4),
        "dN_dS": round(omega, 4) if omega != float("inf") else None,
    }


def extract_eu_motifs(aa):
    """Extract canonical EU-numbered IgG Fc positions from Hippo CH2+CH3 CDS
    (starting at EU 232 after phase-1 splice codon A231), using conserved local
    landmarks so internal 1-aa indels (e.g., Pyg_G3 upstream of N297) never shift calls.
    """
    lh = "A" + aa[0:7] if len(aa) >= 7 else "?"
    c232 = aa[0] if len(aa) > 0 else "?"
    m_253 = re.search(r"D[TI][LM][TMILV]([ILMVST])", aa[:45])
    r253 = m_253.group(1) if m_253 else (aa[21] if len(aa) > 21 else "?")
    m_297 = re.search(r"([ND])ST[YFHL][RH]", aa[50:85])
    r297 = m_297.group(1) if m_297 else (aa[65] if len(aa) > 65 else "?")
    m_310 = re.search(r"PIQ([HQRN])[QN]DWL", aa[65:95])
    r310 = m_310.group(1) if m_310 else (aa[78] if len(aa) > 78 else "?")
    m_322 = re.search(r"C([KQREN])V[NDKS][NKDH][KQ]", aa[80:110])
    if m_322:
        r322 = m_322.group(1)
        idx_327 = 80 + m_322.start() + 6
        motif_327_331 = aa[idx_327:idx_327 + 5]
        r329 = motif_327_331[2] if len(motif_327_331) == 5 else "?"
    else:
        r322 = aa[90] if len(aa) > 90 else "?"
        motif_327_331 = aa[95:100] if len(aa) >= 100 else "?"
        r329 = aa[97] if len(aa) > 97 else "?"
    m_ch3a = re.search(r"VS[LV]([TA])C([LMIV])V", aa[115:150])
    r366 = m_ch3a.group(1) if m_ch3a else (aa[131] if len(aa) > 131 else "?")
    r368 = m_ch3a.group(2) if m_ch3a else (aa[133] if len(aa) > 133 else "?")
    m_ch3b = re.search(r"TTPP[QV]L([DEH])[AS]DGS([FY])F[LMIV]([YFH])S([KR])", aa[150:195])
    if m_ch3b:
        r399, r405, r407, r409 = m_ch3b.groups()
    else:
        r399 = aa[166] if len(aa) > 166 else "?"
        r405 = aa[172] if len(aa) > 172 else "?"
        r407 = aa[174] if len(aa) > 174 else "?"
        r409 = aa[176] if len(aa) > 176 else "?"
    m_435 = re.search(r"MHE[AT]L([HPQR])N|MHE[AT]L([HPQR])S", aa[185:])
    r435 = (m_435.group(1) or m_435.group(2)) if m_435 else (aa[200] if len(aa) > 200 else "?")
    return {
        "lower_hinge_231_238": lh,
        "pos232": c232,
        "I253": r253,
        "N297": r297,
        "H310": r310,
        "K322": r322,
        "motif_327_331": motif_327_331,
        "P329": r329,
        "T366": r366,
        "M368": r368,
        "D399": r399,
        "F405": r405,
        "Y407": r407,
        "R409": r409,
        "H435": r435,
        "fcrn_intact": (r253 == "I" and r310 == "H" and r435 == "H"),
    }


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)

    # 1. Assembly gap audit
    prim = load_single_fasta(resolve_file("hippo_primary_IGH.fna"))
    hap2 = load_single_fasta(resolve_file("hap2_s3_start.fna"))
    pyg4 = load_single_fasta(resolve_file("pygmy_chr4_end.fna"))
    assembly_stats = {
        "common_primary_len": len(prim),
        "common_primary_Ns": prim.count("N"),
        "common_hap2_len": len(hap2),
        "common_hap2_Ns": hap2.count("N"),
        "pygmy_chr4_len": len(pyg4),
        "pygmy_chr4_Ns": pyg4.count("N"),
    }

    # 2. Audit all 17 Hippo IGHG Fc CDSs (9 Common + 8 Pygmy Chr4)
    fc_cds = load_fasta_dict(os.path.join(DATA_DIR, "hippo_ighg_fc_cds.fna"))
    fc_rows = []
    for name, cds in fc_cds.items():
        # Phase check: CH2 begins after a phase-1 splice (1st nucleotide completes previous codon)
        # Try frame 0 and frame 1 to find the open reading frame without internal stops
        best_f = min((0, 1, 2), key=lambda f: trans(cds, f).count("*"))
        aa = trans(cds, best_f)
        motifs = extract_eu_motifs(aa)
        ch2_gc = gc_pct(cds[:330])
        ch3_gc = gc_pct(cds[330:])
        # Detect A93 vs G93 in CH2 (nt 93 from CH2 first complete codon: CTA vs CTG/CCG/CGG in TCLV)
        a93_match = re.search(r"CAC[AC]TGC[TC][TC]([AG])GTGG", cds)
        a93_base = a93_match.group(1) if a93_match else "?"
        fc_rows.append({
            "gene": name,
            "cds_len": len(cds),
            "aa_len": len(aa),
            "ch2_gc": round(ch2_gc, 2),
            "ch3_gc": round(ch3_gc, 2),
            "a93_base": a93_base,
            **motifs,
        })

    # 3. Measure Common Hippo CH1 exon GC% across all 7 conventional IGHG genes (G2, G4-G9)
    # Locate CH1 exons on the coding (-) strand of hippo_primary_IGH.fna via conserved phase-1 start
    prim_rc = rc(prim)
    ch1_exons = []
    for m in re.finditer(r"CCTC[CT][GA]TCACGG|CCTCCGCCACGG|CCTCCATCACGG|CCTCCGTCACGG|CCTCTGTCACGG", prim_rc):
        start = m.start()
        donor = re.search(r"GT[GA]AG", prim_rc[start+260:start+330])
        end = start + 260 + donor.start() if donor else start + 294
        ex = prim_rc[start:end]
        ex90 = prim_rc[start:start+90]
        ch1_exons.append({
            "pos_rc": start, "len": len(ex),
            "gc_pct": round(gc_pct(ex), 2),
            "gc_5p90_pct": round(gc_pct(ex90), 2),
            "aa_prefix": trans("G" + ex, 0)[:15],
        })
    ch1_exons.sort(key=lambda x: x["pos_rc"])

    # 4. Verify G3 (H1) exact 4.0-kb homozygosity between Primary and Hap2 + exact GT->AT hinge
    h1_marker = "GGCCTCCAGGCCCCCAT"  # GLQAP (P329Q)
    p_prim = prim_rc.find(h1_marker)
    p_hap2 = hap2.find(h1_marker)
    if p_hap2 < 0:
        hap2_rc = rc(hap2)
        p_hap2_rc = hap2_rc.find(h1_marker)
        h1_hap2_4kb = hap2_rc[p_hap2_rc - 2500 : p_hap2_rc + 1500] if p_hap2_rc >= 2500 else ""
    else:
        h1_hap2_4kb = hap2[p_hap2 - 2500 : p_hap2 + 1500]
    h1_prim_4kb = prim_rc[p_prim - 2500 : p_prim + 1500] if p_prim >= 2500 else ""
    hap_diffs = sum(a != b for a, b in zip(h1_prim_4kb, h1_hap2_4kb)) if len(h1_prim_4kb) == len(h1_hap2_4kb) == 4000 else -1

    # Verify G3 (H1) mutated hinge splice donor (canonical GT[AG]A[TC] -> ATAAT in H1)
    h1_up = prim_rc[p_prim - 1800 : p_prim]
    m_h1_hng = re.search(r"(TG[CT]CC[ACGT]{12,60}TGCCCAG)([AG]T[AG]A[TC])", h1_up)

    # 5. Pairwise Nei-Gojobori dN/dS of Common_G3_H1 vs Common paralogs (CH2+CH3, and CH3 alone)
    def get_cds(k):
        s = fc_cds[k]
        best_f = min((0, 1, 2), key=lambda f: trans(s, f).count("*"))
        return s[best_f : best_f + ((len(s) - best_f) // 3) * 3]

    dnds_results = {}
    h1_key = [k for k in fc_cds if "G3_H1" in k or "Common_G3" in k][0]
    for k in sorted(fc_cds):
        if k == h1_key or not k.startswith("Com_"):
            continue
        c1, c2 = get_cds(h1_key), get_cds(k)
        if len(c1) == len(c2):
            dnds_results[f"{h1_key}_vs_{k}_Fc"] = nei_gojobori(c1, c2)
            # CH3 alone (last 312 bp = 104 codons from EPQVY onward)
            dnds_results[f"{h1_key}_vs_{k}_CH3"] = nei_gojobori(c1[330:], c2[330:])

    # 6. Verify G1 (H2) ancestral CH1-less gene in Common Hippo Primary + Pygmy Hippo (GCA_964059215.1)
    # Locate G1 CH2 via 3-frame translation of PELLRKPRVFSFPP
    g1_ch2_start = -1
    for f in range(3):
        aa = trans(prim_rc, f)
        gm = re.search(r"PELLRKPRVFSFPP", aa)
        if gm:
            # Phase-1 exon starts 2 nt before PELL (G of A231 split codon is at previous exon, CC completes Ala -> C starts CH2 exon)
            g1_ch2_start = f + gm.start() * 3 - 2
            break
    g1_info = {}
    if g1_ch2_start > 1200:
        g1_ch2 = prim_rc[g1_ch2_start : g1_ch2_start + 327]
        g1_up = prim_rc[g1_ch2_start - 1500 : g1_ch2_start]
        hinge_exons = []
        # Phase-1 hinge exons begin with 2 nt (AC/AA/AG) after AG acceptor, end with G before GTAAC/GT[AG]A[CG] donor
        for hm in re.finditer(r"AG((?:ACAAAAT|AAAAAAC|AGAGACC)[ACGT]{18,65}G)GT[AG]A[CG]", g1_up):
            ex_nt = hm.group(1)
            # Prepend G from upstream exon phase-1 donor to translate complete hinge exon
            ex_aa = trans("G" + ex_nt[:-1], 0)
            if "*" not in ex_aa and ex_aa.count("C") >= 2:
                hinge_exons.append({"len_bp": len(ex_nt), "aa": ex_aa, "cys_count": ex_aa.count("C")})
        g1_info = {
            "common_ch2_pos_rc": g1_ch2_start,
            "common_ch2_gc": round(gc_pct(g1_ch2), 2),
            "common_tandem_hinges": hinge_exons,
        }
        pyg_strict_path = resolve_file("pygmy_964059215_strict_ig.fna")
        if os.path.exists(pyg_strict_path):
            pyg_scafs = load_fasta_dict(pyg_strict_path)
            found_p = False
            for sname, sseq in pyg_scafs.items():
                if found_p:
                    break
                for st, ss in [("+", sseq), ("-", rc(sseq))]:
                    if found_p:
                        break
                    for f in range(3):
                        aa = trans(ss, f)
                        pm = re.search(r"PELLRKPRVFSFPP", aa)
                        if pm:
                            pch2_s = f + pm.start() * 3 - 2
                            if pch2_s >= 125 and pch2_s + 327 <= len(ss):
                                p_ch2 = ss[pch2_s : pch2_s + 327]
                                c_ch2 = prim_rc[g1_ch2_start : g1_ch2_start + 327]
                                ch2_diffs = sum(a != b for a, b in zip(c_ch2, p_ch2))
                                p_int = ss[pch2_s - 125 : pch2_s]
                                c_int = prim_rc[g1_ch2_start - 125 : g1_ch2_start]
                                int_diffs = sum(a != b for a, b in zip(c_int, p_int))
                                g1_info["pygmy_ortholog_scaffold"] = sname
                                g1_info["common_vs_pygmy_ch2_diffs"] = f"{ch2_diffs}/327"
                                g1_info["common_vs_pygmy_intron_diffs"] = f"{int_diffs}/125"
                                found_p = True
                                break

    # 7. Check outgroup CH2 lower-hinge 231-238, P329, R409/K409, and FcRn H435 in Dolphin, Camel, Cattle, Pig
    outgroup_fc = {}
    for sp, fn in [
        ("Dolphin", "dolphin_IGH.fna"),
        ("Camel", "camel_IGH.fna"),
        ("Cattle", "cattle_IGH_start.fna"),
        ("Pig", "pig_IGH_right.fna"),
    ]:
        fpath = resolve_file(fn)
        if not os.path.exists(fpath):
            continue
        seq = load_single_fasta(fpath)
        lhs, r409s, p329s, h435s = Counter(), Counter(), Counter(), Counter()
        for ss in (seq, rc(seq)):
            for f in range(3):
                aa = trans(ss, f)
                for m in re.finditer(r"([A-Z]{8})SVF[IL]FPP", aa):
                    if "*" not in m.group(1):
                        lhs[m.group(1)] += 1
                for m in re.finditer(r"TTPP[QVIL][LV][DE][AS]DGS[FY]F[LMIV][YFH]S([KR])", aa):
                    r409s[m.group(1)] += 1
                for m in re.finditer(r"C[KQRE]V[NSKD][NKDH][A-Z]{2}([AGVD][LFIV][PQAKTV][AGP][PQA])", aa):
                    p329s[m.group(1)] += 1
                for m in re.finditer(r"[ML]HE[AT]L([HPQR])N[HQN]", aa):
                    h435s[m.group(1)] += 1
        outgroup_fc[sp] = {
            "lower_hinges": dict(lhs),
            "pos409": dict(r409s),
            "motif_327_331": dict(p329s),
            "pos435": dict(h435s),
        }

    # Write TSV matrix
    tsv_path = os.path.join(RESULTS_DIR, "ighg_eu_fc_matrix.tsv")
    cols = ["gene", "cds_len", "ch2_gc", "ch3_gc", "a93_base", "lower_hinge_231_238",
            "pos232", "I253", "N297", "H310", "K322", "motif_327_331", "P329",
            "T366", "M368", "D399", "F405", "Y407", "R409", "H435", "fcrn_intact"]
    with open(tsv_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in fc_rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")

    summary = {
        "assembly_stats": assembly_stats,
        "h1_hap1_vs_hap2_4kb_diffs": hap_diffs,
        "h1_hinge_donor_check": m_h1_hng.group(2) if m_h1_hng else None,
        "common_ch1_exons": ch1_exons,
        "common_ch1_gc_range": [min(x["gc_pct"] for x in ch1_exons), max(x["gc_pct"] for x in ch1_exons)] if ch1_exons else [],
        "common_ch1_5p90_gc_range": [min(x["gc_5p90_pct"] for x in ch1_exons), max(x["gc_5p90_pct"] for x in ch1_exons)] if ch1_exons else [],
        "common_ch2_gc_range": [min(r["ch2_gc"] for r in fc_rows if r["gene"].startswith("Com_")),
                                max(r["ch2_gc"] for r in fc_rows if r["gene"].startswith("Com_"))],
        "fc_genes": fc_rows,
        "dnds_h1_vs_paralogs": dnds_results,
        "g1_h2_ancestral": g1_info,
        "outgroup_fc": outgroup_fc,
    }
    json_path = os.path.join(RESULTS_DIR, "igh_loci_audit.json")
    with open(json_path, "w") as out:
        json.dump(summary, out, indent=2)

    print(f"Wrote {json_path} and {tsv_path}")
    print(f"  Assembly gaps: Prim={assembly_stats['common_primary_Ns']} Ns ({assembly_stats['common_primary_len']:,} bp), Hap2={assembly_stats['common_hap2_Ns']} Ns")
    print(f"  H1 Hap1 vs Hap2 4.0-kb diffs: {hap_diffs}")
    print(f"  Common Hippo CH1 exons ({len(ch1_exons)}): GC = {summary['common_ch1_gc_range']}% vs CH2 GC = {summary['common_ch2_gc_range']}%")
    print(f"  dN/dS H1 vs paralogs:")
    for k, v in dnds_results.items():
        if k.endswith("_Fc"):
            print(f"    {k}: dN={v['dN']}, dS={v['dS']}, dN/dS={v['dN_dS']} (Nd={v['Nd']}, Sd={v['Sd']})")
    print(f"  G1 (H2) ancestral: {g1_info}")
    print(f"  Outgroup Fc: {outgroup_fc}")


if __name__ == "__main__":
    main()
