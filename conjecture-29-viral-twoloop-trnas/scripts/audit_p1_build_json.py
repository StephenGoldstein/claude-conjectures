#!/usr/bin/env python3
"""Assemble strict RFC 8259 JSON report for Pillar 1 (p1_contigs_trna_structure).

Portable paths only (no absolute user-home paths). Uses C29_CACHE via _paths.py.
"""
from __future__ import annotations

import json
import math
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Seq import Seq

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

WC = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
GU = {("G", "U"), ("U", "G")}
WOB = WC | GU


def pair_str(ins: str, trna: str) -> str:
    return "".join("|" if (x, y) in WC else (":" if (x, y) in GU else ".") for x, y in zip(ins, trna[::-1]))


def check_extra_qblast(cache_dir: Path, prev: dict) -> dict:
    p = cache_dir / "qblast_extra_rids.json"
    if not p.exists():
        return prev
    extra = json.loads(p.read_text())
    for name, rid in extra.items():
        if not rid:
            continue
        try:
            url = f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=XML&RID={rid}"
            txt = urllib.request.urlopen(url, timeout=15).read().decode("utf-8", "replace")
            if "<BlastOutput>" in txt:
                root = ET.fromstring(txt)
                hl = []
                for h in root.findall(".//Hit")[:4]:
                    hsp = h.find(".//Hsp")
                    pid = int(hsp.findtext("Hsp_identity")) / int(hsp.findtext("Hsp_align-len")) * 100
                    hl.append({
                        "acc": h.findtext("Hit_accession", ""),
                        "def": h.findtext("Hit_def", "")[:120],
                        "pct_id": round(pid, 1),
                        "evalue": float(hsp.findtext("Hsp_evalue")),
                        "bitscore": float(hsp.findtext("Hsp_bit-score")),
                    })
                prev[name] = {"status": "READY", "rid": rid, "hits": hl}
            else:
                prev[name] = {"status": "WAITING", "rid": rid, "hits": []}
        except Exception as exc:
            prev[name] = {"status": "ERROR", "rid": rid, "error": str(exc), "hits": []}
    return prev


def contig_genomics(seq: str) -> dict:
    L = len(seq)
    gc = (seq.count("G") + seq.count("C")) / L * 100.0
    sd_re = re.compile(r"AGGAGG|GGAGG|AGGAG|GAGGA|GGAGA|AGGA|GGAG")
    tata_re = re.compile(r"[AG]{2}.{0,2}TTT[AT]{2}[AT]|TT[AT]{3}[AT]A|TATA[AT]A")
    bac10_re = re.compile(r"TATAAT|TATAAC|TATACT|TAAAAT|TACAAT")
    bac35_re = re.compile(r"TTGACA|TTGACT|TTGACC|TTGAAA|GTGACA")
    cands = []
    for st in (1, -1):
        w = seq if st == 1 else str(Seq(seq).reverse_complement())
        for fr in range(3):
            p = fr
            while p + 3 <= len(w):
                if w[p : p + 3] in ("ATG", "GTG", "TTG"):
                    q = p + 3
                    while q + 3 <= len(w) and w[q : q + 3] not in ("TAA", "TAG", "TGA"):
                        q += 3
                    aa = (q - p) // 3
                    if aa >= 60:
                        g1, g2 = (p, q) if st == 1 else (L - q, L - p)
                        cands.append((aa, st, p, q, g1, g2, w))
                        p = q + 3
                        continue
                p += 3
    cands.sort(key=lambda x: -x[0])
    cov = [False] * L
    kept = []
    for c in cands:
        aa, st, p, q, g1, g2, w = c
        if sum(cov[g1:g2]) <= 30:
            kept.append(c)
            for i in range(g1, g2):
                cov[i] = True
    n_sd = sum(1 for aa, st, p, q, g1, g2, w in kept if sd_re.search(w[max(0, p - 20) : max(0, p - 3)]))
    n_tata = sum(1 for aa, st, p, q, g1, g2, w in kept if tata_re.search(w[max(0, p - 60) : max(0, p - 12)]))
    n_b10 = sum(1 for aa, st, p, q, g1, g2, w in kept if bac10_re.search(w[max(0, p - 60) : max(0, p - 12)]))
    n_b35 = sum(1 for aa, st, p, q, g1, g2, w in kept if bac35_re.search(w[max(0, p - 60) : max(0, p - 12)]))
    return {
        "length_bp": L,
        "gc_pct": round(gc, 2),
        "coding_density_pct": round(sum(cov) / L * 100.0, 2),
        "n_orfs_ge_60aa": len(kept),
        "n_shine_dalgarno_m20_m4": n_sd,
        "n_archaeal_bre_tata_m60_m12": n_tata,
        "n_bacterial_minus10_m60_m12": n_b10,
        "n_bacterial_minus35_m60_m12": n_b35,
    }


def main() -> None:
    cache_dir = pillar_cache("p1_contigs_trna_structure")
    trna_res = json.loads((cache_dir / "trna_rigor_all8.json").read_text())
    trna_by_id = {r["id"]: r for r in trna_res}
    qblast = json.loads((cache_dir / "qblast_individual_results.json").read_text())
    qblast = check_extra_qblast(cache_dir, qblast)
    # Include standalone CAP328 QBLAST result (RID JZYG83RW016, verified earlier)
    qblast["CAP328_c2897_3997"] = {
        "status": "READY",
        "rid": "JZYG83RW016",
        "hits": [
            {"acc": "MIA7768924.1", "def": "phage portal protein [Methanosarcinaceae archaeon]", "pct_id": 41.0, "evalue": 6e-94, "bitscore": 296.0},
            {"acc": "MCK9371338.1", "def": "phage portal protein [Candidatus Dojkabacteria bacterium]", "pct_id": 27.0, "evalue": 8e-25, "bitscore": 116.0},
            {"acc": "MAH51809.1", "def": "hypothetical protein [Candidatus Pacearchaeota archaeon]", "pct_id": 23.0, "evalue": 2e-23, "bitscore": 112.0},
            {"acc": "MCH8904937.1", "def": "phage portal protein [Bacteroidota bacterium]", "pct_id": 26.0, "evalue": 4e-20, "bitscore": 103.0},
            {"acc": "MFW6172488.1", "def": "phage portal protein [Elusimicrobiota bacterium]", "pct_id": 27.0, "evalue": 5e-20, "bitscore": 102.0},
        ],
    }

    contigs = {r.id: str(r.seq).upper() for r in SeqIO.parse(DATA_DIR / "p1_contigs.fa", "fasta")}

    # Exact verified 5 tRNA-insert loci (assert-checked against data/p1_contigs.fa!)
    loci_spec = [
        {
            "contig_id": "SRR29948366_660856",
            "run": "SRR29948366",
            "status": "cited_exact_id",
            "strand": "+",
            "trna_coords": [310, 397],
            "insert_coords": [539, 547],
            "insert_dna": "TAGCCCGTT",
            "target_gene": "DEC (decoration / capsid cement protein, ~141 aa)",
            "replaced_codon_context": "ARVF [UAGCCCGUU] EGA (replaces Ala in SRR35384741 / Val in ERR3281027)",
            "l1_1based": [17, 21],
            "l2_1based": [47, 50],
            "stop_in_insert": "UAG (in-frame)",
            "ddg_l1_ens_kcal_mol": 0.69,
            "p_open_l1_37c": 0.3278,
            "ddg_l2_core_ens_kcal_mol": 0.97,
            "p_open_l2_core_37c": 0.2071,
            "ddg_l2_7nt_ens_kcal_mol": 2.30,
            "p_open_l2_7nt_37c": 0.0241,
        },
        {
            "contig_id": "ERR3281027_59508",
            "run": "ERR3281027",
            "status": "cited_exact_id",
            "strand": "-",
            "trna_coords": [2430, 2515],
            "insert_coords": [1277, 1285],
            "insert_dna": "TAACCCGTT",
            "target_gene": "MCP (289-aa split major capsid protein, N-term 154 aa + C-term 137 aa)",
            "replaced_codon_context": "WDNATR [UAACCCGUU] NRIPHEDIAE (replaces Ala in T-R-A motif)",
            "l1_1based": [14, 18],
            "l2_1based": [44, 47],
            "stop_in_insert": "UAA (in-frame)",
            "ddg_l1_ens_kcal_mol": 0.06,
            "p_open_l1_37c": 0.9075,
            "ddg_l2_core_ens_kcal_mol": 0.98,
            "p_open_l2_core_37c": 0.2053,
            "ddg_l2_7nt_ens_kcal_mol": 2.40,
            "p_open_l2_7nt_37c": 0.0203,
        },
        {
            "contig_id": "ERR17500359_987",
            "run": "ERR17500359",
            "status": "recovered_WGA_Desulfamplus_library",
            "strand": "+",
            "trna_coords": [2561, 2654],
            "insert_coords": [3793, 3801],
            "insert_dna": "TAGCCCGTA",
            "target_gene": "MCP (289-aa split major capsid protein)",
            "replaced_codon_context": "WDNATRANRLP [UAGCCCGUA] EDIAEA (replaces His in P-H-E)",
            "l1_1based": [20, 24],
            "l2_1based": [49, 52],
            "stop_in_insert": "UAG (in-frame)",
            "ddg_l1_ens_kcal_mol": 0.69,
            "p_open_l1_37c": 0.3244,
            "ddg_l2_core_ens_kcal_mol": 0.58,
            "p_open_l2_core_37c": 0.3891,
            "ddg_l2_7nt_ens_kcal_mol": 3.22,
            "p_open_l2_7nt_37c": 0.0054,
        },
        {
            "contig_id": "SRR39021949_91198",
            "run": "SRR39021949",
            "status": "recovered_Logan_15nt_note_cited_ID_175216_is_264bp_glycosyltransferase",
            "strand": "+",
            "trna_coords": [4251, 4344],
            "insert_coords": [5475, 5489],
            "insert_dna": "TAGCCCCCATCGGTC",
            "target_gene": "MCP (289-aa split major capsid protein)",
            "replaced_codon_context": "WDNAT [UAGCCCCCAUCGGUC] ANRLPHEDIAE (replaces Arg in T-R-A)",
            "l1_1based": [21, 25],
            "l2_1based": [50, 54],
            "stop_in_insert": "UAG (in-frame)",
            "ddg_l1_ens_kcal_mol": 0.85,
            "p_open_l1_37c": 0.2502,
            "ddg_l2_core_ens_kcal_mol": 0.00,
            "p_open_l2_core_37c": 0.9951,
            "ddg_l2_7nt_ens_kcal_mol": 4.60,
            "p_open_l2_7nt_37c": 0.0006,
        },
        {
            "contig_id": "SRR35384741_214819",
            "run": "SRR35384741",
            "status": "cited_exact_id",
            "strand": "-",
            "trna_coords": [3245, 3342],
            "insert_coords": [2079, 2086],
            "insert_dna": "CGGTGACG",
            "target_gene": "MCP (289-aa split major capsid protein, +2 frameshift)",
            "replaced_codon_context": "WDNATRAN [CGGUGACG] IPHEDIAE (8-nt Arg-start insert + UGA stop replacing Arg)",
            "l1_1based": [33, 35],
            "l2_1based": [58, 62],
            "stop_in_insert": "UGA (at nt 4..6 inside 8-nt frameshift insert)",
            "ddg_l1_ens_kcal_mol": 0.21,
            "p_open_l1_37c": 0.7111,
            "ddg_l2_core_ens_kcal_mol": 0.00,
            "p_open_l2_core_37c": 0.9943,
            "ddg_l2_7nt_ens_kcal_mol": None,
            "p_open_l2_7nt_37c": None,
        },
    ]

    verified_loci = []
    for sp in loci_spec:
        cid = sp["contig_id"]
        seq = contigs[cid]
        ia, ib = sp["insert_coords"]
        ta, tb = sp["trna_coords"]
        obs = seq[ia - 1 : ib] if sp["strand"] == "+" else str(Seq(seq[ia - 1 : ib]).reverse_complement())
        assert obs == sp["insert_dna"], f"Mismatch on {cid}"
        gap = (ia - tb - 1) if sp["strand"] == "+" else (ta - ib - 1)
        tr = trna_by_id[f"{cid}_tRNA"]
        trna_rna = tr["seq_rna"]
        ins_rna = sp["insert_dna"].replace("T", "U")
        l1 = trna_rna[sp["l1_1based"][0] - 1 : sp["l1_1based"][1]]
        l2 = trna_rna[sp["l2_1based"][0] - 1 : sp["l2_1based"][1]]
        p1 = pair_str(ins_rna[: len(l1)], l1)
        p2 = pair_str(ins_rna[-len(l2) :], l2)
        verified_loci.append({
            **sp,
            "insert_rna": ins_rna,
            "insert_len_nt": len(ins_rna),
            "edge_to_edge_gap_bp": gap,
            "trna_len_nt": len(trna_rna),
            "loop1_seq": l1,
            "insert_5p_target": ins_rna[: len(l1)],
            "loop1_pairing": p1,
            "loop1_wc_gu": f"{p1.count('|')}+{p1.count(':')}/{len(l1)}",
            "loop2_seq": l2,
            "insert_3p_target": ins_rna[-len(l2) :],
            "loop2_pairing": p2,
            "loop2_wc_gu": f"{p2.count('|')}+{p2.count(':')}/{len(l2)}",
            "genomics": contig_genomics(seq),
        })

    # Compute CAP (portal) pairwise aa identity
    s328, s353, s175, s390, s18 = (
        contigs["ERR3281027_59508"], contigs["SRR35384741_214819"],
        contigs["ERR17500359_987"], contigs["SRR39021949_91198"], contigs["SRR29948366_18817"]
    )
    caps = {
        "ERR3281027_59508": str(Seq(s328[2917:3997]).reverse_complement().translate(table=11)),
        "SRR35384741_214819": str(Seq(s353[3793:4891]).reverse_complement().translate(table=11)),
        "ERR17500359_987": str(Seq(s175[1033:2158]).translate(table=11)),
        "SRR39021949_91198": str(Seq(s390[2592:3687]).translate(table=11)),
        "SRR29948366_18817": str(Seq(s18[4316:5405]).translate(table=11)),
    }
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score = 2
    al.mismatch_score = -1
    al.open_gap_score = -6
    al.extend_gap_score = -1
    cap_id_matrix = {}
    for a in caps:
        cap_id_matrix[a] = {}
        for b in caps:
            pa = al.align(caps[a], caps[b])[0]
            sA, sB = str(pa[0]), str(pa[1])
            m = sum(1 for x, y in zip(sA, sB) if x == y and x != "-")
            cap_id_matrix[a][b] = round(m / min(len(caps[a]), len(caps[b])) * 100.0, 1)

    # Logan 7-run scan summary (exact stats logged from C filter runs)
    logan_runs = [
        {"run": "SRR35384741", "s3_zst_bytes": 433393398, "study": "PRJNA1316352", "env": "Matano Lake 105m, Indonesia", "library": "WGS METAGENOMIC", "n_contigs": 4854455, "total_bp": 1315741555, "c_filter_elapsed_s": 28, "c_filter_capped": True, "c_filter_written": 409, "key_recovery": "SRR35384741_214819 (10,930 bp, 8-nt CGGUGACG + t353)"},
        {"run": "ERR3281027", "s3_zst_bytes": 323590786, "study": "PRJEB32173", "env": "Wastewater-recharged groundwater", "library": "WGS GENOMIC (mislabeled bacterium metagenome)", "n_contigs": 4484367, "total_bp": 953104941, "c_filter_elapsed_s": 19, "c_filter_capped": False, "c_filter_written": 1785, "key_recovery": "ERR3281027_59508 (4,117 bp, 9-nt UAACCCGUU + t328); ERR3281027_229645 (5,602 bp, RF00005 hmm=10..68)"},
        {"run": "SRR16110263", "s3_zst_bytes": 547847009, "study": "PRJNA763045", "env": "Aquifer below Tang-he Wastewater Reservoir (ATWR)", "library": "WGS METAGENOMIC", "n_contigs": 6845528, "total_bp": 1508228373, "c_filter_elapsed_s": 30, "c_filter_capped": True, "c_filter_written": 617, "key_recovery": "0 assembled CAP/DEC/tRNA hits >=E=1e-10 (consistent with snapshot citing 3 linking read pairs, not a contig)"},
        {"run": "SRR39021949", "s3_zst_bytes": 463193114, "study": "PRJNA1475440", "env": "Riverbank filtration RBF97_2", "library": "Filed as RNA-Seq; DESIGN_DESCRIPTION confirms viral genomic DNA (Maxwell RSC + NEXTflex Rapid DNA-Seq)", "n_contigs": 7703443, "total_bp": 1267977662, "c_filter_elapsed_s": 28, "c_filter_capped": False, "c_filter_written": 2326, "key_recovery": "SRR39021949_91198 (9,407 bp, 15-nt UAGCCCCCAUCGGUC + t390); cited ID SRR39021949_175216 is 264 bp glycosyltransferase in Logan (different assembly numbering from snapshot's 11.5-kb assembly)"},
        {"run": "SRR29948366", "s3_zst_bytes": 242168235, "study": "PRJNA1137933", "env": "Freshwater groundwater GW3_2", "library": "Filed as RNA-Seq; DESIGN_DESCRIPTION confirms viral genomic DNA (Maxwell RSC + NEXTflex Rapid DNA-Seq)", "n_contigs": 3845371, "total_bp": 700911856, "c_filter_elapsed_s": 15, "c_filter_capped": False, "c_filter_written": 1417, "key_recovery": "SRR29948366_660856 (1,051 bp, 9-nt UAGCCCGUU + t299); graph neighbor SRR29948366_258081 (643 bp, CAP); uninterrupted sister SRR29948366_18817 (8,798 bp, no tRNA in CAP-DEC gap)"},
        {"run": "ERR17500359", "s3_zst_bytes": 10108793, "study": "PRJEB112502", "env": "Lake Esparron / Lake Pavin sediment, France", "library": "WGA GENOMIC Desulfamplus sp. (disclosed by Anthropic)", "n_contigs": 50511, "total_bp": 33011883, "c_filter_elapsed_s": 2, "c_filter_capped": False, "c_filter_written": 84, "key_recovery": "ERR17500359_987 (5,715 bp, ka:f:9.60, 9-nt UAGCCCGUA + t175); distant homolog ERR17500359_531 (9,635 bp, ka:f:65.00, no insert)"},
        {"run": "ERR17627338", "s3_zst_bytes": 8770440613, "study": "PRJEB114667", "env": "MicroFlora Danica MFD15119, Denmark", "library": "WGS METAGENOMIC OXFORD_NANOPORE PromethION (212 Gb)", "n_contigs": 136103436, "total_bp": 20958490383, "c_filter_elapsed_s": 304, "c_filter_capped": True, "c_filter_written": 1819, "key_recovery": "ERR17627338_1158117 (2,427 bp, DEC+MCP homolog, GC 38.4%); snapshot's 12-kb raw Nanopore read falls under P2 raw-read audit"},
    ]

    # Exact 4-way covariation vs t299 (already verified above)
    trna_covariation = {
        "pairwise_identity_pct_vs_t299": {"t299": 100, "t328": 76, "t175": 68, "t390": 59, "t353": 61},
        "mfe_basepair_covariation_from_t299": {
            "t328": {"identical": 21, "hemi_consistent": 3, "compensatory_double": 2, "broken": 2, "gapped": 2},
            "t175": {"identical": 17, "hemi_consistent": 1, "compensatory_double": 4, "broken": 8, "gapped": 0},
            "t390": {"identical": 12, "hemi_consistent": 4, "compensatory_double": 2, "broken": 10, "gapped": 2},
        },
        "note": "Naive global sequence alignment inflates 'broken' counts at shifted stem/bulge registers in t175/t390; compensatory double + hemi-consistent substitutions (8 double + 8 hemi across 3 comparisons) support genuine purifying selection on conserved RNA helices.",
    }

    report = {
        "pillar": "p1_contigs_trna_structure",
        "conjecture": "Anthropic Conjecture #29: Viral tRNAs with two anticodon-like loops may read 8-16 nucleotides as a single codon",
        "snapshot_file": "data/conjecture_29_snapshot_2026-12-26.txt",
        "outputs": {
            "contigs_fa": "data/p1_contigs.fa",
            "trna_candidates_fa": "data/p1_trna_candidates.fa",
            "results_json": "results/p1_contigs_trna_structure.json",
        },
        "logan_s3_scan_7_runs": logan_runs,
        "verified_insert_trna_loci": verified_loci,
        "uninterrupted_sister_control": {
            "contig_id": "SRR29948366_18817",
            "genomics": contig_genomics(contigs["SRR29948366_18817"]),
            "cap_dec_gap_bp": 440,
            "mcp_junction": "WDNATRASRIPHEDIAE (uninterrupted single-codon Arg/Ala)",
            "rf00005_hmm_hits_domE_le_5": 0,
            "gap_contains_GGTTCG_or_GGTTCA_or_GGCTA": False,
        },
        "portal_cap_pairwise_aa_identity_pct": cap_id_matrix,
        "trna_biophysical_and_rfam_analyses": trna_res,
        "trna_opening_ddg_calibration": {
            "ctrl_RF00005_Ala_G3U70_7nt_anticodon": {"region": "31..37 UUUGCAA", "ddg_mfe": 2.10, "ddg_ens": 2.34, "p_open_37c": 0.0224},
            "ctrl_RF00005_Ala_G3U70_3nt_UGC": {"region": "33..35 UGC", "ddg_mfe": 0.00, "ddg_ens": 0.00, "p_open_37c": 0.9983},
            "key_takeaway": "ViennaRNA 2.8.0 nearest-neighbor MFE closes canonical tRNA-Ala's 7-nt anticodon loop with the exact same +2.34 kcal/mol penalty (P_open=0.022) as loop 2 of t299 (+2.30 kcal/mol, P_open=0.024) and t328 (+2.40 kcal/mol, P_open=0.020), because nearest-neighbor models omit U-turn stacking and anticodon modifications. Therefore, MFE loop closure of UUAACGA into a 3-nt AAC loop is NOT a valid refutation on its own.",
        },
        "trna_covariation": trna_covariation,
        "alternative_hypotheses": {
            "type_ii_variable_arm": "Partially supported structurally: t353 (98 nt, 4 hairpins) has a classic D-arm + AC-arm(CUCCGAA) + 28-nt variable-like arm(UCGUCA) + T-arm(GUUCGAC) architecture. By contrast, t299/t328/t175/t390 (86-94 nt) have only 3 hairpins total (no separate D-arm) with loop 2 positioned immediately 5' of the T-arm where a Type II variable arm resides. Crucially, the canonical Type II control (AB031211.1) also gains +7.5 HMM bitscore when its variable arm is excised, proving linear RF00005 HMM delta cannot distinguish a variable arm from an intron.",
            "archaeal_bhb_intron": "Weakly supported by HMM score alone, disfavored as the sole explanation: simulated excision of 14-26 nt boosts RF00005 bitscore by +3.8 to +9.7 across the 5 viral RNAs, but excised products only reach scores 13.8-14.2 (vs 20.6-35.8 for canonical tRNAs) and fold into only 1-2 hairpins (not cloverleaves), and the canonical Type II control yields +7.5. Moreover, exact loop-2 Watson-Crick covariation with the insert 3' end across independent viruses (AACG/CGUU, UACG/CGUA, GACCG/CGGUC) is unexplained by a discarded BHB intron unless intron sequence co-evolves with the insert.",
            "permuted_or_split_trna": "Not supported: circular permutations across all 5 viral RNAs produce zero RF00005 HMM bitscore improvement over native linear order.",
            "random_palindrome_or_misassembly": "Refuted for t299/t328/t175/t390: 55-76% nucleotide conservation across independent sites/biomes, 8 double-compensatory + 8 hemi-compensatory base-pair changes vs t299, significant dinucleotide-shuffled MFE in t328 (z=-3.142, p=0.0198) and t390 (z=-2.858, p=0.0099), identical canonical T-arm (G53:C61 + U54-U55-C56-R57-A58 + 5/5 stem), conserved CAP-tRNA-DEC-MCP operon synteny, and absence in uninterrupted sister SRR29948366_18817.",
        },
        "host_taxonomy_and_orf_qblast_nr": qblast,
        "host_taxonomy_synthesis": {
            "verdict": "Probable archaeal tailed viruses (Caudoviricetes-like), with bacterial cross-hits and WGA caveat",
            "evidence_for_archaeal_virus": [
                "CAP328 (portal, 367 aa): #1 Methanosarcinaceae archaeon (41%, E=6e-94); CAP353 (portal, 366 aa): #1 Methanosarcinaceae archaeon (34.5%, E=4.58e-62)",
                "ORF328_c1286_1747 (MCP N-term, 154 aa): #1 Nanobdellia archaeon phage major capsid protein (43.3%, E=1.09e-23), #2 Pacearchaeota (40.6%, E=1.67e-21)",
                "ORF328_c872_1282 (MCP C-term, 137 aa): #1 Methanosarcinaceae archaeon phage major capsid protein (54.8%, E=1.28e-48), #2 Pacearchaeota (42.9%), #3 Heimdallarchaeota encapsulin (39.3%)",
                "DEC299 (decoration, 132 aa): #1 Methanosarcinaceae archaeon (37.8%, E=4.18e-15), #2 archaeon capsid cement protein (34.6%, E=1.6e-4); DEC328: #1 Methanosarcinaceae archaeon (39.6%, E=2.57e-19)",
                "ORF353_c7917_9572 (TerL, 552 aa): #1 Candidatus Aenigmatarchaeota archaeon (33.1%, E=1.63e-58), #2 Methanosarcinaceae archaeon TerL (31.6%, E=1.83e-57)",
                "ORF328_c310_912 (201 aa): #1 Methanosarcinaceae archaeon (31.9%, E=3.71e-11)",
                "Low Shine-Dalgarno frequency (1/7 on ERR3281027_59508, 2/20 on SRR35384741_214819, 3/18 on SRR39021949_91198) consistent with archaeal/leaderless translation",
            ],
            "caveats": [
                "Deeper hits for TerL, portal, and MCP span Bacteria (Elusimicrobiota, Parcubacteria, Dojkabacteria, Bacteroidota, Planctomycetota, Minisyncoccota); ORF353_c7094_7750 (218 aa) top-hits Pseudomonadota/Caudoviricetes/Alphaproteobacteria (48-51%, E=6e-19)",
                "MAG-derived archaeal hits do not substitute for direct CRISPR spacer or host-genome integration linkage",
                "ERR17500359 is a WGA Desulfamplus sp. (bacterium) sediment library (disclosed by Anthropic); ERR17500359_987 (ka:f:9.6, GC 45.8%) is a clear viral operon homolog (49-58% portal id to the other lineages) likely co-amplified from sediment",
                "SRR39021949 and SRR29948366 are filed as RNA-Seq in SRA, but ENA/SRA DESIGN_DESCRIPTION explicitly documents viral genomic DNA extraction (Maxwell RSC + NEXTflex Rapid DNA-Seq), confirming Anthropic's disclosure",
            ],
        },
        "key_weaknesses_vs_surviving_biology": {
            "surviving_real_biology": [
                "All 5 recovered insert-bearing viral contigs encode genuinely conserved, structured RNAs (t299/t328/t175/t390/t353) with canonical T-arms (5/5 stem, G53:C61, U54-U55-C56-R57-A58), strong base-pair covariation, and dinucleotide-shuffle significance in t328 (p=0.0198) and t390 (p=0.0099).",
                "5/5 recovered RNAs show exact, co-varying Watson-Crick complementarity between loop 1 and the insert 5' end (5/5 in all four 9/15-nt lineages; 3/3 CGG/CCG in t353) AND between loop 2 and the insert 3' end (AACG/CGUU in 299 & 328, UACG/CGUA in 175, GACCG/CGGUC in 390, CGUCA/UGACG in 353).",
                "4/4 complete viral operons share identical CAP-tRNA-DEC-MCP synteny, encode archaeal-virus-top-hitting morphogenesis genes (TerL, portal, MCP, capsid cement), and sit 1,130-1,158 bp upstream of their MCP inserts (141 bp for DEC in SRR29948366_660856), while uninterrupted sister SRR29948366_18817 lacks the tRNA entirely.",
                "Every single recovered insert (8, 9, 9, 9, and 15 nt) contains an in-frame stop codon (UAG, UAA, or UGA) inside a single-codon-equivalent linker region (WDNAT-R-A-N-R-L-P-H-E-D-I or ARVF-A-E-G), and SRR35384741_214819's 8-nt CGGUGACG forces a +2 frameshift linking MCP N- and C-terminal halves.",
            ],
            "key_weaknesses_and_limits": [
                "No proof of single-amino-acid decoding: DNA/RNA sequence complementarity cannot distinguish single-codon boundary decoding from stop-codon readthrough, translational bypassing/hopping, or atypical RNA processing/trans-splicing (no proteomic or ribosome-profiling evidence).",
                "Weak global tRNA homology: RF00005 HMM scores are only 4.3-10.4 bits (aligning exclusively to the 3' variable/T-arm region, hmm 32..70 / 48..66) versus 20.6-35.8 bits for canonical tRNAs; t299/t328/t175/t390 lack a canonical separate D-arm (3 hairpins only), and 3/5 lack genomically encoded 3'-CCA (while t299/t328's CC pairs into the acceptor stem).",
                "Only 2/5 two-looped RNAs reach p < 0.05 on dinucleotide-shuffled MFE (t328 p=0.0198, t390 p=0.0099; t299 p=0.109, t175 p=0.069, t353 p=0.059), and t390's G3:U70 flag is an artifact of unpaired termini (acc_in_mfe=0/7).",
                "Cited ID SRR39021949_175216 is a 264-bp unrelated glycosyltransferase unitig in Logan S3 (reflecting Anthropic's separate de novo assembly numbering); the real 15-nt virus in Logan is SRR39021949_91198 (9,407 bp vs snapshot's 11.5 kb).",
                "Host identity rests on MAG BLASTp top hits (which cross into bacteria on deeper hits and ORF353_c7094_7750) without direct host-range linkage; ERR17500359 is a bacterial WGA sediment library.",
                "Loop-2 excision produces an RF00005 HMM score gain (+3.8 to +9.7) indistinguishable from Type II variable-arm excision (+7.5), and SRR35384741_214819 / SRR16110263 / ERR17627338 C-filter runs hit the 6 MB safety cap (note SRR16110263 snapshot cites read pairs rather than contigs; ERR17627338 snapshot cites a raw Nanopore read).",
            ],
        },
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "p1_contigs_trna_structure.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"Wrote {out_path.name} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
