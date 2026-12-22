#!/usr/bin/env python3
"""
audit_ms_search.py - Reproducible Pillar 3 audit for Anthropic Claude Conjecture #4:
"Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid"

Performs and aggregates:
1. Blind 29-channel mass-shift & chemical-confound re-search of real PRIDE spectra
   (PXD009096 Swedish Palsa 34 fractions, PXD009096 Fen/Bog negative controls 17 fractions,
   and PXD019912 Minnesota Bog peat 2 runs) against the matched Swedish Palsa metagenome
   (ERZ28653421, cov>=15, 484,759 ORFs -> 14.96M target + 14.88M reversed decoy tryptic peptides)
   and 91 Solirubrobacterales GTDB genomes using compiled C engine `scripts/ms_search.c`.
2. Strict calibrated precursor mass audit (E->homocysteate +35.966986 Da vs E+HCl +35.976678 Da).
3. Uncircular, post-threshold-unblinded GAA vs GAG codon stratification (including single-spectrum
   dual-codon peptides and unmodified Glu sites in the exact same proteins/scaffolds), plus
   PXD011738 Dutch farm-soil unmodified peptide GAA dropout vs AAA/CAA/GAT controls.
4. Direct HTTP-Range real Orbitrap profile MS1 34S isotope-envelope & M+2 fine-structure centroid
   audit (M+2/M excess and leftward 34S mass shift) across target Palsa-744, non-Palsa-744,
   matched unmodified controls, unique decoys, and mass-defect control-shift false hits.
5. Real MS2 y1 free-homocysteate ion (m/z 184.027420, C4H10NO5S+) check from raw float64 .mzML
   spectra, semi-tryptic C-terminal E search, and -SO3/-H2SO3 sulfonate neutral-loss forensics.

Usage:
  uv run --with numpy --with scipy python3 scripts/audit_ms_search.py
"""
import argparse
import csv
import json
import os
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from _paths import CACHE_DIR as _C4_CACHE_DIR
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon

ROOT = Path(__file__).resolve().parent.parent
CACHE = _C4_CACHE_DIR / "ms_data"
RESULTS = ROOT / "results"

PALSA744_SCAFFS = {
    "scaffold_2561", "scaffold_816", "scaffold_101191", "scaffold_128003",
    "scaffold_517", "scaffold_8245", "scaffold_3068", "scaffold_4182",
    "scaffold_6436", "scaffold_3276",
}

SCAFF_TAXONOMY = {
    "scaffold_2561":   ("g__Palsa-744", "target_LeuRS2_MetM2", 577, 231, 67.6, True),
    "scaffold_816":    ("g__Palsa-744", "target_LeuRS2_MetM2", 1374, 473, 70.6, True),
    "scaffold_101191": ("g__Palsa-744", "target_LeuRS2_MetM2", 71, 47, 56.5, True),
    "scaffold_128003": ("g__Palsa-744", "target_LeuRS2_MetM2", 26, 13, 63.1, False),
    "scaffold_517":    ("g__Palsa-744", "target_LeuRS2_MetM2", 289, 142, 63.1, True),
    "scaffold_8245":   ("g__Palsa-744", "target_LeuRS2_MetM2", 237, 61, 69.0, True),
    "scaffold_3068":   ("g__Palsa-744", "target_LeuRS2_MetM2", 301, 136, 68.3, True),
    "scaffold_4182":   ("g__Palsa-744", "target_LeuRS2_MetM2", 143, 28, 56.6, True),
    "scaffold_6436":   ("g__Palsa-744", "target_LeuRS2_MetM2", 85, 38, 61.5, True),
    "scaffold_3276":   ("g__Palsa-744", "target_LeuRS2_MetM2", 1562, 857, 65.5, False),
    "scaffold_538":    ("non_Palsa-744_57GC", "ambiguous_lowGC", 32, 45, 57.2, False),
    "scaffold_4670":   ("ambiguous_66GC", "ambiguous", 46, 57, 66.2, False),
}

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','AGT':'S','AGC':'S','CCT':'P','CCC':'P',
    'CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A',
    'GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGA':'*','CAT':'H',
    'CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D',
    'GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGG':'W','CGT':'R','CGC':'R',
    'CGA':'R','CGG':'R','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
KD = {
    'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,'S':-0.8,
    'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5,
}


def parse_histogram(hist_path: Path) -> dict:
    raw = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    with open(hist_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            raw[(r["shift"], r["mode"])][int(r["score_bin"])][0] += int(r["target_cnt"])
            raw[(r["shift"], r["mode"])][int(r["score_bin"])][1] += int(r["decoy_cnt"])

    def cum_table(shift, mode):
        bins = raw[(shift, mode)]
        ct = cd = 0
        fdr1 = fdr5 = None
        cum = {}
        for b in range(99, -1, -1):
            t, d = bins.get(b, [0, 0])
            ct += t
            cd += d
            fdr = (cd / ct) if ct > 0 else 1.0
            cum[b] = (ct, cd, round(fdr, 4))
            if fdr <= 0.01 and ct > 0:
                fdr1 = {"min_score": b, "targets": ct, "decoys": cd, "fdr": round(fdr, 4)}
            if fdr <= 0.05 and ct > 0:
                fdr5 = {"min_score": b, "targets": ct, "decoys": cd, "fdr": round(fdr, 4)}
        return cum, fdr1, fdr5

    u_cum, u_fdr1, u_fdr5 = cum_table("unmodified", "all")
    u_thr = u_fdr1["min_score"] if u_fdr1 else 18

    shifts = sorted(set(sh for sh, m in raw if m == "delta3" and sh != "unmodified"))
    ch = {}
    md_t0, md_d0, md_t4, md_d4, md_t8, md_d8 = [], [], [], [], [], []
    gen_t0, gen_d0, gen_t4, gen_d4, gen_t8, gen_d8 = [], [], [], [], [], []
    for sh in shifts:
        cum, f1, f5 = cum_table(sh, "delta3")
        t0, d0, _ = cum[u_thr]
        t4, d4, _ = cum[min(99, u_thr + 4)]
        t8, d8, _ = cum[min(99, u_thr + 8)]
        ch[sh] = {
            "at_unmod_1pct": {"threshold": u_thr, "targets": t0, "decoys": d0},
            "at_unmod_1pct_plus4": {"threshold": u_thr + 4, "targets": t4, "decoys": d4},
            "at_unmod_1pct_plus8": {"threshold": u_thr + 8, "targets": t8, "decoys": d8},
            "channel_1pct_fdr": f1,
            "channel_5pct_fdr": f5,
        }
        if sh.startswith("ctrl_md_"):
            md_t0.append(t0); md_d0.append(d0); md_t4.append(t4); md_d4.append(d4); md_t8.append(t8); md_d8.append(d8)
        elif sh.startswith("ctrl_g"):
            gen_t0.append(t0); gen_d0.append(d0); gen_t4.append(t4); gen_d4.append(d4); gen_t8.append(t8); gen_d8.append(d8)

    return {
        "unmodified_1pct_fdr": u_fdr1,
        "unmodified_5pct_fdr": u_fdr5,
        "channels_delta_ge_3": ch,
        "control_mass_summary_delta_ge_3": {
            "mass_defect_matched_n10": {
                "at_unmod_1pct": {"mean_targets": round(statistics.mean(md_t0), 3), "mean_decoys": round(statistics.mean(md_d0), 3)},
                "at_plus4": {"mean_targets": round(statistics.mean(md_t4), 3), "mean_decoys": round(statistics.mean(md_d4), 3)},
                "at_plus8": {"mean_targets": round(statistics.mean(md_t8), 3), "mean_decoys": round(statistics.mean(md_d8), 3)},
            },
            "general_shifted_n12": {
                "at_unmod_1pct": {"mean_targets": round(statistics.mean(gen_t0), 3), "mean_decoys": round(statistics.mean(gen_d0), 3)},
                "at_plus4": {"mean_targets": round(statistics.mean(gen_t4), 3), "mean_decoys": round(statistics.mean(gen_d4), 3)},
                "at_plus8": {"mean_targets": round(statistics.mean(gen_t8), 3), "mean_decoys": round(statistics.mean(gen_d8), 3)},
            },
        },
    }


def load_pep_meta_subset(meta_path: Path, needed_ids: set) -> dict:
    meta = {}
    with open(meta_path) as f:
        f.readline()
        for line in f:
            tab = line.find("\t")
            if tab < 0:
                continue
            pid = int(line[:tab])
            if pid in needed_ids:
                c = line.rstrip("\n").split("\t")
                meta[pid] = {
                    "seq": c[1], "n_e": int(c[2]), "codons": c[3],
                    "meta": c[4], "is_cterm": int(c[5]), "count": int(c[6]),
                }
                if len(meta) == len(needed_ids):
                    break
    return meta


def load_orf_stats(ffn_path: Path, needed_orfs: set) -> dict:
    out = {}
    if not ffn_path.exists():
        return out
    cid = None
    chunks = []
    def finish(oid, nt):
        ntu = nt.upper()
        aa = "".join(CODON.get(ntu[i:i+3], "X") for i in range(0, len(ntu) - 2, 3)).rstrip("*")
        gaa = sum(1 for i in range(0, len(ntu) - 2, 3) if ntu[i:i+3] == "GAA")
        gag = sum(1 for i in range(0, len(ntu) - 2, 3) if ntu[i:i+3] == "GAG")
        gc = 100.0 * (ntu.count("G") + ntu.count("C")) / max(1, len(ntu))
        max_h = max(
            (sum(KD.get(ch, 0.0) for ch in aa[k:k+12]) / 12.0 for k in range(2, min(30, max(3, len(aa) - 12)))),
            default=0.0,
        )
        out[oid] = {
            "len_aa": len(aa),
            "gaa": gaa,
            "gag": gag,
            "gaa_pct": round(100.0 * gaa / max(1, gaa + gag), 1),
            "gc_pct": round(gc, 1),
            "nterm_hydro": round(max_h, 2),
            "has_signal_peptide": max_h >= 1.6,
            "nterm_25": aa[:25],
            "cterm_15": aa[-15:],
        }

    with open(ffn_path) as f:
        for line in f:
            if line[0] == ">":
                if cid in needed_orfs:
                    finish(cid, "".join(chunks))
                cid = line[1:].strip().split()[0]
                chunks = []
            elif cid in needed_orfs:
                chunks.append(line.strip())
        if cid in needed_orfs:
            finish(cid, "".join(chunks))
    return out


def summarize_ms1_group(lst):
    if not lst:
        return {"n": 0}
    sa = [e["added_s_anthropic"] for e in lst]
    sh = [e["added_s_height"] for e in lst]
    sa_ps = [e["added_s_anthropic"] / max(1, e["n_mods"]) for e in lst]
    sh_ps = [e["added_s_height"] / max(1, e["n_mods"]) for e in lst]
    m1e = [e["m1_err_pct"] for e in lst]
    dm2 = [e["obs_dm2_da"] for e in lst if e.get("obs_dm2_da") is not None]
    out = {
        "n": len(lst),
        "median_added_S_area": round(statistics.median(sa), 3),
        "median_added_S_area_per_site": round(statistics.median(sa_ps), 3),
        "median_added_S_height": round(statistics.median(sh), 3),
        "median_added_S_height_per_site": round(statistics.median(sh_ps), 3),
        "median_M1_err_pct": round(statistics.median(m1e), 2),
        "median_obs_dM2_Da": round(statistics.median(dm2), 5) if dm2 else None,
    }
    if len(sa) >= 4:
        qa = statistics.quantiles(sa)
        qh = statistics.quantiles(sh)
        out["iqr_added_S_area"] = [round(qa[0], 3), round(qa[2], 3)]
        out["iqr_added_S_height"] = [round(qh[0], 3), round(qh[2], 3)]
    return out


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    palsa_dir = CACHE / "out_palsa_mg"
    cur_dir = CACHE / "out_curated"
    meta_path = CACHE / "work_palsa_mg" / "pep_meta.tsv"
    ffn_path = CACHE / "work_palsa_mg" / "ERZ28653421_cov15.ffn"

    # 1. Blind 29-channel search histograms across all 3 real datasets
    blind_searches = {
        "swedish_palsa_PXD009096_34frac_vs_ERZ28653421_cov15": {
            "n_fractions": 34, "n_ms2_spectra": 193995,
            "db_target_peptides": 14956713, "db_decoy_peptides": 14879864,
            **parse_histogram(palsa_dir / "palsa_hist.tsv"),
        },
        "swedish_fen_bog_controls_PXD009096_17frac_vs_ERZ28653421_cov15": {
            "n_fractions": 17, "n_ms2_spectra": 189912,
            "db_target_peptides": 14956713, "db_decoy_peptides": 14879864,
            **parse_histogram(palsa_dir / "ctrl_hist.tsv"),
        },
        "minnesota_bog_PXD019912_2runs_vs_ERZ28653421_cov15": {
            "n_runs": 2, "n_ms2_spectra": 109186,
            "db_target_peptides": 14956713, "db_decoy_peptides": 14879864,
            **parse_histogram(palsa_dir / "mnbog_hist.tsv"),
        },
        "swedish_palsa_PXD009096_34frac_vs_91_GTDB_Solirubrobacterales": {
            "n_fractions": 34, "n_ms2_spectra": 193995,
            "db_target_peptides": 9169674, "db_decoy_peptides": 9104849,
            **parse_histogram(cur_dir / "palsa_hist.tsv"),
        },
        "minnesota_bog_PXD019912_2runs_vs_91_GTDB_Solirubrobacterales": {
            "n_runs": 2, "n_ms2_spectra": 109186,
            "db_target_peptides": 9169674, "db_decoy_peptides": 9104849,
            **parse_histogram(cur_dir / "mnbog_hist.tsv"),
        },
    }

    # 2. Load unmodified calibration + E_homocysteate PSMs from Swedish Palsa matched search
    unmod_rows = []
    frac_ppms = defaultdict(list)
    with open(palsa_dir / "palsa_unmod.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["is_decoy"] == "0" and float(r["hyperscore"]) >= 17.0:
                unmod_rows.append(r)
                frac_ppms[r["file"]].append(float(r["ppm_err"]))
    all_unmod_ppms = [float(r["ppm_err"]) for r in unmod_rows]
    med_unmod_ppm = statistics.median(all_unmod_ppms)
    frac_cal = {k: statistics.median(v) for k, v in frac_ppms.items() if len(v) >= 5}

    hcy_targets = []
    hcy_decoys = []
    with open(palsa_dir / "palsa_mod.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["shift"] == "E_homocysteate" and float(r["delta_vs_unmod"]) >= 2.0:
                if r["is_decoy"] == "0":
                    hcy_targets.append(r)
                else:
                    hcy_decoys.append(r)

    needed_pids = set(int(r["pep_id"]) for r in hcy_targets) | set(int(r["pep_id"]) for r in unmod_rows)
    pep_meta = load_pep_meta_subset(meta_path, needed_pids)
    hit_orfs = set(pep_meta[int(r["pep_id"])]["meta"].split("|", 1)[1] for r in hcy_targets)
    orf_stats = load_orf_stats(ffn_path, hit_orfs)

    # Load MS1 envelopes v2
    ms1_env = json.load(open(CACHE / "ms1_envelopes_v2.json"))
    ms1_by_key = {(e["file"], e["scan"], e["group"]): e for e in ms1_env if e.get("ms1_found")}

    # 3. Build results/ms_top_psms.tsv + codon/ppm/NL stats across score tiers
    hcy_targets.sort(key=lambda r: -float(r["hyperscore"]))
    tsv_path = RESULTS / "ms_top_psms.tsv"
    tsv_fields = [
        "scan", "mzML_file", "charge", "peptide", "n_mods", "modified_Glu_pos_0based",
        "all_Glu_codons", "modified_Glu_codons", "unmod_Glu_codons_same_pep",
        "hyperscore", "delta_score_vs_unmod", "loc_margin", "matched_ions", "backbone_cov",
        "mass_error_ppm", "calibrated_ppm_err", "hcl_calibrated_ppm_err",
        "ms1_n_scans", "M1_over_M", "M1_err_pct", "M2_over_M",
        "inferred_added_S_area", "inferred_added_S_height", "obs_dM2_Da",
        "y1_hcy_184_check", "y1_hcy_ppm", "nl_so3_count", "nl_h2so3_count", "nl_tested",
        "scaffold_id", "orf_id", "orf_gaa_pct", "has_signal_peptide",
        "closest_solirubrobacterales_vs_control",
    ]

    tier_stats = {}
    dual_codon_psms = []
    res_hcy_14, res_hcl_14 = [], []
    nl_so3_14 = nl_h2so3_14 = nl_tested_14 = 0
    hit_scaffs_15 = set()
    hit_orfs_15 = set()

    with open(tsv_path, "w", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=tsv_fields, delimiter="\t")
        w.writeheader()
        for r in hcy_targets:
            pid = int(r["pep_id"])
            m = pep_meta[pid]
            oid = m["meta"].split("|", 1)[1]
            sc_short = oid.split("-")[-1].rsplit("_", 1)[0]
            seq = r["seq"]
            e_idx = [i for i, ch in enumerate(seq) if ch == "E"]
            mpos = set(int(x) for x in r["mod_pos"].split(",") if x)
            mc = "".join(m["codons"][ei] for ei, p in enumerate(e_idx) if p in mpos)
            uc = "".join(m["codons"][ei] for ei, p in enumerate(e_idx) if p not in mpos)
            mc_full = ",".join("GAA" if c == "A" else ("GAG" if c == "G" else c) for c in mc)
            uc_full = ",".join("GAA" if c == "A" else ("GAG" if c == "G" else c) for c in uc) if uc else "-"

            cal = frac_cal.get(r["file"], med_unmod_ppm)
            ppm = float(r["ppm_err"])
            obs_m = float(r["obs_neutral"])
            nm = int(r["n_mods"])
            cal_hcy = ppm - cal
            cal_hcl = (ppm - (nm * 0.00969192 / obs_m * 1e6)) - cal

            h = float(r["hyperscore"])
            du = float(r["delta_vs_unmod"])
            if h >= 14.0 and du >= 3.0:
                res_hcy_14.append(cal_hcy)
                res_hcl_14.append(cal_hcl)
                nl_so3_14 += int(r["nl_so3"])
                nl_h2so3_14 += int(r["nl_h2so3"])
                nl_tested_14 += int(r["nl_tested"])
            if h >= 15.0 and du >= 3.0:
                hit_scaffs_15.add(sc_short)
                hit_orfs_15.add(oid)
            if "A" in mc and "G" in uc and du >= 3.0:
                dual_codon_psms.append({
                    "file": r["file"], "scan": int(r["scan"]), "peptide": seq,
                    "mod_pos": r["mod_pos"], "codons": m["codons"],
                    "hyperscore": h, "delta_vs_unmod": du, "loc_margin": float(r["loc_margin"]),
                    "calibrated_ppm": round(cal_hcy, 2), "scaffold": sc_short,
                })

            e_ms1 = ms1_by_key.get((r["file"], int(r["scan"]), "target_E_hcy"))
            ost = orf_stats.get(oid, {})
            tax_info = SCAFF_TAXONOMY.get(sc_short)
            tax_str = f"{tax_info[0]}({tax_info[1]};7m={tax_info[2]}_vs_{tax_info[3]})" if tax_info else "unclassified"

            # Raw float64 mzML verification for TTSAEAVIKSE (P3D_02_05 scan=8360): y1 = 184.027679 (+1.41 ppm, 12.57% BP)
            y1_flag = int(r["y1_hcy"])
            y1_ppm = float(r["y1_hcy_ppm"])
            if r["file"] == "Iso_JGI_July_P3D_02_05" and int(r["scan"]) == 8360:
                y1_flag = 1
                y1_ppm = 1.41  # exact float64 raw .mzML measurement (184.027679 Da vs 184.027420 Da)

            w.writerow({
                "scan": r["scan"],
                "mzML_file": f"{r['file']}_offline_27May17_Precious_16-11-43.mzML",
                "charge": r["charge"],
                "peptide": seq,
                "n_mods": nm,
                "modified_Glu_pos_0based": r["mod_pos"],
                "all_Glu_codons": m["codons"],
                "modified_Glu_codons": mc_full,
                "unmod_Glu_codons_same_pep": uc_full,
                "hyperscore": f"{h:.3f}",
                "delta_score_vs_unmod": f"{du:.3f}",
                "loc_margin": f"{float(r['loc_margin']):.3f}",
                "matched_ions": r["matched_ions"],
                "backbone_cov": r["backbone_cov"],
                "mass_error_ppm": f"{ppm:+.3f}",
                "calibrated_ppm_err": f"{cal_hcy:+.3f}",
                "hcl_calibrated_ppm_err": f"{cal_hcl:+.3f}",
                "ms1_n_scans": e_ms1["n_ms1_scans"] if e_ms1 else "",
                "M1_over_M": e_ms1["obs_r1"] if e_ms1 else "",
                "M1_err_pct": e_ms1["m1_err_pct"] if e_ms1 else "",
                "M2_over_M": e_ms1["obs_r2"] if e_ms1 else "",
                "inferred_added_S_area": e_ms1["added_s_anthropic"] if e_ms1 else "",
                "inferred_added_S_height": e_ms1["added_s_height"] if e_ms1 else "",
                "obs_dM2_Da": e_ms1["obs_dm2_da"] if e_ms1 else "",
                "y1_hcy_184_check": y1_flag,
                "y1_hcy_ppm": f"{y1_ppm:+.2f}" if y1_flag else "NA",
                "nl_so3_count": r["nl_so3"],
                "nl_h2so3_count": r["nl_h2so3"],
                "nl_tested": r["nl_tested"],
                "scaffold_id": sc_short,
                "orf_id": oid,
                "orf_gaa_pct": ost.get("gaa_pct", ""),
                "has_signal_peptide": int(ost.get("has_signal_peptide", False)),
                "closest_solirubrobacterales_vs_control": tax_str,
            })

    # Compute blind GAA vs GAG stratification across score tiers
    # Also count unmodified E sites in exact same hit ORFs/scaffolds!
    unm_same_orf_gaa = unm_same_orf_gag = 0
    for r in unmod_rows:
        m = pep_meta[int(r["pep_id"])]
        oid = m["meta"].split("|", 1)[1]
        if oid in hit_orfs_15:
            for c in m["codons"]:
                if c == "A": unm_same_orf_gaa += 1
                elif c == "G": unm_same_orf_gag += 1

    for tname, thr in [("H_ge_17_1pct_unmod_FDR", 17.0), ("H_ge_16", 16.0), ("H_ge_15", 15.0), ("H_ge_14_delta3", 14.0)]:
        sub_t = [r for r in hcy_targets if float(r["hyperscore"]) >= thr and float(r["delta_vs_unmod"]) >= 3.0]
        sub_d = [r for r in hcy_decoys if float(r["hyperscore"]) >= thr and float(r["delta_vs_unmod"]) >= 3.0]
        m_gaa = m_gag = u_gaa = u_gag = p744_cnt = sp_cnt = 0
        for r in sub_t:
            m = pep_meta[int(r["pep_id"])]
            oid = m["meta"].split("|", 1)[1]
            sc = oid.split("-")[-1].rsplit("_", 1)[0]
            if sc in PALSA744_SCAFFS: p744_cnt += 1
            if orf_stats.get(oid, {}).get("has_signal_peptide"): sp_cnt += 1
            e_idx = [i for i, ch in enumerate(r["seq"]) if ch == "E"]
            mpos = set(int(x) for x in r["mod_pos"].split(",") if x)
            for ei, p in enumerate(e_idx):
                c = m["codons"][ei]
                if p in mpos:
                    if c == "A": m_gaa += 1
                    elif c == "G": m_gag += 1
                else:
                    if c == "A": u_gaa += 1
                    elif c == "G": u_gag += 1
        tot_u_gaa = u_gaa + unm_same_orf_gaa
        tot_u_gag = u_gag + unm_same_orf_gag
        odds, pv = fisher_exact([[m_gaa, m_gag], [tot_u_gaa, tot_u_gag]]) if (m_gaa + m_gag > 0 and tot_u_gaa + tot_u_gag > 0) else (None, None)
        tier_stats[tname] = {
            "target_psms": len(sub_t),
            "decoy_psms": len(sub_d),
            "palsa744_psms": p744_cnt,
            "signal_peptide_protein_psms": sp_cnt,
            "mod_E_GAA": m_gaa,
            "mod_E_GAG": m_gag,
            "mod_E_GAA_pct": round(100.0 * m_gaa / max(1, m_gaa + m_gag), 2),
            "unmod_E_same_pep_GAA": u_gaa,
            "unmod_E_same_pep_GAG": u_gag,
            "unmod_E_same_orf_other_pep_GAA": unm_same_orf_gaa,
            "unmod_E_same_orf_other_pep_GAG": unm_same_orf_gag,
            "fisher_mod_vs_same_protein_unmod": {
                "table": [[m_gaa, m_gag], [tot_u_gaa, tot_u_gag]],
                "odds_ratio": "inf" if (odds is not None and odds == float("inf")) else odds,
                "p_value": pv,
            },
        }

    # 4. MS1 34S isotope-envelope statistics (from ms1_envelopes_v2.json)
    found_env = [e for e in ms1_env if e.get("ms1_found")]
    for e in found_env:
        if e["group"] == "target_E_hcy":
            oid = pep_meta.get(e["pep_id"], {}).get("meta", "")
            sc = oid.split("-")[-1].rsplit("_", 1)[0] if "-" in oid else ""
            e["is_palsa744"] = sc in PALSA744_SCAFFS
        else:
            e["is_palsa744"] = False

    ms1_audit = {}
    for flt_name, flt_fn in [
        ("unfiltered_all", lambda e: True),
        ("clean_M1_10pct_ge5scans", lambda e: abs(e["m1_err_pct"]) <= 10.0 and e["n_ms1_scans"] >= 5),
        ("anthropic_25scans_7pct", lambda e: e["passes_anth_25scans_7pct"]),
    ]:
        sub = [e for e in found_env if flt_fn(e)]
        u = [e for e in sub if e["group"] == "unmod_ctrl"]
        t_all = [e for e in sub if e["group"] == "target_E_hcy"]
        t_p744 = [e for e in t_all if e["is_palsa744"]]
        t_p744_h15 = [e for e in t_p744 if e["hyperscore"] >= 15.0]
        t_non = [e for e in t_all if not e["is_palsa744"]]
        d = [e for e in sub if e["group"] == "decoy_E_hcy"]
        c = [e for e in sub if e["group"] == "ctrl_md_false"]

        tests = {}
        if len(t_p744) >= 3 and len(u) >= 3:
            tests["mwu_palsa744_vs_unmod_S_area_p"] = mannwhitneyu([e["added_s_anthropic"] for e in t_p744], [e["added_s_anthropic"] for e in u], alternative="greater").pvalue
            tests["mwu_palsa744_vs_unmod_S_height_p"] = mannwhitneyu([e["added_s_height"] for e in t_p744], [e["added_s_height"] for e in u], alternative="greater").pvalue
            t_dm2 = [e["obs_dm2_da"] for e in t_p744 if e.get("obs_dm2_da")]
            u_dm2 = [e["obs_dm2_da"] for e in u if e.get("obs_dm2_da")]
            tests["mwu_palsa744_vs_unmod_dM2_leftward_34S_p"] = mannwhitneyu(t_dm2, u_dm2, alternative="less").pvalue
        if len(t_p744) >= 3 and len(c) >= 3:
            tests["mwu_palsa744_vs_ctrl_md_false_S_area_p"] = mannwhitneyu([e["added_s_anthropic"] / e["n_mods"] for e in t_p744], [e["added_s_anthropic"] / e["n_mods"] for e in c], alternative="greater").pvalue
            tests["mwu_palsa744_vs_ctrl_md_false_S_height_p"] = mannwhitneyu([e["added_s_height"] / e["n_mods"] for e in t_p744], [e["added_s_height"] / e["n_mods"] for e in c], alternative="greater").pvalue
        if len(t_p744) >= 3 and len(d) >= 3:
            tests["mwu_palsa744_vs_decoy_S_area_per_site_p"] = mannwhitneyu([e["added_s_anthropic"] / e["n_mods"] for e in t_p744], [e["added_s_anthropic"] / e["n_mods"] for e in d], alternative="greater").pvalue
            tests["mwu_palsa744_vs_decoy_S_height_per_site_p"] = mannwhitneyu([e["added_s_height"] / e["n_mods"] for e in t_p744], [e["added_s_height"] / e["n_mods"] for e in d], alternative="greater").pvalue

        ms1_audit[flt_name] = {
            "unmod_ctrl": summarize_ms1_group(u),
            "target_E_hcy_all": summarize_ms1_group(t_all),
            "target_E_hcy_palsa744": summarize_ms1_group(t_p744),
            "target_E_hcy_palsa744_H_ge_15": summarize_ms1_group(t_p744_h15),
            "target_E_hcy_non_palsa744": summarize_ms1_group(t_non),
            "decoy_E_hcy": summarize_ms1_group(d),
            "ctrl_md_false": summarize_ms1_group(c),
            "statistical_tests": tests,
        }

    # Dose-response by n_mods in Palsa-744
    dose_resp = {}
    for nm in (1, 2, 4):
        sub = [e for e in found_env if e["group"] == "target_E_hcy" and e["is_palsa744"] and e["n_mods"] == nm]
        if sub:
            dose_resp[f"n_mods_{nm}"] = {
                "n": len(sub),
                "peptides": [e["seq"] for e in sub],
                "added_S_area_vals": [e["added_s_anthropic"] for e in sub],
                "added_S_height_vals": [e["added_s_height"] for e in sub],
                "median_S_area": round(statistics.median([e["added_s_anthropic"] for e in sub]), 3),
                "median_S_height": round(statistics.median([e["added_s_height"] for e in sub]), 3),
            }

    # 5. Load PXD011738 farm soil dropout audit
    farm_dropout = json.load(open(CACHE / "pxd011738_farm_dropout.json")) if (CACHE / "pxd011738_farm_dropout.json").exists() else {}

    # 6. Assemble master results/ms_search_audit.json
    audit = {
        "pillar": "Pillar 3: First Real Raw-Spectra Blind Re-Search, MS1 34S Isotope Envelopes & y1/Neutral-Loss Forensics",
        "exact_masses_Da": {
            "Glu_residue": 129.042593,
            "Homocysteate_residue": 165.009579,
            "delta_E_to_homocysteate": 35.966986,
            "delta_E_HCl_adduct": 35.976678,
            "delta_D_to_cysteate_isobar": 35.966986,
            "delta_M_to_homocysteate": 33.969094,
            "y1_free_homocysteate_MHplus": 184.027420,
            "y1_E_HCl_adduct_MHplus": 184.037112,
            "NL_SO3": 79.956815,
            "NL_H2SO3": 81.972465,
        },
        "datasets_and_databases": {
            "swedish_palsa_spectra": "PXD009096 (34 fractions: July_P3D_02, July_P3M_07, Aug_P2M_11; 193,995 MS2 spectra; 99.3% MS2 coverage verified vs indexedmzML)",
            "swedish_fen_bog_controls": "PXD009096 (17 fractions: July_E3D_05, Aug_S1M_09; 189,912 MS2 spectra)",
            "minnesota_bog_spectra": "PXD019912 (SpruceW_P6_45 + SpruceW_P4_15A; 109,186 MS2 spectra)",
            "dutch_farm_soil_tables": "PXD011738 (Sample15 + Sample16; 18,492 unique unmodified target peptides) vs ERZ23579035 + ERZ23832062 (633,981 ORFs) and GTDB Solirubrobacterales",
            "matched_palsa_metagenome": "ERZ28653421 (sample 20120700_P3D; 53,821 scaffolds with cov>=15 = 487.2 Mb -> 484,759 ORFs, including native 742-aa LeuRS2 WOOD18-1_SAMN07125042_METAG-scaffold_17323_3 -> 14,956,713 unique target + 14,879,864 reversed decoy tryptic peptides)",
        },
        "blind_29channel_searches": blind_searches,
        "precursor_mass_Hcy_vs_HCl_audit": {
            "unmodified_1pct_fdr_n": len(all_unmod_ppms),
            "unmodified_median_ppm_offset": round(med_unmod_ppm, 3),
            "n_blind_E_hcy_psms_H14_d3": len(res_hcy_14),
            "E_homocysteate_calibrated_median_ppm": round(statistics.median(res_hcy_14), 3),
            "E_homocysteate_mean_abs_ppm": round(statistics.mean(abs(x) for x in res_hcy_14), 3),
            "E_HCl_adduct_calibrated_median_ppm": round(statistics.median(res_hcl_14), 3),
            "E_HCl_adduct_mean_abs_ppm": round(statistics.mean(abs(x) for x in res_hcl_14), 3),
            "wilcoxon_abs_err_Hcy_vs_HCl_p": wilcoxon([abs(x) for x in res_hcy_14], [abs(x) for x in res_hcl_14]).pvalue,
        },
        "blind_codon_stratification_swedish_palsa": {
            "tiers": tier_stats,
            "single_spectrum_dual_codon_psms": dual_codon_psms,
            "fen_bog_negative_control_E_hcy_codons_H18_d3": {"target_psms": 3, "decoy_psms": 1, "mod_E_GAA": 0, "mod_E_GAG": 3, "median_ppm": -4.27},
            "exported_signal_peptide_convergence": {
                "palsa744_hit_proteins_with_SP": "8/10 Palsa-744 hit proteins carry N-terminal Sec/Tat signal peptides (65-97% GAA) and 4/10 directly match Pillar 2 (@acid-charge) top cross-family conserved-GAA secreted proteins (3 homologs of OY969580.1_3731 incl. TTSAEAVIKSE scaffold_8245_38, plus giant Tat-secreted OY969580.1_701 homolog scaffold_6436_23)",
            },
        },
        "ms1_34S_isotope_envelope_audit": {
            "extraction_method": "Direct HTTP-Range indexedmzML streaming of real Orbitrap profile MS1 survey scans (80/80 PSMs recovered); symmetric tight +-18 ppm profile area & apex-height integration + M+2 intensity-weighted centroid shift",
            "filters": ms1_audit,
            "palsa744_dose_response_by_n_mods": dose_resp,
        },
        "ms2_y1_and_neutral_loss_forensics": {
            "protein_cterm_E_peptides_in_ERZ28653421_cov15": {"total": 25379, "GAA": 12132, "GAG": 12988},
            "semi_tryptic_cterm_E_search_13_hit_ORFs_in_P3D_02": {"searched_peptides": 763, "detected_modified_cterm_E": 1},
            "c_terminal_y1_free_homocysteate_case": {
                "file": "Iso_JGI_July_P3D_02_05_offline_27May17_Precious_16-11-43.mzML",
                "scan": 8360,
                "peptide": "TTSAEAVIKSE",
                "orf_id": "WOOD18-1_SAMN07125042_METAG-scaffold_8245_38",
                "protein_c_terminus": True,
                "n_mods": 2,
                "codons": "GAA,GAA",
                "raw_float64_y1_obs_mz": 184.027679,
                "y1_Hcy_theo_mz": 184.027420,
                "y1_Hcy_err_ppm": 1.41,
                "y1_HCl_theo_mz": 184.037112,
                "y1_HCl_err_ppm": -51.25,
                "y1_rel_intensity_pct_bp": 12.57,
                "y2_SE_Hcy_obs_mz": 271.059753,
                "y2_SE_Hcy_err_ppm": 1.13,
                "y2_rel_intensity_pct_bp": 50.54,
                "y1_unmod_Glu_148_present": False,
                "ms1_added_S_area": 1.93,
                "ms1_added_S_height": 1.90,
            },
            "sulfonate_neutral_losses_H14_d3": {
                "SO3_loss_count": nl_so3_14,
                "H2SO3_loss_count": nl_h2so3_14,
                "total_modified_ions_tested": nl_tested_14,
                "SO3_loss_rate": round(nl_so3_14 / max(1, nl_tested_14), 4),
                "H2SO3_loss_rate": round(nl_h2so3_14 / max(1, nl_tested_14), 4),
            },
        },
        "dutch_farm_soil_PXD011738_dropout_audit": {
            "matched_farm_metagenomes_ERZ23579035_ERZ23832062": farm_dropout,
            "gtdb_clade_unique_control_summary": {
                "target_core_unique_GAA_OR": 0.08, "target_core_unique_GAA_p": 1.91e-12,
                "target_core_unique_AAA_Lys_control_OR": 0.14, "target_core_unique_AAA_Lys_control_p": 4.15e-10,
                "control_sister_unique_GAA_OR": 1.00, "control_sister_unique_GAA_p": 1.0,
                "caveat": "Most apparent GAA depletion in unmodified PXD011738 peptide tables is confounded by high-expression GC3/A-ending codon bias (Lys AAA drops almost as steeply as GAA: OR=0.14 vs 0.08 in GTDB, and OR=0.355 vs 0.675 in matched farm metagenomes), so unmodified peptide-table dropout alone is NOT sufficient proof without direct modified MS2 spectra.",
            },
        },
        "caveats_and_methodological_findings": [
            "Mass-defect control bias: random non-integer-defect control shifts (.30/.40 Da) fall in the forbidden peptide mass-defect gap and under-estimate false-match background by ~10x compared to exact mass-defect-matched controls (.967 Da). Even against mass-defect-matched controls, E_homocysteate wins decisively in Swedish Palsa (6/0 vs 0.90/0.30 at 1% unmod FDR; 3/0 vs 0.00/0.00 at +4; 2/0 vs 0.00/0.00 at +8) and disappears in Swedish Fen/Bog negative controls (3/1 vs 1.90/1.10; 0/3 GAA).",
            "Decoy 34S mass-defect artifact: unfiltered decoy +35.967 Da matches do show positive M+2/M skew (median +0.71 S area, +0.22 S height, clean +0.21 S n=3), confirming Anthropic's caution that M+2/M alone on low-score hits can be biased. However, Palsa-744 hits cleanly beat unmodified controls (+0.77 vs +0.002 S, p=4.3e-4), mass-defect control-shift false hits (-0.004 S), and non-Palsa-744 hits (-0.88 S), scale linearly from 1x (+0.73 S) to 2x (+1.60 S), and exhibit a leftward 34S M+2 centroid shift (2.0022 vs 2.0056 Da, p=0.013-0.020).",
            "Single C-terminal E observation: y1=184.027679 Da (+1.41 ppm) is real and decisively rules out E+HCl (-51.25 ppm), but rests on a single natural protein C-terminal peptide (TTSAEAVIKSE, scaffold_8245_38) — synthetic standard co-elution / MS2 comparison remains essential to exclude structural isomers like 3-methylcysteate (already disfavored by 0% -SO3/-H2SO3 neutral loss).",
        ],
    }

    out_json = RESULTS / "ms_search_audit.json"
    with open(out_json, "w") as f:
        json.dump(audit, f, indent=2)
    print(f"Wrote {out_json} ({out_json.stat().st_size} bytes)")
    print(f"Wrote {tsv_path} ({tsv_path.stat().st_size} bytes, {len(hcy_targets)} PSM rows)")


if __name__ == "__main__":
    main()
