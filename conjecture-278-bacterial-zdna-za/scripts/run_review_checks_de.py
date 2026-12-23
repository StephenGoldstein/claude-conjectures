#!/usr/bin/env python3
"""
Domain-review Checks D and E for Conjecture #278:
  "Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA"

Computes from locally cached primary data (zero network calls, zero hardcoded
personal paths):
  - Check E1: Empirical P(inside / outside defense island | known defense system)
              base rate using the exact 50-Pfam panel (audit_all_flanks.domtbl) +
              curated annotation regexes + ±10-ORF window from audit_defense_islands.py,
              excluding the focal system's own genes (and focal anchor genes).
              Deduplicated by (contig_id, true chromosomal start, end, strand) AND
              clustered into one representative per same-system operon (gap <= 3 ORFs).
              Reported separately for:
                (a) unbiased CTRL random windows (n=84),
                (b) all 582 cached GenBank slices (anchor-excluded; caveat: 498 slices
                    are centered on candidate carriers, so P(inside) is an upper bound
                    and P(outside) is a lower bound),
                (c) Zorya directly from the Zα-less ZorC cohort (n=44).
  - Check E2: Flanking-ORF completeness / contig-edge truncation audit across Pillar 3
              (all families + CTRL, exact n_left/n_right/n_flanks from GenBank slices)
              and Pillar 4 (smallnuc_50_neighborhoods.json, n=45), including:
                - exact BER (13/45) operon-partner vs ±10-ORF breakdown + redundancy check,
                - exact CRISPR/RM (and full DEFENSE_REGEXES) neighbor identities,
                - untruncated-only defense-island sensitivity analyses.
  - Check D:  Clean A0A3E5GQV8 / 240-270 aa Bacillota solo-defense vs repair audit across
              Pillar 3 (n=10 Triad+, n=4 Triad-_mutated) and Pillar 4 (n=45 Triad+) for:
                (a) CARF / Cas10 / Type III CRISPR / SAVED / SMODS / Can1-2,
                (b) paired DNA methyltransferase (vs lone MTase vs non-DNA MTase),
                (c) DUF2075 / helicase fusion or neighbor.
  - Fig 3b:   Per-family Triad+ vs Triad- ORs + 95% CIs (Haldane-Anscombe where zero
              cells occur) + Triad+ vs CTRL % differences & ORs (both family-matched
              CTRL and global 13/84 = 15.5% CTRL), plus pooled CMH summary rows.

Output:
  results/review_checks_de.json  (strict RFC 8259 JSON, allow_nan=False)
"""

import collections
import csv
import json
import math
import os
import re
import sys

import numpy as np
from Bio import SeqIO
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)
import audit_defense_islands as adi  # reuse exact regexes, HMM map, stats helpers

DEF_CACHE = os.environ.get("C278_CACHE", os.path.join("/tmp", "c278_cache", "defense"))
FU_CACHE = os.environ.get("C278_FOLLOWUPS_CACHE", os.path.join("/tmp", "c278_cache", "followups"))
GB_DIR = os.path.join(DEF_CACHE, "gb_slices")
FAA_PATH = os.path.join(DEF_CACHE, "audit_all_flanks.faa")
DOMTBL_PATH = os.path.join(DEF_CACHE, "audit_all_flanks.domtbl")
SCORED_TSV = os.path.join(CONJ_DIR, "data", "neighborhoods", "cohort_loci_scored.tsv")
SN_NB_JSON = os.path.join(FU_CACHE, "smallnuc_50_neighborhoods.json")
SN_NUCCORE_META = os.path.join(FU_CACHE, "nuccore_meta.json")
SN_OPERONS_TSV = os.path.join(CONJ_DIR, "data", "neighborhoods", "small_nuclease_operons.tsv")
DEF_AUDIT_JSON = os.path.join(CONJ_DIR, "results", "defense_island_audit.json")
OUT_JSON = os.path.join(CONJ_DIR, "results", "review_checks_de.json")


# ---------------------------------------------------------------------------
# Subtyping & Check D Regexes
# ---------------------------------------------------------------------------

RE_REGION = re.compile(r"REGION:\s*(\d+)\.\.(\d+)")

RE_TYPE_I_RM = re.compile(
    r"\b(type\s+i(?:\s|-)(?:restriction|rm|r-m)|hsdr|hsdm|hsds|"
    r"eco(?:ai|bi|ki)|type[- ]?1\s+restriction|specificity\s+subunit|"
    r"subunit\s+[rms]\b.*restriction|restriction.*subunit\s+[rms]\b|"
    r"restriction\s+endonuclease\s+subunit\s+[rs]\b)\b", re.I
)
RE_TYPE_II_RM = re.compile(
    r"\b(type\s+ii(?!i)[a-z]?(?:\s|-)(?:restriction|rm|r-m)|"
    r"foki|alwi|bcgi|ecori\b|ecorv\b|pmeii|bsai|hhai|haeiii|mboi|dpni|sau3ai|"
    r"type\s+ii(?!i)(?:g|s|p|m|b|c|e|f|h|t)?\s+restriction)\b", re.I
)
RE_TYPE_III_RM = re.compile(
    r"\b(type\s+iii(?:\s|-)(?:restriction|rm|r-m)|ecop1i|ecop15i|res\s+subunit.*restriction|"
    r"type\s+iii\s+restriction)\b", re.I
)
RE_DNA_MTASE_STRICT = re.compile(
    r"\b(dna\s+(?:\(?cytosine-?5-?\)?[- ]?|n-?6[- ]?adenine[- ]?|n-?4[- ]?cytosine[- ]?|"
    r"cytosine[- ]?|adenine[- ]?)?(?:methyltransferase|methylase)|"
    r"c-?5\s+cytosine[- ]specific\s+dna\s+methyltransferase|"
    r"n-?6[- ]?adenine\s+dna\s+methyltransferase|"
    r"n-?4/n-?6|site-specific\s+dna[- ]methyltransferase|"
    r"modification\s+methylase|eco(?:ai|bi|ki|57i|ri|rv).*methyl|"
    r"methyltransferase\s+subunit|type\s+i+\s+.*methyltransferase)\b", re.I
)
RE_HOUSEKEEPING_DAM_DCM = re.compile(r"\b(dam\b|dcm\b)", re.I)
RE_REASE_STRICT = re.compile(
    r"\b(restriction\s+endonuclease|restriction\s+enzyme|type\s+i+\s+restriction|"
    r"hsdr|mcr[abc]|mrr|foki|alwi|bcgi|pmeii|ecori|ecorv)\b", re.I
)
RE_CARF_TYPEIII = re.compile(
    r"\b(carf\b|cas10\b|cmr[1-6]\b|csm[1-6]\b|csx[0-9]+\b|type\s+iii(?:-[a-f])?\s+crispr|"
    r"can[12]\b|saved\s+domain|smods\b|cya[0-9]*\b.*cyclase|ring\s+nuclease|crn[1-4]\b)\b", re.I
)
RE_NON_CRISPR_TYPEIII_FP = re.compile(r"plp-dependent|secretion|t3ss", re.I)
RE_DUF2075_HEL = re.compile(r"\b(duf2075|helicase|dead/deah|uvrd|recd|xpb|cas3['′]?|schlafen\s+group\s+3)\b", re.I)
RE_BER = re.compile(
    r"\b(endonuclease\s+iii|very\s+short\s+patch\s+repair|uvra\b|giy-yig|"
    r"3'-5'\s+exonuclease|ribonuclease\s+hii|dna\s+polymerase\s+iv)\b", re.I
)
RE_CRISPR_RM_FU = re.compile(r"\b(cas1c?\b|cas2\b|restriction\s+endonuclease)\b", re.I)
RE_DNA_MTASE_BROAD = re.compile(r"\b(methyltransferase|methylase|mtase)\b", re.I)
RE_NON_DNA_MTASE = re.compile(
    r"\b(hydroxymethyltransferase|trna\b|rrna\b|rna\s+methyltransferase|"
    r"ribosomal\s+protein|chemotaxis|protein\s+methyltransferase|glutamine\s+methyltransferase|"
    r"trmh\b|ubiquitin|lipid|o-methyltransferase|n-methyltransferase|s-methyltransferase)\b", re.I
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def clean_num(x):
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    return x


def load_cached_hmm_hits():
    """Load exact audit_all_flanks.faa + audit_all_flanks.domtbl (i-Evalue <= 1e-5, score >= 25)."""
    seq_to_id = {}
    sid_cur = None
    buf = []
    with open(FAA_PATH) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if sid_cur is not None:
                    seq_to_id["".join(buf)] = sid_cur
                sid_cur = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line)
        if sid_cur is not None:
            seq_to_id["".join(buf)] = sid_cur

    hmm_hits = collections.defaultdict(list)
    with open(DOMTBL_PATH) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            sid = parts[0]
            qname = parts[3]
            qacc = parts[4].split(".")[0]
            ievalue = float(parts[12])
            domscore = float(parts[13])
            if ievalue <= 1e-5 and domscore >= 25.0:
                hmm_hits[sid].append((qacc, qname, domscore, ievalue))
    return seq_to_id, hmm_hits


def parse_slice_with_abs_coords(gb_path, target_prot=None, is_ctrl=False):
    rec = SeqIO.read(gb_path, "genbank")
    acc_line = rec.annotations.get("accessions", [])
    # Biopython strips REGION from annotations['accessions']; read header directly.
    offset = 0
    contig_len_header = len(rec.seq)
    with open(gb_path) as f:
        for _ in range(15):
            ln = f.readline()
            if not ln:
                break
            m = RE_REGION.search(ln)
            if m:
                offset = int(m.group(1)) - 1
                break

    cds_list = []
    for feat in rec.features:
        if feat.type != "CDS":
            continue
        q = feat.qualifiers
        if "pseudo" in q:
            continue
        s = int(feat.location.start)
        e = int(feat.location.end)
        strand = int(feat.location.strand or 0)
        pid = q.get("protein_id", [""])[0]
        gene = q.get("gene", [""])[0]
        prod = q.get("product", [""])[0]
        note = " ".join(q.get("note", []))
        trans = q.get("translation", [""])[0]
        cds_list.append({
            "start": s, "end": e,
            "abs_start": offset + s, "abs_end": offset + e,
            "strand": strand,
            "pid": pid, "gene": gene, "product": prod, "note": note,
            "translation": trans,
            "len_aa": len(trans) if trans else (e - s) // 3,
            "text": f"{gene} {prod} {note}".strip(),
        })
    cds_list.sort(key=lambda x: (x["start"], x["end"]))

    anchor_idx = None
    if not is_ctrl and cds_list:
        if target_prot:
            for i, c in enumerate(cds_list):
                if c["pid"] == target_prot:
                    anchor_idx = i
                    break
        if anchor_idx is None:
            center = contig_len_header // 2
            best = None
            for i, c in enumerate(cds_list):
                ov = max(0, min(c["end"], center + 500) - max(c["start"], center - 500))
                dist = abs(((c["start"] + c["end"]) / 2) - center)
                key = (-ov, dist)
                if best is None or key < best[0]:
                    best = (key, i)
            anchor_idx = best[1] if best else len(cds_list) // 2
    else:
        anchor_idx = len(cds_list) // 2 if cds_list else None

    return {
        "contig_id": rec.id,
        "offset": offset,
        "seq_len": contig_len_header,
        "cds": cds_list,
        "anchor_idx": anchor_idx,
        "is_ctrl": is_ctrl,
    }


def classify_cds_defense(c, include_rvt=True):
    """Exact same annotation regex + HMM_CATEGORIES classification as audit_defense_islands.py,
    plus RM subtyping into Type_I_RM / Type_II_RM / RM_other_untyped."""
    da, ma = adi.annotate_text(c["text"])
    d_cats = set(da)
    hmm_accs = set()
    for qacc, qname, score, iev in c.get("hmm_hits", []):
        hmm_accs.add(qacc)
        typ, sub = adi.HMM_CATEGORIES.get(qacc, ("other", qname))
        if typ == "defense":
            if sub == "Retron_RT":
                if include_rvt:
                    d_cats.add("Retron")
            else:
                d_cats.add(sub)

    rm_sub = set()
    if "RM" in d_cats:
        t = c["text"]
        if ({"PF01420", "PF04313"} & hmm_accs) or RE_TYPE_I_RM.search(t):
            rm_sub.add("Type_I_RM")
        if ({"PF09254", "PF09491"} & hmm_accs) or RE_TYPE_II_RM.search(t):
            rm_sub.add("Type_II_RM")
        if RE_TYPE_III_RM.search(t):
            rm_sub.add("Type_III_RM")
        if not rm_sub:
            rm_sub.add("RM_other_untyped")
    return d_cats, rm_sub, ma


def load_all_slices_and_metadata():
    scored_rows = {}
    with open(SCORED_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            scored_rows[r["acc"]] = r

    seq_to_id, hmm_hits = load_cached_hmm_hits()
    slices = {}
    for fn in sorted(os.listdir(GB_DIR)):
        if not fn.endswith(".gb"):
            continue
        lid = fn[:-3]
        is_ctrl = lid.startswith("CTRL_")
        target_prot = None if is_ctrl else scored_rows.get(lid, {}).get("prot_id")
        sl = parse_slice_with_abs_coords(os.path.join(GB_DIR, fn), target_prot=target_prot, is_ctrl=is_ctrl)
        sl["lid"] = lid
        if is_ctrl:
            ref_acc = lid[5:]
            sl["family"] = scored_rows.get(ref_acc, {}).get("family", "CTRL")
            sl["status"] = "CTRL"
        else:
            sl["family"] = scored_rows.get(lid, {}).get("family", "Unknown")
            sl["status"] = scored_rows.get(lid, {}).get("status", "Unknown")
        # Attach HMM hits (same exact mapping as audit_defense_islands.py)
        for i, c in enumerate(sl["cds"]):
            if not is_ctrl and i == sl["anchor_idx"]:
                c["hmm_hits"] = []
            else:
                sid = seq_to_id.get(c["translation"])
                c["hmm_hits"] = hmm_hits.get(sid, []) if sid else []
            d_cats, rm_sub, m_cats = classify_cds_defense(c)
            c["d_cats"] = d_cats
            c["rm_sub"] = rm_sub
            c["m_cats"] = m_cats
        slices[lid] = sl
    return slices, scored_rows


# ---------------------------------------------------------------------------
# Check E1: Empirical P(inside / outside | known defense system)
# ---------------------------------------------------------------------------

def evaluate_known_system_base_rates(slices, scored_rows, scope_name, include_target_slices=True,
                                     full_flanks_only=False):
    """
    For each candidate known defense system S found in non-anchor CDSs:
      - Deduplicate identical genes across overlapping slices by (contig_id, abs_start, abs_end, strand),
        keeping the slice with the largest ±10-ORF flank count around that gene.
      - Collapse adjacent genes of the same system (<= 3 ORFs apart on the same contig) into ONE
        system operon locus so multi-gene operons (e.g., Type I RM R+M+S, CRISPR-Cas) are not
        multi-counted.
      - For each operon locus, examine the union of ±10-ORF flanks around its member gene(s)
        (excluding the focal anchor gene of target slices AND excluding the operon's own system
        genes — reported both excluding all genes of system S and excluding all RM genes for RM subtypes).
    """
    # Step 1: collect best slice observation for every non-anchor defense gene
    best_gene = {}  # (contig_id, abs_start, abs_end, strand) -> dict
    for lid, sl in slices.items():
        if not include_target_slices and not sl["is_ctrl"]:
            continue
        cds = sl["cds"]
        ai = sl["anchor_idx"]
        for i, c in enumerate(cds):
            if not sl["is_ctrl"] and i == ai:
                continue  # NEVER include focal anchor
            if not c["d_cats"]:
                continue
            n_left = min(10, i)
            n_right = min(10, len(cds) - 1 - i)
            n_tot = n_left + n_right
            key = (sl["contig_id"], c["abs_start"], c["abs_end"], c["strand"])
            prev = best_gene.get(key)
            if prev is None or n_tot > prev["n_flanks"]:
                best_gene[key] = {
                    "key": key,
                    "contig_id": sl["contig_id"],
                    "abs_start": c["abs_start"],
                    "abs_end": c["abs_end"],
                    "strand": c["strand"],
                    "pid": c["pid"],
                    "product": c["product"],
                    "d_cats": c["d_cats"],
                    "rm_sub": c["rm_sub"],
                    "lid": lid,
                    "slice_is_ctrl": sl["is_ctrl"],
                    "slice_family": sl["family"],
                    "cds_idx": i,
                    "n_left": n_left,
                    "n_right": n_right,
                    "n_flanks": n_tot,
                }

    # Helper to extract system memberships for a gene record
    def sys_labels_for_gene(g):
        labs = set()
        for dc in g["d_cats"]:
            if dc == "RM":
                labs.add("RM_all")
                labs |= g["rm_sub"]
            else:
                labs.add(dc)
        return labs

    # For each target system label, define which d_cats belong to "self" (excluded from defense-island call)
    def self_excl_cats(sys_name):
        if sys_name in ("RM_all", "Type_I_RM", "Type_II_RM", "Type_III_RM", "RM_other_untyped"):
            return {"RM"}
        return {sys_name}

    # Strict self-excl for RM subtypes (allows e.g. Type I RM next to Type II RM to count as neighbor)
    def strict_self_excl_fn(sys_name, flank_c):
        if sys_name in ("Type_I_RM", "Type_II_RM", "Type_III_RM"):
            ext = flank_c["d_cats"] - {"RM"}
            other_rm = flank_c["rm_sub"] - {sys_name}
            return bool(ext or other_rm), bool((ext - {"TA"}) or other_rm)
        excl = self_excl_cats(sys_name)
        ext = flank_c["d_cats"] - excl
        return bool(ext), bool(ext - {"TA"})

    by_sys_genes = collections.defaultdict(list)
    for g in best_gene.values():
        for lab in sys_labels_for_gene(g):
            by_sys_genes[lab].append(g)

    systems_order = [
        # Island-prone
        "Zorya", "BREX", "Wadjet", "Type_I_RM",
        # Often-solo / mixed
        "Type_II_RM", "Type_III_RM", "RM_other_untyped", "RM_all",
        "CRISPR_Cas", "CBASS", "TA", "Retron", "HNH_nuclease",
        # Other present
        "DISARM", "Abi", "Gabija", "Thoeris", "SIR2_Thoeris", "TIR_Thoeris", "HEPN", "CapK_CapS", "Other_Defense",
    ]

    results = {}
    for sys_name in systems_order:
        genes = by_sys_genes.get(sys_name, [])
        if not genes:
            results[sys_name] = {
                "n_genes_dedup": 0, "n_operons": 0,
                "inside_excl_self": 0, "outside_excl_self": 0,
                "p_inside": None, "p_outside": None, "ci95_inside": [None, None],
                "inside_non_ta": 0, "p_inside_non_ta": None, "p_outside_non_ta": None,
                "inside_strict_rm_sub": 0, "p_inside_strict_rm_sub": None,
            }
            continue

        # Collapse multi-gene operons of the SAME system within the same contig if gap <= 3 ORFs (approx <= 6 kb)
        genes_sorted = sorted(genes, key=lambda x: (x["contig_id"], x["abs_start"]))
        operons = []
        for g in genes_sorted:
            if (operons
                    and operons[-1][0]["contig_id"] == g["contig_id"]
                    and g["abs_start"] - operons[-1][-1]["abs_end"] <= 5000):
                operons[-1].append(g)
            else:
                operons.append([g])

        n_op_used = 0
        n_inside = 0
        n_inside_nonta = 0
        n_inside_strict = 0
        n_inside_nonta_strict = 0
        flank_counts = []
        example_loci = []

        for op in operons:
            # Pick the operon member whose best slice covers the most flanks around the operon
            # (or evaluate union of ±10 ORFs of operon endpoints across all member slices)
            rep = max(op, key=lambda x: x["n_flanks"])
            if full_flanks_only and rep["n_flanks"] < 15:
                continue
            n_op_used += 1
            flank_counts.append(rep["n_flanks"])

            op_keys = {m["key"] for m in op}
            sl = slices[rep["lid"]]
            cds = sl["cds"]
            ai = sl["anchor_idx"]

            # Use ±10 ORFs from operon start/end indices if present in this slice
            member_idxs = [
                i for i, c in enumerate(cds)
                if (sl["contig_id"], c["abs_start"], c["abs_end"], c["strand"]) in op_keys
            ]
            lo = max(0, min(member_idxs) - 10)
            hi = min(len(cds) - 1, max(member_idxs) + 10)

            hit_any = False
            hit_nonta = False
            hit_strict = False
            hit_nonta_strict = False
            hit_sys_seen = set()
            excl = self_excl_cats(sys_name)

            for i in range(lo, hi + 1):
                if i in member_idxs:
                    continue
                if not sl["is_ctrl"] and i == ai:
                    continue  # exclude focal anchor gene!
                c = cds[i]
                ext = c["d_cats"] - excl
                if ext:
                    hit_any = True
                    hit_sys_seen |= ext
                    if ext - {"TA"}:
                        hit_nonta = True
                hs, hns = strict_self_excl_fn(sys_name, c)
                if hs:
                    hit_strict = True
                if hns:
                    hit_nonta_strict = True

            if hit_any:
                n_inside += 1
            if hit_nonta:
                n_inside_nonta += 1
            if hit_strict:
                n_inside_strict += 1
            if hit_nonta_strict:
                n_inside_nonta_strict += 1

            if len(example_loci) < 3:
                example_loci.append({
                    "slice": rep["lid"],
                    "pid": rep["pid"],
                    "product": rep["product"],
                    "n_members": len(op),
                    "n_flanks_rep": rep["n_flanks"],
                    "hit_any": hit_any,
                    "neighbor_systems": sorted(hit_sys_seen),
                })

        if n_op_used == 0:
            results[sys_name] = {
                "n_genes_dedup": len(genes), "n_operons": 0,
                "inside_excl_self": 0, "outside_excl_self": 0,
                "p_inside": None, "p_outside": None, "ci95_inside": [None, None],
            }
            continue

        p_in = n_inside / n_op_used
        p_in_nt = n_inside_nonta / n_op_used
        p_in_st = n_inside_strict / n_op_used
        results[sys_name] = {
            "n_genes_dedup": len(genes),
            "n_operons": n_op_used,
            "median_rep_flanks": int(np.median(flank_counts)),
            "inside_excl_self": n_inside,
            "outside_excl_self": n_op_used - n_inside,
            "p_inside": round(p_in, 4),
            "p_outside": round(1.0 - p_in, 4),
            "pct_inside": round(100.0 * p_in, 1),
            "pct_outside": round(100.0 * (1.0 - p_in), 1),
            "ci95_inside": wilson_ci(n_inside, n_op_used),
            "ci95_outside": wilson_ci(n_op_used - n_inside, n_op_used),
            "inside_non_ta": n_inside_nonta,
            "pct_inside_non_ta": round(100.0 * p_in_nt, 1),
            "pct_outside_non_ta": round(100.0 * (1.0 - p_in_nt), 1),
            "inside_strict_rm_sub": n_inside_strict,
            "pct_inside_strict_rm_sub": round(100.0 * p_in_st, 1),
            "pct_outside_strict_rm_sub": round(100.0 * (1.0 - p_in_st), 1),
            "examples": example_loci,
        }

    return {
        "scope": scope_name,
        "include_target_slices": include_target_slices,
        "full_flanks_only": full_flanks_only,
        "n_unique_non_anchor_def_genes": len(best_gene),
        "systems": results,
    }


def compute_check_e1(slices, scored_rows):
    ctrl_br = evaluate_known_system_base_rates(
        slices, scored_rows,
        scope_name="CTRL_84_unbiased_random_windows",
        include_target_slices=False, full_flanks_only=False
    )
    all_br = evaluate_known_system_base_rates(
        slices, scored_rows,
        scope_name="All_582_slices_dedup_anchor_excluded_BIAS_NOTE_498_carrier_contigs",
        include_target_slices=True, full_flanks_only=False
    )
    all_full_br = evaluate_known_system_base_rates(
        slices, scored_rows,
        scope_name="All_582_slices_dedup_anchor_excluded_flanks_ge15",
        include_target_slices=True, full_flanks_only=True
    )

    # Also compute exact Zorya base rate directly from the Zα-less ZorC cohort (n=44),
    # plus Triad-_mutated (n=11) and Triad+ (n=18) for complete comparison.
    zorc_summary = {}
    for st in ("Triad-_noZa", "Triad-_mutated", "Triad+", "CTRL"):
        if st == "CTRL":
            sub = [r for r in scored_rows.values() if r["family"] == "ZorC" and r["status"] == "CTRL"]
        else:
            sub = [r for r in scored_rows.values() if r["family"] == "ZorC" and r["status"] == st]
        k = sum(1 for r in sub if r["any_def"] == "True")
        k_nt = sum(1 for r in sub if r["any_def_non_ta"] == "True")
        n = len(sub)
        zorc_summary[st] = {
            "inside": k, "outside": n - k, "n": n,
            "pct_inside": round(100.0 * k / n, 1) if n else None,
            "pct_outside": round(100.0 * (n - k) / n, 1) if n else None,
            "ci95_inside": wilson_ci(k, n),
            "inside_non_ta": k_nt,
            "pct_inside_non_ta": round(100.0 * k_nt / n, 1) if n else None,
        }

    # Global random CTRL reference from cohort_loci_scored.tsv
    ctrl_rows = [r for r in scored_rows.values() if r["status"] == "CTRL"]
    ck = sum(1 for r in ctrl_rows if r["any_def"] == "True")
    ck_nt = sum(1 for r in ctrl_rows if r["any_def_non_ta"] == "True")
    cn = len(ctrl_rows)

    return {
        "random_ctrl_reference": {
            "n_windows": cn,
            "inside": ck, "outside": cn - ck,
            "pct_inside": round(100.0 * ck / cn, 1),
            "pct_outside": round(100.0 * (cn - ck) / cn, 1),
            "ci95_inside": wilson_ci(ck, cn),
            "inside_non_ta": ck_nt,
            "pct_inside_non_ta": round(100.0 * ck_nt / cn, 1),
            "note": "Random shifted same-contig CTRL baseline (15.5% inside / 84.5% outside), NOT known defense-system baseline.",
        },
        "zorya_cohort_direct_excl_self": zorc_summary,
        "ctrl_windows_known_systems": ctrl_br,
        "all_cached_slices_known_systems": all_br,
        "all_cached_slices_known_systems_flanks_ge15": all_full_br,
        "method_caveats": [
            "CTRL windows (n=84) are unbiased shifted genomic regions but have small operon counts per defense system.",
            "All-582-slice non-anchor scan yields larger operon counts, BUT 498/582 slices are centered on candidate carrier anchors (ZorC, CapK, UvrD, XPB, Hel-nuc, Small nuc), which enriches slices for defense islands — so P(inside) is an upper bound and P(outside) is a lower bound.",
            "Focal anchor genes are always excluded from both target counts and neighbor calls.",
            "50-Pfam panel + annotation regexes is narrower than full DefenseFinder/PADLOC catalogs, so absolute island rates may slightly underestimate true clustering (affecting Small nuc, ZorC, and known systems alike).",
        ],
    }


# ---------------------------------------------------------------------------
# Check E2: Flanking ORF completeness / contig-edge truncation
# ---------------------------------------------------------------------------

def compute_check_e2(slices, scored_rows):
    # Per-(family, status) exact n_left, n_right, n_flanks from cached GenBank slices
    per_locus = []
    for lid, sl in sorted(slices.items()):
        r = scored_rows.get(lid)
        if not r:
            continue
        cds = sl["cds"]
        ai = sl["anchor_idx"]
        n_left = min(10, ai) if ai is not None else 0
        n_right = min(10, len(cds) - 1 - ai) if ai is not None else 0
        n_tot_check = n_left + n_right
        # Slice edge distance from anchor
        if ai is not None and cds:
            a = cds[ai]
            dist_left_bp = a["start"]
            dist_right_bp = max(0, sl["seq_len"] - a["end"])
        else:
            dist_left_bp = dist_right_bp = 0
        rec = {
            "lid": lid,
            "family": r["family"],
            "status": r["status"],
            "src": r["src"],
            "len_aa": int(r["len_aa"]) if r["len_aa"] else None,
            "n_flanks_tsv": int(r["n_flanks"]),
            "n_left": n_left,
            "n_right": n_right,
            "n_flanks_gb": n_tot_check,
            "seq_len_slice": sl["seq_len"],
            "dist_left_bp": dist_left_bp,
            "dist_right_bp": dist_right_bp,
            "any_def": r["any_def"] == "True",
            "any_def_non_ta": r["any_def_non_ta"] == "True",
            "both_ge5": (n_left >= 5 and n_right >= 5),
            "full_20": (n_left == 10 and n_right == 10),
            "truncated_lt10": (n_tot_check < 10),
        }
        per_locus.append(rec)

    def summarize_flanks(lst):
        if not lst:
            return None
        nfs = [x["n_flanks_tsv"] for x in lst]
        nls = [x["n_left"] for x in lst]
        nrs = [x["n_right"] for x in lst]
        n = len(lst)
        def_all = sum(x["any_def"] for x in lst)
        u10 = [x for x in lst if x["n_flanks_tsv"] >= 10]
        u55 = [x for x in lst if x["both_ge5"]]
        u20 = [x for x in lst if x["full_20"]]
        return {
            "n": n,
            "n_flanks_min": int(min(nfs)),
            "n_flanks_q25": round(float(np.percentile(nfs, 25)), 1),
            "n_flanks_median": round(float(np.median(nfs)), 1),
            "n_flanks_mean": round(float(np.mean(nfs)), 2),
            "n_flanks_max": int(max(nfs)),
            "n_left_min": int(min(nls)),
            "n_left_median": round(float(np.median(nls)), 1),
            "n_right_min": int(min(nrs)),
            "n_right_median": round(float(np.median(nrs)), 1),
            "n_lt10": sum(x["n_flanks_tsv"] < 10 for x in lst),
            "n_10_to_19": sum(10 <= x["n_flanks_tsv"] < 20 for x in lst),
            "n_eq20": sum(x["n_flanks_tsv"] >= 20 for x in lst),
            "n_both_ge5": len(u55),
            "n_full_10_10": len(u20),
            "def_all": f"{def_all}/{n}",
            "def_all_pct": round(100.0 * def_all / n, 1),
            "def_flanks_ge10": f"{sum(x['any_def'] for x in u10)}/{len(u10)}",
            "def_flanks_ge10_pct": round(100.0 * sum(x["any_def"] for x in u10) / len(u10), 1) if u10 else None,
            "def_both_ge5": f"{sum(x['any_def'] for x in u55)}/{len(u55)}",
            "def_both_ge5_pct": round(100.0 * sum(x["any_def"] for x in u55) / len(u55), 1) if u55 else None,
            "def_full_10_10": f"{sum(x['any_def'] for x in u20)}/{len(u20)}",
            "def_full_10_10_pct": round(100.0 * sum(x["any_def"] for x in u20) / len(u20), 1) if u20 else None,
        }

    by_fam_stat = collections.defaultdict(lambda: collections.defaultdict(list))
    by_stat = collections.defaultdict(list)
    for x in per_locus:
        by_fam_stat[x["family"]][x["status"]].append(x)
        by_stat[x["status"]].append(x)

    pillar3_summary = {}
    for fam in sorted(by_fam_stat):
        pillar3_summary[fam] = {
            st: summarize_flanks(by_fam_stat[fam][st])
            for st in ("Triad+", "Triad-_mutated", "Triad-_noZa", "CTRL")
            if by_fam_stat[fam].get(st)
        }

    # Exact per-locus table for Small_nuclease_like_240_270 (Triad+ and Triad-_mutated)
    sn_p3_loci = [
        {
            "acc": x["lid"], "prot_id": scored_rows[x["lid"]]["prot_id"],
            "status": x["status"], "src": x["src"], "len_aa": x["len_aa"],
            "n_left": x["n_left"], "n_right": x["n_right"],
            "n_flanks_tsv": x["n_flanks_tsv"],
            "seq_len_slice": x["seq_len_slice"],
            "dist_left_bp": x["dist_left_bp"], "dist_right_bp": x["dist_right_bp"],
            "both_ge5": x["both_ge5"], "full_20": x["full_20"],
            "any_def": x["any_def"],
        }
        for x in per_locus
        if x["family"] == "Small_nuclease_like_240_270" and x["status"] in ("Triad+", "Triad-_mutated")
    ]

    # Check Small_nuclease_like_240_270 vs other families flank counts
    sn_tp = [x["n_flanks_tsv"] for x in per_locus if x["family"] == "Small_nuclease_like_240_270" and x["status"] == "Triad+"]
    zorc_tp = [x["n_flanks_tsv"] for x in per_locus if x["family"] == "ZorC" and x["status"] == "Triad+"]
    ctrl_all = [x["n_flanks_tsv"] for x in per_locus if x["status"] == "CTRL"]

    # Pillar 4 n=45 audit
    nb = json.load(open(SN_NB_JSON))
    nm = json.load(open(SN_NUCCORE_META)) if os.path.exists(SN_NUCCORE_META) else {}

    p4_flanks = [x["n_flank_orfs"] for x in nb]
    p4_ber = []
    p4_crispr_rm = []
    p4_all_adi_def = []
    p4_loci_trunc = []
    for x in nb:
        nuc = x["nuc"]
        m = nm.get(nuc) or nm.get(nuc.split(".")[0]) or {}
        slen = int(m.get("slen") or 0)
        st, sp = int(x["start"]), int(x["stop"])
        fps = x["flank_products"]
        ops = x.get("operon_partners", [])

        # Defense regex check (exact Pillar 3 adi.annotate_text)
        def_hits = collections.defaultdict(list)
        for p in fps:
            dc, mc = adi.annotate_text(p)
            for c in dc:
                def_hits[c].append(p)
        if def_hits:
            p4_all_adi_def.append({
                "prot": x["prot"], "org": x["org"], "nuc": nuc,
                "n_flank_orfs": x["n_flank_orfs"],
                "defense_hits": {k: v for k, v in sorted(def_hits.items())},
                "in_operon_partners": [p for p in ops if adi.annotate_text(p)[0]],
            })

        # BER check
        ber_flank = [p for p in fps if RE_BER.search(p)]
        ber_op = [p for p in ops if RE_BER.search(p)]
        if ber_flank:
            p4_ber.append({
                "prot": x["prot"], "org": x["org"], "assem": x.get("assem"),
                "n_flank_orfs": x["n_flank_orfs"],
                "ber_in_flanks": ber_flank,
                "ber_in_operon_partners": ber_op,
            })

        # CRISPR/RM check (exact Pillar 4 regex)
        cr_flank = [p for p in fps if RE_CRISPR_RM_FU.search(p)]
        cr_op = [p for p in ops if RE_CRISPR_RM_FU.search(p)]
        if cr_flank:
            p4_crispr_rm.append({
                "prot": x["prot"], "org": x["org"], "nuc": nuc,
                "n_flank_orfs": x["n_flank_orfs"],
                "hits_in_flanks": cr_flank,
                "hits_in_operon_partners": cr_op,
                "all_defense_regex_hits": {k: v for k, v in sorted(def_hits.items())},
            })

        p4_loci_trunc.append({
            "prot": x["prot"], "org": x["org"], "nuc": nuc,
            "n_flank_orfs": x["n_flank_orfs"],
            "n_flank_products_saved": len(fps),
            "start_bp": st, "stop_bp": sp,
            "contig_slen": slen if slen else None,
            "dist_right_bp": (slen - sp) if slen else None,
            "near_left_edge_le15kb": st <= 15000,
            "adi_any_def": bool(def_hits),
            "adi_def_cats": sorted(def_hits.keys()),
        })

    # Redundancy check in Pillar 4 (identical flank_products sets)
    sigs = collections.defaultdict(list)
    for x in nb:
        sigs[tuple(sorted(x["flank_products"]))].append({"prot": x["prot"], "org": x["org"], "assem": x.get("assem")})
    dup_groups = [v for v in sigs.values() if len(v) > 1]

    p4_ge10 = [x for x in p4_loci_trunc if x["n_flank_orfs"] >= 10]
    p4_ge20 = [x for x in p4_loci_trunc if x["n_flank_orfs"] >= 20]
    p4_lt10 = [x for x in p4_loci_trunc if x["n_flank_orfs"] < 10]
    p4_raw_def = sum(x["adi_any_def"] for x in p4_loci_trunc)
    p4_ge10_def = sum(x["adi_any_def"] for x in p4_ge10)
    p4_ge20_def = sum(x["adi_any_def"] for x in p4_ge20)
    p4_raw_nonta_def = sum(bool(set(x["adi_def_cats"]) - {"TA"}) for x in p4_loci_trunc)

    # Check exact operon_partners count for BER + redundancy
    ber_in_op_loci = [b for b in p4_ber if b["ber_in_operon_partners"]]
    ber_org_counts = collections.Counter(b["org"] for b in p4_ber)

    return {
        "pillar3_flanks_by_family_status": pillar3_summary,
        "pillar3_flanks_by_status_pooled": {st: summarize_flanks(by_stat[st]) for st in ("Triad+", "Triad-_mutated", "Triad-_noZa", "CTRL")},
        "pillar3_smallnuc_loci_detail": sn_p3_loci,
        "pillar3_smallnuc_vs_ctrl_flank_mwu_p": float(stats.mannwhitneyu(sn_tp, ctrl_all).pvalue),
        "pillar3_smallnuc_vs_zorc_flank_mwu_p": float(stats.mannwhitneyu(sn_tp, zorc_tp).pvalue),
        "pillar4_smallnuc_45_truncation": {
            "n_loci": len(nb),
            "n_flank_orfs_min": int(min(p4_flanks)),
            "n_flank_orfs_q25": round(float(np.percentile(p4_flanks, 25)), 1),
            "n_flank_orfs_median": round(float(np.median(p4_flanks)), 1),
            "n_flank_orfs_mean": round(float(np.mean(p4_flanks)), 2),
            "n_flank_orfs_max": int(max(p4_flanks)),
            "n_lt10": len(p4_lt10),
            "pct_lt10": round(100.0 * len(p4_lt10) / len(nb), 1),
            "n_10_to_19": sum(10 <= c < 20 for c in p4_flanks),
            "n_ge20": len(p4_ge20),
            "n_near_left_edge_le15kb": sum(x["near_left_edge_le15kb"] for x in p4_loci_trunc),
            "nuccore_slen_matched": sum(1 for x in p4_loci_trunc if x["contig_slen"] is not None),
            "coordinates_available_note": "smallnuc_50_neighborhoods.json stores n_flank_orfs, start/stop of anchor, operon_partners (gene product names), and flank_products (product names within window), NOT per-ORF coordinates/strands. Co-operonization is therefore assessed via cached operon_partners.",
            "identical_flank_duplicate_pairs": dup_groups,
        },
        "pillar4_defense_rate_recomputed_with_adi_regex": {
            "all_45": f"{p4_raw_def}/45",
            "all_45_pct": round(100.0 * p4_raw_def / 45, 1),
            "all_45_ci95": wilson_ci(p4_raw_def, 45),
            "all_45_non_ta": f"{p4_raw_nonta_def}/45",
            "untruncated_ge10": f"{p4_ge10_def}/{len(p4_ge10)}",
            "untruncated_ge10_pct": round(100.0 * p4_ge10_def / len(p4_ge10), 1) if p4_ge10 else None,
            "untruncated_ge10_ci95": wilson_ci(p4_ge10_def, len(p4_ge10)),
            "untruncated_ge20": f"{p4_ge20_def}/{len(p4_ge20)}",
            "untruncated_ge20_pct": round(100.0 * p4_ge20_def / len(p4_ge20), 1) if p4_ge20 else None,
            "untruncated_ge20_ci95": wilson_ci(p4_ge20_def, len(p4_ge20)),
            "note_raw_cache_has_defense_fp": "Raw cached has_defense_gene=True (19/45) suffers substring false positives matching 'methyltransferase' on serine/3-methyl-2-oxobutanoate hydroxymethyltransferase, L-arabinose isomerase, etc. Applying exact Pillar 3 adi.annotate_text gives 4/45 (8.9%), plus 1 truncated locus (MBO6092396.1, 5 flanks) with a lone 'DNA methylase'.",
            "loci_matching_adi_regex": p4_all_adi_def,
        },
        "pillar4_ber_13_audit": {
            "n_ber_in_flanks": len(p4_ber),
            "n_ber_in_operon_partners": len(ber_in_op_loci),
            "ber_in_operon_partner_loci": [b["prot"] for b in ber_in_op_loci],
            "ber_in_operon_partner_products": sorted({p for b in ber_in_op_loci for p in b["ber_in_operon_partners"]}),
            "org_counts_within_13": dict(ber_org_counts.most_common()),
            "details": p4_ber,
        },
        "pillar4_crispr_rm_2_audit": {
            "n_hits": len(p4_crispr_rm),
            "details": p4_crispr_rm,
        },
    }


# ---------------------------------------------------------------------------
# Check D: Clean A0A3E5GQV8 / 240-270 aa Bacillota solo-defense vs repair
# ---------------------------------------------------------------------------

def compute_check_d(slices, scored_rows):
    # Pillar 3: n=10 Triad+, n=4 Triad-_mutated
    p3_results = {"Triad+": [], "Triad-_mutated": []}
    for lid, r in sorted(scored_rows.items()):
        if r["family"] != "Small_nuclease_like_240_270" or r["status"] not in ("Triad+", "Triad-_mutated"):
            continue
        sl = slices[lid]
        cds = sl["cds"]
        ai = sl["anchor_idx"]
        anchor = cds[ai] if ai is not None and cds else None
        lo = max(0, ai - 10)
        hi = min(len(cds) - 1, ai + 10)
        carf_hits = []
        dna_mt_hits = []
        nondna_mt_hits = []
        rease_hits = []
        duf_hel_hits = []
        for i in range(lo, hi + 1):
            c = cds[i]
            t = c["text"]
            is_anc = (i == ai)
            if RE_CARF_TYPEIII.search(t) and not RE_NON_CRISPR_TYPEIII_FP.search(t):
                carf_hits.append({"rel_orf": i - ai, "product": c["product"], "is_anchor": is_anc})
            if RE_DNA_MTASE_STRICT.search(t) and not RE_NON_DNA_MTASE.search(t) and not RE_HOUSEKEEPING_DAM_DCM.search(t):
                dna_mt_hits.append({"rel_orf": i - ai, "product": c["product"], "is_anchor": is_anc})
            elif RE_DNA_MTASE_BROAD.search(t) or RE_HOUSEKEEPING_DAM_DCM.search(t):
                nondna_mt_hits.append({"rel_orf": i - ai, "product": c["product"], "note_excerpt": c["note"][:140], "is_anchor": is_anc})
            if RE_REASE_STRICT.search(t):
                rease_hits.append({"rel_orf": i - ai, "product": c["product"], "is_anchor": is_anc})
            if RE_DUF2075_HEL.search(t):
                duf_hel_hits.append({"rel_orf": i - ai, "product": c["product"], "is_anchor": is_anc})
        p3_results[r["status"]].append({
            "acc": lid, "prot_id": r["prot_id"], "species": r["species"],
            "phylum": r["phylum"], "len_aa": int(r["len_aa"]),
            "anchor_product": anchor["product"] if anchor else "",
            "n_flanks": int(r["n_flanks"]),
            "carf_cas10_typeiii": carf_hits,
            "dna_mtase": dna_mt_hits,
            "nondna_or_generic_mtase": nondna_mt_hits,
            "rease": rease_hits,
            "paired_typeII_rm": bool(dna_mt_hits and rease_hits),
            "duf2075_or_helicase": duf_hel_hits,
        })

    # Pillar 4: n=45
    nb = json.load(open(SN_NB_JSON))
    p4_carf_real = []
    p4_carf_fp = []
    p4_dna_mt = []
    p4_paired_rm = []
    p4_nondna_mt = []
    p4_duf_hel = []
    p4_duf_hel_in_op = []
    for x in nb:
        fps = x["flank_products"]
        ops = x.get("operon_partners", [])
        cf_r = [p for p in fps if RE_CARF_TYPEIII.search(p) and not RE_NON_CRISPR_TYPEIII_FP.search(p)]
        cf_fp = [p for p in fps if ("type iii" in p.lower() or "carf" in p.lower()) and RE_NON_CRISPR_TYPEIII_FP.search(p)]
        if cf_r:
            p4_carf_real.append({"prot": x["prot"], "org": x["org"], "hits": cf_r})
        if cf_fp:
            p4_carf_fp.append({"prot": x["prot"], "org": x["org"], "hits": cf_fp})
        dm = [p for p in fps if (RE_DNA_MTASE_STRICT.search(p) or re.search(r"\bdna\s+methylase\b", p, re.I)) and not RE_NON_DNA_MTASE.search(p)]
        ndm = [p for p in fps if RE_DNA_MTASE_BROAD.search(p) and p not in dm]
        rs = [p for p in fps if RE_REASE_STRICT.search(p)]
        if dm:
            p4_dna_mt.append({"prot": x["prot"], "org": x["org"], "n_flanks": x["n_flank_orfs"], "dna_mtase": dm, "rease": rs, "in_operon_partners": [p for p in ops if p in dm]})
        if dm and rs:
            p4_paired_rm.append({"prot": x["prot"], "org": x["org"], "dna_mtase": dm, "rease": rs})
        if ndm:
            p4_nondna_mt.append({"prot": x["prot"], "org": x["org"], "hits": ndm})
        dh = [p for p in fps if RE_DUF2075_HEL.search(p)]
        dho = [p for p in ops if RE_DUF2075_HEL.search(p)]
        if dh:
            p4_duf_hel.append({"prot": x["prot"], "org": x["org"], "hits": dh, "in_operon_partners": dho})
        if dho:
            p4_duf_hel_in_op.append({"prot": x["prot"], "org": x["org"], "hits": dho})

    # Length breakdown of Small_nuclease_like_240_270 Triad-_noZa (for clarity)
    sn_noza_lens = [int(r["len_aa"]) for r in scored_rows.values()
                    if r["family"] == "Small_nuclease_like_240_270" and r["status"] == "Triad-_noZa"]

    # Pillar 3 vs Pillar 4 overlap check
    p3_prots = {x["prot_id"].split(".")[0] for x in p3_results["Triad+"]}
    p4_prots = {x["prot"].split(".")[0] for x in nb}

    # Explicit A0A3E5GQV8 check
    a0_detail = next((x for x in p3_results["Triad+"] if x["acc"] == "A0A3E5GQV8"), None)
    a0_tsv = None
    with open(SN_OPERONS_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["acc"] == "A0A3E5GQV8":
                a0_tsv = r
                break

    def summarize_p3(lst):
        n = len(lst)
        return {
            "n": n,
            "carf_cas10_typeiii": sum(bool(x["carf_cas10_typeiii"]) for x in lst),
            "dna_mtase_any": sum(bool(x["dna_mtase"]) for x in lst),
            "paired_typeII_rm": sum(x["paired_typeII_rm"] for x in lst),
            "nondna_or_generic_sam_mtase": sum(bool(x["nondna_or_generic_mtase"]) for x in lst),
            "duf2075_or_helicase_neighbor": sum(bool(x["duf2075_or_helicase"]) for x in lst),
            "anchor_len_range": [min(x["len_aa"] for x in lst), max(x["len_aa"] for x in lst)] if lst else None,
            "details": lst,
        }

    return {
        "a0a3e5gqv8_anchor_detail": {
            "slice_check": a0_detail,
            "operon_tsv_row": a0_tsv,
        },
        "pillar3_smallnuc_Triad_pos_10": summarize_p3(p3_results["Triad+"]),
        "pillar3_smallnuc_Triad_mut_4": summarize_p3(p3_results["Triad-_mutated"]),
        "pillar3_smallnuc_noZa_len_summary": {
            "n": len(sn_noza_lens),
            "min": min(sn_noza_lens),
            "median": float(np.median(sn_noza_lens)),
            "max": max(sn_noza_lens),
            "n_gt_350aa": sum(l > 350 for l in sn_noza_lens),
        },
        "pillar4_smallnuc_45": {
            "n": len(nb),
            "overlap_with_p3_by_prot_id": sorted(p3_prots & p4_prots),
            "carf_cas10_typeiii_real": len(p4_carf_real),
            "carf_cas10_typeiii_real_details": p4_carf_real,
            "carf_regex_false_positives_filtered": p4_carf_fp,
            "dna_mtase_any": len(p4_dna_mt),
            "dna_mtase_details": p4_dna_mt,
            "paired_dna_mtase_plus_rease": len(p4_paired_rm),
            "paired_dna_mtase_plus_rease_details": p4_paired_rm,
            "nondna_sam_rna_protein_mtase": len(p4_nondna_mt),
            "duf2075_or_helicase_neighbor": len(p4_duf_hel),
            "duf2075_or_helicase_in_operon_partners": len(p4_duf_hel_in_op),
            "duf2075_or_helicase_details": p4_duf_hel,
        },
        "note": "No locus in Pillar 3 (0/10 Triad+, 0/4 mut.) or Pillar 4 (0/45) encodes CARF/Cas10/Type III CRISPR or a DUF2075/helicase fusion/operon partner (the 4 Pillar 4 helicase hits are distant ±10-ORF neighbors: 3 DEAD/DEAH + 1 Type I-C Cas3'). Exactly 1/45 Pillar 4 locus (MIX4193309.1) has a paired Type II RM (PmeII REase + DNA cytosine MTase) in ±10 ORFs, 1/45 (WP_316636818.1) has a DNA cytosine MTase + AbiH + AIPR + PD-(D/E)XK defense island, and 1/45 (MBO6092396.1, truncated 5 flanks) has a lone DNA methylase; 0/10 Pillar 3 Triad+ and 0/4 mut. have a paired DNA MTase (C0C541 has a weak KEGG note 'dam' E=6.6e-5 on a HTH protein at -6 ORFs, and A0A1C5R0V7 has a generic class I SAM-dependent MTase at -5 ORFs). This is consistent with a solo Zα-like+PD-(D/E)XK architecture rather than a CRISPR-Can2 or classical paired RM locus.",
    }


# ---------------------------------------------------------------------------
# Figure 3b Table: Per-family Triad+ vs Triad- ORs + 95% CIs & vs CTRL %
# ---------------------------------------------------------------------------

def compute_fig3b_stats(scored_rows):
    def_audit = json.load(open(DEF_AUDIT_JSON))
    prim = def_audit["enrichment_analyses"]["primary_defense_pm10_orfs_excl_self"]

    ctrl_all = [r for r in scored_rows.values() if r["status"] == "CTRL"]
    ctrl_k = sum(1 for r in ctrl_all if r["any_def"] == "True")
    ctrl_n = len(ctrl_all)
    ctrl_pct = 100.0 * ctrl_k / ctrl_n

    # Ordered cleanly for redesigned Figure 3b
    fam_order = [
        ("ZorC", "ZorC", False),
        ("Small_UvrD_helicase", "UvrD helicase", False),
        ("CapK_kinase", "CapK kinase", False),
        ("Other_carrier", "Other carriers", False),
        ("Helicase_nuclease", "Hel-nuc", False),
        ("XPB_like_helicase", "XPB helicase", False),
        ("Cyano_250_unchar", "Cyano 250 aa", False),
        ("Small_nuclease_like_240_270", "Small nuc (length-matched: vs. mut. only)", True),
        ("Small_nuclease_like_240_270", "Small nuc (raw: incl. 36/39 >350 aa no-Zα)", False),
    ]

    rows_out = []
    for fam_key, display_label, mut_only in fam_order:
        f_rows = [r for r in scored_rows.values() if r["family"] == fam_key]
        pos = [r["any_def"] == "True" for r in f_rows if r["status"] == "Triad+"]
        mut = [r["any_def"] == "True" for r in f_rows if r["status"] == "Triad-_mutated"]
        noz = [r["any_def"] == "True" for r in f_rows if r["status"] == "Triad-_noZa"]
        neg_all = mut + noz
        f_ctrl = [r["any_def"] == "True" for r in f_rows if r["status"] == "CTRL"]

        a, b = sum(pos), len(pos) - sum(pos)
        cm, dm = sum(mut), len(mut) - sum(mut)
        cn, dn = sum(noz), len(noz) - sum(noz)
        ca, da = sum(neg_all), len(neg_all) - sum(neg_all)
        fc_k, fc_n = sum(f_ctrl), len(f_ctrl) - sum(f_ctrl)

        comp_vs_all = adi.fisher_2x2(a, b, cm, dm) if mut_only else adi.fisher_2x2(a, b, ca, da)
        comp_vs_mut = adi.fisher_2x2(a, b, cm, dm) if (pos and mut) else None
        comp_vs_noz = adi.fisher_2x2(a, b, cn, dn) if (pos and noz) else None
        vs_global_ctrl = adi.fisher_2x2(a, b, ctrl_k, ctrl_n - ctrl_k)
        vs_fam_ctrl = adi.fisher_2x2(a, b, fc_k, fc_n) if f_ctrl else None

        pos_pct = round(100.0 * a / len(pos), 1)
        ctrl_fam_pct = round(100.0 * fc_k / len(f_ctrl), 1) if f_ctrl else None
        comp_pct = round(100.0 * (cm / len(mut) if mut_only else ca / len(neg_all)), 1) if (mut if mut_only else neg_all) else None

        rows_out.append({
            "family_key": fam_key,
            "display_label": display_label,
            "is_length_matched_variant": mut_only,
            "triad_pos": {"k": a, "n": len(pos), "pct": pos_pct, "ci95_pct": [round(100 * v, 1) for v in wilson_ci(a, len(pos))]},
            "triad_mut": {"k": cm, "n": len(mut), "pct": round(100.0 * cm / len(mut), 1) if mut else None},
            "triad_noza": {"k": cn, "n": len(noz), "pct": round(100.0 * cn / len(noz), 1) if noz else None},
            "triad_neg_all": {"k": ca, "n": len(neg_all), "pct": round(100.0 * ca / len(neg_all), 1) if neg_all else None},
            "fam_ctrl": {"k": fc_k, "n": len(f_ctrl), "pct": ctrl_fam_pct},
            "comparator_used": "Triad-_mutated" if mut_only else "Triad-_all",
            "triad_pos_vs_comparator": comp_vs_all,
            "triad_pos_vs_mut": comp_vs_mut,
            "triad_pos_vs_noza": comp_vs_noz,
            "triad_pos_pct_minus_global_ctrl_15_5": round(pos_pct - ctrl_pct, 1),
            "triad_pos_vs_global_ctrl": vs_global_ctrl,
            "triad_pos_pct_minus_fam_ctrl": round(pos_pct - ctrl_fam_pct, 1) if ctrl_fam_pct is not None else None,
            "triad_pos_vs_fam_ctrl": vs_fam_ctrl,
        })

    # Pooled summary rows directly matching defense_island_audit.json
    pooled_rows = {
        "global_ctrl": {
            "k": ctrl_k, "n": ctrl_n, "pct": round(ctrl_pct, 1),
            "ci95_pct": [round(100 * v, 1) for v in wilson_ci(ctrl_k, ctrl_n)],
        },
        "cmh_all_8_families_vs_all_neg": {
            k: v for k, v in prim["cmh_Triad_pos_vs_all_Triad_neg"].items() if k != "strata_names"
        },
        "cmh_clean_7_families_excl_smallnuc_noza": {
            k: v for k, v in prim["cmh_clean_excl_smallnuc_noZa"].items() if k != "strata_names"
        },
        "cmh_clean_by_family_and_source_db": {
            k: v for k, v in prim["cmh_clean_by_family_and_source_db"].items() if k != "strata_names"
        },
        "pooled_Triad_pos_vs_CTRL": prim["Triad_pos_vs_CTRL_fisher"],
        "pooled_Triad_neg_vs_CTRL": prim["all_Triad_neg_vs_CTRL_fisher"],
        "paired_mcnemar_Triad_pos_vs_CTRL": prim["Triad_pos_vs_CTRL_paired_mcnemar"],
    }

    return {
        "metric": "primary_defense_pm10_orfs_excl_self",
        "note": "ORs with any zero cell use Haldane-Anscombe +0.5 correction and Woolf 95% CI (matching audit_defense_islands.py). Raw OR is null when infinite/undefined.",
        "per_family_rows": rows_out,
        "pooled_rows": pooled_rows,
    }


def main():
    print("Loading cached GenBank slices & HMM hits...", flush=True)
    slices, scored_rows = load_all_slices_and_metadata()
    print(f"Loaded {len(slices)} GenBank slices ({sum(s['is_ctrl'] for s in slices.values())} CTRL, "
          f"{sum(not s['is_ctrl'] for s in slices.values())} target).", flush=True)

    print("Running Check E1 (known defense-system base rates)...", flush=True)
    e1 = compute_check_e1(slices, scored_rows)

    print("Running Check E2 (flanking ORF completeness / truncation)...", flush=True)
    e2 = compute_check_e2(slices, scored_rows)

    print("Running Check D (A0A3E5GQV8 / Small nuc solo-defense vs repair)...", flush=True)
    d = compute_check_d(slices, scored_rows)

    print("Computing Figure 3b per-family ORs + CIs & vs CTRL %...", flush=True)
    fig3b = compute_fig3b_stats(scored_rows)

    out = {
        "conjecture": "Anthropic Claude Conjecture #278",
        "artifact": "Domain-review Checks D and E + redesigned Figure 3b statistics",
        "data_sources": {
            "cohort_loci_scored": "data/neighborhoods/cohort_loci_scored.tsv",
            "small_nuclease_operons": "data/neighborhoods/small_nuclease_operons.tsv",
            "defense_island_audit": "results/defense_island_audit.json",
            "cache_gb_slices_count": len(slices),
            "cache_ctrl_slices_count": sum(s["is_ctrl"] for s in slices.values()),
            "cache_target_slices_count": sum(not s["is_ctrl"] for s in slices.values()),
        },
        "check_e1_known_defense_base_rates": e1,
        "check_e2_flanking_completeness_and_truncation": e2,
        "check_d_smallnuc_solo_defense_vs_repair": d,
        "fig3b_per_family_stats": fig3b,
    }

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Wrote strict RFC 8259 JSON -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
