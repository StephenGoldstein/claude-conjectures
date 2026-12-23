#!/usr/bin/env python3
"""
Pillar 3 Independent Computational Audit of Anthropic Claude Conjecture #278:
"Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA"
(https://conjectures.claude.com/genome-gazing/278)

Modules / subcommands:
  fetch   - Download any missing ±15 kb GenBank slices for the 498-locus nr85 cohort
            (master_v2_ipg_loci.json) and same-contig shifted random/background CTRL
            windows for all 119 Triad+ loci (cached in /tmp/c278_cache/defense/gb_slices/,
            NCBI throttled at >=0.4s sleep).
  analyze - Parse all target + CTRL GenBank slices, run hmmsearch against the curated
            50-Pfam defense/MGE panel (defense_mge_panel_clean.hmm), classify every
            flanking CDS via both curated annotations and HMMs, compute per-family &
            family-stratified Cochran-Mantel-Haenszel (CMH) odds ratios + sensitivity
            analyses, and run deep dives on Zorya/ZorC, 240-270 aa Bacillota small
            nuclease-like operons, and CapK/CapS operons.
  all     - Run fetch then analyze.

Owned outputs:
  data/neighborhoods/cohort_loci_scored.tsv
  data/neighborhoods/small_nuclease_operons.tsv
  data/neighborhoods/zorya_operon_table.tsv
  data/neighborhoods/capk_operon_table.tsv
  results/defense_island_audit.json
"""

import argparse
import collections
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
from Bio import SeqIO
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
CACHE_DIR = os.environ.get("C278_CACHE", "/tmp/c278_cache/defense")
GB_DIR = os.path.join(CACHE_DIR, "gb_slices")
OUT_NEIGH_DIR = os.path.join(CONJ_DIR, "data", "neighborhoods")
OUT_JSON = os.path.join(CONJ_DIR, "results", "defense_island_audit.json")

PANEL_HMM = os.path.join(CACHE_DIR, "hmms", "defense_mge_panel_clean.hmm")
IPG_JSON = os.path.join(CACHE_DIR, "master_v2_ipg_loci.json")
ZORYA_SUMMARY_JSON = os.path.join(CACHE_DIR, "zorya_deep_dive_summary.json")
MASTER_V2_JSON = os.path.join(CACHE_DIR, "master_v2_classified.json")

FLANK_BP = 15000
NCBI_SLEEP = 0.45
NCBI_TOOL = "c278_defense_audit"
NCBI_EMAIL = "research@example.org"


# ---------------------------------------------------------------------------
# NCBI Fetching (cached, throttled >=0.4s)
# ---------------------------------------------------------------------------

def ncbi_efetch_gb(nuc, start, stop, out_path, max_retries=4):
    start = max(1, int(start))
    stop = max(start + 1000, int(stop))
    params = {
        "db": "nuccore",
        "id": nuc,
        "rettype": "gbwithparts",
        "retmode": "text",
        "seq_start": str(start),
        "seq_stop": str(stop),
        "tool": NCBI_TOOL,
        "email": NCBI_EMAIL,
    }
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(params)
    for attempt in range(max_retries):
        try:
            time.sleep(NCBI_SLEEP)
            req = urllib.request.Request(url, headers={"User-Agent": f"{NCBI_TOOL}/1.0"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = resp.read().decode("utf-8", errors="replace")
            if data.startswith("LOCUS ") and len(data) > 1000 and "//" in data:
                tmp = out_path + ".tmp"
                with open(tmp, "w") as f:
                    f.write(data)
                os.replace(tmp, out_path)
                return True, len(data)
            # Retry with standard rettype=gb if gbwithparts failed
            if attempt == 1:
                params["rettype"] = "gb"
                url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(params)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (attempt + 1))
                continue
            return False, f"HTTP {e.code}"
        except Exception as e:
            time.sleep(1.2 * (attempt + 1))
            if attempt == max_retries - 1:
                return False, str(e)
    return False, "invalid_or_empty_gb"


def cmd_fetch(args):
    os.makedirs(GB_DIR, exist_ok=True)
    ipg = json.load(open(IPG_JSON))
    missing_targets = []
    missing_ctrls = []

    for acc, rec in sorted(ipg.items()):
        c = rec.get("coord")
        if not c or not c.get("nuc"):
            continue
        p = os.path.join(GB_DIR, f"{acc}.gb")
        if not (os.path.exists(p) and os.path.getsize(p) > 1000):
            missing_targets.append((acc, rec))
        if rec.get("status") == "Triad+":
            cp = os.path.join(GB_DIR, f"CTRL_{acc}.gb")
            if not (os.path.exists(cp) and os.path.getsize(cp) > 1000):
                missing_ctrls.append((acc, rec))

    print(f"IPG loci total: {len(ipg)}")
    print(f"Missing target slices: {len(missing_targets)}")
    print(f"Missing CTRL slices (for Triad+): {len(missing_ctrls)}")

    ok_t, fail_t = 0, []
    for i, (acc, rec) in enumerate(missing_targets, 1):
        c = rec["coord"]
        s = max(1, int(c["start"]) - FLANK_BP)
        e = int(c["stop"]) + FLANK_BP
        p = os.path.join(GB_DIR, f"{acc}.gb")
        ok, info = ncbi_efetch_gb(c["nuc"], s, e, p)
        if ok:
            ok_t += 1
        else:
            fail_t.append((acc, c["nuc"], info))
        if i % 20 == 0 or i == len(missing_targets):
            print(f"  [targets {i}/{len(missing_targets)}] ok={ok_t} fail={len(fail_t)}")
            sys.stdout.flush()

    ok_c, fail_c = 0, []
    for i, (acc, rec) in enumerate(missing_ctrls, 1):
        c = rec["coord"]
        st = int(c["start"])
        sp = int(c["stop"])
        # Shift 60 kb upstream if space permits, else 60 kb downstream (same contig)
        if st >= 80000:
            cs, ce = st - 75000, st - 45000
        else:
            cs, ce = sp + 45000, sp + 75000
        cp = os.path.join(GB_DIR, f"CTRL_{acc}.gb")
        ok, info = ncbi_efetch_gb(c["nuc"], cs, ce, cp)
        # If downstream fell off short contig, try 30-60 kb upstream or skip
        if not ok and st >= 45000:
            cs, ce = max(1, st - 55000), max(1, st - 25000)
            ok, info = ncbi_efetch_gb(c["nuc"], cs, ce, cp)
        if ok:
            ok_c += 1
        else:
            fail_c.append((acc, c["nuc"], info))
        if i % 20 == 0 or i == len(missing_ctrls):
            print(f"  [ctrls {i}/{len(missing_ctrls)}] ok={ok_c} fail={len(fail_c)}")
            sys.stdout.flush()

    print(f"Fetch complete: targets ok={ok_t}/{len(missing_targets)} fail={len(fail_t)}; "
          f"ctrls ok={ok_c}/{len(missing_ctrls)} fail={len(fail_c)}")
    if fail_t:
        print("  Target failures (up to 10):", fail_t[:10])
    if fail_c:
        print("  CTRL failures (up to 10):", fail_c[:10])


# ---------------------------------------------------------------------------
# Pfam HMM Classification + Curated Annotation Regex Classifier
# ---------------------------------------------------------------------------

# Mapping of the 50 HMMs in defense_mge_panel_clean.hmm (by accession prefix)
HMM_CATEGORIES = {
    # Defense systems (strict, excluding anchor-self Zorya/CapK separately)
    "PF00145": ("defense", "RM"),           # DNA_methylase (C-5)
    "PF01420": ("defense", "RM"),           # Methylase_S (Type I RM)
    "PF01555": ("defense", "RM"),           # N6_N4_Mtase
    "PF02384": ("defense", "RM"),           # N6_Mtase
    "PF04313": ("defense", "RM"),           # HSDR_N (Type I RM)
    "PF04471": ("defense", "RM"),           # Mrr_cat
    "PF09254": ("defense", "RM"),           # FokI_cleav_dom
    "PF09491": ("defense", "RM"),           # RE_AlwI
    "PF10117": ("defense", "RM"),           # McrBC
    "PF10923": ("defense", "BREX"),         # BrxC_BrxD
    "PF01867": ("defense", "CRISPR_Cas"),   # Cas_Cas1
    "PF01930": ("defense", "CRISPR_Cas"),   # Cas_Cas4
    "PF09827": ("defense", "CRISPR_Cas"),   # CRISPR_Cas2
    "PF18134": ("defense", "CBASS"),        # AGS_C (SMODS)
    "PF18145": ("defense", "CBASS"),        # SAVED
    "PF01582": ("defense", "TIR_Thoeris"),  # TIR
    "PF02146": ("defense", "SIR2_Thoeris"), # SIR2
    "PF07751": ("defense", "Abi"),          # Abi_2
    "PF14253": ("defense", "Abi"),          # AbiH
    "PF01844": ("defense", "HNH_nuclease"), # HNH
    "PF05168": ("defense", "HEPN"),         # HEPN
    "PF00078": ("defense", "Retron_RT"),    # RVT_1 (also mobile group II intron RT; tracked separately!)
    "PF01845": ("defense", "TA"),           # CcdB
    "PF01850": ("defense", "TA"),           # PIN
    "PF02452": ("defense", "TA"),           # PemK_toxin
    "PF02604": ("defense", "TA"),           # PhdYeFM_antitox
    "PF02661": ("defense", "TA"),           # Fic/DOC
    "PF04014": ("defense", "TA"),           # MazE_antitoxin
    "PF05016": ("defense", "TA"),           # ParE_toxin
    "PF07804": ("defense", "TA"),           # HipA_C
    "PF07927": ("defense", "TA"),           # HicA_toxin
    "PF09907": ("defense", "TA"),           # HigB_toxin
    # Anchor-specific (ZorC PF15611 is excluded as non-island self-hit)
    "PF15611": ("self_anchor", "ZorC_EH"),
    # Mobile Genetic Elements / Prophage / Plasmid
    "PF00239": ("mge", "recombinase_resolvase"), # Resolvase
    "PF00589": ("mge", "integrase"),             # Phage_integrase
    "PF00665": ("mge", "integrase_transposase"), # rve
    "PF00959": ("mge", "phage_lysis"),           # Phage_lysozyme
    "PF01385": ("mge", "transposase"),           # OrfB_IS605
    "PF01527": ("mge", "transposase"),           # HTH_Tnp_1
    "PF01548": ("mge", "transposase"),           # DEDD_Tnp_IS110
    "PF01609": ("mge", "transposase"),           # DDE_Tnp_1
    "PF02195": ("mge", "plasmid_partition"),     # ParB_N
    "PF02371": ("mge", "transposase"),           # Transposase_20
    "PF02534": ("mge", "conjugation_T4SS"),      # T4SS-DNA_transf
    "PF02914": ("mge", "transposase"),           # DDE_2
    "PF03237": ("mge", "phage_structural"),      # Terminase_6N
    "PF04986": ("mge", "transposase"),           # Y2_Tnp
    "PF05100": ("mge", "phage_structural"),      # Phage_tail_L
    "PF05135": ("mge", "phage_structural"),      # Phage_connect_1
    "PF07508": ("mge", "recombinase_resolvase"), # Recombinase
}

# Note: PF00078 (RVT_1) can be either Retron or Group II intron/diversity-generating retroelement;
# we keep a strict flag for "defense_no_rvt" sensitivity too.

DEFENSE_REGEXES = [
    ("RM", re.compile(
        r"\b(restriction[- ]modification|restriction endonuclease|restriction enzyme|"
        r"type\s+(?:i{1,3}|iv)\s+restriction|hsdr|hsdm|hsds|mcrbc|mcrb|mcrc|mcra|mrr|"
        r"c-?5\s+cytosine[- ]specific\s+dna\s+methyltransferase|"
        r"dna\s+\(cytosine-?5[- ]\)[- ]methyltransferase|"
        r"site-specific\s+dna[- ]methyltransferase|"
        r"n-?6[- ]?adenine\s+dna\s+methyltransferase|"
        r"dna\s+n-?6[- ]adenine\s+methyltransferase|"
        r"n-?4/n-?6|sam[- ]dependent\s+dna\s+methyltransferase|"
        r"adenine[- ]specific\s+dna\s+methylase|dna[- ]cytosine\s+methyltransferase|"
        r"eco(?:ai|bi|ki|ri|rv|p1i|p15i)|foki|alwi|bcgi|type\s+ii(?:g|s)?\s+restriction|"
        r"methyltransferase\s+subunit|specificity\s+subunit)\b", re.I)),
    ("CRISPR_Cas", re.compile(
        r"\b(crispr|cas[1-9]|cas1[0-4]|cmr[1-6]|csm[1-6]|csx\d+|cse\d+|csy\d+|csf\d+|"
        r"cascade|c2c\d+)\b", re.I)),
    ("CBASS", re.compile(
        r"\b(cbass|cgas|cd-ntase|smods|saved\s+domain|cap[23456789]|cap1[0-9]|"
        r"cyclase/smods|oligonucleotide\s+cyclase|dinucleotide\s+cyclase|"
        r"capv|capp|cape|caph)\b", re.I)),
    ("CapK_CapS", re.compile(
        r"\b(capk|caps|capr|cbass[- ]associated|dna\s+damage[- ]activated\s+kinase)\b", re.I)),
    ("Zorya", re.compile(
        r"\b(zorya|zor[abcde][12]?)\b", re.I)),
    ("Thoeris", re.compile(
        r"\b(thoeris|ths[ab]|sir2[- ]like.*defense|tir[- ]domain)\b", re.I)),
    ("Gabija", re.compile(
        r"\b(gabija|gaj[ab])\b", re.I)),
    ("Retron", re.compile(
        r"\b(retron|reverse\s+transcriptase|rna[- ]directed\s+dna\s+polymerase)\b", re.I)),
    ("Wadjet", re.compile(
        r"\b(wadjet|jet[abcd])\b", re.I)),
    ("BREX", re.compile(
        r"\b(brex|brx[a-hx]|pgl[xyz])\b", re.I)),
    ("DISARM", re.compile(
        r"\b(disarm|drm[a-e])\b", re.I)),
    ("Abi", re.compile(
        r"\b(abortive\s+infection|abi[a-z0-9]?|abi[- ]like|abih|abii|abig|abid|abie|abik)\b", re.I)),
    ("TA", re.compile(
        r"\b(toxin[- ]antitoxin|type\s+ii\s+toxin|type\s+i\s+toxin|type\s+iii\s+toxin|"
        r"maz[ef]|rel[be]|hig[ab]|hic[ab]|par[de]|ccd[ab]|phd[- ]?yefm|yefm|hip[ab]|"
        r"vap[bc]|pem[ik]|doc\s+family|fic/doc|pin\s+domain|zeta\s+toxin|epsilon\s+antitoxin|"
        r"mqs[ra]|chp[ab]|tas[ab]|brn[ta]|tox[in]\s+domain|antitoxin)\b", re.I)),
    ("Other_Defense", re.compile(
        r"\b(hachiman|ham[ab]|kiwa|kwa[ab]|lamassu|lmu[abc]|septu|ptu[ab]|druantia|dru[a-h]|"
        r"shedu|sdua|mokosh|mko[ab]|avast|avs[1-4]|viperin|pycsar|pyca|dart[g]?|dar[tg]|"
        r"rosmerta|shosta|argonaute|pago|dnd[a-e]|ssp[a-h]|bsta|qat[a-d]|prrc|lit\s+protein|"
        r"anti-?phage|antiphage|phage\s+defense|phage\s+resistance|defense\s+system|"
        r"defense[- ]associated|hepn\s+domain|hnh\s+endonuclease|nuc[s]\s+domain|"
        r"endonuclease\s+nucs|pif1[- ]like|sirtuin|sir2\s+family|nadar|tmn\s+family|"
        r"mensa|sparta|kom[ab]|pdc[- ]s[0-9]+|gsr[a-z])\b", re.I)),
]

# Guard against housekeeping false positives matching loose keywords
DEFENSE_EXCLUDE = re.compile(
    r"\b(type\s+i+\s+restriction[- ]modification\s+never|exotoxin|enterotoxin|cytotoxin|"
    r"neurotoxin|leukotoxin|hemolysin|virulence|pathogenicity|t3ss|type\s+iii\s+secretion|"
    r"siderophore|antibiotic|beta[- ]lactamase|multidrug|efflux|abc\s+transporter|"
    r"ribosom|dna\s+polymerase\s+i+\b|reca\b|dna\s+ligase|gyrase|topoisomerase|"
    r"dna\s+methylase\s+dam\b|dam\s+methyltransferase|dcm\b|trna\s+methyltransferase|"
    r"rrna\s+methyltransferase|chemotaxis\s+protein\s+methyltransferase|"
    r"protein\s+methyltransferase|ubiquitin|phosphotransferase)\b", re.I)

MGE_REGEXES = [
    ("transposase", re.compile(
        r"\b(transposase|insertion\s+sequence|is\d+\s+family|is[a-z]+\d+\s+family|"
        r"transposon|tnsa|tnsb|tnsc|tnsd|tnse|dde\s+transposase|orf[ab]\s+is)\b", re.I)),
    ("integrase", re.compile(
        r"\b(integrase|tyrosine[- ]type\s+recombinase|phage\s+integrase|site[- ]specific\s+integrase)\b", re.I)),
    ("recombinase_resolvase", re.compile(
        r"\b(resolvase|invertase|serine\s+recombinase|hin\s+invertase|"
        r"site[- ]specific\s+recombinase|excisionase|xis)\b", re.I)),
    ("conjugation_T4SS", re.compile(
        r"\b(conjugal\s+transfer|conjugative|type\s+iv\s+secretion|t4ss|relaxase|"
        r"mobilization\s+protein|mob[abc]\b|tra[a-z]\b|trb[a-z]\b|virb\d+|vird4|"
        r"coupling\s+protein|pilus\s+assembly\s+protein\s+tra)\b", re.I)),
    ("plasmid_partition", re.compile(
        r"\b(plasmid\s+partition|par[ab]\b|rep[abc]\b|replication\s+initiation\s+protein|"
        r"plasmid\s+replication|plasmid\s+stabil|sop[ab]\b|inc\s+protein)\b", re.I)),
    ("phage_structural_lysis", re.compile(
        r"\b(bacteriophage|prophage|phage\s+(?:tail|head|capsid|portal|baseplate|fiber|"
        r"neck|collar|tube|sheath|lysozyme|endolysin|holin|terminase|coat|structural|"
        r"scaffold|tape\s+measure|connector|gp\d+|protein|antirepressor|repressor|"
        r"major\s+capsid|minor\s+tail)|terminase\s+(?:large|small)|endolysin|holin|"
        r"capsid\s+protein|tail\s+(?:protein|fiber|sheath|tube|length)|baseplate|"
        r"portal\s+protein|mu[- ]like)\b", re.I)),
]

# Guard housekeeping recombinases (RecA/XerC/XerD/Ruv) and phage shock protein (pspA)
MGE_EXCLUDE = re.compile(
    r"\b(reca|recb|recc|recd|recf|recg|recn|reco|recq|recr|xerc|xerd|ruva|ruvb|ruvc|"
    r"phage\s+shock\s+protein|pspa|pspb|pspc|pspf|rad51|trna|rrna)\b", re.I)

# Functional categories specifically for deep-dive annotation (240-270 aa operon neighbors)
FUNC_REGEXES = [
    ("DNA_repair_replication", re.compile(
        r"\b(dna\s+polymerase|dna\s+ligase|dna\s+repair|dna\s+helicase|uvr[abcd]|mut[slh]|"
        r"rec[a-z]|ruv[abc]|rad[0-9]|xerc|xerd|gyr[ab]|top[ab]|par[ce]|dna[abcegijknqx]|"
        r"ssb|single[- ]stranded\s+dna|mismatch|recombin|exonuclease|endonuclease|nuclease|"
        r"primase|nucleotidyl|holliday|resolvase|nucs|glycosylase|uracil[- ]dna|alkyltransferase)\b", re.I)),
    ("Transcription_reg", re.compile(
        r"\b(transcriptional\s+regulator|repressor|activator|response\s+regulator|"
        r"sigma\s+factor|sigma[- ]70|helix[- ]turn[- ]helix|lysr|arac|tetr|marr|gntr|"
        r"lacI|iclr|luxr|arsr|merR|padR|xre\s+family|crp/fnr|winged\s+helix|two[- ]component)\b", re.I)),
    ("Transport_metabolism", re.compile(
        r"\b(transporter|permease|symporter|antiporter|pts\s+system|abc\s+|mfs\s+|efflux|"
        r"kinase|dehydrogenase|reductase|transferase|synthase|synthetase|hydrolase|"
        r"phosphatase|esterase|peptidase|protease|aminotransferase|isomerase|mutase|"
        r"lyase|decarboxylase|oxidase|carboxylase|aldolase|epimerase|ligase|amidohydrolase|"
        r"glycosyl|esterase|lipase|phospholipase|cytochrome|flavodoxin|ferredoxin|thioredoxin|"
        r"channel|porin|binding\s+protein|metabolism|catabol|biosynth|enolase|pyruvate)\b", re.I)),
    ("Sporulation_cell_wall_biofilm", re.compile(
        r"\b(sporulat|spo[0iv][a-z]|spore|germinat|ger[a-z]|cell\s+wall|peptidoglycan|"
        r"murein|transpeptidase|penicillin[- ]binding|glycosyltransferase|teichoic|"
        r"capsule|polysaccharide|biofilm|flagell|chemotax|pilin|fimbri|divis|ftsz|ftsk|"
        r"minc|mind|mreb|autolysin|amidase|sortase|s[- ]layer|surface\s+protein|lpXtg)\b", re.I)),
    ("Hypothetical_DUF", re.compile(
        r"\b(hypothetical|uncharacterized|unknown\s+function|duf\d+)\b", re.I)),
]


def annotate_text(text):
    """Return (defense_cats, mge_cats) sets from product+gene+note string."""
    t = text or ""
    d_cats = set()
    if not DEFENSE_EXCLUDE.search(t):
        for cat, rx in DEFENSE_REGEXES:
            if rx.search(t):
                # Avoid false match on "antitoxin" alone already covered; keep clean
                d_cats.add(cat)
    else:
        # Still allow unequivocal named defense systems even if e.g. 'DNA polymerase' in note
        for cat, rx in DEFENSE_REGEXES:
            if cat in ("CRISPR_Cas", "Zorya", "Thoeris", "Gabija", "Wadjet", "BREX",
                       "DISARM", "Abi", "CBASS", "CapK_CapS", "TA") and rx.search(t):
                d_cats.add(cat)
    m_cats = set()
    if not MGE_EXCLUDE.search(t):
        for cat, rx in MGE_REGEXES:
            if rx.search(t):
                m_cats.add(cat)
    return d_cats, m_cats


def classify_func_deepdive(text, d_cats, m_cats):
    if m_cats:
        return "MGE_phage_plasmid"
    if d_cats:
        if "RM" in d_cats:
            return "Defense_RM"
        if "TA" in d_cats:
            return "Defense_TA"
        return "Defense_other"
    for cat, rx in FUNC_REGEXES:
        if rx.search(text or ""):
            return cat
    return "Other_annotated"


# ---------------------------------------------------------------------------
# GenBank Parsing
# ---------------------------------------------------------------------------

def parse_gb_slice(gb_path, target_prot=None, target_start=None, target_stop=None, is_ctrl=False):
    rec = SeqIO.read(gb_path, "genbank")
    cds_list = []
    # Determine slice genomic origin offset from accession/region header if available
    seq_len = len(rec.seq)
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
        lt = q.get("locus_tag", [""])[0]
        gene = q.get("gene", [""])[0]
        prod = q.get("product", [""])[0]
        note = " ".join(q.get("note", []))
        trans = q.get("translation", [""])[0]
        cds_list.append({
            "start": s, "end": e, "strand": strand,
            "pid": pid, "locus_tag": lt, "gene": gene,
            "product": prod, "note": note, "translation": trans,
            "len_aa": len(trans) if trans else (e - s) // 3,
            "text": f"{gene} {prod} {note}".strip(),
        })
    cds_list.sort(key=lambda x: (x["start"], x["end"]))

    anchor_idx = None
    if not is_ctrl and cds_list:
        # 1. Exact protein_id match
        if target_prot:
            for i, c in enumerate(cds_list):
                if c["pid"] == target_prot:
                    anchor_idx = i
                    break
        # 2. Fallback: closest CDS to slice center (~FLANK_BP) with expected length
        if anchor_idx is None:
            center = seq_len // 2
            best = None
            for i, c in enumerate(cds_list):
                ov = max(0, min(c["end"], center + 500) - max(c["start"], center - 500))
                dist = abs(((c["start"] + c["end"]) / 2) - center)
                key = (-ov, dist)
                if best is None or key < best[0]:
                    best = (key, i)
            anchor_idx = best[1] if best else len(cds_list) // 2
    else:
        # For CTRL windows, pick the middle CDS as dummy center for ±10 ORF comparisons
        anchor_idx = len(cds_list) // 2 if cds_list else None

    return {
        "contig_desc": rec.description,
        "contig_id": rec.id,
        "seq_len": seq_len,
        "cds": cds_list,
        "anchor_idx": anchor_idx,
    }


def run_hmmsearch_flanks(all_loci, hmm_domtbl_path):
    """Run hmmsearch over all unique flanking CDS translations against PANEL_HMM."""
    faa_path = os.path.join(CACHE_DIR, "audit_all_flanks.faa")
    seen_seqs = {}
    seq_to_id = {}
    # Deduplicate exact amino acid sequences for speed and low RAM
    for lid, loc in all_loci.items():
        for i, c in enumerate(loc["cds"]):
            if not loc["is_ctrl"] and i == loc["anchor_idx"]:
                continue
            tr = c["translation"]
            if not tr or len(tr) < 25:
                continue
            if tr not in seq_to_id:
                sid = f"S{len(seq_to_id):06d}"
                seq_to_id[tr] = sid
                seen_seqs[sid] = tr

    need_run = True
    if os.path.exists(hmm_domtbl_path) and os.path.getsize(hmm_domtbl_path) > 1000:
        # Check if faa has same count
        if os.path.exists(faa_path):
            with open(faa_path) as f:
                n_prev = sum(1 for ln in f if ln.startswith(">"))
            if n_prev == len(seen_seqs):
                need_run = False
                print(f"Reusing cached hmmsearch domtbl ({n_prev} unique flanking proteins): {hmm_domtbl_path}")

    if need_run:
        print(f"Writing {len(seen_seqs)} unique flanking proteins to {faa_path} and running hmmsearch...")
        with open(faa_path, "w") as f:
            for sid, tr in seen_seqs.items():
                f.write(f">{sid}\n{tr}\n")
        cmd = [
            "hmmsearch", "--noali", "--cpu", "2", "-E", "1e-4", "--domE", "1e-4",
            "--domtblout", hmm_domtbl_path, PANEL_HMM, faa_path,
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        print(f"hmmsearch finished -> {hmm_domtbl_path}")

    # Parse domtblout (strict threshold: i-Evalue <= 1e-5 AND domain score >= 25.0)
    hmm_hits = collections.defaultdict(list)
    with open(hmm_domtbl_path) as f:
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

    # Map back to CDS dicts
    for lid, loc in all_loci.items():
        for i, c in enumerate(loc["cds"]):
            if not loc["is_ctrl"] and i == loc["anchor_idx"]:
                c["hmm_hits"] = []
                continue
            sid = seq_to_id.get(c["translation"])
            c["hmm_hits"] = hmm_hits.get(sid, []) if sid else []

    return len(seen_seqs), sum(1 for v in hmm_hits.values() if v)


# ---------------------------------------------------------------------------
# Statistics Helpers (Exact Fisher, Haldane OR CI, CMH, Breslow-Day, McNemar)
# ---------------------------------------------------------------------------

def fisher_2x2(a, b, c, d):
    """[[a, b], [c, d]] = [[Triad+_pos, Triad+_neg], [Ctrl_pos, Ctrl_neg]]."""
    if a + b == 0 or c + d == 0:
        return None
    odds_raw, p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    # Haldane-Anscombe corrected OR + Woolf 95% CI when any cell is 0
    if min(a, b, c, d) == 0:
        a1, b1, c1, d1 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        or_ci_est = (a1 * d1) / (b1 * c1)
        se = math.sqrt(1/a1 + 1/b1 + 1/c1 + 1/d1)
    else:
        or_ci_est = odds_raw
        se = math.sqrt(1/a + 1/b + 1/c + 1/d)
    ci_lo = math.exp(math.log(or_ci_est) - 1.96 * se)
    ci_hi = math.exp(math.log(or_ci_est) + 1.96 * se)
    return {
        "a_pos_case": int(a), "b_neg_case": int(b),
        "c_pos_ctrl": int(c), "d_neg_ctrl": int(d),
        "n_case": int(a + b), "n_ctrl": int(c + d),
        "rate_case": round(a / (a + b), 4),
        "rate_ctrl": round(c / (c + d), 4),
        "odds_ratio_raw": None if (math.isinf(odds_raw) or math.isnan(odds_raw)) else round(float(odds_raw), 4),
        "odds_ratio_haldane": round(float(or_ci_est), 4),
        "ci95_low": round(float(ci_lo), 4),
        "ci95_high": round(float(ci_hi), 4),
        "fisher_p": float(p),
    }


def cmh_stratified(tables):
    """
    Exact Cochran-Mantel-Haenszel test across strata.
    tables: list of (stratum_name, a, b, c, d).
    Returns common OR, Robins-Breslow-Greenland 95% CI, CMH chi2 & p (continuity-corrected
    and uncorrected), and Breslow-Day homogeneity p.
    """
    num_or = 0.0
    den_or = 0.0
    sum_diff = 0.0
    sum_var = 0.0
    # RBG variance terms
    P = Q = R = S = 0.0
    used_strata = []
    for name, a, b, c, d in tables:
        n = a + b + c + d
        if n == 0 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
            continue
        used_strata.append((name, a, b, c, d))
        num_or += (a * d) / n
        den_or += (b * c) / n
        ea = (a + b) * (a + c) / n
        va = ((a + b) * (c + d) * (a + c) * (b + d)) / (n * n * (n - 1)) if n > 1 else 0.0
        sum_diff += (a - ea)
        sum_var += va
        r_i = (a * d) / n
        s_i = (b * c) / n
        P += ((a + d) / n) * r_i
        Q += ((b + c) / n) * r_i + ((a + d) / n) * s_i
        R += s_i
        S += ((b + c) / n) * s_i

    if den_or == 0 or num_or == 0 or sum_var == 0:
        return {"n_strata": len(used_strata), "cmh_or": None, "note": "degenerate_marginals"}

    or_mh = num_or / den_or
    chi2_uncorr = (sum_diff ** 2) / sum_var
    chi2_cc = ((max(0.0, abs(sum_diff) - 0.5)) ** 2) / sum_var
    p_uncorr = float(stats.chi2.sf(chi2_uncorr, 1))
    p_cc = float(stats.chi2.sf(chi2_cc, 1))

    # Robins-Breslow-Greenland variance of ln(OR_MH)
    var_ln = (P / (2 * num_or * num_or)) + (Q / (2 * num_or * den_or)) + (S / (2 * den_or * den_or))
    se_ln = math.sqrt(max(0.0, var_ln))
    ci_lo = math.exp(math.log(or_mh) - 1.96 * se_ln)
    ci_hi = math.exp(math.log(or_mh) + 1.96 * se_ln)

    # Breslow-Day test for homogeneity of OR across strata
    bd_stat = 0.0
    df_bd = max(0, len(used_strata) - 1)
    if df_bd > 0:
        for _, a, b, c, d in used_strata:
            n1 = a + b
            n0 = c + d
            m1 = a + c
            # Solve quadratic for expected a_i given common OR = or_mh
            A = or_mh - 1.0
            if abs(A) < 1e-12:
                e_a = n1 * m1 / (n1 + n0)
            else:
                B = -(n1 + m1) * or_mh - (n0 - m1)
                C = or_mh * n1 * m1
                disc = max(0.0, B * B - 4 * A * C)
                r1 = (-B - math.sqrt(disc)) / (2 * A)
                r2 = (-B + math.sqrt(disc)) / (2 * A)
                lo_a = max(0.0, m1 - n0)
                hi_a = min(n1, m1)
                e_a = r1 if lo_a - 1e-9 <= r1 <= hi_a + 1e-9 else r2
            v_a = 1.0 / (1.0/max(e_a, 1e-9) + 1.0/max(n1 - e_a, 1e-9)
                         + 1.0/max(m1 - e_a, 1e-9) + 1.0/max(n0 - m1 + e_a, 1e-9))
            bd_stat += ((a - e_a) ** 2) / v_a
        bd_p = float(stats.chi2.sf(bd_stat, df_bd))
    else:
        bd_p = None

    # Pooled (unstratified) total for Simpson's paradox check
    pa = sum(t[1] for t in used_strata)
    pb = sum(t[2] for t in used_strata)
    pc = sum(t[3] for t in used_strata)
    pd = sum(t[4] for t in used_strata)
    pooled = fisher_2x2(pa, pb, pc, pd)

    return {
        "n_strata": len(used_strata),
        "strata_names": [t[0] for t in used_strata],
        "cmh_or": round(float(or_mh), 4),
        "ci95_low": round(float(ci_lo), 4),
        "ci95_high": round(float(ci_hi), 4),
        "cmh_chi2_cc": round(float(chi2_cc), 4),
        "cmh_p_cc": p_cc,
        "cmh_chi2_uncorr": round(float(chi2_uncorr), 4),
        "cmh_p_uncorr": p_uncorr,
        "breslow_day_stat": round(float(bd_stat), 4) if df_bd > 0 else None,
        "breslow_day_df": df_bd,
        "breslow_day_p": bd_p,
        "pooled_unstratified": pooled,
    }


def mcnemar_paired(pairs):
    """pairs: list of (case_bool, ctrl_bool)."""
    b = sum(1 for x, y in pairs if x and not y)
    c = sum(1 for x, y in pairs if not x and y)
    n_disc = b + c
    if n_disc == 0:
        return {"n_pairs": len(pairs), "both_pos": sum(1 for x, y in pairs if x and y),
                "case_only": b, "ctrl_only": c, "both_neg": sum(1 for x, y in pairs if not x and not y),
                "exact_p": 1.0, "or_paired": None}
    p = float(stats.binomtest(b, n_disc, 0.5).pvalue)
    return {
        "n_pairs": len(pairs),
        "both_pos": sum(1 for x, y in pairs if x and y),
        "case_only": b,
        "ctrl_only": c,
        "both_neg": sum(1 for x, y in pairs if not x and not y),
        "exact_p": p,
        "or_paired": round(b / c, 4) if c > 0 else None,
    }


# ---------------------------------------------------------------------------
# Locus Scoring
# ---------------------------------------------------------------------------

def score_locus(loc, family, window_mode="pm10_orfs", use_annot=True, use_hmm=True, exclude_self_sys=True, include_rvt=True):
    cds = loc["cds"]
    ai = loc["anchor_idx"]
    if ai is None or not cds:
        return {
            "n_flanks": 0, "def_count": 0, "def_systems": [],
            "mge_count": 0, "mge_systems": [],
            "any_def": False, "any_def_non_ta": False, "any_mge": False,
            "min_def_orf_dist": None, "min_def_bp_dist": None,
            "n_def_incl_partner": 0, "any_def_incl_partner": False,
        }

    anchor = cds[ai]
    flanks = []
    for i, c in enumerate(cds):
        if not loc["is_ctrl"] and i == ai:
            continue
        orf_d = abs(i - ai)
        bp_d = 0
        if c["end"] < anchor["start"]:
            bp_d = anchor["start"] - c["end"]
        elif c["start"] > anchor["end"]:
            bp_d = c["start"] - anchor["end"]
        if window_mode == "pm10_orfs" and orf_d <= 10:
            flanks.append((i, orf_d, bp_d, c))
        elif window_mode == "pm5_orfs" and orf_d <= 5:
            flanks.append((i, orf_d, bp_d, c))
        elif window_mode == "pm15kb" and bp_d <= 15000:
            flanks.append((i, orf_d, bp_d, c))

    # Determine self-operon system labels to exclude when measuring *defense-island* clustering
    self_sys = set()
    if exclude_self_sys:
        if family == "ZorC":
            self_sys.add("Zorya")
        elif family == "CapK_kinase":
            self_sys.add("CapK_CapS")

    def_hits = []
    def_hits_incl = []
    def_hits_non_ta = []
    mge_hits = []

    for i, orf_d, bp_d, c in flanks:
        d_cats = set()
        m_cats = set()
        if use_annot:
            da, ma = annotate_text(c["text"])
            d_cats |= da
            m_cats |= ma
        if use_hmm:
            for qacc, qname, score, iev in c.get("hmm_hits", []):
                typ, sub = HMM_CATEGORIES.get(qacc, ("other", qname))
                if typ == "defense":
                    if sub == "Retron_RT":
                        if include_rvt:
                            d_cats.add("Retron")
                    else:
                        d_cats.add(sub)
                elif typ == "mge":
                    m_cats.add(sub)

        if not include_rvt:
            d_cats.discard("Retron")

        if d_cats:
            def_hits_incl.append((orf_d, bp_d, sorted(d_cats), c["product"]))
            d_ext = d_cats - self_sys
            # Special case: for ZorC, ZorD is often annotated generically as "DEAD/DEAH box helicase"
            # (already excluded from DEFENSE_REGEXES), and ZorA/ZorB are "Zorya" (excluded by self_sys).
            if d_ext:
                def_hits.append((orf_d, bp_d, sorted(d_ext), c["product"]))
                if d_ext - {"TA"}:
                    def_hits_non_ta.append((orf_d, bp_d, sorted(d_ext - {"TA"}), c["product"]))
        if m_cats:
            mge_hits.append((orf_d, bp_d, sorted(m_cats), c["product"]))

    def_sys = sorted({s for h in def_hits for s in h[2]})
    mge_sys = sorted({s for h in mge_hits for s in h[2]})
    return {
        "n_flanks": len(flanks),
        "def_count": len(def_hits),
        "def_systems": def_sys,
        "mge_count": len(mge_hits),
        "mge_systems": mge_sys,
        "any_def": len(def_hits) > 0,
        "any_def_non_ta": len(def_hits_non_ta) > 0,
        "any_mge": len(mge_hits) > 0,
        "min_def_orf_dist": min((h[0] for h in def_hits), default=None),
        "min_def_bp_dist": min((h[1] for h in def_hits), default=None),
        "n_def_incl_partner": len(def_hits_incl),
        "any_def_incl_partner": len(def_hits_incl) > 0,
    }


def get_immediate_neighbors(loc, max_gap=100):
    """Return same-strand immediate operon neighbors (intergenic gap <= max_gap bp) and direct ±2 neighbors."""
    cds = loc["cds"]
    ai = loc["anchor_idx"]
    if ai is None or not cds:
        return [], []
    a = cds[ai]
    operon_same_strand = []
    # Walk left on same strand
    cur = a
    idx = ai - 1
    while idx >= 0:
        c = cds[idx]
        gap = cur["start"] - c["end"]
        if c["strand"] == a["strand"] and gap <= max_gap:
            da, ma = annotate_text(c["text"])
            for qacc, qname, score, iev in c.get("hmm_hits", []):
                typ, sub = HMM_CATEGORIES.get(qacc, ("other", qname))
                if typ == "defense" and sub != "Retron_RT":
                    da.add(sub)
                elif typ == "mge":
                    ma.add(sub)
            operon_same_strand.append({
                "rel_orf": idx - ai, "gap_bp": gap, "strand": c["strand"],
                "pid": c["pid"], "gene": c["gene"], "product": c["product"],
                "len_aa": len(c["translation"]),
                "def_cats": sorted(da), "mge_cats": sorted(ma),
                "hmm_hits": [f"{q[1]}({q[0]})" for q in c.get("hmm_hits", [])],
                "func_cat": classify_func_deepdive(c["text"], da, ma),
            })
            cur = c
            idx -= 1
        else:
            break
    operon_same_strand.reverse()
    # Walk right on same strand
    cur = a
    idx = ai + 1
    while idx < len(cds):
        c = cds[idx]
        gap = c["start"] - cur["end"]
        if c["strand"] == a["strand"] and gap <= max_gap:
            da, ma = annotate_text(c["text"])
            for qacc, qname, score, iev in c.get("hmm_hits", []):
                typ, sub = HMM_CATEGORIES.get(qacc, ("other", qname))
                if typ == "defense" and sub != "Retron_RT":
                    da.add(sub)
                elif typ == "mge":
                    ma.add(sub)
            operon_same_strand.append({
                "rel_orf": idx - ai, "gap_bp": gap, "strand": c["strand"],
                "pid": c["pid"], "gene": c["gene"], "product": c["product"],
                "len_aa": len(c["translation"]),
                "def_cats": sorted(da), "mge_cats": sorted(ma),
                "hmm_hits": [f"{q[1]}({q[0]})" for q in c.get("hmm_hits", [])],
                "func_cat": classify_func_deepdive(c["text"], da, ma),
            })
            cur = c
            idx += 1
        else:
            break

    direct_pm2 = []
    for rel in (-2, -1, 1, 2):
        idx = ai + rel
        if 0 <= idx < len(cds):
            c = cds[idx]
            gap = (a["start"] - c["end"]) if rel < 0 else (c["start"] - a["end"])
            da, ma = annotate_text(c["text"])
            direct_pm2.append({
                "rel_orf": rel, "same_strand": c["strand"] == a["strand"],
                "gap_bp": gap, "pid": c["pid"], "gene": c["gene"],
                "product": c["product"], "len_aa": len(c["translation"]),
                "def_cats": sorted(da), "mge_cats": sorted(ma),
                "func_cat": classify_func_deepdive(c["text"], da, ma),
            })
    return operon_same_strand, direct_pm2


# ---------------------------------------------------------------------------
# Statistical Battery Runner
# ---------------------------------------------------------------------------

def run_enrichment_battery(records, ctrl_records, metric_key="any_def", label=""):
    by_fam = collections.defaultdict(lambda: {"Triad+": [], "Triad-_noZa": [], "Triad-_mutated": []})
    for r in records:
        by_fam[r["family"]][r["status"]].append(r[metric_key])

    per_family = {}
    strata_vs_noza = []
    strata_vs_mut = []
    strata_vs_allneg = []
    strata_vs_allneg_no_zcap = []
    strata_clean_matched = []

    for fam in sorted(by_fam):
        pos = by_fam[fam]["Triad+"]
        noz = by_fam[fam]["Triad-_noZa"]
        mut = by_fam[fam]["Triad-_mutated"]
        neg_all = noz + mut
        a, b = sum(pos), len(pos) - sum(pos)
        c1, d1 = sum(noz), len(noz) - sum(noz)
        cm, dm = sum(mut), len(mut) - sum(mut)
        c2, d2 = sum(neg_all), len(neg_all) - sum(neg_all)
        per_family[fam] = {
            "counts": {
                "Triad+": f"{a}/{len(pos)}",
                "Triad-_noZa": f"{c1}/{len(noz)}",
                "Triad-_mutated": f"{cm}/{len(mut)}",
                "Triad-_all": f"{c2}/{len(neg_all)}",
            },
            "vs_noZa": fisher_2x2(a, b, c1, d1) if pos and noz else None,
            "vs_mutated": fisher_2x2(a, b, cm, dm) if pos and mut else None,
            "vs_all_Triad_neg": fisher_2x2(a, b, c2, d2) if pos and neg_all else None,
        }
        if pos and noz:
            strata_vs_noza.append((fam, a, b, c1, d1))
        if pos and mut:
            strata_vs_mut.append((fam, a, b, cm, dm))
        if pos and neg_all:
            strata_vs_allneg.append((fam, a, b, c2, d2))
            if fam not in ("ZorC", "CapK_kinase"):
                strata_vs_allneg_no_zcap.append((fam, a, b, c2, d2))
            # Clean length-matched CMH: exclude Small_nuclease_like_240_270 Triad-_noZa
            # (36/39 are >350 aa DUF2075/helicases, median 635 aa vs 252 aa Triad+!)
            if fam == "Small_nuclease_like_240_270":
                if pos and mut:
                    strata_clean_matched.append((fam + "_mut_only", a, b, cm, dm))
            else:
                strata_clean_matched.append((fam, a, b, c2, d2))

    # Joint (family x RefSeq/INSDC) clean CMH to control source-DB flank-completeness imbalance
    strata_clean_by_db = []
    for fam in sorted(by_fam):
        recs_f = [r for r in records if r["family"] == fam]
        for db_grp, pred in (("RefSeq", lambda r: str(r.get("src", "")).lower() == "refseq"),
                             ("INSDC", lambda r: str(r.get("src", "")).lower() != "refseq")):
            sub = [r for r in recs_f if pred(r)]
            pos = [r[metric_key] for r in sub if r["status"] == "Triad+"]
            if fam == "Small_nuclease_like_240_270":
                neg = [r[metric_key] for r in sub if r["status"] == "Triad-_mutated"]
            else:
                neg = [r[metric_key] for r in sub if r["status"] != "Triad+"]
            if pos and neg:
                strata_clean_by_db.append((f"{fam}__{db_grp}", sum(pos), len(pos) - sum(pos), sum(neg), len(neg) - sum(neg)))

    # Compare Triad+ and Triad- against CTRL (same-genome shifted windows)
    tp_all = [r[metric_key] for r in records if r["status"] == "Triad+"]
    tn_all = [r[metric_key] for r in records if r["status"] != "Triad+"]
    ct_all = [r[metric_key] for r in ctrl_records]
    ctrl_map = {r["acc"]: r[metric_key] for r in ctrl_records}
    pairs = [(r[metric_key], ctrl_map[r["acc"]]) for r in records if r["status"] == "Triad+" and r["acc"] in ctrl_map]

    return {
        "label": label,
        "metric": metric_key,
        "per_family": per_family,
        "cmh_Triad_pos_vs_noZa": cmh_stratified(strata_vs_noza),
        "cmh_Triad_pos_vs_mutated": cmh_stratified(strata_vs_mut),
        "cmh_Triad_pos_vs_all_Triad_neg": cmh_stratified(strata_vs_allneg),
        "cmh_clean_excl_smallnuc_noZa": cmh_stratified(strata_clean_matched),
        "cmh_clean_by_family_and_source_db": cmh_stratified(strata_clean_by_db),
        "cmh_excl_ZorC_CapK_vs_all_Triad_neg": cmh_stratified(strata_vs_allneg_no_zcap),
        "Triad_pos_vs_CTRL_fisher": fisher_2x2(sum(tp_all), len(tp_all) - sum(tp_all), sum(ct_all), len(ct_all) - sum(ct_all)),
        "Triad_pos_vs_CTRL_paired_mcnemar": mcnemar_paired(pairs),
        "all_Triad_neg_vs_CTRL_fisher": fisher_2x2(sum(tn_all), len(tn_all) - sum(tn_all), sum(ct_all), len(ct_all) - sum(ct_all)),
    }


# ---------------------------------------------------------------------------
# Deep Dives: Zorya/ZorC, 240-270 aa Bacillota, CapK
# ---------------------------------------------------------------------------

def parse_anchor_operon(gb_filename, center_kw=None):
    p = os.path.join(CACHE_DIR, gb_filename)
    if not os.path.exists(p):
        return None
    rec = SeqIO.read(p, "genbank")
    cds = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        q = f.qualifiers
        if "pseudo" in q:
            continue
        s, e = int(f.location.start), int(f.location.end)
        strand = int(f.location.strand or 0)
        pid = q.get("protein_id", [""])[0]
        gene = q.get("gene", [""])[0]
        prod = q.get("product", [""])[0]
        da, ma = annotate_text(f"{gene} {prod}")
        cds.append({
            "start": s, "end": e, "strand": strand, "len_aa": len(q.get("translation", [""])[0]),
            "pid": pid, "gene": gene, "product": prod,
            "def_cats": sorted(da), "mge_cats": sorted(ma),
        })
    cds.sort(key=lambda x: x["start"])
    return {
        "file": gb_filename,
        "contig_id": rec.id,
        "description": rec.description,
        "seq_len": len(rec.seq),
        "cds": cds,
    }


def analyze_zorya_anchors_and_cohort(all_loci, ipg, scored_rows):
    anchor_files = [
        ("P_paraeruginosa_PA7_TypeI_Triad+", "anchor_WP_023096322.1.gb", "WP_023096322.1"),
        ("Marinomonas_fungiae_TypeI_Triad+", "anchor_WP_055463033.1.gb", "WP_055463033.1"),
        ("E_coli_E24377A_TypeI_noZa", "anchor_WP_000186585.1.gb", "WP_000186585.1"),
        ("E_coli_K12_MG1655_MotA_ctrl", "anchor_WP_000906340.1.gb", "NP_416404.1"),
        ("E_coli_ATCC8739_TypeII_ZorE", "ecoli_atcc8739_zorya2.gb", "WP_000777276.1"),
    ]
    anchors = {}
    for label, fn, key_pid in anchor_files:
        op = parse_anchor_operon(fn)
        if not op:
            continue
        # Extract ±6 ORFs around key_pid or center
        ci = next((i for i, c in enumerate(op["cds"]) if c["pid"] == key_pid), None)
        if ci is None:
            mid = op["seq_len"] // 2
            ci = min(range(len(op["cds"])), key=lambda i: abs((op["cds"][i]["start"] + op["cds"][i]["end"])/2 - mid))
        lo, hi = max(0, ci - 6), min(len(op["cds"]), ci + 7)
        # Flag defense genes excluding Zorya
        adj_non_zorya_def = [c for c in op["cds"] if any(x != "Zorya" for x in c["def_cats"])]
        anchors[label] = {
            "contig_id": op["contig_id"],
            "description": op["description"],
            "anchor_idx": ci,
            "window_cds": op["cds"][lo:hi],
            "n_non_zorya_defense_in_slice": len(adj_non_zorya_def),
            "non_zorya_defense_systems": sorted({x for c in adj_non_zorya_def for x in c["def_cats"] if x != "Zorya"}),
        }

    # Summarize ZorC cohort loci (operon completeness: ZorA/B/D present + external defense island)
    zorc_rows = []
    for r in scored_rows:
        if r["family"] != "ZorC":
            continue
        loc = all_loci[r["acc"]]
        cds = loc["cds"]
        ai = loc["anchor_idx"]
        # Check ±4 ORFs for ZorA/B/D (note ZorD is often annotated DEAD/DEAH box helicase; ZorB as TolQ/ExbB/MotB/ZorB)
        has_zora = has_zorb = has_zord = False
        near_orfs = []
        for i in range(max(0, ai - 5), min(len(cds), ai + 6)):
            if i == ai:
                continue
            c = cds[i]
            t = c["text"].lower()
            if "zora" in t or "zorab" in t or ("mota" in t and c["len_aa"] > 450):
                has_zora = True
            if "zorb" in t or "motb" in t or "exbd" in t or "tolr" in t:
                has_zorb = True
            if "zord" in t or "dead/deah" in t or "deah-box" in t or ("helicase" in t and c["len_aa"] > 800):
                has_zord = True
            near_orfs.append(f"{i-ai:+d}:{c['gene'] or c['product'][:35]}")
        zorc_rows.append({
            "acc": r["acc"], "status": r["status"], "triad": r["triad"],
            "za_score": r["za_score"], "len_aa": r["len_aa"],
            "species": r["species"], "phylum": r["phylum"],
            "nuc": r["nuc"], "has_zorA_like": has_zora, "has_zorB_like": has_zorb,
            "has_zorD_like": has_zord,
            "any_ext_def_pm10": r["any_def"],
            "ext_def_systems": r["def_systems"],
            "any_mge_pm10": r["any_mge"],
            "near_orfs_pm5": "; ".join(near_orfs),
        })

    # Write zorya_operon_table.tsv
    out_tsv = os.path.join(OUT_NEIGH_DIR, "zorya_operon_table.tsv")
    if zorc_rows:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(zorc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(zorc_rows)

    # Summarize by status
    by_status = {}
    for st in ["Triad+", "Triad-_mutated", "Triad-_noZa"]:
        sub = [z for z in zorc_rows if z["status"] == st]
        if sub:
            by_status[st] = {
                "n": len(sub),
                "has_zorA_pct": round(100 * sum(z["has_zorA_like"] for z in sub) / len(sub), 1),
                "has_zorB_pct": round(100 * sum(z["has_zorB_like"] for z in sub) / len(sub), 1),
                "has_zorD_pct": round(100 * sum(z["has_zorD_like"] for z in sub) / len(sub), 1),
                "ext_def_island_pm10": f"{sum(z['any_ext_def_pm10'] for z in sub)}/{len(sub)}",
                "ext_def_island_pct": round(100 * sum(z["any_ext_def_pm10"] for z in sub) / len(sub), 1),
                "mge_pm10": f"{sum(z['any_mge_pm10'] for z in sub)}/{len(sub)}",
                "mge_pct": round(100 * sum(z["any_mge_pm10"] for z in sub) / len(sub), 1),
            }

    # Include cached large-scale ZorC C-terminal HMM survey
    zdeep = json.load(open(ZORYA_SUMMARY_JSON)) if os.path.exists(ZORYA_SUMMARY_JSON) else {}
    return {
        "anchor_operons": anchors,
        "cohort_summary_by_status": by_status,
        "large_scale_cterm_survey": zdeep,
        "cohort_n": len(zorc_rows),
    }


def analyze_capk_anchors_and_cohort(all_loci, scored_rows):
    anchor_files = [
        ("E_roggenkampii_CapK", "anchor_Erog_CapK.gb"),
        ("P_columbae_CapK_Chambers", "anchor_Vchol_CapK.gb"),
    ]
    anchors = {}
    for label, fn in anchor_files:
        op = parse_anchor_operon(fn)
        if not op:
            continue
        mid = op["seq_len"] // 2
        ci = min(range(len(op["cds"])), key=lambda i: abs((op["cds"][i]["start"] + op["cds"][i]["end"])/2 - mid))
        lo, hi = max(0, ci - 6), min(len(op["cds"]), ci + 7)
        anchors[label] = {
            "contig_id": op["contig_id"],
            "description": op["description"],
            "anchor_idx": ci,
            "window_cds": op["cds"][lo:hi],
        }

    capk_rows = []
    for r in scored_rows:
        if r["family"] != "CapK_kinase":
            continue
        loc = all_loci[r["acc"]]
        op_same, pm2 = get_immediate_neighbors(loc, max_gap=100)
        cds = loc["cds"]
        ai = loc["anchor_idx"]
        # Check ±4 ORFs for CapS-like (small HTH/repressor/XRE/transcriptional regulator) and CBASS/cGAS/SAVED/nucleotidyltransferase/RM
        has_caps_like = False
        has_cbass_like = False
        has_rm_like = False
        has_helicase_like = False
        for i in range(max(0, ai - 5), min(len(cds), ai + 6)):
            if i == ai:
                continue
            c = cds[i]
            t = c["text"].lower()
            da, ma = annotate_text(c["text"])
            hmm_subs = {HMM_CATEGORIES.get(q[0], ("", ""))[1] for q in c.get("hmm_hits", [])}
            if ("caps" in t or ("helix-turn-helix" in t and c["len_aa"] < 260) or
                "repressor" in t or "xre" in t or "transcriptional regulator" in t):
                if abs(i - ai) <= 2:
                    has_caps_like = True
            if ("CBASS" in da or "CBASS" in hmm_subs or "nucleotidyltransferase" in t or
                "saved" in t or "smods" in t or "cd-ntase" in t or "cyclase" in t):
                has_cbass_like = True
            if "RM" in da or "RM" in hmm_subs:
                has_rm_like = True
            if "helicase" in t:
                has_helicase_like = True

        capk_rows.append({
            "acc": r["acc"], "status": r["status"], "triad": r["triad"],
            "za_score": r["za_score"], "len_aa": r["len_aa"],
            "species": r["species"], "phylum": r["phylum"], "nuc": r["nuc"],
            "has_CapS_like_pm2": has_caps_like,
            "has_CBASS_effector_pm5": has_cbass_like,
            "has_RM_pm5": has_rm_like,
            "has_helicase_pm5": has_helicase_like,
            "any_ext_def_pm10": r["any_def"],
            "ext_def_systems": r["def_systems"],
            "any_mge_pm10": r["any_mge"],
            "same_strand_100bp": "; ".join(f"{n['rel_orf']:+d}({n['gap_bp']}bp):{n['product'][:40]}" for n in op_same),
            "direct_pm2": "; ".join(f"{n['rel_orf']:+d}({'=' if n['same_strand'] else '!'}{n['gap_bp']}bp):{n['product'][:35]}" for n in pm2),
        })

    out_tsv = os.path.join(OUT_NEIGH_DIR, "capk_operon_table.tsv")
    if capk_rows:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(capk_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(capk_rows)

    by_status = {}
    for st in ["Triad+", "Triad-_mutated", "Triad-_noZa"]:
        sub = [z for z in capk_rows if z["status"] == st]
        if sub:
            by_status[st] = {
                "n": len(sub),
                "has_CapS_like_pm2_pct": round(100 * sum(z["has_CapS_like_pm2"] for z in sub) / len(sub), 1),
                "has_CBASS_effector_pm5_pct": round(100 * sum(z["has_CBASS_effector_pm5"] for z in sub) / len(sub), 1),
                "has_RM_pm5_pct": round(100 * sum(z["has_RM_pm5"] for z in sub) / len(sub), 1),
                "has_helicase_pm5_pct": round(100 * sum(z["has_helicase_pm5"] for z in sub) / len(sub), 1),
                "ext_def_island_pm10": f"{sum(z['any_ext_def_pm10'] for z in sub)}/{len(sub)}",
                "ext_def_island_pct": round(100 * sum(z["any_ext_def_pm10"] for z in sub) / len(sub), 1),
                "mge_pm10": f"{sum(z['any_mge_pm10'] for z in sub)}/{len(sub)}",
                "mge_pct": round(100 * sum(z["any_mge_pm10"] for z in sub) / len(sub), 1),
            }

    return {
        "anchor_operons": anchors,
        "cohort_summary_by_status": by_status,
        "cohort_n": len(capk_rows),
    }


def analyze_small_nuclease_operons(all_loci, scored_rows):
    rows = []
    func_counts = {"Triad+": collections.Counter(), "Triad-_mutated": collections.Counter(), "Triad-_noZa": collections.Counter()}
    detailed_triad_pos = []

    for r in scored_rows:
        if r["family"] != "Small_nuclease_like_240_270":
            continue
        loc = all_loci[r["acc"]]
        op_same_100, pm2 = get_immediate_neighbors(loc, max_gap=100)
        op_same_300, _ = get_immediate_neighbors(loc, max_gap=300)
        for n in op_same_100:
            func_counts[r["status"]][n["func_cat"]] += 1
        rec_out = {
            "acc": r["acc"], "status": r["status"], "triad": r["triad"],
            "za_score": r["za_score"], "len_aa": r["len_aa"],
            "phylum": r["phylum"], "species": r["species"], "nuc": r["nuc"],
            "anchor_product": loc["cds"][loc["anchor_idx"]]["product"],
            "n_same_strand_100bp": len(op_same_100),
            "n_same_strand_300bp": len(op_same_300),
            "same_strand_100bp": "; ".join(
                f"{n['rel_orf']:+d}({n['gap_bp']}bp,{n['len_aa']}aa,{n['func_cat']}):{n['product']}"
                for n in op_same_100),
            "direct_pm2": "; ".join(
                f"{n['rel_orf']:+d}({'=' if n['same_strand'] else '!'}{n['gap_bp']}bp,{n['func_cat']}):{n['product']}"
                for n in pm2),
            "any_def_pm10": r["any_def"],
            "def_systems_pm10": r["def_systems"],
            "any_mge_pm10": r["any_mge"],
            "mge_systems_pm10": r["mge_systems"],
        }
        rows.append(rec_out)
        if r["status"] == "Triad+":
            detailed_triad_pos.append({
                "acc": r["acc"], "species": r["species"], "phylum": r["phylum"],
                "triad": r["triad"], "len_aa": r["len_aa"], "nuc": r["nuc"],
                "anchor_product": rec_out["anchor_product"],
                "same_strand_100bp": op_same_100,
                "direct_pm2": pm2,
                "any_def_pm10": r["any_def"], "def_systems_pm10": r["def_systems"],
                "any_mge_pm10": r["any_mge"], "mge_systems_pm10": r["mge_systems"],
            })

    out_tsv = os.path.join(OUT_NEIGH_DIR, "small_nuclease_operons.tsv")
    if rows:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    by_status = {}
    for st in ["Triad+", "Triad-_mutated", "Triad-_noZa"]:
        sub = [x for x in rows if x["status"] == st]
        if sub:
            by_status[st] = {
                "n": len(sub),
                "has_same_strand_100bp_partner": f"{sum(x['n_same_strand_100bp']>0 for x in sub)}/{len(sub)}",
                "has_same_strand_300bp_partner": f"{sum(x['n_same_strand_300bp']>0 for x in sub)}/{len(sub)}",
                "def_pm10": f"{sum(x['any_def_pm10'] for x in sub)}/{len(sub)}",
                "mge_pm10": f"{sum(x['any_mge_pm10'] for x in sub)}/{len(sub)}",
                "operon_partner_func_counts_100bp": dict(func_counts[st]),
            }

    return {
        "cohort_n": len(rows),
        "summary_by_status": by_status,
        "triad_pos_detailed": detailed_triad_pos,
    }


def analyze_cyano_bonus(all_loci, scored_rows):
    rows = []
    for r in scored_rows:
        if r["family"] != "Cyano_250_unchar":
            continue
        loc = all_loci[r["acc"]]
        op_same_100, _ = get_immediate_neighbors(loc, max_gap=100)
        rows.append({
            "acc": r["acc"], "status": r["status"], "species": r["species"],
            "any_def_pm10": r["any_def"], "def_systems": r["def_systems"],
            "any_mge_pm10": r["any_mge"],
            "same_strand_100bp": [f"{n['rel_orf']:+d}({n['gap_bp']}bp):{n['product']}" for n in op_same_100],
        })
    return rows


# ---------------------------------------------------------------------------
# Main Analyze Pipeline
# ---------------------------------------------------------------------------

def cmd_analyze(args):
    os.makedirs(OUT_NEIGH_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)

    ipg = json.load(open(IPG_JSON))
    all_loci = {}
    ctrl_meta = {}
    skipped = []

    for acc, rec in sorted(ipg.items()):
        p = os.path.join(GB_DIR, f"{acc}.gb")
        if not (os.path.exists(p) and os.path.getsize(p) > 1000):
            skipped.append((acc, rec["family"], rec["status"], "missing_gb"))
            continue
        c = rec.get("coord") or {}
        try:
            loc = parse_gb_slice(p, target_prot=c.get("prot"), target_start=c.get("start"),
                                 target_stop=c.get("stop"), is_ctrl=False)
            loc["is_ctrl"] = False
            loc["acc"] = acc
            all_loci[acc] = loc
        except Exception as e:
            skipped.append((acc, rec["family"], rec["status"], f"parse_err:{e}"))
            continue

        # Control window for Triad+
        cp = os.path.join(GB_DIR, f"CTRL_{acc}.gb")
        if os.path.exists(cp) and os.path.getsize(cp) > 1000:
            try:
                cloc = parse_gb_slice(cp, is_ctrl=True)
                cloc["is_ctrl"] = True
                cloc["acc"] = f"CTRL_{acc}"
                all_loci[f"CTRL_{acc}"] = cloc
                ctrl_meta[acc] = rec
            except Exception:
                pass

    n_targets = sum(1 for v in all_loci.values() if not v["is_ctrl"])
    n_ctrls = sum(1 for v in all_loci.values() if v["is_ctrl"])
    print(f"Parsed {n_targets} target loci and {n_ctrls} CTRL windows (skipped={len(skipped)})")

    # Run hmmsearch across all unique flanking proteins
    hmm_domtbl = os.path.join(CACHE_DIR, "audit_all_flanks.domtbl")
    n_uniq_flanks, n_hmm_pos = run_hmmsearch_flanks(all_loci, hmm_domtbl)
    print(f"Unique flanking proteins scanned: {n_uniq_flanks}, HMM hits (E<=1e-5, score>=25): {n_hmm_pos}")

    # Primary scoring (±10 ORFs, Annotation ∪ HMM, excluding self-system for defense-island test)
    def build_scored(window_mode="pm10_orfs", use_annot=True, use_hmm=True, exclude_self_sys=True, include_rvt=True):
        recs, crecs = [], []
        for acc, rec in sorted(ipg.items()):
            if acc not in all_loci:
                continue
            sc = score_locus(all_loci[acc], rec["family"], window_mode, use_annot, use_hmm, exclude_self_sys, include_rvt)
            c = rec.get("coord") or {}
            recs.append({
                "acc": acc,
                "family": rec["family"],
                "status": rec["status"],
                "triad": rec.get("triad", ""),
                "za_score": rec.get("za_score"),
                "len_aa": rec.get("len"),
                "phylum": rec.get("phylum", ""),
                "species": rec.get("species", ""),
                "protein_name": rec.get("name", ""),
                "nuc": c.get("nuc", ""),
                "prot_id": c.get("prot", ""),
                "src": c.get("src", ""),
                "n_flanks": sc["n_flanks"],
                "def_count": sc["def_count"],
                "def_systems": ";".join(sc["def_systems"]),
                "any_def": sc["any_def"],
                "any_def_non_ta": sc["any_def_non_ta"],
                "any_def_incl_partner": sc["any_def_incl_partner"],
                "min_def_orf_dist": sc["min_def_orf_dist"],
                "min_def_bp_dist": sc["min_def_bp_dist"],
                "mge_count": sc["mge_count"],
                "mge_systems": ";".join(sc["mge_systems"]),
                "any_mge": sc["any_mge"],
            })
            if acc in ctrl_meta:
                csc = score_locus(all_loci[f"CTRL_{acc}"], rec["family"], window_mode, use_annot, use_hmm, exclude_self_sys, include_rvt)
                crecs.append({
                    "acc": acc,
                    "family": rec["family"],
                    "status": "CTRL",
                    "n_flanks": csc["n_flanks"],
                    "def_count": csc["def_count"],
                    "def_systems": ";".join(csc["def_systems"]),
                    "any_def": csc["any_def"],
                    "any_def_non_ta": csc["any_def_non_ta"],
                    "any_def_incl_partner": csc["any_def_incl_partner"],
                    "mge_count": csc["mge_count"],
                    "mge_systems": ";".join(csc["mge_systems"]),
                    "any_mge": csc["any_mge"],
                })
        return recs, crecs

    primary_recs, primary_ctrls = build_scored("pm10_orfs", True, True, True, True)

    # Save full scored TSV (targets + CTRL)
    tsv_path = os.path.join(OUT_NEIGH_DIR, "cohort_loci_scored.tsv")
    fields = list(primary_recs[0].keys())
    with open(tsv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(primary_recs)
        for cr in primary_ctrls:
            row = {k: "" for k in fields}
            row.update(cr)
            row["acc"] = f"CTRL_{cr['acc']}"
            w.writerow(row)
    print(f"Wrote {tsv_path} ({len(primary_recs)} targets + {len(primary_ctrls)} CTRLs)")

    # Primary & sensitivity enrichment batteries
    batteries = {
        "primary_defense_pm10_orfs_excl_self": run_enrichment_battery(
            primary_recs, primary_ctrls, "any_def",
            "±10 ORFs, Annotation∪HMM, excl. self-operon (Zorya/CapK)"
        ),
        "primary_defense_non_ta_pm10_orfs": run_enrichment_battery(
            primary_recs, primary_ctrls, "any_def_non_ta",
            "±10 ORFs, Annotation∪HMM, excl. self-operon & excl. TA"
        ),
        "primary_defense_incl_partner_pm10_orfs": run_enrichment_battery(
            primary_recs, primary_ctrls, "any_def_incl_partner",
            "±10 ORFs, Annotation∪HMM, incl. partner ZorA/B/CapS"
        ),
        "primary_mge_pm10_orfs": run_enrichment_battery(
            primary_recs, primary_ctrls, "any_mge",
            "±10 ORFs, Annotation∪HMM, MGE/prophage/plasmid"
        ),
    }

    # Window / method sensitivity analyses
    r5, c5 = build_scored("pm5_orfs", True, True, True, True)
    batteries["sens_defense_pm5_orfs"] = run_enrichment_battery(r5, c5, "any_def", "±5 ORFs, Annotation∪HMM")

    r15, c15 = build_scored("pm15kb", True, True, True, True)
    batteries["sens_defense_pm15kb"] = run_enrichment_battery(r15, c15, "any_def", "±15 kb, Annotation∪HMM")

    rhmm, chmm = build_scored("pm10_orfs", False, True, True, True)
    batteries["sens_defense_hmm_only_pm10"] = run_enrichment_battery(rhmm, chmm, "any_def", "±10 ORFs, HMM only (excl. RVT? No)")

    rhmm_nr, chmm_nr = build_scored("pm10_orfs", False, True, True, False)
    batteries["sens_defense_hmm_only_no_rvt_pm10"] = run_enrichment_battery(rhmm_nr, chmm_nr, "any_def", "±10 ORFs, HMM only excl. RVT_1")

    rann, cann = build_scored("pm10_orfs", True, False, True, True)
    batteries["sens_defense_annot_only_pm10"] = run_enrichment_battery(rann, cann, "any_def", "±10 ORFs, Annotation only")

    # Strict za_score >= 40 bits sensitivity (for Triad+)
    strict_recs = [r for r in primary_recs if r["status"] != "Triad+" or (r["za_score"] is not None and r["za_score"] >= 40.0)]
    strict_accs = {r["acc"] for r in strict_recs if r["status"] == "Triad+"}
    strict_ctrls = [c for c in primary_ctrls if c["acc"] in strict_accs]
    batteries["sens_defense_strict_za40_pm10"] = run_enrichment_battery(
        strict_recs, strict_ctrls, "any_def", "±10 ORFs, Triad+ restricted to za_score >= 40 bits"
    )

    # Carrier-level RefSeq vs INSDC quality check
    src_counts = collections.Counter((r["src"], r["status"]) for r in primary_recs)

    # Deep dives
    zorya_dd = analyze_zorya_anchors_and_cohort(all_loci, ipg, primary_recs)
    capk_dd = analyze_capk_anchors_and_cohort(all_loci, primary_recs)
    sn_dd = analyze_small_nuclease_operons(all_loci, primary_recs)
    cyano_dd = analyze_cyano_bonus(all_loci, primary_recs)

    # Family composition & length/phylum balance audit
    fam_summary = collections.defaultdict(lambda: {"Triad+": 0, "Triad-_mutated": 0, "Triad-_noZa": 0, "CTRL": 0})
    cohort_balance = {}
    for fam in sorted({r["family"] for r in primary_recs}):
        cohort_balance[fam] = {}
        for st in ["Triad+", "Triad-_mutated", "Triad-_noZa"]:
            sub = [r for r in primary_recs if r["family"] == fam and r["status"] == st]
            if not sub:
                continue
            lens = [int(r["len_aa"]) for r in sub if r["len_aa"] is not None]
            cohort_balance[fam][st] = {
                "n": len(sub),
                "len_min": min(lens) if lens else None,
                "len_median": float(np.median(lens)) if lens else None,
                "len_max": max(lens) if lens else None,
                "top_phyla": dict(collections.Counter(r["phylum"] for r in sub).most_common(4)),
                "def_pm10": f"{sum(r['any_def'] for r in sub)}/{len(sub)}",
                "def_pct": round(100 * sum(r["any_def"] for r in sub) / len(sub), 1),
            }
    for r in primary_recs:
        fam_summary[r["family"]][r["status"]] += 1
    for cr in primary_ctrls:
        fam_summary[cr["family"]]["CTRL"] += 1

    # Top defense systems & MGE types observed in Triad+ vs Triad- vs CTRL
    def count_systems(recs, key):
        c = collections.Counter()
        for r in recs:
            if r[key]:
                for s in set(r[key].split(";")):
                    if s:
                        c[s] += 1
        return dict(c.most_common(20))

    system_breakdown = {
        "defense_Triad+": count_systems([r for r in primary_recs if r["status"] == "Triad+"], "def_systems"),
        "defense_Triad-_all": count_systems([r for r in primary_recs if r["status"] != "Triad+"], "def_systems"),
        "defense_CTRL": count_systems(primary_ctrls, "def_systems"),
        "mge_Triad+": count_systems([r for r in primary_recs if r["status"] == "Triad+"], "mge_systems"),
        "mge_Triad-_all": count_systems([r for r in primary_recs if r["status"] != "Triad+"], "mge_systems"),
        "mge_CTRL": count_systems(primary_ctrls, "mge_systems"),
    }

    # Distance to nearest defense gene (among loci that have one)
    def dist_stats(recs):
        ds = [r["min_def_orf_dist"] for r in recs if r["min_def_orf_dist"] is not None]
        if not ds:
            return None
        return {"n": len(ds), "median_orf_dist": float(np.median(ds)), "mean_orf_dist": round(float(np.mean(ds)), 2)}

    # Assemble final JSON
    out = {
        "meta": {
            "conjecture": "Anthropic Claude Conjecture #278",
            "n_target_loci": len(primary_recs),
            "n_triad_pos": sum(1 for r in primary_recs if r["status"] == "Triad+"),
            "n_triad_neg_mutated": sum(1 for r in primary_recs if r["status"] == "Triad-_mutated"),
            "n_triad_neg_noZa": sum(1 for r in primary_recs if r["status"] == "Triad-_noZa"),
            "n_ctrl_windows": len(primary_ctrls),
            "n_skipped": len(skipped),
            "skipped_sample": skipped[:20],
            "n_unique_flanks_hmm_scanned": n_uniq_flanks,
            "n_flanks_with_hmm_hit_e1e5_s25": n_hmm_pos,
            "n_panel_hmms": 50,
            "source_db_counts": {f"{k[0]}|{k[1]}": v for k, v in sorted(src_counts.items())},
            "family_cohort_counts": {k: dict(v) for k, v in sorted(fam_summary.items())},
            "cohort_balance_audit": cohort_balance,
            "nearest_defense_orf_dist": {
                "Triad+": dist_stats([r for r in primary_recs if r["status"] == "Triad+"]),
                "Triad-_noZa": dist_stats([r for r in primary_recs if r["status"] == "Triad-_noZa"]),
                "Triad-_mutated": dist_stats([r for r in primary_recs if r["status"] == "Triad-_mutated"]),
            },
        },
        "enrichment_analyses": batteries,
        "system_breakdown": system_breakdown,
        "deep_dive_zorya": zorya_dd,
        "deep_dive_capk": capk_dd,
        "deep_dive_small_nuclease_240_270": sn_dd,
        "deep_dive_cyano_250": cyano_dd,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON}")

    # Concise console summary
    pdef = batteries["primary_defense_pm10_orfs_excl_self"]
    print("\n=== PRIMARY DEFENSE-ISLAND ENRICHMENT (±10 ORFs, Annotation∪HMM, excl. self-operon) ===")
    for fam, d in pdef["per_family"].items():
        vs = d["vs_all_Triad_neg"]
        or_s = f"OR={vs['odds_ratio_haldane']:.2f} ({vs['ci95_low']:.2f}-{vs['ci95_high']:.2f}), p={vs['fisher_p']:.4g}" if vs else "n/a"
        print(f"  {fam:28s}  T+={d['counts']['Triad+']:6s}  T-(noZa)={d['counts']['Triad-_noZa']:6s}  T-(mut)={d['counts']['Triad-_mutated']:6s}  | vs all T-: {or_s}")
    cmh_all = pdef["cmh_Triad_pos_vs_all_Triad_neg"]
    print(f"  CMH (vs all T-):   OR={cmh_all['cmh_or']} ({cmh_all['ci95_low']}-{cmh_all['ci95_high']}), p_cc={cmh_all['cmh_p_cc']:.4g}, BD_p={cmh_all['breslow_day_p']}")
    cmh_noz = pdef["cmh_Triad_pos_vs_noZa"]
    print(f"  CMH (vs noZa):     OR={cmh_noz['cmh_or']} ({cmh_noz['ci95_low']}-{cmh_noz['ci95_high']}), p_cc={cmh_noz['cmh_p_cc']:.4g}, BD_p={cmh_noz['breslow_day_p']}")
    cmh_mut = pdef["cmh_Triad_pos_vs_mutated"]
    print(f"  CMH (vs mutated):  OR={cmh_mut['cmh_or']} ({cmh_mut['ci95_low']}-{cmh_mut['ci95_high']}), p_cc={cmh_mut['cmh_p_cc']:.4g}, BD_p={cmh_mut['breslow_day_p']}")
    cmh_cln = pdef["cmh_clean_excl_smallnuc_noZa"]
    print(f"  CMH (clean len):   OR={cmh_cln['cmh_or']} ({cmh_cln['ci95_low']}-{cmh_cln['ci95_high']}), p_cc={cmh_cln['cmh_p_cc']:.4g}, BD_p={cmh_cln['breslow_day_p']}")
    cmh_exc = pdef["cmh_excl_ZorC_CapK_vs_all_Triad_neg"]
    print(f"  CMH (excl Z/CapK): OR={cmh_exc['cmh_or']} ({cmh_exc['ci95_low']}-{cmh_exc['ci95_high']}), p_cc={cmh_exc['cmh_p_cc']:.4g}, BD_p={cmh_exc['breslow_day_p']}")
    tvc = pdef["Triad_pos_vs_CTRL_fisher"]
    print(f"  T+ vs CTRL Fisher: T+={tvc['a_pos_case']}/{tvc['n_case']} ({tvc['rate_case']*100:.1f}%) vs CTRL={tvc['c_pos_ctrl']}/{tvc['n_ctrl']} ({tvc['rate_ctrl']*100:.1f}%), OR={tvc['odds_ratio_haldane']:.2f}, p={tvc['fisher_p']:.4g}")
    nvc = pdef["all_Triad_neg_vs_CTRL_fisher"]
    print(f"  T- vs CTRL Fisher: T-={nvc['a_pos_case']}/{nvc['n_case']} ({nvc['rate_case']*100:.1f}%) vs CTRL={nvc['c_pos_ctrl']}/{nvc['n_ctrl']} ({nvc['rate_ctrl']*100:.1f}%), OR={nvc['odds_ratio_haldane']:.2f}, p={nvc['fisher_p']:.4g}")
    mcn = pdef["Triad_pos_vs_CTRL_paired_mcnemar"]
    print(f"  T+ vs CTRL McNemar (n={mcn['n_pairs']}): case_only={mcn['case_only']}, ctrl_only={mcn['ctrl_only']}, p={mcn['exact_p']:.4g}")

    pmge = batteries["primary_mge_pm10_orfs"]
    print("\n=== PRIMARY MGE ENRICHMENT (±10 ORFs, Annotation∪HMM) ===")
    cmh_m = pmge["cmh_Triad_pos_vs_all_Triad_neg"]
    print(f"  CMH (vs all T-): OR={cmh_m['cmh_or']} ({cmh_m['ci95_low']}-{cmh_m['ci95_high']}), p_cc={cmh_m['cmh_p_cc']:.4g}, BD_p={cmh_m['breslow_day_p']}")
    tmc = pmge["Triad_pos_vs_CTRL_fisher"]
    print(f"  T+ vs CTRL:      T+={tmc['a_pos_case']}/{tmc['n_case']} ({tmc['rate_case']*100:.1f}%) vs CTRL={tmc['c_pos_ctrl']}/{tmc['n_ctrl']} ({tmc['rate_ctrl']*100:.1f}%), OR={tmc['odds_ratio_haldane']:.2f}, p={tmc['fisher_p']:.4g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cmd", choices=["fetch", "analyze", "all"])
    args = parser.parse_args()
    if args.cmd in ("fetch", "all"):
        cmd_fetch(args)
    if args.cmd in ("analyze", "all"):
        cmd_analyze(args)


if __name__ == "__main__":
    main()
