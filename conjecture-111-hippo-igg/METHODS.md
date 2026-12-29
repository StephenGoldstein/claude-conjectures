# Online Methods: Computational Stress Test of Anthropic Claude Conjecture #111 (Common Hippo Heavy-Chain-Only IgG)

This document provides complete primary-data provenance, algorithmic details, exact probes and coordinates, statistical tests, independent adversarial quality-control (QC) revisions, reproducibility instructions, and coded session compute telemetry for the independent computational audit of [Claude Conjectures: Genome Gazing #111](https://conjectures.claude.com/genome-gazing/111) (*"Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids"*, snapshot archived in `data/conjecture_111_snapshot_2026-12-18.txt`).

---

## 1. Primary Datasets and Provenance

All analyses were performed strictly on primary public genome assemblies, uncollapsed whole-genome sequencing (WGS) Logan `c/` contig indexes, raw paired-end RNA-seq reads from AWS SRA Open Data, and RCSB Protein Data Bank (PDB) experimental mmCIF structures.

### 1.1 Reference genome assemblies and extracted `IGH` intervals

| Species | Assembly accession | Contig / Chromosome | Extracted interval (1-based) | Length / Gaps | Role |
|---|---|---|---|---:|---|
| Common hippo (*Hippopotamus amphibius*) | `GCF_030028045.1` (Primary) | `NC_080189.1` (Chr 16) | `187,580,000–188,313,745` | `733,746 bp` (`0` `N`s) | Gap-free `IGH` constant cluster (`G1–G9`, `M/E/A`, `TMEM121`), `IGHJ`, & `CH1` GC |
| Common hippo (*H. amphibius*) | `GCA_030028035.1` (Alt Hap2) | `JASFZM010000003.1` | `1–1,500,000` | `1,500,000 bp` (`0` `N`s) | Full `53`-gene functional `VH` cluster & `G3 (H1)` 4.0-kb homozygosity check |
| Pygmy hippo (*Choeropsis liberiensis*) | `GCA_023065765.1` | `CM041152.1` (Chr 4) | `184,000,000–185,585,493` | `1,585,494 bp` | `8` Chr4 `IGHG` paralogs (`Pyg_G1–G8`) |
| Pygmy hippo (*C. liberiensis*) | `GCA_964059215.1` | `CAXKWH010064426.1` (+ IG scaffolds) | Coding-filtered IG scaffolds | `143 MB` filtered | Ancestral `G1 (H2)` ortholog (`0/327` `CH2` diffs) & `15` functional germline `VH`s |
| Bottlenose dolphin (*Tursiops truncatus*) | `GCF_011762595.1` | `NC_047035.1` | `1–620,000` | `620 kb` | Outgroup `IGH` (`21` functional `VH`s; `ACELPGGP`/`R435` & `APELPGGP`/`H435` `CH2`) |
| Blue whale (*Balaenoptera musculus*) | `GCF_009873245.2` | `NC_045786.1` | `175,650,000–end` | `246 kb` | Cetacean `IGHG` constant-region control |
| Bactrian camel (*Camelus bactrianus*) | `GCF_000767855.1` | `NC_133544.1` | `1–720,000` | `720 kb` | Convergent `VHH` outgroup (`24` functional `VH`s, `3` `FERG`; `APELLGGP` `CH2`) |
| Cattle (*Bos taurus*) | `GCF_002263795.3` | `NC_037348.1` | `1–900,000` | `900 kb` | Ruminant outgroup (`9` functional `VH`s, `1` `Cys47`; `TTEPLGGL` `CH2`) |
| Pig (*Sus scrofa*) | `GCF_000003025.6` | `NC_139389.1` | `136,690,000–137,250,000` | `560 kb` | Suina outgroup (`9` functional `VH`s, `0` `Cys47`; `3/4` `Cys232` `CH2`) |

### 1.2 Whole-genome sequencing (WGS) and RNA-seq datasets

- **Uncollapsed 5-genome WGS audit (Logan S3 `c/` contig indexes):** Three unrelated common hippos (`SRR5663646` [`PRJNA389773`, `TMEM121` `8.4 ka`], `SRR14572852` [`PRJNA399399`, low depth where `TMEM121` dropped out; raw `VH_C47_TGT = 109.7 ka`], `SRR17072457` [`PRJNA767781`, `TMEM121` `6.6 ka`]) and two high-depth pygmy hippos (`SRR13515416` [`PRJNA694317`, `TMEM121` `54.3 ka`], `ERR13148090` [`PRJEB75318`, `TMEM121` `38.0 ka`]).
- **Raw paired-end RNA-seq (`SRR2183469`, `PRJNA293689`):** Adult female common hippo multi-tissue pool (including spleen), Illumina HiSeq 2000 `2 × 90 bp` paired-end (`60,470,753` total read pairs = `120,941,506` reads). Downloaded directly from AWS S3 (`s3://sra-pub-run-odp/sra/SRR2183469/SRR2183469`) and streamed through `fasterq-dump` (`sratoolkit.3.4.1-mac-arm64`) into compiled C k-mer extractors (`scripts/extract_ig_interleaved.c` and `scripts/strict_pe_filter.c`), yielding `2,431,354` IG-enriched pairs (`SRR2183469_ig_R1/R2.fq`) and `1,116,133` strict coding-IG pairs (`SRR2183469_strict_R1/R2.fq`).
- **Tissue-control hippo RNA-seq runs (Logan S3 `c/` and `u/`):** `SRR5642359` (pygmy hippo cell culture), `SRR5642367` (common hippo cell culture), and `SRR8270566` (common hippo skin) were verified via ENA tissue metadata and Logan `u/` scans to contain essentially zero lymphoid/B-cell immunoglobulin expression.

### 1.3 Experimental 3D crystal structures (RCSB PDB)

| PDB ID | Molecule | Resolution | Chains analyzed | Purpose |
|---|---|---:|---|---|
| `7EO0` | Bovine (*Bos taurus*) Fab (`H:Cys47–H:Cys106` disulfide) | `1.95 Å` | `H` (VH), `L` (VL) | Tests whether `Cys47–CDR3` tethering prevents `VL` pairing; measures `H:Met44`/`H:Leu45 ↔ L:Phe102` |
| `1HZH` | Intact human IgG1 b12 (`κ` light chain + full Fc) | `2.70 Å` | `H`, `K` (Fc dimer) | Maps `H1` lower-hinge `EU P232` (`Cα–Cα` `9.90 Å`), `P329` (`H1 P329Q`), and `K409–D399` (`2.60 Å`) |
| `5DK3` | Intact human IgG4 pembrolizumab (`R409` CH3) | `2.30 Å` | `B`, `G` (Fc dimer) | Measures `EU R409–D399` CH3 contact (`2.73–2.99 Å`) for hippo-wide `R409` |
| `1MEL` | Camelid `VHH` `cAb-Lys3` (`F37-E44-R45-G47`) | `2.50 Å` | `A` (VHH) | Reference camelid `FR2` (`G47`/`F37`) packing against `26-aa` `CDR3` (`3.50–3.74 Å`) |

---

## 2. Genomic Locus, EU-Fc, Selection, and Exon GC Audits (`scripts/audit_igh_loci.py`)

1. **Gap & diploid homozygosity verification:** Nucleotide `N` counts were computed directly across `hippo_primary_IGH.fna` (`0` `N`s / `733,746 bp`) and `hap2_s3_start.fna` (`0` `N`s / `1,500,000 bp`). `G3 (H1)` was anchored by its unique `P329Q` (`GGCCTCCAGGCCCCCAT`) motif on the coding (`-`) strand of Primary and compared across a `4,000-bp` window (`-2,500` to `+1,500 bp`, spanning the `1,091-bp` `CH1` deletion breakpoint, mutated `GT→AT` [`ATAAT`] hinge donor, and `CH2–CH3`) against Hap2 (`0/4,000` differences).
2. **Landmark-anchored EU-numbered Fc functional matrix (`results/ighg_eu_fc_matrix.tsv`):** All `17` `642-bp` (`214-aa`) hippo `CH2+CH3` coding sequences (`data/hippo_ighg_fc_cds.fna`: `9` Common `Com_G1–G9` + `8` Pygmy Chr4 `Pyg_G1–G8`) begin at `EU 232` immediately following the phase-1 splice codon `A231`. Functional positions (`pos232`, `I253`, `N297`, `H310`, `K322`, `EU 327–331`/`P329`, `T366`, `M368`, `D399`, `F405`, `Y407`, `R409`, `H435`) are extracted using conserved local sequence landmarks so internal `1-aa` indels (such as `Pyg_G3`'s `1-aa` deletion upstream of `N297`, correctly yielding `N297=N`, `H310=H`, `K322=K`, `GLKAP`) never shift coordinate assignments. Outgroup lower-hinge `231–238` and `H435` motifs were extracted directly from Dolphin (`ACELPGGP`/`R435` + `APELPGGP`/`H435`), Camel (`2× APELLGGP`, `H435`), Cattle (`TTEPLGGL`), and Pig (`3/4` `Cys232`, `H435`).
3. **Purifying selection (`dN/dS`):** Pairwise `dN`, `dS`, and $\omega = d_N / d_S$ between `Com_G3_H1` and each common hippo `IGHG` paralog were computed via exact unweighted Nei–Gojobori (1986) path averaging with Jukes–Cantor correction ($d = -\tfrac{3}{4}\ln(1 - \tfrac{4}{3}p)$, guarding $p = 0 \Rightarrow d = 0.0$) across both full `CH2+CH3` (`214` codons) and `CH3` alone (`104` codons).
4. **Ancestral `G1 (H2)` cross-species conservation:** `G1 (H2)` was located on the coding strand of `hippo_primary_IGH.fna` via `PELLRKPRVFSFPP`, its four upstream phase-1 tandem Cys-rich hinge exons (`AG...G|GT[AG]A[CG]`) were extracted (`60 + 33 + 42 + 54 bp`, `18` total cysteines), and its `327-bp` `CH2` exon and `125-bp` upstream intron were aligned to pygmy hippo `GCA_964059215.1` (`CAXKWH010064426.1`), yielding `0/327` (`0.0%`) coding differences versus `2/125` (`1.60%`) intronic differences.
5. **Exon GC% profiling:** All `7` conventional common hippo `CH1` exons (`294 bp` each, anchored at `CCTC[CT][GA]TCACGG|CCTCCGCCACGG|CCTCCATCACGG|CCTCCGTCACGG|CCTCTGTCACGG` through `GT[GA]AG`) were scored for both full-exon GC% (`64.29–69.05%`; `67.35–69.05%` across active `G2/G4–G8`) and `5′` 90-bp junction-window GC% (`66.7–73.3%`; `71.1–73.3%` across active `G2/G4–G8`), and compared directly to `H1 CH2` (`61.21%` full, `63.3%` `5′` 90-bp).

---

## 3. Comparative Germline `VH` & Uncollapsed 5-Genome WGS Audits (`scripts/audit_comparative_vh.py`, `scripts/wgs_hippo_audit.c`)

1. **6-species functional germline `VH` census (`data/germline_vh_comparative.fna`):** Functional `VH` exons were extracted from Common Hippo Hap2 (`n = 53`), Pygmy Hippo `GCA_964059215.1` (`n = 15`), Bottlenose Dolphin (`n = 21`), Bactrian Camel (`n = 24`), Cattle (`n = 9`), and Pig (`n = 9`). Each sequence is translated in its minimum-stop reading frame (`trans_best_frame`, correctly recovering frame-1 `PygmyHippo_VH13`) and scored at Kabat `FR2` positions `37`, `44`, `45`, and `47` via `W([A-Z])RQ[A-Z][PGAS][GRW][KQREN]([A-Z])([A-Z])[EQDKH]([A-Z])` (capturing `R42`/`W42` outgroup variants in Dolphin and Camel). Direct `3′` `CACAGTG` RSS auditing on all `20` common hippo `Cys47` `VH`s confirms `19/20` exact `CACAGTG` heptamers within `35 bp` of the `3′` coding end. Enrichment of `Cys47` in Common Hippo (`20/53 = 37.7%`) versus each outgroup and the pooled outgroup (`2/78 = 2.6%`) was tested by exact two-sided Fisher's test (`scipy.stats.fisher_exact`, *P* = `1.21 × 10⁻⁷`).
2. **Uncollapsed 5-genome WGS copy-number audit (`scripts/wgs_hippo_audit.c`):** Compiled with `clang -O3`, `wgs_hippo_audit.c` streamed compressed Logan `c/` WGS contigs (`curl | zstd -dc`) for 3 common and 2 pygmy hippos and summed exact bidirectional k-mer contig depths (`ka:f`) for `H1` (`CH1` deletion breakpoint, `GT→AT` hinge, `A93`, `P329Q`), `G1 (H2)` (`CH2` core, `Hinge 1`), `VH_C47_TGT`, `VH_W47_TGG`, `VH_Y47_TAC`, and single-copy control `TMEM121`. Normalizing `sum(ka)` to `TMEM121` quantifies uncollapsed germline copy number (`33.7×` & `18.1×` in Common #1/#3 vs `0.0×` in deep `54.3×`/`38.0×` Pygmy #1/#2; `Common #2` `SRR14572852` had `TMEM121 = 0` at low depth with `109.7 ka` raw `VH_C47_TGT`; `data/wgs_5genome_logan_audit.txt`).

---

## 4. Raw Paired-End `SRR2183469` Repertoire & Zero-Hop `FR2` Audits (`scripts/audit_srr2183469_repertoire.py`)

### 4.1 Read extraction, deduplication, and junction classification
1. **Two-stage C k-mer extraction:** All `60,470,753` interleaved read pairs from `SRR2183469` were filtered with `scripts/extract_ig_interleaved.c` (`k = 15`, `≥ 2` hits against `113` hippo IG references → `2,431,354` pairs) and `scripts/strict_pe_filter.c` (coding-only IG references → `1,116,133` pairs). For unbiased `FR2`/`VH` recovery prior to strict filtering, `scripts/extract_all_vh_fr2.c` performed 6-frame translation directly across all `2,431,354` IG-enriched pairs (`9,129` raw `FR2` pairs, `86,229` raw `VH` pairs = `59,694` unique deduplicated `VH` pairs).
2. **Exact pair deduplication:** All read-pair counts in `audit_srr2183469_repertoire.py` were strictly deduplicated on canonical unordered mate sequence tuples `min((s1, s2), (s2, s1))` (`67,366` seed-matched unique pairs), eliminating PCR duplicates.
3. **Isotype, allele, `G1 (H2)`, and `M1` classifiers:** Spliced constant junctions were classified on exact phase-1 exon start motifs: `H1` (`J→CH2`, `CCTG[CT]GAGA[CT]C[CT]`), conventional IgG (`HNG→CH2` ending in `TGCCCAG`/`TGTCCAG`, and `J→CH1` at `CCTC[CT][GA]TCACGG|CCTCCGCCACGG`), `IgM` (`J→IGHM` at `CGAGCCCATCCT[CA]CC`), and `G1 (H2)` (`J→Hinge` / `Hinge→CH2`, directly verified on single pair `SRR2183469.29634327`). `CH2` allele `A93` (`CACCTGCTTAGTGG`) vs `G93` (`CACCTGCTTGGTGG` et al.), `P329Q` (`AAGGGCCTCCAGGCCCCCAT`) vs `P329`, and membrane `CH3→M1` (`TCTCCGGAACTGCTCCTG`) / `H1_M1` (`CGACGCCCAGGAAGGGGAGCTGGACGGGCTGTGGACA`, verified at `0/90` mm on both `M1` reads and `0/180` across the full `CH3+M1` pair `SRR2183469.369325` vs `≥2/90` [`≥3/180`] to all 8 other common hippo paralogs) were scored independently on each mate.

### 4.2 `WGxG`-anchored somatic neo-hinge `J`-insertion audit (pair-level & clone-collapsed)
- Direct inspection of `hippo_primary_IGH.fna` (`455–475 kb` coding strand) identified three functional germline `IGHJ` genes (`WGQGLSVTVSS`, `WGHGLRVFVST`, and `WGRGIPVTVTS`), all spanning **exactly `33 bp` (`11 aa`) + `1 bp` splice `G` (`34 bp`)** from `WGxG` (`TGGGG[ACGT]{4}GG[ACGT]`) to the constant exon boundary.
- **Unified `parse_j_junction(pre)` classifier:** Whenever `WGxG` is present in the upstream `J` sequence `pre`, exact distance `len(pre) - wg_start == 34` (ending in `G`) is scored `CLEAN`, while `37 ≤ rem ≤ 96` (ending in `G`) extracts the exact somatic insert `pre[wg_start + 33 : -1]` (`3–60 bp`), simultaneously eliminating false `WGHGLRVFVST` frameshifts and capturing tandem `VTVSS + intron + VTVSS` duplications. For shorter reads starting downstream of `WGxG`, a `VTVSS`/`VFVST` fallback (`RE_J_END`/`RE_J_INS_FALL`) handles clean and inserted junctions while excluding `WGHGLR` internal matches (`GTCTCCGGG...GTCTCCACAG`) and `CDR3` upstream hits.
- **Intron & stop-codon filtering:** All reads ending in or containing unspliced `G9`/paralog intron motifs (`CCCCTCCCAG`, `CCTCCCAG`, `CCCTCCCAG`, `CCCCCCCCAG`, `CCCATCAG`, `CCCATTAG`) are classified as `INTRON_CH2` and excluded. Productive in-frame insertions require both `len(ins) % 3 == 0` AND absence of internal stop codons (`"*" not in trans(ins, 0)`).
- **Symmetric clone collapsing:** Every `J→C` pair across `H1`, `CONV_IgG`, and `IgM` was keyed strictly *upstream* of the `J`-junction (`A:<15-bp C+12bp CDR3_5′>` if `YYC` appeared on either mate, else `W:<18-bp directly upstream of WGxGT>`), assigning each clone its dominant junction status (`clean`, `inframe`, or `fs`). Frame bias was evaluated by exact two-sided binomial test against $p_0 = 1/3$ (`scipy.stats.binomtest`); cross-isotype enrichment was evaluated by exact two-sided Fisher's test (`data/neohinge_clones.tsv`).

### 4.3 `CDR3` remodeling and zero-hop single-molecule 3-isotype `FR2` + codon-NW `R/S` SHM audit
1. **Unique `CDR3` distributions:** Complete translated `CDR3` loops (`[YF][YF]C([A-Z]{3,38})WG[A-Z]G`) physically linked to `J→CH2` (`H1`, `n = 45`), `J→CH1` (`CONV_IgG`, `n = 92`), or `J→IGHM` (`IgM`, `n = 68`) were deduplicated by exact amino-acid sequence and compared via two-sided Mann–Whitney *U* tests (length) and two-sided Fisher's tests (`1-Cys` prevalence).
2. **Zero-hop single-molecule physical `FR2` linkage (`data/zero_hop_3iso_clones.tsv`):** Because `SRR2183469` has a `198-bp` median insert size (`5–95% = 149–237 bp`, `~18-bp` inter-mate gap), multi-hop `FR3` de Bruijn graphs collapse across shared germline `DTAVYYC` hubs. Restricting `FR2` attribution strictly to **zero-hop** single physical cDNA molecules (combining (i) clone-unique `15–18 bp` `CDR3_5′ ↔ FR2` physical pairs (`≥ 85%` consensus, canonical `G[KQR]` core regexes `RE_FR2_A/B/C`) and (ii) direct `J→C ↔ FR2` pairs deduplicated at Hamming `≤ 3` over `45 bp`) yielded `n = 19` `H1`, `n = 13` `CONV_IgG`, and `n = 10` `IgM` independent clones with `0` assembly hops, `0` false-positive `FR2` hits, and `0` cross-isotype ambiguity.
3. **Codon-level Needleman–Wunsch germline alignment & `R/S` SHM:** Each zero-hop clone's `FR2` (`pos. 43–49`) + `CDR2` (`pos. 50–66`) nucleotide read (`≥ 45 bp` aligned) was aligned against all `53` Common Hippo Hap2 germline `VH` genes using an exact semi-global codon-level Needleman–Wunsch DP aligner (`exact codon = +3`, `synonymous = +2`, `nonsynonymous = -1`, `codon indel = -4`, free `3′` germline overhang). This aligns somatic `CDR2` indels (specifically two `2-aa` `CDR2` indels in `CONV_IgG` clones `CAKCSG` and `JC_6`) in exact codon register without generating artificial frameshift mismatches, scoring `FR2` (`pos. 43–49`) and `CDR2` (`pos. 50–66`) `R/S` ratios cleanly across all 3 isotypes (`H1` `FR2 R/S = 12/12 = 1.00` vs `CONV_IgG` `3/15 = 0.20`, Fisher *P* = `0.0493`; `H1` `CDR2 R/S = 98/29 = 3.38`, *P* = `0.0109` vs `H1` `FR2`).

---

## 5. 3D Crystal Structure Measurements & Rendering (`scripts/audit_3d_structures.py`, `scripts/render_7eo0_1hzh_3d.py`)

All heavy-atom distances were computed directly from RCSB `.cif.gz` coordinates via `Bio.PDB.MMCIFParser` (`Biopython 1.88`, `NumPy 2.5.4`), excluding hydrogen atoms:
- **`PDB: 7EO0` (Cattle Fab):** `H:Cys47.SG–H:Cys106.SG = 2.04 Å`; core `VH–VL` contacts to conserved `L:Phe102` (excluding a disordered N-terminal tail `L:Ala4` crystal contact at `1.52 Å`) = `2.91 Å` (`H:Leu45.CB–L:Phe102.CD2`), `3.79 Å` (`H:Met44.CE–L:Phe102.O`), and `4.19 Å` (`H:Cys47.N–L:Phe102.CE1`, with `H:Cys47.SG` `6.56 Å` from `L:Thr98.O`); `63` `VH–VL` residue pairs `≤ 4.5 Å`.
- **`PDB: 1HZH` (Intact IgG1 Fc, chains `H` & `K`):** `EU P232` (`auth 245`) `Cα–Cα = 9.90 Å`; `EU L234` `Cα–Cα = 7.37 Å` (lower-hinge loop `C226–L234` `Cα` B-factors `162–199 Å²`; canonical `C229–C229` `Cα–Cα = 15.45 Å`); `EU P329` (`auth 348`) `Cα–Cα = 23.89 Å`; `EU K409–D399` minimum heavy-atom distance = `2.60 Å` (`H→K`) / `3.01 Å` (`K→H`).
- **`PDB: 5DK3` (Human IgG4 Fc, chains `B` & `G`):** `EU R409–D399` = `2.73 Å` (`B→G`) / `2.99 Å` (`G→B`).
- **`PDB: 1MEL` (Camelid `VHH` `cAb-Lys3`, chain `A`):** `G47 ↔ A:Leu113 (CDR3) = 3.74 Å`; `F37 ↔ A:Ala97 (CDR3) = 3.50 Å`.

Ray-traced 3D structural panels (`figures/1hzh_h1_fc_3d.png`, `figures/7eo0_cys47_fr2_3d.png`) and portable PyMOL sessions (`figures/1hzh_h1_fc.pse`, `figures/7eo0_cys47_fr2.pse`) were rendered headlessly via `scripts/render_7eo0_1hzh_3d.py` (`ray=1`, neutral `/tmp/` cache staging so zero local paths appear inside `.pse` binaries), with 2D anchor coordinates exported to `figures/3d_anchors.json`.

---

## 6. Independent Adversarial QC Revisions

Following initial pipeline completion and drafting, a fresh-context adversarial QC subagent (`qc-c111-1`) independently re-executed all four audit scripts, verified primary read-level evidence for every claim, inspected all `42` zero-hop clones and all three PNG figures, and scanned all `37` repository files (including `.pse` binaries) for personal/path leaks. Every critical, moderate, and minor finding was resolved:
1. **`WGxG`-anchored `IGHJ` junction parsing & exon–intron tandem-duplication mechanism:** QC discovered that our initial `RE_J_INS` regex matched inside the second germline `IGHJ` (`WGHGLRVFVST`: `GTCTCCGGG`), creating false `14-bp` frameshifts on `CONV_IgG`/`IgM`, while `RE_J_END` hid `34` `H1` `VTVSS+intron+VTVSS` tandem duplications inside `J_CH2_CLEAN`, and that germline `IGHJ` intron `+15..+21` is `TCCAGG` (not a cryptic `+21 bp` splice donor). Rebuilding `parse_j_junction()` on the exact `34-bp` `WGxG` anchor, excluding `CCCCCCCCAG` `G9` intron reads and internal stop codons (`*`), yielded cleaner and stronger `H1` neo-hinge enrichment (`7.03%` pairs / `7.83%` clones vs `1.34%` Conv / `0.75%` IgM; *P* = `3.8 × 10⁻¹²` & `2.8 × 10⁻¹⁷`) and pinpointed the somatic AID-mediated exon–intron tandem-duplication mechanism.
2. **Codon-level Needleman–Wunsch alignment for `CDR2` indels:** QC identified genuine `2-aa` somatic `CDR2` indels in two `CONV_IgG` zero-hop clones (`CAKCSG`, `JC_6`) that caused ungapped `zip()` to fabricate `28` `c2R` mutations. Switching to exact semi-global codon-level NW corrected `CONV_IgG` to `FR2 R/S = 3/15 (0.20)` and `CDR2 R/S = 57/17 (3.35)`, rendering `H1` vs `CONV_IgG` `FR2` `R/S` directly significant (`12/12` vs `3/15`, *P* = `0.0493`).
3. **Landmark-anchored EU-Fc extraction & outgroup/provenance precision:** Anchored `extract_eu_motifs()` on local conserved motifs (fixing `Pyg_G3`'s `1-aa` indel shift), fixed `h1_hinge_donor_check` (`"ATAAT"`), corrected Dolphin `FcRn` (`H435 / R435` across its 2 IgGs) in Figure 1b, corrected Pygmy `VH` provenance (`GCA_964059215.1`), added multi-frame + `[GRW]` `FR2` translation and direct `CACAGTG` RSS verification (`19/20`), corrected `1MEL` chain labels (`A:Leu113`/`A:Ala97`), updated `H1_M1` mismatch counts to `0/90` (`0/180` pair) vs `≥2/90` (`≥3/180`), reconciled all prose numbers to `results/*.json`, and resolved all figure footnote placements (`Fig. 1b/c`, `Fig. 2a/b`, `Fig. 3a/b/c`).

---

## 7. Visualization Standards (`scripts/make_figures.py`)

Figures 1–3 (`figures/fig1_igh_loci_and_fc_evolution.{png,svg}`, `figures/fig2_repertoire_and_neohinge.{png,svg}`, `figures/fig3_vh_evolution_fr2_and_3d.{png,svg}`) were generated at `300 DPI` (PNG) and editable vector SVG (`svg.fonttype = none`) using `scripts/_pub_style.py` (`Python 3.12+`, `matplotlib`, `numpy`, Arial/Helvetica/DejaVu Sans typography, pure white `#FFFFFF` background, dark ink `#111827`/`#000000`, bold uppercase panel letters `A`–`C`, centered bold titles, open top/right spines, zero gridlines, and frameless legends). Every figure reads all values dynamically from `results/*.json`, `results/ighg_eu_fc_matrix.tsv`, and `figures/3d_anchors.json`, uses the locked colorblind-safe semantic palette (`#C2410C` vermilion = `H1`/`Cys47`, `#0F766E` teal = conventional IgG/controls, `#1D4ED8` indigo = `IgM`/`G1 (H2)`/`P329Q`), passes programmatic `verify_min_font(fig, min_pt=11.8)` validation and `pub_style_audit.py` (0 violations), replays bit-for-bit deterministically across consecutive runs, and passed high-resolution visual inspection.

---

## 8. Session and Computational Telemetry

This audit was executed interactively via Antigravity CLI (`session-c111-main`; human-readable model: Gemini 4 Neon, XHigh/High) and independently audited by a fresh-context adversarial QC subagent (`qc-c111-1`; Gemini 4 Neon, High). Exact execution, token, and tool-call telemetry extracted directly from the JSONL transcripts (`scripts/extract_telemetry.py`, sliced from the initial Conjecture #111 prompt through QC revision & final verification):

| Component | Window (UTC) | Active span | Inference calls | Tool calls | Uncached input | Cache reads (hit %) | Output tokens |
|---|---|---:|---:|---:|---:|---:|---:|
| Main session (`session-c111-main`, incl. QC revisions)* | `2026-12-19 06:52–19:05` | `~105 min`† | `198` (+1 cp) | `261` | `1,325,763` | `54,991,297` (`97.65%`) | `565,003` |
| Adversarial QC subagent (`qc-c111-1`) | `2026-12-19 18:34–18:46` | `12.2 min` | `23` | `47` | `266,492` | `3,833,977` (`93.50%`) | `70,828` |
| **Combined end-to-end total (main + QC agent)** | N/A | **`~117 min`** | **`221` (+1 cp)** | **`308`** | **`1,592,255`** | **`58,825,274` (`97.36%`)** | **`635,831`** |

*\*Main-session breakdown: `183` XHigh calls (`853,372` uncached, `48.65M` cache reads [`98.28%`], `495,151` output) + `15` High calls (`460,248` uncached, `5.84M` cache reads [`92.69%`], `59,916` output) + `1` compaction checkpoint (`12,143` uncached, `503,378` cache reads, `9,936` output). Tool-call breakdown (main): `run_command`: 158, `manage_task`: 34, `read_file`: 30, `edit_file`: 19, `write_file`: 10, `update_steps`: 8, `search_web`: 1, `invoke_subagent`: 1; (QC agent): `read_file`: 28, `run_command`: 16, `manage_task`: 2, `send_message`: 1.*  
*†Main-session wall-clock spanned `12.2 h` (`22:52–11:05 PST`) including an overnight pause between initial exploration (`81.0 min` active) and morning drafting + QC revisions (`~24 min` active; the script's raw per-turn active span includes idle wait before the overnight pause).*

### Data throughput
- **Raw paired-end RNA-seq (`SRR2183469`):** `60,470,753` read pairs (`~4.8 GB` `.sra` streamed and deleted post-extraction; `2,431,354` IG-enriched pairs; `1,116,133` strict pairs).
- **Logan S3 `c/` & `u/` indexes (`9` runs):** `5` hippo WGS `c/` runs (`SRR5663646`, `SRR14572852`, `SRR17072457`, `SRR13515416`, `ERR13148090`) + `4` hippo RNA-seq `c/`/`u/` runs (`SRR2183469`, `SRR5642359`, `SRR5642367`, `SRR8270566`).
- **Genomic & structural references:** `9` Cetartiodactyla genome intervals (`~7.4 Mb` targeted `IGH` + `143 MB` filtered pygmy `GCA_964059215.1`) and `4` RCSB `.cif.gz` crystal structures (`1.10 MB` compressed).

---

## 9. Code, Data Manifest, and Reproducibility

All `4` compiled C programs (`284` LOC), `1` cache-builder shell script (`63` LOC), `9` portable Python scripts (`3,039` LOC, zero hardcoded personal paths), `1` self-contained interactive walkthrough (`explainer.html`, zero external dependencies), `6` archived data files (`data/`), and `5` machine-readable results files (`results/`) live under `conjecture-111-hippo-igg/`. External caches are resolved via `C111_CACHE` (`scripts/_paths.py`).

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/wgs_hippo_audit.c` | C (83) | Uncollapsed bidirectional k-mer `sum(ka)` scanner for 5 hippo Logan `c/` WGS genomes |
| `scripts/extract_ig_interleaved.c` | C (65) | Streaming 15-mer paired-end IG read extractor (`fasterq-dump --stdout --split-spot` pipe) |
| `scripts/strict_pe_filter.c` | C (30) | High-specificity coding-IG paired-end FASTQ filter |
| `scripts/extract_all_vh_fr2.c` | C (106) | Unbiased 6-frame `FR2`/`VH` paired-end extractor across all `2.43M` IG-enriched pairs |
| `scripts/build_cache.sh` | Bash (63) | Fetches the 8 pinned NCBI nuccore `IGH` intervals (Section 1.1) and 4 RCSB PDB `.cif.gz` crystal structures (Section 1.3) into `C111_CACHE` for clean-checkout replay |
| `scripts/_paths.py` | Py (20) | Portable path & `C111_CACHE` resolver |
| `scripts/_pub_style.py` | Py (159) | Publication figure style, dark-ink palette, & `>= 11.8 pt` font validator |
| `scripts/audit_igh_loci.py` | Py (434) | Diploid `IGH` gap/homozygosity, landmark EU-Fc matrix, `G1 (H2)` hinges, `dN/dS`, & exon GC% |
| `scripts/audit_comparative_vh.py` | Py (201) | 6-species germline `VH` `Cys47`/`FR2` + RSS census, Fisher tests, & 5-genome WGS ratio parser |
| `scripts/audit_srr2183469_repertoire.py` | Py (900) | Unified `SRR2183469` share, `A93` linkage, `M1`/`G1`, `WGxG` neo-hinges, `CDR3`, & zero-hop `FR2`/codon-NW SHM |
| `scripts/audit_3d_structures.py` | Py (194) | Quantitative mmCIF distance measurements on `7EO0`, `1HZH`, `5DK3`, and `1MEL` |
| `scripts/render_7eo0_1hzh_3d.py` | Py (240) | Headless PyMOL ray-tracer for `1HZH` & `7EO0` panels + leak-free `.pse` sessions + `3d_anchors.json` |
| `scripts/make_figures.py` | Py (704) | Generates verified `≥ 11.8 pt` publication-grade Figures 1–3 (`PNG` 300 DPI + `SVG`) |
| `scripts/extract_telemetry.py` | Py (187) | Reproducible extraction of session time, token/cache counts, tool calls, and LOC inventory |
| `explainer.html` | HTML/JS | Self-contained interactive walkthrough embedding verified `results/` + `data/` tables and Figures 1–3 |

```bash
# 1. Compile C paired-end and WGS scanners
clang -O3 conjecture-111-hippo-igg/scripts/wgs_hippo_audit.c -o wgs_hippo_audit
clang -O3 conjecture-111-hippo-igg/scripts/extract_ig_interleaved.c -o extract_ig_interleaved
clang -O3 conjecture-111-hippo-igg/scripts/strict_pe_filter.c -o strict_pe_filter
clang -O3 conjecture-111-hippo-igg/scripts/extract_all_vh_fr2.c -o extract_all_vh_fr2

# 2. Populate C111_CACHE with the 8 pinned NCBI reference IGH intervals, then re-run audits
export C111_CACHE=/path/to/c111_cache
bash conjecture-111-hippo-igg/scripts/build_cache.sh
python3 conjecture-111-hippo-igg/scripts/audit_igh_loci.py
python3 conjecture-111-hippo-igg/scripts/audit_comparative_vh.py
python3 conjecture-111-hippo-igg/scripts/audit_3d_structures.py
python3 conjecture-111-hippo-igg/scripts/audit_srr2183469_repertoire.py

# 3. Render 3D PyMOL panels and verified >= 11.8 pt Figures 1-3
python3 conjecture-111-hippo-igg/scripts/render_7eo0_1hzh_3d.py
uv run --with matplotlib --with numpy --with scipy --with pillow python3 conjecture-111-hippo-igg/scripts/make_figures.py

# 4. Recompute coded session + QC telemetry
python3 conjecture-111-hippo-igg/scripts/extract_telemetry.py /path/to/main_transcript.jsonl \
    --subagent qc-c111-1:/path/to/qc_transcript.jsonl
```
