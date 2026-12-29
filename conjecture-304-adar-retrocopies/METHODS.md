# Online Methods: Computational Audit of Anthropic Claude Conjecture #304

**Target Conjecture:** [Claude Conjectures: Genome Gazing #304](https://conjectures.claude.com/genome-gazing/304) (*"RNA edits made by ADAR may be inherited as DNA changes in some human retrocopies"*, archived verbatim in [`data/conjecture_304_snapshot_2026-12-22.txt`](data/conjecture_304_snapshot_2026-12-22.txt)).  
**Execution Date:** 2026-12-22 (4-worker parallel swarm + stall monitor + coordinator synthesis + independent fresh-context QC).  
**Reproducibility Policy:** Every reported metric, statistic, and figure panel is computed deterministically from primary public genomic, epigenomic, transcriptomic, and long-read sequencing datasets via `9` compiled C scanners (`3,054` LOC), `1` tiered cache-builder & compiler script (`83` LOC), and `8` portable Python scripts (`8,610` LOC) under `scripts/` (zero hardcoded personal paths; external caches resolved via `C304_CACHE` in `scripts/_paths.py`).

---

## 1. Software Environment & Primary Public Datasets

### 1.1 Environment
- **OS & Tools:** macOS (Apple Silicon `arm64`), `cc` (`clang` / `gcc`, `-O3`), `curl`, `uv`, `minimap2`, `samtools`, `RNAfold` (ViennaRNA), `pyhmmer`.
- **Python Stack:** Python `3.14` via `uv run` (`biopython`, `edlib`, `matplotlib`, `numpy`, `pandas`, `py2bit`, `pyhmmer`, `requests`, `scipy`, `viennarna`).

### 1.2 Primary Public Datasets Audited

| Pillar / Dataset | Accessions / Source | Scale Audited | Role |
|---|---|---|---|
| **Human GRCh38, GENCODE v44 & Primate Outgroups** | `GCF_000001405.40`, GENCODE v44 GTF, UCSC `ucscRetroAli9` / `ucscRetroInfo9` & `rmsk`, Ensembl `EPO_EXTENDED` (21+ primates), Loyfer et al. 2023 human WGBS (6 primary tissues) | `14,364` retrocopies (`4,381` genes) → `96` hairpin loci (`23,731` sites) + `229` unpaired Alu + `222` nonrepetitive controls | Independent human hairpin discovery, 21-primate polarization, leave-top-genes-out, ADAR1 biochemistry, Follow-up #2 CpG restoration & in vivo WGBS methylation |
| **Primary Human RNA-seq & ADAR1-KO/KD/E912A-KI** | `SRP040525`, `SRP125954`, `SRP295571` (H9 WT/ADAR1-KD); `SRP317795` (Oocyte GV/MII); `GSE293278` (HAP1 WT/ADAR1-KO/`ADAR1-E912A-KI`); `GSE99249` (HEK293T WT/KO); `PRJNA1274714` (RPE-1); REDIportal v3 (`15.68M` sites) | `15` primary SRA runs (`>548M` read spots), `2,676` unique parent hairpin adenosines | Direct parent-mRNA editing verification, catalytic-dead `E912A-KI` mismapping control, joint `(gene × trinuc × pair_state)` CMH tests, leave-top-genes-out, Follow-up #2 germline editing |
| **De Novo LINE-1 Retrocopies & Human Pangenome** | `PRJNA1197453` (5 Dox-induced RPE-1 PacBio Revio HiFi clones: `Dox_E2`, `Dox_A3`, `Dox_A6`, `Dox_C4`, `Dox_C3`); HPRC v2.1 (`464` haplotypes), HGSVC3, gnomAD-SV (`126k+` alleles) | `12.66M` HiFi CCS reads (`39` clone-private de novo + `9` shared retrocopies); `96/96` GRCh38 hairpin loci | Direct *de novo* LINE-1 retrocopy substitution audit and modern human population polymorphism check |
| **Rhesus *ZNF669*, 8 Mammal Pairs & Retrotransposon Subfamilies** | Rhesus `GCF_003339765.1` (`NC_041754.1:1.90 Mb`) & `GCF_049350105.2`, Cynomolgus `GCF_037993035.2`, Cattle, Camel, Rabbit, Horse (*E. przewalskii* outgroup), Dog, Rat (*R. rattus* outgroup); GRCh38 `AluY` (`114,649`) & `L1HS` (`298`) | `5` RNA + `67` DNA *ZNF669* copies; `101,943` young mammal insertions → `2,846` RNA hairpins + `196` DNA controls; `7` SINE/LINE families | Rhesus *ZNF669* phylogenetic & four-gamete independence tests; cross-mammal APOBEC3 vs. ADAR1 & 35-nt spacing peak; Follow-up #1 ADAR-seeded subfamilies & `L1HS` stop-codon audit |
| **43-Genome ADAR-Loss Panel & Single-Molecule Long Reads** | `16` ADAR+ animals (`4` free-living flatworms, `5` ADAR+ nematodes, `3` ctenophores, `4` others), `17` ADAR− animals (`10` Neodermata, `3` Clade III filaria, *S. ratti*, `2` Clade I nematodes, *T. adhaerens*), `7` plants, `3` fungi; PacBio HiFi/ONT UL (`SRR34474420`, `SRR27325392`, `SRR31026025`, `SRR18516525`) | `43` genomes (`2,802 Mb` young repeats, `11.3 Mb` young ≤5 kb hairpins); `80` single-copy-flanked chromosomal loci (`832` spanning reads) | HMM + 6-frame genomic ADAR verification, hairpin-normalized ADAR-loss depletion, head-to-head *F. hepatica* vs. *S. mediterranea* confound falsification, 100% long-read chromosomal confirmation |

---

## 2. Pillar 1: Human Retrocopy Hairpins, Primate Polarization & Follow-up #2 (`scripts/audit_human_retro.py`)

1. **Retrocopy & mature-mRNA hairpin discovery (`--stage discover`):** Merged UCSC GRCh38 RetroGenes v9 (`ucscRetroAli9` / `ucscRetroInfo9`) with GENCODE v44 processed pseudogenes across `4,381` mature `protein_coding`/`lncRNA` parent genes (`14,364` deduplicated retrocopies). Detected inverted-repeat hairpins within spliced mature parent mRNAs (`≥35` paired nucleotides, arms `<3 kb` apart) verified structurally via ViennaRNA (`RNAfold`), collapsing `6` DNA-duplicated retrocopies to yield `96` independent hairpin loci (`93` with `≥10` scorable polarized sites across `50` genes: `16` two-arm / `11` genes, `77` one-arm / `44` genes), plus `229` unpaired-Alu (`171` genes) and `222` nonrepetitive (`222` genes) matched controls (`data/human_retrocopy_hairpins.tsv`, `data/human_hairpin_sites.tsv`).
2. **21-primate `EPO_EXTENDED` polarization & symmetric masking (`--stage polarize`):** Extracted orthologous parent-gene and retrocopy sequences across Ensembl `EPO_EXTENDED` (21+ primates) and macaque outgroups (`Mmul_10` / `T2T-MFA8v1.1`). Polarized every substitution (`A→G`, `T→C`, `G→A`, `C→T` on mRNA strand), excluding low-complexity sites and applying symmetric non-CpG / non-CpA-TpG masking (`is_cpg_parent==0 & is_cpg_ancestral==0 & is_cpa_or_tpg==0`) to eliminate ancestral parent-branch CpG deamination bias (alongside sensitivity checks for 3-way CpG exclusion, macaque-only outgroup, and CpG-included sets).
3. **Robustness, ADAR1 biochemistry & Follow-up #2 WGBS (`--stage analyze`):** Evaluated copy- and gene-level bootstrap 95% CIs, 1-copy-per-gene Wilcoxon signed-rank tests, leave-top-`k`-genes-out (`k = 1, 2, 3, 5, 7, 10, 14`), `5′`/`3′` neighbor enrichment (Fisher's exact), ViennaRNA dsRNA pairing state (`A:C` mismatch vs. symmetric `U:G` `T→C` control; `A:U` vs. `U:A`), structural-disruption periodicity (`32–38 nt` / `24–28 nt`), dense cluster counts (`P < 10⁻⁴`, `10⁻³`, `10⁻²`), insertion-time primate ortholog sharing (`≥88%` ID), and Follow-up #2 `CpA→CpG` restoration stratified by opposite-strand pairing (`CpA_opp_CpG_AC` vs. `CpA_opp_UpG_AU` vs. `TpG_opp_CpG_TC_ctrl`). In vivo DNA methylation of restored retrocopy CpGs versus intact ancestral Alu CpGs was quantified across `6` primary human tissues from Loyfer et al. 2023 WGBS (`data/human_cpg_restoration.tsv`, `data/human_cpg_restoration_wgbs_sites.tsv`).

---

## 3. Pillar 2: Primary RNA-Seq Editing, ADAR1-KO/E912A-KI & *De Novo* LINE-1 (`scripts/audit_rna_editing.py`)

1. **Dual-mode alignment across `15` primary SRA runs (`>548M` spots):** Streamed reads from H9 hESCs (`SRP040525`, `SRP125954`, `SRP295571`, including matched WT `SRR1203776` vs. ADAR1-KD `SRR1203782`), human oocytes (`SRP317795`, GV + MII), HAP1 (`GSE293278`: WT `SRR32907292`, ADAR1-KO `SRR32907285`, catalytically dead `ADAR1-E912A-KI` `SRR32907287`), HEK293T (`GSE99249`: WT vs. ADAR1-KO), and RPE-1 (`PRJNA1274714`), plus full `REDIportal v3` (`15.68M` sites; `2,259/2,676` parent hairpin adenosines matched). Every condition was evaluated in two concordant modes: `strict4` (4-letter full-GRCh38 alignment, `MAPQ ≥ 10`) and `rescue3` (hyper-editing-aware 3-letter mate-anchored alignment with explicit retrocopy-vs-parent competitive scoring, `min_cov ≥ 10`, non-`A→G` error QC `0.006%–0.068%`).
2. **Confound-controlled & leave-top-genes-out statistics:** Compared RNA editing at retrocopy `A→G`-changed sites versus unchanged hairpin adenosines using exact 16-trinucleotide weighting, within-gene paired Wilcoxon signed-rank tests, and joint `(gene × trinucleotide × pair_state)` Cochran–Mantel–Haenszel (CMH) tests, repeated across `all_genes`, `leave_top5_out`, `leave_top10_out`, and `leave_top14_out`, as well as separately for two-arm, dense-cluster, one-arm, and Follow-up #2 `CpA_opp_CpG_AC` sites (`data/rna_editing_site_comparison.tsv`).
3. **PacBio Revio HiFi *de novo* LINE-1 retrocopies & HPRC polymorphism:** Scanned `12.66M` HiFi CCS reads across `5` Dox-induced RPE-1 clones (`PRJNA1197453`) against `295,467` non-reference GENCODE v44 exon–exon junctions, recovering `39` clone-private *de novo* LINE-1 retrocopies (`35` non-redundant loci) and `9` shared polymorphic RPE-1 retrocopies (`data/rpe1_denovo_retrocopies.tsv`). Audited all `96` GRCh38 hairpin retrocopies against HPRC v2.1 (`464` long-read haplotypes), HGSVC3, and gnomAD-SV (`126k+` alleles).

---

## 4. Pillar 3: Rhesus *ZNF669*, Cross-Mammal Hairpins & Follow-up #1 (`scripts/audit_mammal_znf.py`)

1. **Rhesus *ZNF669*-like locus (`--stage znf`):** Extracted the parent locus (`NC_041754.1:1.90 Mb` in `Mmul_10`, `GCF_003339765.1`) plus all `5` canonical RNA-derived copies (shared poly(A) site `1,910,840`, poly(A) `7–27 nt`, `4/5` TSDs `10–16 nt`, `3/5` intron-less) and `67` DNA duplicates (`57/67` subtelomeric/unplaced), verified flanking sequence divergence (`~46%`), polarized against the human-supported ancestral `DNA_cons`, and computed collapsed unique sites, private singletons, leave-`RNA1`-out, four-gamete phylogenetic incompatibility across shared `A→G` pairs (`36/78 = 46.2%`), ADAR1 motifs, and Follow-up #2 `CpA_opp_CpG` restoration (`data/rhesus_znf669_copies.tsv`).
2. **8-mammal-pair young RNA-vs-DNA hairpin census (`--stage mammals`):** Paired `8` closely related assemblies across `6` mammalian orders (`Rhesus_intra`, `Rhesus_vs_Cyno`, `Cattle`, `Camel`, `Rabbit`, `Horse`, `Dog`, `Rat`), identifying `101,943` source-traced young insertions (`8,265` strict young RNA copies → `2,846` hairpins with `≥20` paired A's) plus `196` DNA-control hairpins (`64` empty-site DNA + `132` dispersed segmental DNA duplicates across `7` mammals). Scored all four transition channels (`A→G`, `T→C`, `G→A`, `C→T`, both-CpG-excluded), separated ADAR1 (`5′-G` depleted, `A:C`/`A:U` excess) from APOBEC3 (`G→A` `3′-A/G`, `C→T` `5′-T/C`), and profiled single-nucleotide and 5-nt-binned substitution rates `5–55 nt` upstream of hairpin stem disruptions/mismatches.
3. **Follow-up #1 retrotransposon subfamilies & `L1HS` stops (`--stage subfamilies`):** Screened `114,649` full-length GRCh38 `AluY*` elements, `298` full-length `L1HS` ORF1+ORF2 coding sequences (counting single-nucleotide premature stop codons by mutation type), and `6` non-human young mammal SINE families (`Horse_ERE1`, `Rat_B2_Rn`, `Rabbit_CSINE`, `Dog_SINEC`, `Rhesus_AluYRa`, `Cattle_BovtA`) for multi-copy subfamilies (`≥3` copies, `≥2` chromosomes, `≥4` shared non-CpG substitutions) verified against sister-species outgroups (*E. przewalskii* `116` copies; *R. rattus* `400` copies; `data/mammal_hairpins_and_subfamilies.tsv`).

---

## 5. Pillar 4: Comparative ADAR-Loss & Long-Read DNA Verification (`scripts/audit_adar_loss.py`)

1. **43-genome ADAR HMM + 6-frame genomic DNA census:** Screened `43` RefSeq/GenBank genomes (`16` ADAR+ animals, `17` ADAR− animals spanning `5` independent loss clades, `7` plants, `3` fungi) using `pyhmmer` (`PF02137` Adenosine_deam + `PF00035` dsRM + intact catalytic `H-A-E` / `x-C-G-x` / `x-C-[ST]-D` triad) on proteomes and direct 6-frame genomic DNA translations (`data/adar_loss_species_census.tsv`).
2. **Symmetric dual-strand young-repeat & hairpin-normalized scanner:** Built a symmetric `{R,C,T}` repeat-clustering scanner quantifying `≥8`, `≥15`, and `≥20` `AG+TC` runs versus control `GA+CT` runs across `2,802 Mb` of young repeats and normalizing explicitly per Mb of young `≤5 kb` inverted-repeat hairpins (`11.3 Mb` total). Evaluated ADAR `5′-G` odds ratios, hairpin-arm versus unpaired-flank enrichment, head-to-head flatworm controls (*F. hepatica* vs. *S. mediterranea*), and multi-copy shared `A→G` runs (`sh ≥ 2`).
3. **Single-molecule long-read chromosomal confirmation (`80` loci):** Streamed PacBio HiFi (`SRR34474420` *S. mediterranea*, `SRR27325392` *S. polychroa*), PacBio Sequel II (`SRR18516525` *B. microptera*), and ONT PromethION ultra-long (`SRR31026025` *M. leidyi*, `31–52 kb`) reads spanning strictly single-copy (`genome_freq == 1`) chromosomal flanking regions of `80` `≥15 A→G` repeat-run loci, tallying edited vs. ancestral spanning reads and per-site base calls (`data/planarian_longread_audit.tsv`).

---

## 6. Visualization, Font Verification & Independent QC

- **Figures (`scripts/make_figures.py`):** Figures 1–4 follow `scripts/_pub_style.py` (`#FFFFFF` background, dark ink `#111827`/`#000000`, `0.95 pt` open axes, `#C2410C` vermilion / `#0F766E` teal / `#1D4ED8` indigo palette, `Arial` / `Helvetica` / `DejaVu Sans`), load all values dynamically from `results/*.json` and `data/*.tsv`, pass programmatic `verify_min_font(fig, min_pt=11.8)`, and underwent direct visual inspection and layout refinement across all 16 panels.
- **Interactive Explainer (`explainer.html`):** Self-contained zero-dependency Tufte / *Nature* editorial supplement embedding verified subsets of `results/*.json` and `data/*.tsv`, verified syntax-clean via `node --check`.
- **Independent Fresh-Context QC (`qc-c304-1`):** A fresh-context adversarial auditor (`90b3ee4c-eaf5-451d-960d-7ff5ca354db9`, 19 model calls, 58 tool calls, 7.6 min) audited all code, JSON/TSV outputs, figures, `explainer.html`, and markdown documentation against primary data and reproducibility requirements, identifying **5 CRITICAL**, **8 MODERATE**, and **8 MINOR** defects, all resolved prior to `.cache/` cleanup:
  - *Reproducibility & hygiene (Critical 1–4):* Rescued all `9` C scanner sources (`3,054` LOC) from `.cache/` into `scripts/`, wired `--compile` into `scripts/build_cache.sh`, and verified clean standalone compilation (`9/9` binaries into a fresh `/tmp` cache with zero `.cache/` dependency); scrubbed a hardcoded personal path in `scripts/audit_rna_editing.py` and `results/rna_editing_audit.json` (`data/human_hairpin_sites.tsv`) and added missing `shutil` import; fixed the `explainer.html` flatworm dropdown filter (`platyhelminthes || neodermata`, returning all `14` flatworms); corrected `build_cache.sh` UCSC filenames (`ucscRetroAli9.txt.gz`, `ucscRetroInfo9.txt.gz`, `hg38.2bit`) and cache subdirectories, plus exact `uv run --with` dependencies below.
  - *Numerical, statistical & figure fidelity (Critical 5, Moderates 1–8, Minors 1–7):* Corrected Horse `ERE-1` outgroup polarization (`94.0–95.7%` across all text/figures/HTML, computed dynamically in `make_figures.py`); corrected Follow-up #2 `ADAR1-E912A-KI` drop (`0.15603 / 0.00166 = 94×` everywhere); harmonized Pillar 4 hairpin-arm odds ratios (`M. lignano` `16.8`, non-planarians `6.5`, ctenophores `2.3`); scoped Pillar 2 leave-top-10-out accurately (`MWU P > 0.12` across H9/oocytes/HAP1/REDIportal v3; all WT systems null by confound-controlled CMH `P ≥ 0.17`); clarified `AluYh7/9` (`19` clustered across `11` chromosomes [`17 AluYh7 + 2 AluYh9`]; `24/24` full-length `AluYh7` with unique flanks), Pillar 1 `5′` motif non-CpA vs. inclCpA (`OR = 0.23` vs. `0.33`), two-arm L5 P-values (gene-boot `0.085`, Fisher `0.13`, Wilcoxon `0.44`), `LIN28A` oldest ortholog (*Rhinopithecus bieti*, `28.8 Mya`), `d = 35 nt` peak *P*-value (`3.52 × 10⁻¹¹` in `audit_mammal_znf.py` + TSV), and `Camel` (`n = 0`) note in `explainer.html`; and refined Fig 1b, 2c, 2d, 3d, and 4a–d legends, rounding (`0.48 / Mb`), and spacing, re-verifying all 16 panels visually and programmatically (`≥ 9.0 pt`).

---

## 7. Code, Data Manifest, and Reproducibility

All `9` compiled C scanners (`3,054` LOC), `1` tiered cache builder & compiler (`83` LOC), and `8` portable Python scripts (`8,610` LOC, zero hardcoded personal paths), `1` self-contained editorial walkthrough (`explainer.html`), archived primary data (`data/`), and `4` machine-readable results files (`results/`) live under `conjecture-304-adar-retrocopies/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (11) | Portable path & `C304_CACHE` resolver |
| `scripts/_pub_style.py` | Py (157) | Journal-grade publication figure style, deterministic SVG hashsalt, and `11.8 pt` font verifier |
| `scripts/build_cache.sh` | Bash (83) | Tiered cache builder & C compiler (`--core`, `--compile`, `--mammals`, `--rna`, `--adar-loss`, `--all`) |
| `scripts/audit_human_retro.py` | Py (2,689) | Pillar 1 GRCh38/GENCODE v44 retrocopy hairpins, 21-primate `EPO_EXTENDED`, Follow-up #2 CpG + WGBS |
| `scripts/audit_rna_editing.py` | Py (2,002) | Pillar 2 15-run primary RNA-seq (`strict4`/`rescue3`), ADAR1-KO/`E912A-KI`, REDIportal v3, `PRJNA1197453` HiFi & HPRC |
| `scripts/audit_mammal_znf.py` | Py (1,979) | Pillar 3 Rhesus *ZNF669* phylogeny, 8-mammal-pair 35-nt spacing & APOBEC3 dissection, Follow-up #1 subfamilies & `L1HS` |
| `scripts/audit_adar_loss.py` | Py (922) | Pillar 4 43-genome ADAR HMM + 6-frame census, hairpin-normalized repeat scanner & 80-locus long-read verification |
| `scripts/make_figures.py` | Py (646) | Generates verified `≥ 11.8 pt` Figures 1–4 (`PNG` 300 DPI + `SVG`) |
| `scripts/extract_telemetry.py` | Py (204) | Reproducible extraction of coded swarm/session time, token/cache counts, tool calls, and LOC inventory |
| `scripts/rediportal_query.c` | C (185) | Pillar 2 streaming REDIportal v3 site extractor (`bin/rediportal_query`) |
| `scripts/rna_hairpin_extract.c` | C (288) | Pillar 2 dual-mode `strict4`/`rescue3` RNA-seq pileup & editing counter (`bin/rna_hairpin_extract`) |
| `scripts/pacbio_retro_scan.c` | C (176) | Pillar 2 PacBio Revio HiFi exon–exon junction *de novo* retrocopy scanner (`bin/pacbio_retro_scan`) |
| `scripts/mammal_ins_v2.c` | C (679) | Pillar 3 paired-mammal young insertion & 35-nt disruption scanner (`mammal_znf/bin/mammal_ins_v2`) |
| `scripts/dna_dup_hairpins.c` | C (211) | Pillar 3 dispersed DNA-duplicated hairpin control scanner (`mammal_znf/bin/dna_dup_hairpins`) |
| `scripts/repeat_scanner.c` | C (810) | Pillar 4 symmetric `{R,C,T}` young-repeat & `≤5 kb` hairpin-normalized scanner (`adar_loss/bin/repeat_scanner`) |
| `scripts/extract_orfs.c` | C (94) | Pillar 4 6-frame genomic DNA ORF extractor for ADAR HMM scans (`adar_loss/bin/extract_orfs`) |
| `scripts/extract_loci.c` | C (267) | Pillar 4 single-copy-flanked chromosomal run-locus extractor (`adar_loss/bin/extract_loci`) |
| `scripts/longread_verifier.c` | C (344) | Pillar 4 HiFi/ONT single-molecule spanning-read chromosomal verifier (`adar_loss/bin/longread_verifier`) |
| `explainer.html` | HTML/JS | Self-contained Tufte / *Nature* editorial interactive walkthrough with 7 domain tabs & lightbox figures |

```bash
# 1. Populate core annotations & compile all 9 C scanners into C304_CACHE (full 4-pillar raw caches require ~110 GB scratch)
export C304_CACHE=/path/to/c304_cache
bash conjecture-304-adar-retrocopies/scripts/build_cache.sh --core --compile

# 2. Re-run pillar audits (each script streams/caches missing assemblies or SRA runs on demand)
uv run --with biopython --with numpy --with pandas --with py2bit --with requests --with scipy --with viennarna \
  python3 conjecture-304-adar-retrocopies/scripts/audit_human_retro.py --stage all
uv run --with numpy --with py2bit --with scipy \
  python3 conjecture-304-adar-retrocopies/scripts/audit_rna_editing.py
uv run --with biopython --with edlib --with numpy --with py2bit --with requests --with scipy \
  python3 conjecture-304-adar-retrocopies/scripts/audit_mammal_znf.py --stage all
uv run --with numpy --with pyhmmer --with requests --with scipy \
  python3 conjecture-304-adar-retrocopies/scripts/audit_adar_loss.py

# 3. Regenerate verified >= 11.8 pt Figures 1-4 (requires only archived results/ and data/)
uv run --with matplotlib --with numpy --with scipy --with pillow python3 conjecture-304-adar-retrocopies/scripts/make_figures.py
```

---

## 8. Coded Compute & Swarm Telemetry

Executed via **Antigravity CLI** using a 7-agent pipeline (`session-c304-main` coordinator + `4` parallel domain workers + `worker-monitor` + independent fresh-context pre-release QC auditor `qc-c304-1`). Totals extracted reproducibly via `scripts/extract_telemetry.py` (`--start-pattern "/swarm execute #304"`):

| Coded Session | Role | Wall / Active Time | Model Calls | Tool Calls | Uncached Input | Cache Reads (`Hit%`) | Output Tokens |
|---|---|---|---:|---:|---:|---:|---:|
| `session-c304-main` | Coordinator + synthesis, figures, explainer, docs & QC fixes | 136.9 m / 130.8 m | 45 (+1 cp) | 104 | 989,668 | 14,629,124 (`93.66%`) | 157,552 |
| `worker-1-human-retro` | Pillar 1 GRCh38 hairpins, 21-primate EPO & WGBS | 105.5 m / 105.5 m | 66 | 72 | 689,624 | 9,751,406 (`93.40%`) | 187,607 |
| `worker-2-rna-editing` | Pillar 2 15-run RNA-seq, `E912A-KI`, `PRJNA1197453` & HPRC | 109.7 m / 109.7 m | 132 | 241 | 1,272,356 | 30,042,559 (`95.94%`) | 177,400 |
| `worker-3-mammal-znf` | Pillar 3 Rhesus *ZNF669*, 8 mammal pairs & Follow-up #1 | 68.0 m / 68.0 m | 130 (+1 cp) | 214 | 1,044,047 | 32,769,512 (`96.91%`) | 313,720 |
| `worker-4-adar-loss` | Pillar 4 43-genome ADAR-loss & 80-locus long-read DNA | 58.0 m / 58.0 m | 77 | 104 | 354,332 | 12,780,275 (`97.30%`) | 177,987 |
| `worker-monitor` | Swarm stall monitor (`swarm_monitor`) | 107.0 m / 107.0 m | 91 | 136 | 242,849 | 5,156,293 (`95.50%`) | 14,890 |
| `qc-c304-1` | Independent fresh-context adversarial QC auditor | 7.6 m / 7.6 m | 19 | 58 | 302,125 | 3,936,181 (`92.87%`) | 60,458 |
| **7-Agent Pipeline Total** | **Coordinator + 4 workers + monitor + QC auditor** | **136.9 m wall** | **560 (+2 cp)** | **929** | **4,895,001** | **109,065,350 (`95.70%`)** | **1,089,614** |
