# Online Methods: Computational Audit of Anthropic Claude Conjecture #4

**Target Conjecture:** [Claude Conjectures: Genome Gazing #4](https://conjectures.claude.com/genome-gazing/4) (*"Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid"*, archived verbatim in [`data/conjecture_4_snapshot_2026-12-21.txt`](data/conjecture_4_snapshot_2026-12-21.txt)).  
**Execution Date:** 2026-12-21 (4-worker parallel swarm + coordinator synthesis + independent fresh-context QC).  
**Reproducibility Policy:** Every reported metric, statistic, and figure panel is computed deterministically from public GTDB R232, NCBI GenBank/RefSeq, UniProt/Swiss-Prot, ENA/SRA, PRIDE (`PXD009096`, `PXD019912`, `PXD011738`), RCSB PDB, and AlphaFold DB datasets via `1` compiled C search engine (`1,033` LOC), `1` tiered cache-builder script (`92` LOC), and `8` portable Python scripts (`4,002` LOC) under `scripts/` (zero hardcoded personal paths; external caches resolved via `C4_CACHE` in `scripts/_paths.py`).

---

## 1. Software Environment & Primary Public Datasets

### 1.1 Environment
- **OS & Compilers:** macOS (Apple Silicon `arm64`), Apple `clang` (`-O3 -pthread`), `curl`, `uv`.
- **Python & Bio/MS Stack:** Python `3.14` via `uv run` (`biopython`, `numpy`, `scipy`, `matplotlib`, `pyrodigal`, `pyhmmer`, `pyteomics`, `lxml`), plus public REST APIs (GTDB API `gtdb-api.ecogenomic.org`, NCBI Datasets/E-utilities, ENA Portal API, PRIDE Archive v2 API, UniProt/Swiss-Prot, RCSB PDB, AlphaFold DB API).

### 1.2 Primary Public Datasets Audited

| Pillar / Dataset | Accessions / Source | Scale Audited | Role |
|---|---|---|---|
| **GTDB R232 *Solirubrobacterales* Order** | `o__Solirubrobacterales` (`2,592` total genomes, `146` genera, `6` families); `333` stratified genomes (`100%` of all `146/146` genera, median CheckM2 completeness `92.84%`, `1,129,924` CDS) | `333` genomes (`1.13M` CDS) + `2,592` biome metadata (`1,141` Microflora Danica `PRJEB58634`) | Complete machinery census, 2-lineage anomaly causal dissection, Follow-up #1 & #2 audits, acidic-biome enrichment |
| **Ligated Bulk-Soil Small RNA** | `PRJNA1107220`: `SRR28876308` (`8.51M`), `SRR28876338` (`12.69M`), `SRR28876379` (`12.71M`) | `33.91M` raw reads | Untemplated post-transcriptional `3′-CC/CCA` maturation on `96-nt` target & `~200-nt` giant `tRNA(UUC)` |
| **Swedish Palsa Metagenome & Raw Proteomics** | Metagenome `ERZ28653421` (`20120700_P3D`, `53,821` scaffolds `cov≥15`, `487.2 Mb`, `484,759` ORFs → `14.96M` T / `14.88M` D peptides); `PXD009096` (`34` Palsa fractions `P3D_02`/`P3M_07`/`P2M_11` + `17` Fen/Bog controls `E3D_05`/`S1M_09`) | `193,995` Palsa MS2 + `189,912` Fen/Bog MS2 + `80/80` real `.mzML` MS1 envelopes | First blind 29-channel raw-spectra re-search, `E+HCl` refutation, blind `GAA`/`GAG` codons, real MS1 `³⁴S` & float64 `y1` |
| **Minnesota Bog & Dutch Farm Soil** | `PXD019912` (`SpruceW_P6_45`, `SpruceW_P4_15A`: `109,186` MS2); `PXD011738` (`Sample15`/`Sample16`: `18,492` unmodified peptides) vs `ERZ23579035` + `ERZ23832062` (`633,981` ORFs) | `109,186` bog MS2 + `18,492` farm peptides | Independent peat cross-check & unmodified farm-soil `GAA` vs `AAA` GC3 dropout control |
| **Crystal & AlphaFold DB Structures** | PDB `4AQ7` (*E. coli* LeuRS–tRNA–Leu-AMS), `2V0C` (CP1 editing analogue `ANZ1817`), `1N78` (GluRS–tRNA), `1V7C` (ThrC+OPHS), `9K3C`/`9K3O` (CapA2 cysteate synthase), `1IXH` (`PstS`+`PO4`); AFDB `A0A1M3BLX3` (`70-9` LeuRS2), `A0A1M3BM49` (`MetM2`), `A0A1M3BK71` (`canMetM`), `D3FAT5`/`D3EZZ0`/`A0A9X3MUZ0` + `65` exact `70-9` AFDB proteins | `7` crystal structures + `71` AFDB models (`2,343` `Glu` sites) | `LeuRS2`/`MetM2` catalytic geometry, CP1/CTD rewiring, spare-LeuRS2 anomaly pockets, and 3D `rSASA` proof of Follow-up #1 |

---

## 2. Pillar 1: Comparative Genomics, 2-Lineage Anomaly & Wobble `U34` (`scripts/audit_genomics.py`)

1. **Taxonomically complete 333-genome sweep:** All `2,592` GTDB R232 *Solirubrobacterales* accessions across `146` genera (`6` families) were queried via the GTDB API. A stratified panel of `333` genomes covering `100%` (`146/146`) of genera (median CheckM2 completeness `92.84%`) was downloaded from NCBI and gene-called with `pyrodigal` (`1,129,924` CDS, `data/genome_catalog.tsv`).
2. **Machinery & tRNA identification:** `LeuRS2` (≈`740 aa`, `HMGH`, `KMSKH`, `F493H`, CP1-truncated/CTD-deleted), `MetM2` (≈`435 aa`), canonical `LeuRS`, canonical `MetM`, `ThiS/MetO`, `GluRS`/`GluQ`, and wobble `U34` modification enzymes (`MnmE` `PF10396`, `MnmG` `PF13932`, `MnmA` `PF03054` + `SGGxDS` motif check, `TusA/B/E`, `TrmL`, `TilS`) were screened via `pyhmmer` (`Pfam` HMMs + curated `phmmer` thresholds). Canonical 72-nt `tRNA-Glu(UUC)`, `tRNA-Glu(CUC)`, 96-nt enlarged-D-loop `tRNA(UUC)` (`d_gap = 42`, `v = 5`, `A73`), and the newly discovered `191–209 nt` giant-D-loop `tRNA(UUC)` in `g__Conexibacter` (`14/20`) and `g__JAAYBF01` (`9/25`) were identified via structural stem–loop covariation and conserved anticodon/TΨC motifs (`data/representative_trna.fna`, `data/representative_machinery.faa`).
3. **Swiss-Prot catalytic/binding Glu `GAA` avoidance:** Live UniProt/Swiss-Prot `ACT_SITE` (`77` columns) and `BINDING` (`181` columns) Glu annotations across `202` universal bacterial enzymes were mapped onto all `333` genomes alongside `818` `≥95%`-conserved non-catalytic Glu columns and `cons85` Gln/Lys controls. Within-genus natural experiments compared `Conexibacter` giant-tRNA+ (`n = 14`) vs sister spare-LeuRS2-only (`n = 6`), `JAAYBF01` giant-tRNA+ (`n = 9`) vs sister control (`n = 16`), and `Solirubrobacter` spare-LeuRS2-only (`n = 5`) vs control (`n = 10`) using two-sided Fisher, Mann–Whitney *U*, and paired Wilcoxon tests.
4. **Multi-run soil small-RNA `3′-CCA` audit:** Three independent bulk-soil ligated small-RNA runs from `PRJNA1107220` (`SRR28876308` `8.51M`, `SRR28876338` `12.69M`, `SRR28876379` `12.71M`; `33.91M` reads total) were streamed directly from ENA and matched to exact 3′ acceptor-stem motifs of `96-nt` target `tRNA(UUC)` and `~200-nt` giant `tRNA(UUC)` immediately upstream of the Illumina 3′ ligation adapter (`AGATCGGAAGAGCACACGT`), distinguishing untemplated `+C`/`+CC`/`+CCA` from genomic-flank precursors (`0/32` target genomes encode `CCA`).

---

## 3. Pillar 2: Follow-up #1, Acid-Proof Permanent Charge & Exported `GAA` Selection (`scripts/audit_acid_charge.py`)

1. **Subcellular, topological & 9-codon-pair controls:** Across `26` core targets (`Palsa-744`, `VAYN01`, `VRUE01`, mean GC `68.81%`) vs `23` GC-matched sister controls (`69.24%`), plus all `333` genomes stratified into 4 groups, proteins were classified into Sec-secreted, Tat-secreted (`[ST]RRxFLK`), soluble lipoproteins (`[LVI][ASTVI][GAS]C`), transmembrane (`≥1` TM helix with positive-inside orientation across `2,800` dual-domain proteins having `≥50 aa` on both sides), and cytosolic proteins. Identical exported-vs-cytosolic codon ratios were computed across all `9` two-fold degenerate pairs (`GAA/GAG`, `AAA/AAG`, `CAA/CAG`, `GAT/GAC`, `TTT/TTC`, `TAT/TAC`, `CAT/CAC`, `AAT/AAC`, `TGT/TGC`) and across narrow non-Glu GC3 bins (`[0.75, 0.98)`).
2. **Cross-family site conservation & ancestral recruitment:** Orthologous exported (`291` groups, `2,104` Glu columns) and cytosolic (`347` groups) proteins were aligned across independent target families (`f__Solirubrobacteraceae` `Palsa-744` vs `f__70-9` `VAYN01`/`VRUE01`) and sister controls. Site-specific codon conservation was evaluated via exact within-gene hypergeometric `Z`-scores (controlling 100% for gene-level codon frequencies). Ancestral residue distributions in sister controls (`1,762` obs at `259` `≥50%`-conserved exported `GAA` sites vs `6,265` obs at `724` conserved `GAG` sites) and local `i ± 1..6` amino-acid neighborhoods were tested by two-sided Fisher's exact tests. Fifteen top cross-family conserved-`GAA` exported proteins were archived in `data/conserved_gaa_proteins.faa`.
3. **Acid-pH Henderson–Hasselbalch charge modeling & `E/(D+E)` interaction:** Net charge $Z(\text{pH})$ and isoelectric point ($\text{pI}$) were computed across pH `2.0–8.0` for every mature exported and cytosolic domain under canonical `GAA = Glu` ($\text{p}K_a = 4.25$) versus `GAA = homocysteate` ($\text{p}K_a = 0.5$, permanently `-1` at soil pH `3.5–4.5`). Exported-vs-cytosolic `E/(D+E)` and `D%`/`E%` shifts were tested via 2×2 target-vs-control interaction Mann–Whitney *U* tests.
4. **Ecological biome acidity audit (`2,592` genomes + `PRJEB58634`):** NCBI BioSample metadata across all `2,592` GTDB R232 *Solirubrobacterales* (`2,214` species-rep deduplicated) and inside the controlled single-study Microflora Danica survey (`PRJEB58634`, `n = 1,141` MAGs) were stratified by `env_broad_scale` into acidic biomes (temperate heath/scrub, forests, bogs/mires/fens) vs non-acidic biomes and tested via exact Fisher tests.

---

## 4. Pillar 3: Blind Raw-Spectra MS/MS, MS1 `³⁴S` & `y1` Forensics (`scripts/ms_search.c`, `scripts/audit_ms_search.py`)

1. **Codon-aware metagenome & decoy database:** From `ERZ28653421` (matched Swedish palsa `20120700_P3D`), all `53,821` scaffolds with depth `cov ≥ 15` (`487.2 Mb`) were called with `pyrodigal -p meta` (`484,759` ORFs, confirming native 742-aa `LeuRS2` on `scaffold_17323_3`) and digested *in silico* (trypsin, `≤2` missed cleavages, length `7–30 aa`) alongside reversed protein decoys (`14,956,713` target + `14,879,864` decoy peptides), retaining exact nucleotide codons (`GAA`/`GAG`) for every `E`, while keeping codon and taxonomy completely hidden during spectral search and scoring.
2. **Multithreaded C `-O3` 29-channel blind search (`scripts/ms_search.c`):** Exact residue masses used: `Glu = 129.042593 Da`, `Homocysteate = 165.009579 Da`, `Δm = +35.966986 Da` (fixed Cys carbamidomethyl `+57.021464 Da`, variable Met oxidation `+15.994915 Da`). All `193,995` Swedish Palsa MS2 spectra (`34` `PXD009096` fractions: `P3D_02`, `P3M_07`, `P2M_11`; verified `99.3%` MS2 coverage vs `indexedmzML`), `189,912` Swedish Fen/Bog negative-control spectra (`17` fractions: `E3D_05`, `S1M_09`), and `109,186` Minnesota Bog spectra (`PXD019912`) were searched (`±10 ppm` precursor, `±0.02 Da` fragment) blindly across `29` simultaneous channels: `E_homocysteate`, `6` chemical confounds (`E+HCl` `+35.976678`, `E+K` `+37.955882`, `D→cysteate` `+35.966986` exact isobar, `M→homocysteate` `+33.969094`, `C_cam→cysteate`, `C_cam→sulfinic`), `10` mass-defect-matched control shifts (`.967 Da` integer-spaced controls), and `12` general shifted controls (`.30/.40 Da`). Target–decoy FDR was calibrated directly on unmodified peptides (`H ≥ 17` = `0.72%` FDR in Palsa; `H ≥ 18` in Fen/Bog), requiring modified PSMs to beat the best unmodified match by `Δ ≥ 3`.
3. **Precursor mass calibration (`Hcy` vs `HCl`), blind codon mapping & `PXD011738` control:** Systematic Orbitrap drift (`+2.625 ppm`, median of `556` `1%`-FDR unmodified PSMs) was subtracted before comparing paired absolute errors under `E_homocysteate` vs `E + HCl` (two-sided paired Wilcoxon). Codon identity (`GAA` vs `GAG`) and `Palsa-744` homology/signal peptides were unmasked strictly post-hoc (`results/ms_top_psms.tsv`). For `PXD011738` (`Sample15`/`Sample16`, `18,492` unmodified peptides), clade-unique target vs control peptides were mapped against `ERZ23579035` + `ERZ23832062` (`633,981` ORFs) and GTDB proteomes with Lys `AAA/AAG` as a matched GC3 dropout control.
4. **Empirical MS1 `³⁴S` envelopes & float64 MS2 `y1` / neutral loss:** Real Orbitrap profile MS1 survey scans for `80/80` selected PSMs (targets, unmodified controls, mass-defect false matches, decoys) were streamed directly via HTTP-Range `indexedmzML` from PRIDE. Elution-integrated `M`, `M+1`, and `M+2` areas/heights and exact `M+2 − M0` centroid spacings were compared against theoretical averagine-free exact isotopic distributions (`³⁴S` contribution = `+0.0447` per S atom; `³⁴S − ³²S = 1.9958 Da` vs `¹³C₂ = 2.0067 Da`), evaluated unfiltered, under clean QC (`|M+1 err| ≤ 10%`, `≥5` scans), and under Anthropic's exact filter (`≥25` scans, `|M+1 err| ≤ 7%`). All `25,379` natural protein C-terminal `E` peptides and `763` semi-tryptic C-terminal `E` peptides from the `13` hit ORFs were searched across `P3D_02`, directly inspecting float64 MS2 `y1` (`184.027420 Da`), `y2`, and `-H₂SO₃` (`81.972465 Da`) / `-SO₃` (`79.956815 Da`) neutral losses across `94` modified fragment ions.

---

## 5. Pillar 4: 3D Structural & Catalytic Geometry (`scripts/audit_structure.py`)

1. **`LeuRS2` pocket, CP1 & tRNA contacts:** `AF-A0A1M3BLX3` (`70-9` true `LeuRS2`, global pLDDT `88.75`), `AF-D3FAT5` (canonical `Conexibacter` `LeuRS`), `AF-D3EZZ0` (`Conexibacter` spare `LeuRS2`), and `AF-A0A9X3MUZ0` (`Solirubrobacter` spare `LeuRS2`) were superposed onto crystal *E. coli* `LeuRS–tRNA^Leu–Leu-AMS` (`PDB: 4AQ7`, catalytic core RMSD `1.12 Å` over `238 Cα`) and CP1 post-transfer editing complex (`PDB: 2V0C`, analogue `ANZ1817`). Amino-acid binding cavity volumes (`Å³`, 3D grid flood-fill), hydrophobic vs polar atom counts (`≤5.5 Å`), χ₂ rotamer scans for L-homocysteate (`-SO₃⁻`) vs L-glutamate (`-COO⁻`) anchored on `4AQ7` `LEU902`, `2V0C` steric clashes (`<2.0 Å`), and tRNA contact counts (`≤5.0 Å` to acceptor CCA, D-arm, variable arm, elbow, plus *T. thermophilus* `1N78` GluRS D-arm clamp contacts `≤3.6 Å`) were measured quantitatively and cross-checked across `10` target sequences (`9` GTDB target genera + `70-9` AFDB reference; `K45`/`Q521`/`S47`/`S514` `10/10`, `S48` `9/10` with `Ala` in `Palsa-744`), `3` spare-only lineages, and `10` canonical `LeuRS` (`data/structures/leurs2_pocket_alignment.tsv`).
2. **`MetM2` catalytic & channel audit:** `AF-A0A1M3BM49` (`70-9` `MetM2`, pLDDT `94.44`) and same-genome canonical `AF-A0A1M3BK71` (`canMetM`, pLDDT `94.19`; direct RMSD `0.99 Å` over `334 Cα`) were superposed onto crystal `1V7C` (ThrC + OPHS analogue) and `9K3C`/`9K3O` (CapA2 cysteate synthase; PLP-ring RMSD `0.109 Å`), quantifying basic `K/R/H` channel counts (`≤12 Å` of `OPHS Cγ`), immediate `≤7 Å` active-site mutations, C-terminal `MetO`-docking loop shifts (`aa 382–409`), and genomic `MetO` (`ILPAVAGG`) adjacency (`data/structures/metm2_activesite_alignment.tsv`).
3. **3D `rSASA` & electrostatic-neighborhood audit (`65` exact `70-9` AFDB structures):** Sixty-five `100%`-sequence-identity `70-9` AFDB structures (`43` exported + `22` cytosolic housekeeping) were mapped to their exact genomic CDS codons (`GAA` vs `GAG`; `1,020` exp `GAA`, `443` exp `GAG`, `198` cyt `GAA`, `682` cyt `GAG`, restricted to mature folded domains `pLDDT ≥ 70`). Per-residue relative solvent accessibility (`rSASA`, Shrake–Rupley normalized to Tien et al. Gly-X-Gly max SASA), `10 Å` coordination number (`CN10`), and `6.0 Å` heavy-atom neighbor counts (`Lys`, `Arg`, `Asp/Glu`) were computed and archived in `data/structures/exported_gaa_3d_surface.tsv`, alongside `PstS` (`AF-A0A1M3BFK0` vs `1IXH`+`PO4`) and cross-family conserved-`GAA` orthologs (`AF-A0A1M3BIP2`, `AF-A0A1M3BKT2`). Four AlphaFold 3 Server ternary-complex JSON payloads were staged in `data/structures/af3_jobs.json`.

---

## 6. Visualization, Font Verification & Independent QC

- **Figures (`scripts/make_figures.py`):** Figures 1–4 follow `scripts/_pub_style.py` (`#FFFFFF` background, dark ink `#111827`/`#000000`, `0.95 pt` open axes, `#C2410C` vermilion / `#0F766E` teal / `#1D4ED8` indigo palette, `Arial` / `Helvetica` / `DejaVu Sans`), pull all plotted data dynamically from `results/*.json`, `results/ms_top_psms.tsv`, and `data/structures/exported_gaa_3d_surface.tsv`, pass programmatic `verify_min_font(fig, min_pt=11.8)`, and underwent direct visual inspection and spacing refinement on every 300-DPI PNG.
- **Interactive Explainer (`explainer.html`):** Self-contained zero-dependency HTML/CSS/JS walkthrough embedding verified subsets of `results/*.json` and `results/ms_top_psms.tsv`.
- **Independent Fresh-Context QC (`qc-c4-1`):** A fresh-context adversarial auditor verified every reported number, statistical test, figure panel, cache-builder download, and interactive JS calculation against the primary JSON/TSV outputs (`results/*.json`, `results/ms_top_psms.tsv`, `data/structures/*.tsv`). Every flagged item (`5` critical, `7` moderate, `8` minor) was resolved prior to finalization:
  - *MS1 `³⁴S` & Decoy Harmonization:* Unified Figure 3c and all prose under the clean QC filter (`|M+1 err| ≤ 10%`, `≥5` scans: `n = 14` vs `27`, `+0.750 S`, `P = 4.3 × 10⁻³`, `1× n = 11` `+0.664 S` → `2× n = 3` `+1.595 S`, `M+2` `−3.4 mDa` `P = 0.020`) while explicitly distinguishing Anthropic's stricter filter (`≥25` scans, `|M+1 err| ≤ 7%`: `n = 11` vs `25`, `+0.772 S`, `P = 4.3 × 10⁻⁴`, `1× n = 9` `+0.728 S` → `2× n = 2` `+1.590 S`, `M+2` `−2.9 mDa` `P = 0.063`); exported exact clean decoy values (`[0.182, 0.213, 1.207]`) into `results/ms_search_audit.json` and plotted them directly on Figure 3c.
  - *Exact Stats, Conservation & Phrasing:* Corrected canonical `tRNA-Glu(UUC)` control absence rate (`15.5%`, Fisher `P = 8.8 × 10⁻²²`) and `10`-sequence `LeuRS2` conservation (`9` GTDB genera + `70-9` AFDB ref; `S48` `9/10`, `Ala` in `Palsa-744`); clarified blind codon comparison (`GAA` share among modified `E` vs unmodified `E` in the same peptides: `11/11 vs 0/8` at `H ≥ 16`, `P = 1.3 × 10⁻⁵`; `30/34 vs 0/10` at `H ≥ 14`, `P = 4.0 × 10⁻⁷`); clarified `PRJEB58634` (`n = 1,128` classified of `1,141`, adding `Urban` `41.0%` and matching raw biome names); expanded Figure 3b `ylim` to `[-30.0, 9.5]` so all `26` `E+HCl` points (down to `-26.34 ppm`) remain visible; updated Figure 1b control denominator label (`n=233–260`) and Figure 2a arrow (`All exported: 3.76× vs cyto`).
  - *Reproducibility & Explainer JS:* Wired `scripts/_paths.py` (`C4_CACHE`) into all four `audit_*.py` scripts, aligned `scripts/build_cache.sh` PDB/AFDB filenames with `audit_structure.py`, fixed three interactive JS bugs in `explainer.html` (`p744` filter matching `non_Palsa-744`, `y1` badge check, lipoprotein `OY969580.1_3094` N-terminal lipid acylation), restored full untruncated taxonomy strings and click-to-sort `<th>` columns, and added the 2-lineage anomaly comparison table to Tab 1.

---

## 7. Code, Data Manifest, and Reproducibility

All `1` compiled C search engine (`1,033` LOC), `1` tiered cache-builder script (`92` LOC), `8` portable Python scripts (`4,002` LOC, zero hardcoded personal paths), `1` self-contained interactive walkthrough (`explainer.html`), archived primary data (`data/`), and `5` machine-readable results files (`results/`) live under `conjecture-4-soil-23rd-aa/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/ms_search.c` | C (1,033) | Multithreaded `-O3` O(1)-bitmap 29-channel blind MS/MS search engine (`±10 ppm` MS1, `±0.02 Da` MS2) |
| `scripts/build_cache.sh` | Bash (92) | Tiered cache builder (`--core`, `--palsa-ms`, `--farm`, `--all`) populating `C4_CACHE` from RCSB, AFDB, ENA, PRIDE |
| `scripts/_paths.py` | Py (11) | Portable path & `C4_CACHE` resolver |
| `scripts/_pub_style.py` | Py (157) | Journal-grade publication figure style, deterministic SVG hashsalt, and `11.8 pt` font verifier |
| `scripts/audit_genomics.py` | Py (711) | 333-genome GTDB R232 census, 2-lineage anomaly dissection, Swiss-Prot catalytic Glu, wobble `U34` & `PRJNA1107220` smRNA |
| `scripts/audit_acid_charge.py` | Py (563) | Follow-up #1 subcellular/TM/9-codon-pair, cross-family `Z` & *de novo* origin, acid-pH charge, `E/(D+E)` & `2,592`-biome audit |
| `scripts/audit_ms_search.py` | Py (633) | Orchestrates 29-channel search, `Hcy`-vs-`HCl` calibration, blind `GAA`/`GAG`, `indexedmzML` MS1 `³⁴S`, `y1`, & `PXD011738` |
| `scripts/audit_structure.py` | Py (1,031) | `LeuRS2`/`MetM2` superpositions, cavity/rotamer/CP1/CTD/channel audits, `65` AFDB 3D `rSASA` & AF3 JSON staging |
| `scripts/make_figures.py` | Py (705) | Generates verified `≥ 11.8 pt` Figures 1–4 (`PNG` 300 DPI + `SVG`) |
| `scripts/extract_telemetry.py` | Py (191) | Reproducible extraction of coded swarm/session time, token/cache counts, tool calls, and LOC inventory |
| `explainer.html` | HTML/JS | Self-contained interactive walkthrough with acid-pH simulator, 31-PSM blind browser, and lightbox figures |

```bash
# 1. Populate C4_CACHE (--core fetches PDB + AFDB; use --all for ERZ28653421 + farm soil datasets)
export C4_CACHE=/path/to/c4_cache
bash conjecture-4-soil-23rd-aa/scripts/build_cache.sh --core

# 2. Compile C MS/MS search engine
clang -O3 -pthread conjecture-4-soil-23rd-aa/scripts/ms_search.c -o conjecture-4-soil-23rd-aa/.cache/ms_search -lm

# 3. Re-run pillar audits (with uv managing dependencies)
uv run --with biopython --with scipy --with numpy --with pyrodigal --with pyhmmer python3 conjecture-4-soil-23rd-aa/scripts/audit_genomics.py
uv run --with biopython --with scipy --with numpy --with pyrodigal python3 conjecture-4-soil-23rd-aa/scripts/audit_acid_charge.py
uv run --with pyteomics --with lxml --with numpy --with scipy --with pyrodigal --with biopython python3 conjecture-4-soil-23rd-aa/scripts/audit_ms_search.py
uv run --with biopython --with numpy --with scipy --with requests python3 conjecture-4-soil-23rd-aa/scripts/audit_structure.py

# 4. Regenerate verified >= 11.8 pt Figures 1-4 (requires only archived results/ and data/)
uv run --with matplotlib --with numpy --with scipy --with pillow python3 conjecture-4-soil-23rd-aa/scripts/make_figures.py
```

---

## 8. Coded Compute & Swarm Telemetry

Executed via **Antigravity CLI** using a 5-agent swarm (`session-c4-main` coordinator + 4 parallel domain workers) plus an independent fresh-context pre-release QC auditor (`qc-c4-1`), all running **Gemini 4 Neon (High)**. Totals extracted reproducibly via `scripts/extract_telemetry.py` (`--start-pattern "/swarm execute #4"`):

| Coded Session | Role | Wall / Active Time | Model Calls | Tool Calls | Uncached Input | Cache Reads (`Hit%`) | Output Tokens |
|---|---|---|---:|---:|---:|---:|---:|
| `session-c4-main` | Coordinator + synthesis, figures, explainer, QC fixes & docs | 97.2 m / 82.2 m active *(15.0 m user idle)* | 70 (+1 cp) | 142 | 1,255,306 | 22,638,005 (`94.75%`) | 169,019 |
| `worker-1-genomics` | Pillar 1 333-genome census, 2-lineage anomaly & smRNA | 42.6 m / 42.6 m | 101 | 151 | 746,479 | 21,665,027 (`96.67%`) | 173,189 |
| `worker-2-acid-charge` | Pillar 2 Follow-up #1 acid-charge & 2,592-genome biome | 73.4 m / 73.4 m | 71 | 94 | 430,324 | 8,683,106 (`95.28%`) | 133,131 |
| `worker-3-ms-search` | Pillar 3 blind 29-ch raw MS/MS, MS1 `³⁴S` & `y1` | 73.2 m / 73.2 m | 121 | 141 | 800,356 | 29,855,952 (`97.39%`) | 217,010 |
| `worker-4-structure` | Pillar 4 `LeuRS2`/`MetM2` 3D pockets & `65` AFDB `rSASA` | 42.8 m / 42.8 m | 66 | 105 | 642,284 | 11,103,388 (`94.53%`) | 158,275 |
| `qc-c4-1` | Fresh-context adversarial QC auditor (numbers, figures, JS, code) | 7.1 m / 7.1 m | 19 | 49 | 311,368 | 4,234,563 (`93.15%`) | 54,119 |
| **6-Agent Total** | **Swarm + Independent QC** | **97.2 m wall / 82.2 m coord. active** | **448 (+1 cp)** | **682** | **4,186,117** | **98,180,041 (`95.91%`)** | **904,743** |
