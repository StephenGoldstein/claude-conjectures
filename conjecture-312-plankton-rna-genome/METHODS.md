# Online Methods: Computational Audit of Anthropic Claude Conjecture #312

**Target Conjecture:** [Claude Conjectures: Genome Gazing #312](https://conjectures.claude.com/genome-gazing/312) (*"Hundreds of single-gene RNAs in plankton may form an RNA genome tenfold larger than any known"*, archived verbatim in [`data/conjecture_312_snapshot_2026-12-20.txt`](data/conjecture_312_snapshot_2026-12-20.txt)).  
**Execution Date:** 2026-12-20 to 2026-12-21 (4-worker parallel swarm + coordinator synthesis + AlphaFold 3/Foldseek follow-up + 2 rounds of independent fresh-context QC).  
**Reproducibility Policy:** Every reported metric, statistic, and figure panel is computed deterministically from public NCBI/ENA/Logan S3 datasets, RCSB PDB structures, and AlphaFold Server / Foldseek outputs via the `3` C programs (`1,912` LOC) and `9` portable Python scripts (`4,856` LOC) archived under `scripts/` (zero hardcoded machine paths; external caches resolved via `C312_CACHE` in `scripts/_paths.py`).

---

## 1. Software Environment & Primary Datasets

### 1.1 Environment
- **OS & Compilers:** macOS (Apple Silicon `arm64`), Apple `clang` (`-O3`), `zstd` / `zstdcat`, `aws` CLI (`--no-sign-request` for public Logan S3 `s3://logan-pub/`).
- **Python & Bio Stack:** Python `3.12.16` (`numpy`, `scipy`, `matplotlib`, `biopython`), `MMseqs2`, `HMMER 3` (`hmmsearch`, `hmmbuild`, `jackhmmer`, `phmmer`), `minimap2`, and public REST APIs (ENA Portal API, RCSB PDB, Foldseek Search API `search.foldseek.com/api/ticket`, UniProt/Swiss-Prot, Pfam-A).

### 1.2 Primary Public Datasets Audited

| Pillar / Dataset | Accessions / Source | Scale Audited | Role |
|---|---|---|---|
| **Flagship Metatranscriptomes (Logan `c/`)** | Tara Stn 81 (`ERR1740120`, `ERR1740121`), Stn 67 (`ERR1719296`, `ERR1719416`, `ERR1719253`, `ERR1719287`), Arctic (`SRR39733258`), Baltic (`ERR15133526`, `ERR15133527`), Antarctic (`SRR29179197`), Stn 201 (`ERR6349731`, `ERR6349735`), Tara Arctic (`ERR6349682`), Stn 132 (`ERR1711972`), `ERR550514` | 15 Logan `c/` assemblies (`1,948` pooled candidate contigs) | Canonical segment recovery, terminal/SL forensics, paralog clustering, core proteome & helper RdRp census |
| **Paired Same-Filter & Unpaired Metagenomes (Logan `u/` + `c/` + Raw Reads)** | Tara Stn 67 DNA (`ERR599295` `168.2M` `u/` = `8.46 Gb` + `3.25M` raw reads; `ERR599238`), Tara Stn 81 DNA (`ERR1726530` `269.6M` `u/` = `12.46 Gb` + `2.36M` raw reads), Stn 201 DNA (`ERR4691674`, `ERR4691676`, `57 Gb` `c/`), Baltic WGS (`PRJEB110188`: `ERR16844424`, `ERR16864512`) | `437.7M` Logan unitigs (`20.92 Gb`) + `5.61M` raw DNA reads | Stratified DNA depletion vs single-copy dinoflagellate nuclear BUSCOs, high-copy tandem arrays, diatoms, & organellar controls |
| **Raw Stranded Metatranscriptomes** | Arctic (`SRR39733258`, `6.29M` RF pairs = `12.58M` reads), EXPORTS Poly(A) (`SRR30847563/64/67/69`, `3.27M` pairs), DeepDOM (`SRR6233161/63/74/274`, `2.73M` pairs), Cape Cod Bay (`PRJNA1520463`: `23` monthly Logan `c/` runs + `1.2M` raw pairs `SRR40458601`) | `13.49M` raw stranded pairs (`26.98M` reads) + `23` monthly assemblies | Unbiased per-segment antisense, 10-decile gradient, 5′/3′ SL asymmetry, & multi-fraction stoichiometry |
| **Marine dsRNA-seq (FLDS)** | `53` runs across `PRJDB20418` (`18`), `PRJDB5090` (`25`), `PRJDB8897` (`9`), `PRJDB14355` (`1`) | `295,252` contigs `≥ 300 bp` | Independent dsRNA enrichment test vs matched host dinoSL controls |
| **Structural & Viral RdRp References** | `PDB: 3MMP` (Qβ *Lenarviricota* RdRp chain G, `549 aa`), `13` Pfam viral RdRp HMMs + `7` custom fungal *Splipalmivirus*/*Narnaviridae*/*Lenarviricota* HMMs, `PF05183` eukaryotic cellular RdRP, `PR2 v5.0` 18S database | `20` viral RdRp HMMs + `60` published *Splipalmivirus* refs | Split-RdRp verification, `B|C` vs `A|B` topology audit, palm triad geometry, & helper-virus census |

**ENA Metadata Erratum Identified:** In Anthropic's Data list under *Biecheleria-linked sets ("Baltic and Nordic RNA and DNA")*, `ERR12258616`, `ERR12258617`, and `SRR34496505` are registered as **RNA-Seq** (not WGS DNA) in the ENA Portal API. True Baltic WGS DNA runs from `PRJEB110188` (`ERR16844424`, `ERR16864512`) were audited instead (`0/201` exact31 hits).

---

## 2. Pillar 1: Segment Mining, Terminal Forensics, and Paralog-Inflation Audit (`scripts/scan_segments.c`, `scripts/audit_segments.py`)

1. **Canonical segment extraction & orientation:** `scan_segments.c` (`-O3`) streamed Logan S3 `.contigs.fa.zst` files on both strands, orienting every candidate `5′→3′` on the coding/sense strand and deduplicating at `98%` nucleotide identity (`mmseqs easy-cluster`):
   - **Arctic (`SRR39733258`, `data/segments_arctic.fna`):** `362` segments (`356.7 kb`), tagged by recovery tier (`both_ends = 40`, `5_motif = 135`, `3_utr = 187`). Double-ended contigs have median `1,490 nt` / mean `1,586 nt` (implying `~225` full-length equivalents after accounting for BCALM2 `k = 31` splits). Arctic 3′ ends lack poly(G) in Logan `c/` and instead carry a ~90-nt conserved 3′ UTR (`CTGTCAGAG[CT]GG`, `TCCCCACAGG`, `GGTCCACCGGTCG`, `A[CT]AAGCTTGAG`).
   - **Tara Stn 81 (`ERR1740120+121`, `data/segments_st81.fna`):** `94` segments (`84.8 kb`), split into strict `end_motif_polyG` (`54`, `[A/G]AAAAC[A/G][A/G]AAA CTTGAG G{1–7}[A*]`, mode = `5` extra Gs; `3` contigs carrying explicit poly(A) tails *after* `CTTGAG+polyG`) and `end_motif_trunc` (`40`, graph-truncated at `GAAAACAAAAA`).
   - **Tara Stn 67 (`ERR1719296+416`, `data/segments_st67.fna`):** `172` segments (`200.4 kb`), stratified into `STRICT_MOTIF+HOM` (`14`: `6` `end_motif` + `8` `st81_homolog` at `E ≤ 10⁻⁷`) and `comp_shift` (`158`, recovered via Stn 67's `G = 0.34–0.38`, `T = 0.13–0.19`, `G2 ≥ 0.265`, `TpA ≥ 0.50` + `N5–20 >> W0.8->` size-fraction shift).
   - **Baltic (`ERR15133526+27`, `data/segments_baltic.fna`):** `201` homology-recovered contigs (`199.5 kb`; `0.2 µm` PolyA libraries with only `25–29` dinoSL contigs).
2. **Matched dinoflagellate controls:** Extracted full-pool dinoSL-bearing mRNAs (`660` total: `526` Stn 67, `97` Stn 81, `37` Arctic) and expression-depth-matched controls (`200` Stn 67, `200` Stn 81, `109` Arctic) excluding any segment-motif overlap.
3. **Paralog/allele inflation & cross-ocean sharing:** Longest sense ORFs (`≥ 60 aa`) were clustered with `mmseqs easy-cluster` at `95%`, `70%`, `50%`, and `30%` sequence identity (`-c 0.5`), followed by 4-iteration sensitive profile search (`mmseqs search --num-iterations 4 -e 1e-5`) and connected-component clustering. Functional annotations were assigned via `mmseqs search` against Swiss-Prot (`E ≤ 10⁻⁴`) and local Pfam-A (`hmmsearch --cut_ga`). Cross-ocean sharing was evaluated across both all `9` pooled sets (`1,946` ORFs → `1,543` families) and the exact 6-ocean benchmark (`arctic`, `st81`, `st67`, `antarctic`, `err6349682`, `err550514`: `9/1,156` families in `≥ 3` oceans).

---

## 3. Pillar 2: Stratified DNA-Depletion & Dinoflagellate Copy-Number Audit (`scripts/dna_read_scan.c`, `scripts/audit_dna_depletion.py`)

1. **Multi-mode C DNA scanner (`dna_read_scan.c`):** Indexed every target contig (after trimming terminal 35 bp on both ends to prevent shared-motif false matches) and scanned **100% complete Logan `u/` unitigs** (capturing every `k = 31`-mer with depth `≥ 2` in the metagenome) plus raw metagenomic read subsamples in four simultaneous modes:
   - `exact31`: exact `31`-mer match (`cov ≥ 10%` and `≥ 25%` gene-body coverage tracked separately);
   - `strict50`: exact `50`-mer match;
   - `exon30`: intron-aware `30`-bp sliding-window match;
   - `ry45`: purine/pyrimidine (`R/Y`) `45`-mer match allowing arbitrary `C↔T` / `A↔G` transition mismatches (ruling out dinoflagellate RNA editing concealing a DNA template).
2. **Biological null stratification:** Control transcripts from the exact same RNA libraries were classified via Pfam/Swiss-Prot + taxonomic alignment into: (i) **diatom/haptophyte/chlorophyte/ciliate** small-genome controls, (ii) **dinoflagellate organellar** minicircles, (iii) **dinoflagellate high-copy tandem-array genes** (ribosomal proteins, RuBisCO, actin, tubulin, HSP70, LHCs), (iv) **dinoflagellate single-copy nuclear BUSCO orthologs** (`RNAPol`, `DNAPol`, `MCM`, `Spliceosome`, `tRNA_synth`, further stratified by `GC ≥ 57%` / `GC ≥ 62%` and `>10×` `N5–20` host size-fraction shift), and (v) **unannotated host DinoSL mRNAs**.
3. **Forensic inspection & host 18S census:** Every DNA-matching segment contig across Stn 81 (`3/54` `end_motif_polyG` = simple tandem repeats `ATGGATCC×4`, `ACCGGA×7`, `AGAAGCGCC×4`), Stn 67 (`1/14` strict = single 55-bp RRM domain match on `ERR1719296_4503` diverging at nt 1082), and Arctic (`19/322` non-`both_ends` = bacterial/plastid/host contaminants) was audited individually; host community composition was profiled via `PR2 v5.0` 18S rRNA hits in `ERR599295` and `ERR1726530`.

---

## 4. Pillar 3: Stranded Antisense, SL Priming, Stoichiometry, and Marine dsRNA-seq (`scripts/strand_map.c`, `scripts/audit_strand_coabundance.py`)

1. **Unbiased stranded mapping (`strand_map.c` + `minimap2 -x sr` cross-check):** Streamed raw paired-end stranded FASTQ reads from ENA HTTPS for Arctic `SRR39733258` (`6.29M` pairs, empirically calibrated as `RF` dUTP via 400 ORF-oriented host mRNAs), EXPORTS Poly(A) (`4` runs, `3.27M` pairs), and DeepDOM (`4` runs, `2.73M` pairs). Every segment with `≥ 10` uniquely mapped fragments was scored **without** bidirectional pre-filtering (`n = 196` Arctic segments vs `n = 373` ORF-oriented Arctic host mRNAs; two-sided Mann–Whitney U test, *P* = `2.23 × 10⁻⁷⁴`), alongside a direct comparison with Anthropic's `5–95%` bidirectional filter (`22.00% → 22.14%`), a 10-decile (`5′→3′`) transcript-body profile, and native EXPORTS homologs of the `14` strict Stn 67 segments (`5.80%` vs `0.39%`, Fisher *P* = `2.36 × 10⁻³`).
2. **Physical 5′/3′ end & poly(A)-capture forensics:** Inspected soft-clipped and terminal sequences of physical `R2_fwd` (sense 5′ start), `R1_fwd` (antisense 3′ end), and `R2_rev` (antisense 5′ start) reads across `CTCAAG` and the 3′ terminus, and quantified internal `A6+` and `≥10 A in 12 bp` tracts across Stn 81, Stn 67, Arctic, and matched controls (`Fisher` two-sided exact test).
3. **Co-abundance stoichiometry & marine dsRNA-seq:** Quantified `ka` abundance IQR, `p90/p10`, log₁₀ bimodality coefficient, replicate Spearman `ρ`, and Stn 67 `N5–20` vs `W0.8->` `log₂` shift uniformity, plus scanned `23` monthly Cape Cod Bay Logan assemblies (`PRJNA1520463`) and `1.2M` raw pairs of `SRR40458601`. For marine dsRNA-seq, downloaded/scanned `53` FLDS assemblies (`PRJDB20418/5090/8897/14355`, `295,252` contigs `≥ 300 bp`) for terminal motifs, nucleotide hits (`≥ 100 bp`, `≥ 75%` id), and 6-frame `mmseqs` protein hits (`E ≤ 10⁻⁴`, `≥ 40 aa`) against matched host DinoSL controls.

---

## 5. Pillar 4: Split-RdRp Verification, 3D Palm Geometry, Core Proteome, and Helper Census (`scripts/audit_rdrp_core.py`)

1. **20-HMM viral & *Splipalmivirus* RdRp screen:** Built custom `hmmbuild` profiles from `60` published fungal *Splipalmivirus* RNA1 (`F+A+B`) and RNA2 (`C+D/E`) sequences plus *Narnaviridae*/*Mitoviridae*/*Lenarviricota* palm cores, combined with `13` Pfam viral RdRp HMMs (`PF05919`, `PF00680`, `PF00978`, `PF00998`, `PF02123`, `PF04196`, `PF00946`, etc.). Screened all `827` flagship ORFs, all `1,946` pooled 9-ocean ORFs (`E ≤ 10`), and full `≥ 120 nt` (`≥ 45 aa`) 6-frame translations of the core Tara runs (`E ≤ 0.01`).
2. **AA-composition-shuffled blind motif null:** Generated `5×` amino-acid-composition-preserving permuted copies (`n = 3,130`) of all `626` canonical `st81+st67+arctic` ORFs and tested `11` canonical/broad RdRp palm motifs (`GDD`, `Motif B+C`, `Motif F+A` 4-aa & 5-aa *Lenarviricota*, `Motif A` `DxxxxSTD`) via two-sided Fisher exact tests against both `509` dinoSL controls and the `3,130` AA-shuffled null.
3. **3D palm geometry & Foldseek benchmark:** Public ESMFold API (`api.esmatlas.com`) returned `HTTP 410 Gone`. Atomic distances across the canonical *Lenarviricota* palm triad were measured directly on solved Qβ RdRp (`PDB: 3MMP` chain G, `549 aa`), and `3MMP` chain G was benchmarked live via the Foldseek Search API against `bfvd_v3` (`E = 4.94 × 10⁻⁹⁵`, `score = 3,849`) and `pdb100` (`E = 0`).
4. **Core proteome `dN/dS` & co-occurring RdRp census:** Computed pairwise codon-aligned Nei–Gojobori `dN/dS` across `5` pan-oceanic single-copy core families (`4` initially unannotated dark cores `ERR1719296_415312`, `824044`, `223169`, `ERR1740121_1405350`, plus `NPPF` MTase `ERR1719296_436735`), profiled all canonical segments against Pfam-A (`--cut_ga`), and scanned all `11` flagship Logan libraries (`≥ 400 nt`, `E ≤ 10⁻³`) for conventional viral RdRps (`136` contigs in `11/11` libraries) and eukaryotic cellular RdRPs (`PF05183`, `39` contigs in `9/11` libraries).
5. **AlphaFold 3 Server + live Foldseek structural audit & tier provenance of 6 pan-oceanic dark cores (`scripts/analyze_af3_foldseek.py`, `results/af3_foldseek_dark_core.json`):** Because Anthropic did not publish contig IDs or ESMFold2 coordinates for their proposed `28%`/`23%`-Arctic-identity split-RdRp halves, we submitted `6` unannotated pan-oceanic dark-core monomer sequences (full stop-to-stop sense ORFs: `ERR1740121_1405350`, `343 aa`; `ERR1719296_415312`, `585 aa`; `ERR1740121_603261`, `430 aa`; `ERR1719296_824044`, `345 aa`, closest behavioral twin to Anthropic's N-half at `29.1%` Arctic id with 4-ocean `DxxxxD` broken in Arctic; `ERR1719296_97028`, `292 aa`, `5/6`-ocean `GDD`-bearing dark candidate; `ERR1719296_223169`, `516 aa`) to **AlphaFold Server (AlphaFold 3, auto seed, `dialect: "alphafoldserver"`, non-commercial terms)**. Across our entire 9-ocean `jackhmmer` search of `GDD`-containing segments (`139` seqs), every other `≥3`-ocean `GDD` family mapped to known non-RdRp proteins (`RRM_1/RBP1`, `BTB/MATH`, `PI5K`, dynein, `MRP1`, `REXO4`). Top-ranked `model_0.cif` structures were queried live via the **Foldseek Search API** (`mode: 3diaa`) against `5` databases (`bfvd_v3`, `pdb100`, `afdb50`, `cath50`, `mgnify_esm30`), and each candidate's segment tier, terminal motif, and same-filter metagenomic DNA status were cross-checked directly against `data/segments_*.fna` and `results/dna_depletion_audit.json`. **Results (`0/6` RdRp folds):**

| Candidate (`contig`) | Tier / DNA Provenance | Length / Span | AF3 pTM / Mean pLDDT (`≥70`/`≥90`) | Top Structural Foldseek Hit (`prob`, `E`) | Structural & Provenance Interpretation |
|---|---|---:|---:|---|---|
| `ERR1740121_1405350` | **Strict `end_motif_polyG` (`0` DNA)** | `343 aa` (`6/6` oc) | `0.65` / `70.5` (`214`/`160`) | `AFDB50` AlkB-like (`1.0`, `9.96×10⁻¹⁹`); **`BFVD v3` `276` viral hits** (`1.0`, `2.82×10⁻¹²`); `PDB: 3RZL/3BTZ` (`1.0`, `1.60×10⁻¹¹`) | **High-confidence `AlkB` `Fe(II)/2OG` RNA/DNA repair dioxygenase** (`CATH 2.60.120.590`; strict segment) |
| `ERR1719296_415312` | **Stn 81 ortholog `end_motif_trunc` (`0` DNA)** | `585 aa` (`6/6` oc) | `0.15` / `33.7` (`0`/`0`) | `AFDB50` weak (`0.956`, `0.0072`); `CATH` weak (`0.35`, `0.38`); `BFVD`: `0` | Unresolved low-confidence fold (shallow MSA; `23.3%` Arctic id, no `GDD`) |
| `ERR1740121_603261` | **Strict 3-ocean motif (`0` DNA)** | `430 aa` (`3/6` oc) | `0.19` / `30.8` (`0`/`0`) | `AFDB50` weak (`0.817`, `1.53`); `BFVD`: `0` | Unresolved low-confidence fold (shallow MSA) |
| `ERR1719296_824044` (`DxxxxD`) | Stn 67 `comp_shift` (`0` DNA, no motif) | `345 aa` (`5/6` oc incl. Arc) | `0.36` / `41.0` (`17`/`0`; core `54.7`) | `AFDB50` `3′→5′` exo (`0.999`, `0.022`, `q=134–262`) & `DRBM` (`0.992`, `0.0025`); `CATH 3.30.420.10` (`0.992`, `0.019`); `BFVD`: `0` | **Tentative, low-global-confidence** local-core hit to RNase H-like/`3′→5′` exonuclease (not an RdRp; `GFDPLGED` does not align to DEDD active site) |
| `ERR1719296_97028` (`GDD`) | Stn 67 `comp_shift` (`0` DNA, no motif) | `292 aa` (`5/6` oc) | `0.76` / `78.4` (`211`/`153`) | `AFDB50` *Alexandrium catenella* (`1.0`, `1.58×10⁻¹²`, `56.5%` id) + NDP-sugar transferase (`5.03×10⁻⁹`); `CATH 3.90.550.10` (`1.0`, `9.4×10⁻⁵`); `BFVD`: `0` | High-confidence **GT-A glycosyltransferase** (likely *Alexandrium*-clade host `comp_shift` spillover) |
| `ERR1719296_223169` | **Stn 67 `comp_shift` (DIRECT DNA hit in `ERR599295`!)** | `516 aa` (`6/6` oc) | `0.41` / `58.3` (`207`/`127`) | `AFDB50` *Alexandrium andersonii* (`1.0`, `2.28×10⁻⁸`, `32.6%` id); `CATH 3.80.10.10` (`1.0`, `9.8×10⁻⁶`); `PDB: 7VTP` (`1.0`, `4.2×10⁻⁴`), `3TSR` (`1.0`, `0.011`); `BFVD`: `0` | High-confidence **LRR horseshoe solenoid** (confirmed DNA-positive *Alexandrium*-clade host mRNA spillover) |

---

## 6. Visualization, Font Verification & Independent QC

- **Figures (`scripts/make_figures.py`):** Figures 1–3 follow `scripts/_pub_style.py` (`#FFFFFF` background, dark ink `#111827`/`#000000`, bold uppercase panel letters `A`–`D`, centered bold titles, open top/right spines, zero gridlines, frameless legends, and Arial/Helvetica/DejaVu Sans typography) and passed programmatic `verify_min_font(fig, min_pt=11.8)` validation, `pub_style_audit.py` (0 violations), deterministic SHA-256 replay, and manual visual inspection of every rendered 300-DPI PNG.
- **Interactive Explainer (`explainer.html`):** Self-contained HTML/CSS/JS walkthrough embedding verified subsets of `results/*.json`, tested programmatically across all interactive states and zero-leak verified.
- **Independent Fresh-Context QC (Round 1 `qc-c312-1` and Round 2 `qc-c312-r2-sci`, `qc-c312-r2-pub`):**
  - **Round 1 (`qc-c312-1`, pre-AF3):** Independently audited cross-artifact numeric reconciliation across all `4` pillar JSONs, `README.md`, `METHODS.md`, `explainer.html`, and Figures 1–3, plus SVG font sizes (`≥ 9.0 pt`) and zero-leak checks. Fixed 3 critical + 5 moderate issues (separating `≥10 A in 12 bp` from `A6+`; aligning Stn 81 `4.9×` tandem-vs-BUSCO and `P = 8.4 × 10⁻⁵`/`0.0036` stats; removing hardcoded binary/environment hints; correcting the quoted post-poly(G) tail, Cape Cod Bay `2/172` total, explicit `0/62` [`1/68`] denominator, `.gitignore` `.cache/` coverage, and neutral `ERR6349682` labeling).
  - **Round 2 (2-reviewer post-AF3 pass: `qc-c312-r2-sci` & `qc-c312-r2-pub`):** Caught and fixed critical AF3 tier/DNA-provenance distinctions (separating strict `end_motif_polyG` `AlkB` `1405350` from Stn 67 `comp_shift` host spillover `97028` and DNA-positive `223169`; tempering low-pTM `824044` [`pTM = 0.36`, core `pLDDT = 54.7`] to a tentative local-core hit and dropping the unsupported DEDD active-site alignment claim), updated Figure 3c labels + fixed the Figure 3d x-tick collision (`>= 9.0 pt` verified), aligned qualitative evidence ratings and `rating-low` styling across `explainer.html`, added `-lz`/`-lm` to the C build commands, and wired `CACHE_DIR` into `scripts/analyze_af3_foldseek.py`.

---

## 7. Code, Data Manifest, and Reproducibility

All `3` C scanners (`1,912` LOC), `1` tiered cache-builder script (`126` LOC), `9` portable Python scripts (`4,856` LOC, zero hardcoded personal paths), `1` self-contained interactive walkthrough (`explainer.html`), `6` archived data files (`data/`), and `5` machine-readable results JSONs (`results/`) live under `conjecture-312-plankton-rna-genome/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/scan_segments.c` | C (408) | Streaming Logan `c/` terminal-motif (`CTCAAG`/`CTTGAG+polyG`/Arctic 3′ UTR) & dinoSL scanner |
| `scripts/dna_read_scan.c` | C (791) | Multi-mode (`exact31`, `strict50`, `exon30`, `ry45`) Logan `u/`/`c/` & raw DNA read scanner |
| `scripts/strand_map.c` | C (713) | Fast stranded paired-end RNA mapper with decile profiling & 5′/3′ SL/poly(U) end forensics |
| `scripts/build_cache.sh` | Bash (126) | Tiered cache-builder (`--core`, `--dna`, `--stranded`, `--dsrna`, `--all`) populating `C312_CACHE` from Logan S3, RCSB PDB, UniProt, and ENA |
| `scripts/_paths.py` | Py (16) | Portable path & `C312_CACHE` resolver |
| `scripts/_pub_style.py` | Py (159) | Publication figure style, dark-ink palette, & `>= 11.8 pt` font validator |
| `scripts/audit_segments.py` | Py (1,396) | Canonical segment orientation, terminal/SL forensics, MMseqs2 + 4-iter clustering & Swiss-Prot annotation |
| `scripts/audit_dna_depletion.py` | Py (503) | Stratified single-copy/high-copy/organellar dinoflagellate DNA null control & PR2 18S host census |
| `scripts/audit_strand_coabundance.py` | Py (1,053) | Unbiased antisense distributions, SL asymmetry, stoichiometry, Cape Cod Bay & 53-run FLDS dsRNA audit |
| `scripts/audit_rdrp_core.py` | Py (742) | 20-HMM viral/splipalmivirus RdRp screen, 5× AA-shuffled motif null, `3MMP`/Foldseek, `dN/dS`, & helper census |
| `scripts/analyze_af3_foldseek.py` | Py (216) | Summarizes AlphaFold 3 Server `model_0.cif`/confidence metrics and 5-DB Foldseek JSON hits (`results/af3_foldseek_dark_core.json`) |
| `scripts/make_figures.py` | Py (584) | Generates verified `≥ 11.8 pt` publication-grade Figures 1–3 (`PNG` 300 DPI + `SVG`) |
| `scripts/extract_telemetry.py` | Py (187) | Reproducible extraction of coded swarm/session time, token/cache counts, tool calls, and LOC inventory |
| `explainer.html` | HTML/JS | Self-contained interactive walkthrough embedding verified `results/*.json` data and Figures 1–3 |

```bash
# 1. Compile C scanners
clang -O3 conjecture-312-plankton-rna-genome/scripts/scan_segments.c -o scan_segments
clang -O3 conjecture-312-plankton-rna-genome/scripts/dna_read_scan.c -o dna_read_scan -lm
clang -O3 conjecture-312-plankton-rna-genome/scripts/strand_map.c -o strand_map -lz

# 2. Populate C312_CACHE (--core fetches 15 flagship Logan c/ + PDB 3MMP + Swiss-Prot; use --all for DNA/stranded/FLDS)
export C312_CACHE=/path/to/c312_cache
bash conjecture-312-plankton-rna-genome/scripts/build_cache.sh --core
python3 conjecture-312-plankton-rna-genome/scripts/audit_segments.py
python3 conjecture-312-plankton-rna-genome/scripts/audit_dna_depletion.py
python3 conjecture-312-plankton-rna-genome/scripts/audit_strand_coabundance.py
python3 conjecture-312-plankton-rna-genome/scripts/audit_rdrp_core.py
python3 conjecture-312-plankton-rna-genome/scripts/analyze_af3_foldseek.py

# 3. Regenerate verified >= 11.8 pt Figures 1-3
uv run --with matplotlib --with numpy --with scipy --with pillow python3 conjecture-312-plankton-rna-genome/scripts/make_figures.py
```

---

## 8. Coded Compute & Swarm Telemetry

Executed via **Antigravity CLI** using a 5-agent swarm (`session-c312-main` coordinator + 4 parallel domain workers) plus an independent fresh-context pre-release QC auditor (`qc-c312-1`), all running **Gemini 4 Neon (High)**. Final 6-agent totals (extracted reproducibly via `scripts/extract_telemetry.py`):

| Coded Session | Role | Wall / Active Time | Model Calls | Tool Calls | Uncached Input | Cache Reads (`Hit%`) | Output Tokens |
|---|---|---|---:|---:|---:|---:|---:|
| `session-c312-main` | Coordinator + synthesis, figures & AF3/Foldseek | 95.0 m active *(across 2 sessions)* | 166 *(+1 cp)* | 218 | 2,512,747 | 38,888,669 (`93.9%`) | 225,950 |
| `worker-1-segments` | Pillar 1 segment mining & clustering | 46.0 m / 46.0 m | 105 | 139 | 655,590 | 23,427,404 (`97.3%`) | 184,772 |
| `worker-2-dna` | Pillar 2 stratified DNA null control | 54.0 m / 54.0 m | 101 | 145 | 514,992 | 16,647,450 (`97.0%`) | 159,189 |
| `worker-3-strand` | Pillar 3 antisense, SL & FLDS dsRNA | 63.9 m / 63.9 m | 111 | 186 | 546,236 | 20,789,420 (`97.4%`) | 187,685 |
| `worker-4-rdrp` | Pillar 4 split RdRp, core & helpers | 61.8 m / 61.8 m | 107 | 149 | 631,396 | 24,826,026 (`97.5%`) | 214,831 |
| `qc-c312-1` | Fresh-context adversarial QC audit | 6.8 m / 6.8 m | 16 | 43 | 255,858 | 2,801,195 (`91.6%`) | 45,413 |
| **Combined Total** | **6 agents (5-agent swarm + QC)** | **~95 m active coordinator** | **606 *(+1 cp)*** | **880** | **5,116,819** | **127,380,164 (`96.14%`)** | **1,017,840** |
