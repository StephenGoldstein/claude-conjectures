# Methods

*Computational audit of Anthropic Claude Conjecture #29 ("Viral tRNAs with two anticodon-like loops may read 8–16 nucleotides as a single codon").*  
**Date:** 2026-12-26  
**Scope:** Independent computational re-analysis of Logan S3 metagenomic contigs, AWS SRA Open Data raw reads, ENA/NCBI metadata, Rfam `RF00005` and `ViennaRNA 2.8.0` RNA folding, alternative splicing and bypassing tests, statistical and duplicate-study audits, 33-Pfam homing-endonuclease scans, capsid/decoration phylogenies, 20-structure RCSB PDB 3D geometry/steric modeling, and CrossRef/OpenAlex/Europe PMC prior-art verification.

---

## Study design and target claims

The live Conjecture #29 page (`https://conjectures.claude.com/genome-gazing/29`, API version `v3`, released `2026-12-17T16:42:01Z`) and text extracted from its four SVG figures were archived verbatim in `data/conjecture_29_snapshot_2026-12-26.txt` and `data/conjecture_29_figure_text_2026-12-26.txt`. Work was partitioned into four independent pillars running on Apple Silicon (`Darwin 24.6.0 arm64`, 8 cores, 8 GB RAM, Python 3.13.12, `uv`, `gcc`, `HMMER 3.4`, `DIAMOND 2.1.23`, `BLAST+`, `MAFFT`, `IQ-TREE 3`, `ViennaRNA 2.8.0`, `PyMOL`). Strict stdin-pipe streaming prevented full `.contigs.fa.zst` or FASTQ files from touching disk (peak `/tmp/c29_cache` ~113 MB; final pre-purge 108 MB; zero `fasterq-dump` temp directories created).

---

## Public datasets and retrieval

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| Target conjecture | `conjectures.claude.com/genome-gazing/29` (`v3`) | Reference claims, disclosed caveats, follow-ups, cited runs | `data/conjecture_29_snapshot_2026-12-26.txt` |
| 7 gene-and-insert runs (Logan S3) | `SRR35384741`, `ERR3281027`, `SRR16110263`, `SRR39021949`, `SRR29948366`, `ERR17500359`, `ERR17627338` | Recover cited contigs, insert-tRNA pairs, sister control, host ORFs (26.7 Gb / 163.9M contigs streamed) | `data/p1_contigs.fa`, `data/p1_cited_contigs.fa`, `data/p1_fulllength_trnas.fa` |
| Manatee Springs + 16 unique 8-nt runs (Logan S3) | `SRR12852557`, `SRR12852560`, `SRR12852572` (unitigs-only), `SRR12852574`, `SRR12852575`, plus 16 8-nt runs (26 runs total incl. overlaps; 159.0M contigs) | Recover capsid/decoration inserts, clonal Lake Matano check, splicing/BHB/bypassing tests | `data/p2_insert_contigs.fa`, `data/p2_insert_sites.tsv`, `data/p2_ena_metadata.tsv` |
| Raw DNA read pipes (AWS SRA Open Data) | `ERR17500359` (10M), `SRR39021949` (16M), `SRR39021940` (6M, out-of-sample), `ERR3281027` (10M × 2), `SRR35384741` (10M) | Exact read-level insert confirmation (52M mates, 23.18 GB decompressed, 0 bytes saved) | `data/p2_raw_read_checks.json` |
| BioProject duplicate & S3 audits | `PRJNA666620` (72 runs), `PRJNA540674` (15 runs), `PRJNA1475440` (21 runs), 39 named runs | Exact read/base duplicate check, library metadata audit, `aws s3 ls` availability | `data/p3_ena_prjna_comparison.json`, `data/p3_s3_availability.tsv` |
| Pfam HMM libraries | `RF00005` (Rfam 15.0 seed, 955 tRNAs); 33 mobile/HE/EndA/intein HMMs (`PF01844.31`, `PF00961`, `PF03161`, `PF01541`, `PF01974`, `PF14890`, etc.) | tRNA homology scoring and Follow-up #2 homing-endonuclease/mobile-element scan | `data/p3_followup2_hmm_hits.tsv` |
| 20 RCSB PDB structures (51.09 MB `.cif.gz`) | `7K00`, `4V6F`, `8HTZ`, `7ZHG`, `9SRE`, `6Y0G`, `4L47`, `2UXC`, `5NP6`, `6D90`, `4V84`, `1SER`, `4ARC`, `3A3A`, `3RG5`, `3ADD`, `2BTE`, `1WZ2`, `1EHZ`, `4TRA` | Ribosomal mRNA spans, decoding-center clearances, rigid-body steric clashes, Type II tRNA reach | `data/p4_pdb_inventory.tsv`, `data/p4_ribosome_distances.tsv`, `data/p4_steric_clashes.tsv`, `data/p4_trna_landmarks.tsv` |
| Literature & citation APIs | CrossRef, Europe PMC, PubMed E-utilities, OpenAlex (20 cited refs, 220 citing works, 169 2024–2026 hits) | Reference verification, self-citation audit, Anderson 2002 ceiling, 2024–2026 novelty scan | `data/p4_references_verified.tsv`, `data/p4_seligmann_citations_audit.tsv`, `data/p4_recent_literature_2024_2026.tsv` |

---

## Analytical pipelines

### 1. Contig recovery, full-length viral RNA reconciliation, and host taxonomy (`audit_p1_*.py`, `audit_p1_fast_filter.c`)
- **Logan S3 streaming & contig numbering reconciliation:** A compiled C 6-frame protein 6-mer / DNA 15-mer filter scanned 163.9M contigs (26.7 Gb) piped from `aws s3 cp --no-sign-request ... - | zstd -dc`. Output files for `SRR35384741`, `SRR16110263`, and `ERR17627338` reached the 6 MB safety cap. All four cited contig IDs were fetched directly: `SRR35384741_214819` (10,930 bp, 8-nt `CGGUGACG`), `ERR3281027_59508` (4,117 bp, 9-nt `UAACCCGUU`), `SRR29948366_660856` (1,051 bp, 9-nt `UAGCCCGUU`), and `SRR39021949_175216` (264 bp unrelated glycosyltransferase in Logan S3, reflecting Anthropic's separate de novo 11.5-kb assembly IDs). The actual 15-nt virus in Logan is `SRR39021949_91198` (9,407 bp, `UAGCCCCCAUCGGUC`, + strand, 1,130 bp edge-to-edge gap to the insert; 1,239 bp 5'-to-5' distance matching Anthropic's "1.2 kb upstream").
- **Full-length 5'-extension reconciliation (`audit_p1_fulllength_reconcile.py`):** Comparing Pillar 1's initial windows against Pillar 2's longer hit on `SRR39021949_91198` (1-based `4236..4344`, -41.50 kcal/mol) revealed that Pillar 1 had trimmed 15–17 nt off the 5' ends of `t299` (+15), `t328` (+17), `t175` (+16, plus 4 nt trimmed at 3' `2654→2650`), and `t390` (+15), masking their outer acceptor stems and fourth internal hairpin (D-arm position). Re-running `ViennaRNA 2.8.0` with 200 exact Altschul-Erickson dinucleotide shuffles (`rng seed 2901`) and `nhmmer --rna --watson` (both default `-E 10` and `--max -E 100 --incE 100`) on full-length coordinates gave:
  - `t299` (`295..397` +, 103 nt): 4 hairpins, 11 outer bp, MFE -43.00, *z* = -2.72, *P* = 0.0199, `RF00005` max 6.1 bits (`31..70`); trimmed 88 nt: 3 hp, MFE -31.90, *z* = -1.36, *P* = 0.0995.
  - `t328` (`2430..2532` -, 103 nt): 4 hairpins, 11 outer bp, MFE -55.10, *z* = -3.47, *P* = 0.0050, `RF00005` default 6.0 / max 6.0 bits (`45..69`); trimmed 86 nt: 3 hp, MFE -43.20, *z* = -2.85, *P* = 0.0100.
  - `t175` (`2545..2650` +, 106 nt): 4 hairpins, 8 outer bp, MFE -42.30, *z* = -4.25, *P* = 0.0050, `RF00005` max 8.1 bits (`41..66`); trimmed 94 nt: 3 hp, MFE -29.50, *z* = -2.17, *P* = 0.0199.
  - `t390` (`4236..4344` +, 109 nt): 4 hairpins, 7 outer bp, MFE -41.50, *z* = -2.99, *P* = 0.0050, `RF00005` max 6.9 bits (`40..67`); trimmed 94 nt: 3 hp, MFE -33.70, *z* = -2.60, *P* = 0.0149.
  - `t353` (`3245..3342` -, 98 nt): 4 hairpins, 7 outer bp, MFE -37.30, *z* = -1.90, *P* = 0.0547 (Pillar 1 100-shuffle run: *z* = -1.74, *P* = 0.0594), `RF00005` max 2.0 bits (`48..66`).
  - Controls: `ctrl_RF00005_Ala_G3U70` (72 nt, 30.9 bits, `4..68`, MFE -33.60, *z* = -2.59, *P* = 0.0299), `ctrl_RF00005_TypeII_vararm` (86 nt, 15.4 bits, `6..68`, MFE -42.00, *z* = -3.64, *P* = 0.0100), `ctrl_RF00005_Arg_CCG` (72 nt, 16.8 bits, `5..67`, MFE -29.40, *z* = -2.48, *P* = 0.0249).
- **Opening-energy calibration & alternative-RNA tests (`audit_p1_trna_rigor.py`):** MFE closure of `t299`/`t328` loop 2 `UUAACGA` to a 3-nt `AAC` loop incurs `ΔΔG_ens` = +2.30 / +2.40 kcal/mol (*P*_open = 0.024 / 0.020), matching canonical `tRNA-Ala` `UUUGCAA` (`ΔΔG_ens` = +2.34 kcal/mol, *P*_open = 0.022). Excising 14–26 nt from loop 2 raised `RF00005` by +3.8 to +9.7 bits (13.8–14.2 bits max), matching Type II variable-arm excision (+7.5 bits). Circular permutations yielded 0 bitscore gain.
- **Host taxonomy (`NCBI nr` QBLAST):** Fourteen primary ORFs plus `CAP328` were queried (throttled ≥0.4 s; `ERR175` ORF1/ORF5 queued in JSON). Portal (`CAP328`, `CAP353`), MCP (`ORF328_c1286_1747`, `ORF328_c872_1282`), decoration (`DEC299`, `DEC328`), and terminase large subunit (`ORF353_c7917_9572`) top-hit `Methanosarcinaceae`, `Nanobdellia`, and `Aenigmatarchaeota` (33.1–54.8% AA ID), with deeper hits crossing into bacterial phyla and `ORF353_c7094_7750` top-hitting `Pseudomonadota` (48–51%, *E* = 5.95 × 10⁻¹⁹).

### 2. Metadata, 26-run insert recovery, splicing/bypassing, and raw-read streaming (`audit_p2_*.py`)
- **ENA/NCBI metadata:** All 39 unique cited runs across 45 discovered studies were audited via ENA Portal API and NCBI SRA XML. `PRJNA1475440` (`SRX33773504`, `SRR39021940–60`) and `PRJNA1137933` (`SRX25438470`, incl. `SRR29948366`) are labeled `RNA-Seq/METAGENOMIC/PCR` yet state verbatim *"total viral genomic DNA was extracted and purified using Maxwell RSC... NEXTflexTM Rapid DNA-Seq"*. `ERR17500359` (`PRJEB112502`) is `WGA/GENOMIC/RANDOM`; `ERR3281021/27/29` (`PRJEB32173`) are `WGS/GENOMIC/RANDOM PCR`; `ERR17627338` (`PRJEB114667`) is Oxford Nanopore PromethION (168.46 GB FASTQ, 8.77 GB Logan contigs). `SRR8996944` (`library_name=RNA_V3`, `PRJNA540674`) states `sample_title=V3_DNA` and *"HiSeq of DNA from virus particles"*.
- **26-run streaming & frame-agnostic aligner:** Two-stage `diamond blastx` (8 seeds then expanded DB) scanned 158,958,545 contigs (`SRR12852572` unitigs-only, 2.06 GB in `s3://logan-pub/u/`), keeping 2,547 hit contigs (2.17 Mb). Frame-agnostic `v2` alignment against 597 uninterrupted relatives (490 capsid, 107 decoration; `--max-hsps 0 --frameshift 15`, `k = 3` anchors) yielded 39 events (32 at ≥75% flank identity: 20 passing Anthropic's stop rule, 12 stop-free natural indel controls; 10 unique strict loci). All 9 recovered strict-filter Lake Matano assemblies (10/20 cited 8-nt runs are Lake Matano; `SRR7616090` is absent from `data/p2_insert_sites.tsv`) share the identical 50-bp capsid junction `TGGGATAACGCGACCCGCGCCAACCGGTGACGATCCCGCATGAGGACATA`.
- **Mechanisms & raw reads:** Zero-disk `fastq-dump -Z --split-spot` pipes from AWS SRA Open Data streamed 52M read mates (23.18 GB decompressed, `23,182,606,790` bytes) after ENA HTTPS throttled to 1.2 MB/s. `ViennaRNA 2.8.0` tested linear deletions (1–60 nt), canonical `GU-AG`, group I (`5'U`/`3'G`), group II (`GTGYG`), hammerhead (`CUGANGA`), strict/relaxed BHB motifs (20–50 exact dinucleotide shuffles), flanking mRNA stem-loops (`q30`, `[-40,+10]`, `z60`, 100 shuffles), and all-frame 2–3 nt take-off/landing matches.

### 3. Statistical audit, duplicates, Follow-up #2 HMMs, and phylogenies (`audit_p3_*.py`)
- **Statistical recomputations:** Exact two- and one-sided Fisher, Barnard pooled, Boschloo, Clopper-Pearson/Wilson 95% CIs, Šidák/Bonferroni curves (*M* = 1–50), design-effect clustering sensitivity (DEFF 1.25–2.0), exact *n* = 5 permutation partitions (`[2,2,1]` → 4/120 = 0.0333; `[4,1]` → 24/120 = 0.2000), and exact uniform/GC-adjusted in-frame 2-nt hop-repeat math (`1 - (15/16)^2 = 31/256 = 0.1211`, 5.45/45; 30%/70% GC = 7.18/45).
- **`PRJNA666620` vs. `PRJNA540674` & Logan S3:** Three exact read+base duplicates verified (`SRR12852567=SRR8996931` 42,481,767 / 12,829,493,634; `SRR12852569=SRR8996937` 47,428,038 / 14,323,267,476; `SRR12852570=SRR8996938` 33,590,807 / 10,144,423,714) with 0 shared MD5s, `collection_date` shifted `2017-05` to `2020-05`, and `instrument_model` shifted `NextSeq 500` to `Illumina NovaSeq 6000`. `aws s3 ls` verified 38/39 named runs in `s3://logan-pub/c/` (22.79 GB) and 39/39 in `s3://logan-pub/u/` (72.37 GB).
- **Follow-up #2 & phylogenies (`audit_p3_partb_analysis.py`):** 31 deduplicated contigs (92,149 bp; 966 `std` and 1,143 `uagQ` 6-frame ORFs ≥45 aa; 0/31 untruncated ±10 kb) were scanned with 33 Pfam HMMs (`--cut_ga` + exploratory `E <= 1e-3`). Three `PF01844.31` `HNH` hits were compared via 3-way `blastp` (34.7–53.7% AA ID). Exact `tblastn` coordinates aligned the three `HNH` contigs for Fig. 3c: `SRR39021949_91198` (9,407 bp; tRNA `4236..4344` +, DEC `4364..4810` +, MCP `5031..5897` +, insert `5475..5489` +, `HNH` `9216..9407` - truncated), `SRR35384741_214819` (10,930 bp; MCP `1668..2560` -, insert `2079..2086` -, DEC `2750..3211` -, tRNA `3245..3342` -, `HNH` `9398..9652` +), and `ERR3281021_164686` (4,560 bp; `HNH` `684..944` +, intact MCP `3200..4069` -, partial DEC `4360..4560` -). MCP (*n* = 21) and DEC (*n* = 14) alignments (`MAFFT --auto`) were inferred in `IQ-TREE 3` (`Q.PFAM+G4`, `-B 1000`, `-alrt 1000`).

### 4. 3D ribosome geometry, steric clashes, and literature audit (`audit_p4_*.py`, `render_fig4_pymol.py`)
- **Streaming mmCIF parser & coordinate checks:** 20 RCSB PDB structures (51.09 MB `.cif.gz`) were parsed directly from `_atom_site` records with insertion-code-exact `(auth_seq_id, pdbx_PDB_ins_code)` indexing (note `4L47` chain IDs vs. RCSB metadata verified directly from sequences `QX=AUGCCCUA`, `QY=UCGUUCGG1ACGA`). mRNA `P–P` and `C3'–C3'` distances, A-site clearances (`7K00`: `A1493` 2.59, `A1492` 2.70, `uS12` 3.11, `G530` 3.23, `uS3` 2.91, `uS5` 4.25 Å), intramolecular tRNA spans (`1EHZ`, `4TRA`, `3RG5`, `3A3A`, `1WZ2`), and A↔P anticodon steps (21.65–22.28 Å) were measured explicitly.
- **Rigid-body clash & voxel cavity tests (`7K00`):** Sanity checks yielded 0 clashes < 2.2 Å for native `7K00` A-tRNA and 1 for `4L47` `SufA6`. A second motif (`loop_7nt`, `mini_ASL_11nt`, `full_ASL_17nt`) was placed across 48 SO(3) rotations at `+4` to `+15 nt` along the mRNA channel and on a 60-direction × 12-rotation Fibonacci shell (`R = 12–32 Å`). Cavity volumes within `R <= 8 Å` were evaluated at ≥2.6 Å clearance. `render_fig4_pymol.py` rendered `figures/panel_fig4_ribosome_pymol.png` via headless `pymol -cq` (`orthoscopic 1`, `clip slab 50`, `ray 1800, 1200`).
- **Literature audit:** All 20 cited references were verified (`title_overlap = 1.00`) via CrossRef, Europe PMC, PubMed E-utilities, and OpenAlex; 220 citing works for Refs 7, 8, and 12–16 were classified for self-citations and experimental validations; 169 Europe PMC / bioRxiv (`SRC:PPR`) records from 2024–2026 were screened for viral two-looped tRNAs.

---

## Statistical analysis and modeling

All proportions report exact `k/n` and Clopper-Pearson or Wilson 95% confidence intervals. Group tests use two-sided Fisher exact, Barnard pooled, Boschloo, Wilcoxon signed-rank, and exact binomial tests; multiplicity curves use Šidák adjustment. All JSON files enforce strict RFC 8259 (`allow_nan=False`).

---

## Figure generation

All four figures (`figures/fig1` through `figures/fig4`, 300 DPI PNG and vector SVG) were generated cleanly from tracked `results/*.json`, `data/p4_steric_clashes.tsv`, and tracked `figures/panel_fig4_ribosome_pymol.png` via `scripts/make_figures.py` and `../style/figure_style.py` (`uv run --with matplotlib --with numpy --with scipy`), with zero dependency on `C29_CACHE` and programmatic `>= 9.0 pt` font validation.

---

## Session and computational telemetry

| Metric | Scientific investigation | End-to-end through publication prep |
|---|---|---|
| Session date (local / UTC) | 2026-12-26 | 2026-12-26 |
| Parallel pillar workers | 4 × Gemini Helium (XHigh) (`p1`–`p4`) | Pillar 3 Part B triggered post-P1/P2; full-length tRNA reconciliation run in synthesis |
| Fresh-context QC/rigor verifier | Gemini Neon (XHigh) read-only loop | Rounds 1–2 resolved all Critical/Moderate findings (`C1`–`C3`, `M1`–`M9`, `m1`–`m6`); Round 3 `PASS` (0 Critical, 0 Moderate, 0 Minor) |
| Peak disk footprint (`C29_CACHE`) | 108 MB final / ~113 MB peak (0 full FASTQs stored) | All ephemeral caches purged post-verification |

---

## Code, data manifest, and reproducibility

All scripts resolve external scratch caches through **one** environment variable (`C29_CACHE`) via `scripts/_paths.py` (`pillar_cache("<pillar>")`). `scripts/make_figures.py` runs from a clean checkout reading only tracked `results/`, `data/`, and `figures/panel_fig4_ribosome_pymol.png`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (27) | Portable path and single `C29_CACHE` resolver |
| `scripts/build_cache.sh` | Bash (30) | Fetches pinned page JSON, `RF00005` HMM, and `PDB: 7K00` |
| `scripts/audit_p1_extract_cited.py` | Py (134) | Pillar 1: extracts 4 exact cited contigs from Logan S3 |
| `scripts/audit_p1_fast_filter.c` | C (277) | Pillar 1: compiled 6-frame protein 6-mer / DNA 15-mer pipe filter |
| `scripts/audit_p1_scan_7runs.py` | Py (289) | Pillar 1: streams 7 gene-and-insert Logan S3 runs |
| `scripts/audit_p1_trna_rigor.py` | Py (683) | Pillar 1: ViennaRNA, `RF00005`, covariation, BHB, and permutation checks |
| `scripts/audit_p1_build_json.py` | Py (397) | Pillar 1: assembles strict RFC 8259 JSON and QBLAST taxonomy |
| `scripts/audit_p1_fulllength_reconcile.py` | Py (309) | Full-length 5'-extended 5-arm folding, 200 shuffles, `RF00005` `nhmmer` |
| `scripts/audit_p2_metadata.py` | Py (466) | Pillar 2: ENA/NCBI metadata and RNA-seq search across 45 studies |
| `scripts/audit_p2_fetch_seeds.py` | Py (146) | Pillar 2: fetches seed capsid/decoration proteins |
| `scripts/audit_p2_stream_runs.py` | Py (373) | Pillar 2: streams 26 Logan S3 runs via pipe + `DIAMOND` |
| `scripts/audit_p2_inserts_mechanisms.py` | Py (1,399) | Pillar 2: frame-agnostic aligner v1, splicing, and bypassing checks |
| `scripts/audit_p2_inserts_v2.py` | Py (971) | Pillar 2: strict v2 aligner and mechanism assembly |
| `scripts/audit_p2_focal_and_supplement.py` | Py (614) | Pillar 2: focal 15-locus verification, `+4 = C`, and BHB shuffles |
| `scripts/audit_p2_raw_reads.py` | Py (264) | Pillar 2: zero-disk AWS SRA raw-read pipes (52M mates) |
| `scripts/audit_p3_statistical_audit.py` | Py (754) | Pillar 3: exact statistical, power, tie, and transparency audit |
| `scripts/audit_p3_ena_and_s3.py` | Py (484) | Pillar 3: `PRJNA666620`/`PRJNA540674` duplicates and S3 inventory |
| `scripts/audit_p3_followup2_and_phylogeny.py` | Py (697) | Pillar 3: 33-Pfam HMM setup and reusable Follow-up #2/tree pipeline |
| `scripts/audit_p3_partb_analysis.py` | Py (798) | Pillar 3 Part B: 31-contig `HNH` scan, MCP/DEC trees, 3'-end tie check |
| `scripts/audit_p3_build_results.py` | Py (193) | Pillar 3: assembles Part A/B strict JSON |
| `scripts/audit_p4_ribosome_3d.py` | Py (1,260) | Pillar 4: 20-PDB mmCIF parser, spans, clearances, clash and cavity tests |
| `scripts/audit_p4_trna_landmarks.py` | Py (198) | Pillar 4: insertion-code-exact canonical and Type II tRNA landmarks |
| `scripts/audit_p4_literature.py` | Py (611) | Pillar 4: 20-ref check, 220-work citation audit, 2024–2026 scan |
| `scripts/audit_p4_assemble.py` | Py (259) | Pillar 4: assembles strict RFC 8259 JSON |
| `scripts/render_fig4_pymol.py` | Py (150) | Renders tracked `figures/panel_fig4_ribosome_pymol.png` via `pymol -cq` |
| `scripts/make_figures.py` | Py (580) | Clean-checkout 300-DPI PNG + SVG generator for Figs. 1–4 |

```bash
# 1. Populate C29_CACHE core pinned inputs and verify repository hygiene
export C29_CACHE=/tmp/c29_cache
bash conjecture-29-viral-twoloop-trnas/scripts/build_cache.sh
python3 scripts/verify_audit.py --strict conjecture-29-viral-twoloop-trnas

# 2. Regenerate figures from tracked results/ and panel_fig4_ribosome_pymol.png
uv run --with matplotlib --with numpy --with scipy python3 conjecture-29-viral-twoloop-trnas/scripts/make_figures.py
```
