# Methods

*Computational audit of Anthropic Claude Conjecture #29 ("Viral tRNAs with two anticodon-like loops may read 8–16 nucleotides as a single codon").*  
**Date:** 2026-12-26  
**Scope:** Independent computational re-analysis of Logan S3 metagenomic contigs, AWS SRA Open Data raw reads, ENA/NCBI metadata, Rfam `RF00005` and `ViennaRNA 2.8.0` RNA folding, alternative splicing and bypassing tests, statistical and duplicate-study audits, 33-Pfam homing-endonuclease scans, capsid/decoration phylogenies, 20-structure RCSB PDB 3D geometry/steric modeling, CrossRef/OpenAlex/Europe PMC prior-art verification, and an independent 446-run public groundwater and spring metatranscriptome scan via Logan S3 and ENA HTTPS raw-read pipes.

---

## Study design and target claims

The live Conjecture #29 page (`https://conjectures.claude.com/genome-gazing/29`, API version `v3`, released `2026-12-17T16:42:01Z`) and text extracted from its four SVG figures were archived verbatim in `data/conjecture_29_snapshot_2026-12-26.txt` and `data/conjecture_29_figure_text_2026-12-26.txt`. Work was partitioned into four core pillars (`p1`–`p4`) plus a fifth independent freshwater metatranscriptome pillar (`p5`) running on Apple Silicon (`Darwin 24.6.0 arm64`, 8 cores, 8 GB RAM, Python 3.13.12, `uv`, `gcc`, `HMMER 3.4`, `DIAMOND 2.1.23`, `BLAST+`, `MAFFT`, `IQ-TREE 3`, `ViennaRNA 2.8.0`, `PyMOL`). Strict stdin-pipe streaming prevented full `.contigs.fa.zst` or FASTQ files from touching disk (core `p1`–`p4` peak `/tmp/c29_cache` ~113 MB / 108 MB final; `p5` cache 6.6 MB final; zero `fasterq-dump` temp directories retained).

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
| Public freshwater metatranscriptomes (ENA + Logan S3 + ENA HTTPS) | 5,768 ENA `METATRANSCRIPTOMIC` runs filtered to 904 S3-checked (895 available); 446 core groundwater/spring runs streamed (182 BioProjects, 390.8M contigs, 47.828 Gb RNA, 17.58 GB `.zst`); 9.32M raw RNA reads across 4 runs; NCBI `nt` QBLAST `RID: K096V3UC016` | Independent RNA test for viral MCP/DEC/portal transcripts, insert retention vs. excision, and five-arm viral RNA expression | `data/p5_metatranscriptome_inventory.tsv`, `data/p5_rna_hits.tsv`, `data/p5_rna_hits.fa`, `data/p5_raw_rna_read_checks.json` |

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
- **Follow-up #2 & phylogenies (`audit_p3_partb_analysis.py`):** 31 deduplicated contigs (92,149 bp; 966 `std` and 1,143 `uagQ` 6-frame ORFs ≥45 aa; 0/31 untruncated ±10 kb) were scanned with 33 Pfam HMMs (`--cut_ga` + exploratory `E <= 1e-3`). Three `PF01844.31` `HNH` hits were compared via 3-way `blastp` (34.7–53.7% AA ID). Exact `tblastn` coordinates aligned the three `HNH` contigs for Fig. 3C: `SRR39021949_91198` (9,407 bp; tRNA `4236..4344` +, DEC `4364..4810` +, MCP `5031..5897` +, insert `5475..5489` +, `HNH` `9216..9407` - truncated), `SRR35384741_214819` (10,930 bp; MCP `1668..2560` -, insert `2079..2086` -, DEC `2750..3211` -, tRNA `3245..3342` -, `HNH` `9398..9652` +), and `ERR3281021_164686` (4,560 bp; `HNH` `684..944` +, intact MCP `3200..4069` -, partial DEC `4360..4560` -). MCP (*n* = 21) and DEC (*n* = 14) alignments (`MAFFT --auto`) were inferred in `IQ-TREE 3` (`Q.PFAM+G4`, `-B 1000`, `-alrt 1000`).

### 4. 3D ribosome geometry, steric clashes, and literature audit (`audit_p4_*.py`, `render_fig4_pymol.py`)
- **Streaming mmCIF parser & coordinate checks:** 20 RCSB PDB structures (51.09 MB `.cif.gz`) were parsed directly from `_atom_site` records with insertion-code-exact `(auth_seq_id, pdbx_PDB_ins_code)` indexing (note `4L47` chain IDs vs. RCSB metadata verified directly from sequences `QX=AUGCCCUA`, `QY=UCGUUCGG1ACGA`). mRNA `P–P` and `C3'–C3'` distances, A-site clearances (`7K00`: `A1493` 2.59, `A1492` 2.70, `uS12` 3.11, `G530` 3.23, `uS3` 2.91, `uS5` 4.25 Å), intramolecular tRNA spans (`1EHZ`, `4TRA`, `3RG5`, `3A3A`, `1WZ2`), and A↔P anticodon steps (21.65–22.28 Å) were measured explicitly.
- **Rigid-body clash & voxel cavity tests (`7K00`):** Sanity checks yielded 0 clashes < 2.2 Å for native `7K00` A-tRNA and 1 for `4L47` `SufA6`. A second motif (`loop_7nt`, `mini_ASL_11nt`, `full_ASL_17nt`) was placed across 48 SO(3) rotations at `+4` to `+15 nt` along the mRNA channel and on a 60-direction × 12-rotation Fibonacci shell (`R = 12–32 Å`). Cavity volumes within `R <= 8 Å` were evaluated at ≥2.6 Å clearance. `render_fig4_pymol.py` rendered `figures/panel_fig4_ribosome_pymol.png` via headless `pymol -cq` (`orthoscopic 1`, `clip slab 50`, `ray 1800, 1200`).
- **Literature audit:** All 20 cited references were verified (`title_overlap = 1.00`) via CrossRef, Europe PMC, PubMed E-utilities, and OpenAlex; 220 citing works for Refs 7, 8, and 12–16 were classified for self-citations and experimental validations; 169 Europe PMC / bioRxiv (`SRC:PPR`) records from 2024–2026 were screened for viral two-looped tRNAs.

### 5. Freshwater groundwater and spring metatranscriptome scan (`audit_p5_*.py`, `audit_p5_fast_filter.c`)
- **ENA inventory curation & Logan S3 availability (`audit_p5_build_inventory.py`):** Four ENA Portal `library_source="METATRANSCRIPTOMIC"` habitat queries (`groundwater_aquifer` 453, `spring` 637, `lake_river_fw` 5,012, `named_anoxic_lakes` 90) yielded 5,768 deduplicated runs. Filtering excluded 2,263 non-RNA strategies (1,978 `AMPLICON`, 155 `WGS`, 63 `miRNA-Seq`, 46 `WXS`, 12 `WGA`, 8 `CLONE`, 1 `RAD-Seq`), 449 marine/estuarine/hypersaline runs, 326 unmatched habitats, 79 host/food/soil runs, 2 non-hydrologic/seasonal "spring" runs, and the three known mislabeled DNA studies (`PRJNA1137933`, `PRJNA1475440`, `PRJNA540674`), leaving 2,649 candidate runs. Logan S3 HEAD checks covered all 454 core groundwater/spring runs plus 450 curated anoxic/meromictic freshwater lake/river runs (904 checked, 895 S3-available: `groundwater_aquifer` 175/177, `freshwater_spring` 14/14, `geothermal_spring` 261/263, and `freshwater_lake_river` 445/450 pinned in `data/p5_metatranscriptome_inventory.tsv` for future follow-up).
- **Query construction & positive-control calibration (`audit_p5_build_queries.py`, `audit_p5_fast_filter.c`):** Compiled C k-mer filtering (6-frame exact protein 6-mers + reduced 11-letter protein 8-mers + DNA 15-mers + paired 12-mer anchors) was calibrated prior to scanning on all 30 known viral contigs plus the non-viral 264-bp negative control `SRR39021949_175216`. Recall was 30/30 (100.0%) with 0/1 false positive; leave-one-out distant recall holding out four divergent (~31–37% identity) contigs (`ERR17500359_531`, `ERR3281027_229645`, `SRR39021949_6922`, `SRR7617176_145708`) was 4/4 (100.0%); and full-length five-arm viral RNA recall was 5/5 (100.0% via `d15`). Downstream `diamond blastx --sensitive -e 1e-5` recalled 30/30 viral contigs and `blastn -e 1e-3` recalled 5/5 insert-tRNA contigs.
- **Core groundwater & spring scan (`audit_p5_stream_and_verify.py`):** Streaming all Logan-available groundwater, freshwater spring, and geothermal spring assemblies (`aws s3 cp --no-sign-request ... - | zstd -dc | audit_p5_fast_filter`) completed cleanly on 446 runs across 182 BioProjects: `groundwater_aquifer` (174 runs, 59 BioProjects, 184,266,830 contigs, 21.848 Gb), `freshwater_spring` (14 runs, 5 BioProjects, 9,831,933 contigs, 1.551 Gb), and `geothermal_spring` (258 runs, 118 BioProjects, 196,723,044 contigs, 24.429 Gb), totaling 390,821,807 contigs, 47.828 Gb assembled RNA, and 17.58 GB `.contigs.fa.zst` piped (0 full files written). Four large runs timed out (`SRR14366764` 272.1 MB, `SRR6201556` 493.1 MB, `SRR6201554` 522.1 MB, `SRR6201552` 579.4 MB) and 10 runs reached the 24 MB C-filter survivor cap.
- **Deep hit verification, SRA XML audit, and QBLAST (`audit_p5_deep_verify_hits.py`):** SRA XML inspection across all 111 hit-bearing runs confirmed 0 mislabeled DNA libraries (`mislabeled_dna_trap_hits = 0`). `diamond blastx --sensitive -e 1e-5` recovered 26 MCP/DEC/portal homolog contigs (15 MCP, 3 DEC, 8 portal; 16 classified `verified_genuine_rna` by SRA XML alone, 10 `ambiguous_metadata`). Zero contigs retain a Conjecture #29 8–16 nt stop-bearing insert, whereas 7 contigs (2 deduplicated lineages; alongside 10 non-hotspot MCP/DEC, 8 portal, and 1 coincidental 9-mer) span canonical insert hotspots uninterrupted with zero inserts and zero internal stop codons (using programmatically derived seed hotspot positions: `mcp_328` 0-based 154, `mcp_761` 0-based 164 / 1-based 165, `dec_328` 0-based 69 / 1-based 70, `dec_299` 0-based 55 / 1-based 56):
  - *East River, CO floodplain soil/hyporheic metatranscriptome* (`PRJNA444740`, `PRJNA444741`, `PRJNA444743`; confirmed genuine JGI metatranscriptome via *Microbiome* 2021, `DOI: 10.1186/s40168-020-00957-z`, `PMID: 34022966`): MCP `SRR6973926_685215` (607 bp, 56.4% ID, *E* = 2.88 × 10⁻⁸¹, `ka:f:6.28`) and exact substring `SRR7976667_294527` (222 bp, 59.7% ID) span the canonical 8/9/15-nt MCP hotspot uninterrupted (`AAATAWDDGTR--SNRIPQENLA`); overlapping DEC contigs `SRR6973926_98389` (298 bp, 56.8% ID) and `SRR7976667_454365` (151 bp, 51.1% ID; sharing 131 identical bp across the site) both span the canonical 9-nt DEC hotspot uninterrupted; and `SRR7977606_866441` (224 bp) spans a polycistronic `DEC*–MCP` junction. Distant `SRR7976660_36858` (`PRJNA444739`, 2,231 bp, 27.9% ID) carries `TAACCCGTT` translating in-frame as `TNPF` (no stop, coincidental).
  - *South Glens Falls, NY groundwater monitoring well* (`PRJNA366333`, `PRJNA366332`, `PRJNA366330`; verified `METATRANSCRIPTOMIC | RNA-Seq | RT-PCR`, *Environ Microbiol* 2018, `DOI: 10.1111/1462-2920.14309`, `PMID: 30051558`): three overlapping 100%-identical MCP contigs (`SRR5246525_50168` 172 bp, `SRR5246521_67925` 204 bp, `SRR6435396_305968` 162 bp; 67.4–69.4% ID) span the homologous `SRR7617176_145708` 3-nt `TAA` stop MCP site uninterrupted (`ACCGCA` = `TA`), plus C-terminal `SRR5246525_367819` (270 bp, 79.1% ID).
  - *Non-hotspot / gapped lineages:* Cedars alkaline serpentinizing groundwater (`PRJNA351917`, *Front Microbiol* 2018, `DOI: 10.3389/fmicb.2018.03141`, `PMID: 30619209`; 3 portal/MCP contigs in `SRR21423783`) and an unlinked hot spring sediment dataset (`PRJNA898080`, `DESIGN_DESCRIPTION = "metatranscriptome of hot spring sediment"`, though its BioProject `study_title` erroneously says `"normal 16S rRNA amplicon of hot spring sediments."`; `SRR23915746_89758` MCP-N and `SRR23915746_244750` MCP-C leave an unassembled ~40-aa gap across 1-based hotspot 165), plus Hainich CZE (`PRJEB28738`), `PRJNA884812`, and six distant portals.
  - *Five-arm viral RNA screening:* Across 197,656 `blastn` hits (*E* ≤ 10⁻³: 85,912 short T-arm-only, 111,744 extended; max bitscore 48.2 overall on cellular-tRNA-filtered `SRR6439730_1991287`, max 45.5 bits among the 184 retained candidates in `data/p5_rna_hits.tsv`; 0 ≥ 60 bits; 1 hit ≥ 60 nt at 61 nt; 239 retained top/linked contigs → 55 canonical cellular tRNAs filtered by `nhmmer --max -E 10` against `RF00005`, 184 candidates [126 `verified_genuine_rna`, 58 `ambiguous_metadata`]), 0 full-length five-arm two-looped viral RNAs were confirmed. NCBI `nt` QBLAST (`RID: K096V3UC016`) verified six representative longest and highest-scoring ≥40-nt hits (including #1 overall bitscore 48.2 and #1/#2 lengths 61 and 55 nt) as bacterial tRNAs, bacterial GC fragments, or a simple tandem repeat (`SRR7007217_1109378` *Hyphomonadaceae*, `SRR7007217_3153626` *Mycobacterium rhodesiae*, `ERR2809158_1232146` *Candidatus Saccharimonadota*, `SRR7007219_460633` `GAGAACCGTC` tandem repeat *z* = -0.14, `SRR6439730_1991287` *Achromobacter*, `SRR13391606_728027` *Variovorax*).
- **Zero-disk raw RNA read streaming (`audit_p5_raw_reads.py`):** True zero-disk ENA HTTPS gzip pipes (`curl | gzip -dc`, avoiding `fastq-dump` `.sra.cache` accumulation) streamed 9,319,139 raw reads across four hit runs (`SRR5246525` 1,966,080; `SRR6973926` 1,782,499; `SRR7976667` 2,883,584; `SRR23915746` 2,686,976; ~1–5% prefixes). Zero confirmed junction-spanning reads appeared across all eight targeted loci, consistent with low Logan k-mer depths (`ka:f:2.1–10.7`), leaving strand specificity unresolved at prefix depth. Direct read inspection also falsified a bare 15-mer artifact (`TGAAAGGGTGCGGGA` on `SRR5246525_367819`, 9/9 strand-biased hits, binomial *P* = 0.00391) as colliding GC-rich bacterial rRNA-like fragments.

---

## Statistical analysis and modeling

All proportions report exact `k/n` and Clopper-Pearson or Wilson 95% confidence intervals. Group tests use two-sided Fisher exact, Barnard pooled, Boschloo, Wilcoxon signed-rank, and exact binomial tests; multiplicity curves use Šidák adjustment. All JSON files enforce strict RFC 8259 (`allow_nan=False`).

---

## Figure generation

All four figures (`figures/fig1` through `figures/fig4`, 300 DPI PNG and vector SVG) were generated cleanly from tracked `results/*.json`, `data/p4_steric_clashes.tsv`, and tracked `figures/panel_fig4_ribosome_pymol.png` via `scripts/make_figures.py` and `scripts/_pub_style.py` (`uv run --with matplotlib --with numpy --with scipy`), with zero dependency on `C29_CACHE`, deterministic SVG hashing (`conjecture-29-pub`, `Date=None`), and programmatic `>= 11.8 pt` font validation.

---

## Session and computational telemetry

| Metric | Scientific investigation | End-to-end through publication prep |
|---|---|---|
| Session date (local / UTC) | 2026-12-26 | 2026-12-26 |
| Parallel pillar workers | 5 × Gemini Helium (XHigh) (`p1`–`p5`) | Pillar 3 Part B triggered post-P1/P2; full-length tRNA reconciliation run in synthesis; Pillar 5 added independent 446-run freshwater metatranscriptome scan |
| Fresh-context QC/rigor verifier | Gemini Neon (XHigh) read-only loop | Core Rounds 1–3 `PASS` (`C1`–`C3`, `M1`–`M9`, `m1`–`m6` resolved); Pillar 5 Round 1 resolved hotspot coordinate offsets (`dec_299`/`dec_328`/`mcp_761`), TSV export order, raw-read gap strings, stem regexes, and 48.2 vs. 45.5 bitscore framing; Pillar 5 Round 2 `PASS` (0 Critical, 0 Moderate; 3 Minor polish items applied) |
| Peak disk footprint (`C29_CACHE`) | 108 MB core (`p1`–`p4`) / 6.6 MB `p5` (0 full FASTQs stored) | All ephemeral caches purged post-verification |

---

## Code, data manifest, and reproducibility

All scripts resolve external scratch caches through **one** environment variable (`C29_CACHE`) via `scripts/_paths.py` (`pillar_cache("<pillar>")`). `scripts/make_figures.py` runs from a clean checkout reading only tracked `results/`, `data/`, and `figures/panel_fig4_ribosome_pymol.png`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (27) | Portable path and single `C29_CACHE` resolver |
| `scripts/_pub_style.py` | Py (159) | Local publication figure style (`>= 11.8 pt` floor, deterministic SVG, dark ink) |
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
| `scripts/audit_p5_build_inventory.py` | Py (549) | Pillar 5: curates 5,768 ENA metatranscriptomes and checks 904 Logan S3 HEADs |
| `scripts/audit_p5_build_queries.py` | Py (332) | Pillar 5: builds protein/RNA query FASTAs and positive-control panel (`p5_positive_controls.fa`) |
| `scripts/audit_p5_fast_filter.c` | C (373) | Pillar 5: compiled 6-frame protein 6-mer, reduced-11 8-mer, DNA 15-mer, and paired 12-mer pipe filter (24 MB cap) |
| `scripts/audit_p5_stream_and_verify.py` | Py (421) | Pillar 5: streams 446 Logan S3 runs and screens with `DIAMOND` + `BLAST+` |
| `scripts/audit_p5_deep_verify_hits.py` | Py (946) | Pillar 5: SRA XML audit, hotspot alignments, `RF00005` filter, QBLAST, JSON/TSV assembly |
| `scripts/audit_p5_raw_reads.py` | Py (393) | Pillar 5: zero-disk ENA HTTPS raw RNA read pipes (9.32M reads across 4 runs) |
| `scripts/render_fig4_pymol.py` | Py (150) | Renders tracked `figures/panel_fig4_ribosome_pymol.png` via `pymol -cq` |
| `scripts/make_figures.py` | Py (605) | Clean-checkout 300-DPI PNG + SVG generator for Figs. 1–4 |

```bash
# 1. Populate C29_CACHE core pinned inputs and verify repository hygiene
export C29_CACHE=/tmp/c29_cache
bash conjecture-29-viral-twoloop-trnas/scripts/build_cache.sh
python3 scripts/verify_audit.py --strict conjecture-29-viral-twoloop-trnas

# 2. Regenerate figures from tracked results/ and panel_fig4_ribosome_pymol.png
uv run --with matplotlib --with numpy --with scipy python3 conjecture-29-viral-twoloop-trnas/scripts/make_figures.py
```
