# Methods

*Computational audit of Anthropic Claude Conjecture #31 ("Experimentally supported: A family of phage nucleases may use short RNA guides to cut DNA at 8-bp sites").*  
**Date:** 2026-12-26  
**Scope:** Independent computational re-analysis of primary public genomic, structural, phylogenetic, metatranscriptomic, WGS, and published gel image datasets.

---

## Study design and target claims

The live Conjecture #31 page (`https://conjectures.claude.com/genome-gazing/31`, API version `v2`, released `2026-12-17T16:56:35Z`) and its linked technical paper (Yoon et al. 2026, *"Scaling agentic discovery reveals anomalous biological phenomena"*) were fetched freshly on 2026-12-25 and archived verbatim in `data/conjecture_31_snapshot_2026-12-25.txt`. Claims were partitioned into four independent, parallel analytical pillars executed on Apple Silicon (`Darwin 24.6.0 arm64`, 8 CPU cores, 8 GB RAM, Python 3.13.12, `uv`, `MAFFT`, `IQ-TREE 3`, `HMMER 3.4`, `BLAST+`, `minimap2`, `samtools`, `PyMOL`, `ViennaRNA 2.8.0`):

1. **Pillar 1 (`audit_p1_family_structure.py`):** Public FRIDGE family census, structural alignment against `PDB: 9MTY` and `PDB: 8WT6`, catalytic DEDD/Ser241 and domain-charge architecture, Cluster GD synteny, and ML phylogeny.
2. **Pillar 2 (`audit_p2_repeats_guides.py`):** De novo repeat detection across GD1 phages, GD2–4 sisters, and divergent MAGs; per-position Shannon entropy; ViennaRNA secondary-structure folding vs. Altschul-Erickson dinucleotide shuffles; 4-tier guide-end complementarity nulls and 49-pair covariation geometry; and a 1,936-rule multiple-testing scan with held-out cross-validation.
3. **Pillar 3 (`audit_p3_depletion_evolution.py`):** Multi-order Markov (orders 0 to 5) self-target depletion with exact reverse-complement symmetry verification, 1-mismatch/length/reversed/dinucleotide controls, REBASE motif checks, synthetic and empirical ANI identity-by-descent null curves resolving the FRIDGE-negative relative paradox, orthologous dispersed-repeat purging traces, Follow-up #1 real-genome 8-mer availability, and Illumina WGS minor-allele error-floor testing.
4. **Pillar 4 (`audit_p4_rnaseq_and_wetlab.py`):** Exhaustive Logan S3 HMM scan of 154 of 155 non-amplicon runs across all four cited RNA-seq BioProjects (`PRJNA957733`, `PRJEB59221`, `PRJNA364805`, `PRJNA1115801`), primary read mapping onto `SRR29193657_180196`, quantitative pixel densitometry of published gel images (`paper-2de.png` and `yoon_2026.pdf` Supplementary Fig. 4e–f), and a structured biochemical control/transparency audit.

---

## Public datasets and sequence retrieval

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| Target conjecture & technical paper | `conjectures.claude.com/genome-gazing/31` (`v2`), Yoon et al. (2026) PDF, `paper-2de.png` | Reference claims, gel densitometry, Supp Fig. 4e pixel widths | `data/conjecture_31_snapshot_2026-12-25.txt` |
| FRIDGE seed & Cluster GD1 phages | `QIG57856.1` (`MN908685.1` PauloDiaboli), `QWY83972.1` (`MZ150783.1` A3Wally), `YFY45131.1` (`PZ531200.1` Dodo) | Public FRIDGE+ complete phage cohort (18 repeats, 9 unique loci) | `data/p1_fridge_catalog.tsv`, `data/p2_public_repeats.tsv` |
| Cluster GD2–4 FRIDGE-negative sisters | `ON637770.1` (Big4), `OK040793.1` (Zooman), PhagesDB `Erasmago`, `OP068343.1` (Cece), `OK040790.1` / `NC_073468.1` (Pumpernickel) | Synteny and sister-phage depletion controls | `data/p3_genome_depletion.tsv` |
| Divergent MAG & MGnify FRIDGE homologs | `MBU6201269.1` (`JAGWXX010000021.1`), `MHS2006644.1` (`JBXLPE010000182.1`), `HEX7600131.1` (`DASVIC010000062.1`), `MDG6918295.1` (`JAFMAK010000002.1`), `HZV24738.1` (`DASRZB010000016.1`), ENA `OZ512466.1`/`OZ516070.1`/`OZ524933.1`, 9 MGnify30-C2 reps | Family diversity, repeat absence in MAGs, ML phylogeny, 4-seed HMM | `data/p1_fridge_homologs.faa`, `data/p1_fridge_catalog.tsv` |
| Reference structures & AlphaFold model | `PDB: 9MTY` (TasR), `PDB: 8WT6` (IS621), `AF-0000000000271511-model_v2` (archived AlphaFold2 v2 for `QIG57856.1` / `A0A6G6XIK6`) | Domain-resolved `cealign` TM-score, DEDD geometry, Foldseek (`mode=3diaa`) | `data/p1_structure_hits.tsv` |
| Host chromosomes & unrelated phages | `NZ_CP031425.1` (*M. foliorum*), `NZ_CP064873.1`, `NZ_CP162522.1`, `NZ_CP103793.1`; 25 unrelated *Microbacterium* phages; `OR222099.1`, `OQ999401.1` | Host R-M exclusion, Follow-up #1 8-mer availability | `data/p3_genome_depletion.tsv` |
| Phage Illumina WGS runs | `SRR25641502` (A3Wally MiSeq, 1.15M reads), `SRR39864441` (Dodo NextSeq 1000, 781k reads) | Minor-allele target completion and `ATTGATTC->ATTGATTA` validation | `results/p3_depletion_evolution_audit.json` |
| Environmental metatranscriptomes | `PRJNA957733` (46 runs), `PRJEB59221` (41 runs), `PRJNA364805` (1 run), `PRJNA1115801` (79 runs); Logan S3 `s3://logan-pub/c/<RUN>/` (154/155 non-amplicon runs, 29.72 GB); `SRR29193657` 3M read pairs | Exhaustive environmental FRIDGE census and in vivo transcription profile | `data/p4_bioproject_metadata.tsv`, `data/p4_env_fridge_loci.tsv` |

---

## Analytical pipelines

### 1. Family census, structural comparison, and phylogenetics (`audit_p1_family_structure.py`)
- **Iterative sequence & HMM discovery:** Starting from `QIG57856.1`, iterative `nr_cluster_seq` BLASTP walking, 7-phage Cluster GD 6-frame HMMER screening, EBI HMMER v1 `hmmsearch` (`seed4` and `seed8` profiles against UniProt 245.0M, RefProt 89.5M, PDB 170.7k, and MGnify30-C2 v2026_07 128.7M non-singleton clusters), ENA circular Chloroflexota chromosome extraction, and Foldseek `mgnify_esm30` converged on 20 curated homologs plus 3 borderline MGnify30-C2 hits (*E* = 1.89 × 10⁻³ to 6.03 × 10⁻³). Full NCBI `nr`/`refseq_protein`/`env_nr` web queues remained stalled in `WAITING` and were documented explicitly rather than awaited indefinitely.
- **Structure & domain alignment:** `QIG57856.1` mapped via UniParc `UPI0013EFD8AE` to deleted TrEMBL `A0A6G6XIK6`, yielding exact archived model `AF-0000000000271511-model_v2` (264/264 aa, mean pLDDT 91.11). Domain-resolved structural alignments (`N`: 1–135; `C`: 136–264) against `9MTY` (`TasR`) and `8WT6` (`IS621`) were computed in PyMOL via `cealign` with TM-scores normalized to query and target lengths. Pfam 37.2 annotations used `hmmscan`. Foldseek API (`mode=3diaa`) queried `afdb50`, `mgnify_esm30`, `bfvd_v3`, `afdb_swissprot`, `cath50`, and `pdb100`; 8/8 active sampled UniProt hits were verified as canonical IS110 transposases (`PF01548` ± `PF02371` + Ser241 motif).
- **Phylogeny:** 33 sequences (17 FRIDGE, 6 `TasR`, 8 `IS110/IS621`, outgroups `TnpB` `8BF8` and `Cas12f` `9I8Y`) were aligned with `MAFFT L-INS-i`, trimmed (`full_trimmed`: 273 columns; `ruvc_core_trimmed`: 140 columns), and inferred in `IQ-TREE 3` (`-mset LG,WAG,Q.pfam,JTT -m MFP -B 1000 -alrt 1000`, selecting `Q.PFAM+F+R3` and `Q.PFAM+R3`). Unrooted bipartition supports were parsed directly from the raw IQ-TREE `.treefile` without `Bio.Phylo.root_with_outgroup` (which shifts edge labels when outgroups are paraphyletic), separating all 17 FRIDGE taxa from the 16 non-FRIDGE taxa at 85.9/84 and resolving five internal FRIDGE subclades (100/100, 99.8/100, 92.7/95, 85.5/88, 88.2/58) across an unresolved internal backbone (0/22).

### 2. Repeat arrays, RNA folding, complementarity nulls, and rule scan (`audit_p2_repeats_guides.py`)
- **De novo discovery & entropy:** Tandem arrays and genome-wide dispersed repeats were detected across 3 GD1 phages, 4 GD2–4 FRIDGE-negative sisters, and 6 divergent bacterial MAG loci (2.0 to 30.8 kb available; `DASVIC010000062.1` truncated to 1,997 bp) using positive-control-validated `blastn-short` (`word_size=7, dust=no, evalue=10`) and exact 13-mer seeding. Unique 59-nt cassettes (`n = 9` unique guide-pair loci centered on `ACCCGAAATGGGC` at 0-based positions 23..35, corresponding to 1-based positions 24..36 in `README.md`, `explainer.html`, and Fig. 2) were profiled by Shannon entropy (`bits`, base 2). Orthologous dispersed guide turnover was measured between `MN908685.1:81840` / `MZ150783.1:82495` and `MN908685.1:96533` / `PZ531200.1:98093`.
- **RNA secondary structure:** Every repeat was folded on both `+` and `-` strands across four window lengths (43, 51, 59, 67 nt) in `ViennaRNA 2.8.0` (`RNA.fold` and partition-function `pf` unpaired probabilities), compared against 100 exact Altschul-Erickson dinucleotide-preserving shuffles per repeat and 500 non-repeat 59-nt `MN908685.1` windows. Strict internal loops required unpaired central guide strands flanked by base-paired inner and outer stems without extra hairpins; relaxed internal loops permitted 1-nt bulges.
- **4-tier complementarity nulls & 49-pair covariation:** Exact 2-nt Watson-Crick overlap (`L[-2:] == rc(R)[:2]`) on `n = 9` unique guide pairs was tested against (1) uniform 25% bases, (2) empirical `MN908685.1` and guide-marginal base compositions, (3) non-degenerate 10-nt concatenated (`L+R_raw`) Altschul-Erickson dinucleotide shuffles (10,000 replicates, flagging fixed-endpoint degeneracy of isolated 5-nt shuffles), and (4) all `9! = 362,880` exact cross-repeat permutations. Pairwise WC enrichment and mutual information were tested across all 49 0-based positions (16..22 × 37..43) via 2,000 permutations per pair.
- **1,936-rule scan & cross-validation:** All combinations of guide lengths 4+4, 5+5, 6+6, 0-based start offsets `l0=14..20` and `r0=35..41` (non-overlapping), 4 strand polarities, and 0 to 3 nt overlaps were scored with matched-order Markov expectations (order 3 for 5 bp, order 4 for 6 bp, order 5 for >=7 bp), Benjamini-Hochberg FDR, Bonferroni correction, Tandem-4 discovery to Dispersed-5 held-out validation, and 9-fold leave-one-locus-out CV.

### 3. Self-target depletion, ANI identity-by-descent, purging, and WGS minor alleles (`audit_p3_depletion_evolution.py`)
- **Depletion & symmetry controls:** Terminal repeats (15.3–15.5 kb TREPs) were deduplicated for primary counts (both deduplicated and full-genome counts reported), and repeat cassettes were masked ±60 bp (<= 1,000 bp per genome). Expected counts were computed under per-genome Markov models of orders 0 through 5 with exact double-stranded reverse-complement symmetry verified (max discrepancy = 0.00). Controls included reversed sites, complement-only sites (mathematically identical double-stranded to reversed), exact 1-mismatch positions 1 through 8, 6- to 9-mer length step tests, 200 Eulerian dinucleotide-shuffled site sets, and `Bio.Restriction.AllEnzymes` (>=6 bp) REBASE scans.
- **Sister-phage IBD curve & orthologous purging:** Pairwise genome alignments (`blastn` / `minimap2`) quantified weighted ANI and coverage across 13 real phage pairs, supplemented by a 10-point synthetic base-frequency-preserving mutation ladder (70 to 99% ANI, 5 replicates/step) measuring O/E of random 0-count 8-mers (all and GC 3–4/8) in diverged relatives. Orthologous loci for all 3 sibling-specific dispersed swaps (`D1_AW_ONLY`, `D1_PD_ONLY`, `D3_DO_ONLY`) were aligned across GD1 and GD2–4 outgroups.
- **Follow-up #1 & WGS minor alleles:** All 32,896 canonical 8-mers were tallied across PauloDiaboli, 25 unrelated *Microbacterium* phages, and 4 host chromosomes stratified by GC count (0/8 to 8/8). Primary Illumina reads (`SRR25641502` and `SRR39864441`) were mapped with `minimap2 -ax sr` and piled up (`samtools mpileup`, base-quality thresholds `Q>=20`, `Q>=30`, `Q>=35`) to compare minor-allele frequencies completing 1-mismatch target sites against Ti/Tv-matched 0-count (n = 50) and reversed controls, requiring bidirectional strand verification for >=2-read calls.

### 4. Environmental metatranscriptomes and published wet-lab audit (`audit_p4_rnaseq_and_wetlab.py`)
- **4-BioProject Logan scan & read mapping:** All 167 ENA runs across `PRJNA957733`, `PRJEB59221`, `PRJNA364805`, and `PRJNA1115801` were cataloged; 154 of 155 non-amplicon runs (`SRR24667945` absent from Logan S3) totaling 29.72 GB of `.contigs.fa.zst` files were streamed through 6-frame translation (`min_aa = 60`) and `hmmsearch` using a validated 4-seed FRIDGE HMM (`QIG57856.1`, `MBU6201269.1`, `MHS2006644.1`, `HEX7600131.1`; leave-one-out recall *E* <= 3.3 × 10⁻²⁹). Every hit (*E* <= 0.1 / 0.05) was verified by `nr_cluster_seq` BLASTP. For the sole confirmed locus (`SRR29193657_180196`), 3,000,000 paired spots (1.62% of library) were streamed via `fastq-dump`, mapped with `minimap2 -ax sr`, and quantified by strand, insert size, feature depth, and 5′/3′ read endpoints.
- **Gel densitometry & pixel accounting:** `paper-2de.png` and high-resolution raster extracts from `yoon_2026.pdf` page 46 (Supp Fig. 4e–f) were analyzed in Python (`numpy`, `scipy`, `PIL`). Local lane backgrounds (0–255 inverted intensity), saturation-clipped pixel counts (<= 5), uncut vs. cut band integrals, `N18` dust-speck masking (142-px spot at y = 318.4), vertical cut-band peak/FWHM migration, bottom-strand doublet valley-to-peak ratios, WT lane duplication correlation between Fig. 3e and Supp Fig. 4f, and Supp Fig. 4e bar-segment pixel widths (332.931 px total) were computed deterministically.

---

## Statistical analysis and modeling

Small-sample proportions report both numerator/denominator (`k/n`) and exact 95% confidence intervals (Wilson score and Clopper-Pearson where noted). Observed-to-expected Poisson ratios report exact Garwood 95% confidence intervals and one-sided exact Poisson tail probabilities `P(X <= obs | lambda = exp)`. Multiple-hypothesis scans apply both Benjamini-Hochberg FDR (`q`) and Bonferroni adjustments. All JSON artifacts enforce strict RFC 8259 serialization (`allow_nan=False`).

---

## Figure generation

All four publication figures (`figures/fig1` through `figures/fig4`, 300 DPI PNG and vector SVG) were generated directly from tracked `results/*.json` and `data/*.tsv` files via `scripts/make_figures.py` and `scripts/_pub_style.py` (`uv run --with matplotlib --with numpy`) with zero external cache dependency, deterministic SVG hashing (`conjecture-31-pub`, `Date=None`), and programmatic `>= 11.8 pt` font validation.

---

## Session and computational telemetry

| Metric | Scientific investigation | End-to-end through publication prep |
|---|---|---|
| Session date (local / UTC) | 2026-12-25 / 2026-12-26 | 2026-12-26 |
| Coordinator model | Gemini Neon (XHigh) | Gemini Neon (XHigh) |
| Parallel pillar workers | 4 × Gemini Helium (XHigh) (`p1`–`p4`) | 4 × Gemini Helium (XHigh) |
| Fresh-context QC/rigor verifier | Gemini Neon (XHigh) read-only loop | Rounds 1–2 resolved all Critical/Moderate findings; Round 3 `PASS` (0 Critical, 0 Moderate) |
| Data volumes streamed | 29.72 GB Logan S3 zst (154 runs), 3M RNA-seq pairs, 1.94M phage WGS reads, PDB/AFDB/ENA/NCBI | All ephemeral caches purged post-verification |

---

## Code, data manifest, and reproducibility

All scripts resolve external scratch caches through **one** environment variable (`C31_CACHE`) via `scripts/_paths.py` (`pillar_cache("<pillar>")`). `scripts/make_figures.py` runs from a clean checkout reading only tracked `results/` and `data/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (27) | Portable path and single `C31_CACHE` resolver |
| `scripts/_pub_style.py` | Py (159) | Local publication figure style (`>= 11.8 pt` floor, deterministic SVG, dark ink) |
| `scripts/build_cache.sh` | Bash (45) | Fetches pinned primary inputs into `C31_CACHE` for clean-checkout replay |
| `scripts/audit_p1_family_structure.py` | Py (1,231) | Pillar 1: public FRIDGE census, structure (`AF2`/`9MTY`/`8WT6`), Foldseek, ML phylogeny |
| `scripts/audit_p2_repeats_guides.py` | Py (1,924) | Pillar 2: repeat discovery, entropy, ViennaRNA folding, 4-tier nulls, 1,936-rule scan |
| `scripts/audit_p3_depletion_evolution.py` | Py (1,791) | Pillar 3: Markov depletion, sister ANI IBD curve, purging trace, Follow-up #1, WGS alleles |
| `scripts/audit_p4_rnaseq_and_wetlab.py` | Py (1,128) | Pillar 4: 154-run Logan metatranscriptome scan, `SRR29193657` mapping, gel densitometry & controls |
| `scripts/make_figures.py` | Py (497) | Clean-checkout 300-DPI PNG + SVG generator for Figs. 1–4 |

```bash
# 1. Populate C31_CACHE and verify repository hygiene
export C31_CACHE=/tmp/c31_cache
bash conjecture-31-fridge-nucleases/scripts/build_cache.sh
python3 scripts/verify_audit.py --strict conjecture-31-fridge-nucleases

# 2. Regenerate figures from tracked results/ and data/ (zero external cache needed)
uv run --with matplotlib --with numpy python3 conjecture-31-fridge-nucleases/scripts/make_figures.py
```
