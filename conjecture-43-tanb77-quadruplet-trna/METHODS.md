# Methods

*Computational audit of Anthropic Claude Conjecture #43 ("A natural glycine tRNA may read four-base codons in an order of gut bacteria").*  
**Date:** 2026-12-26  
**Scope:** Independent computational re-analysis of primary GTDB r232 genomes, mouse-gut LIME-seq and DM-tRNA-seq (± AlkB), mouse fecal RNA-seq, native animal ONT metadata, mobile-element/MTase HMM scans, and public prior art.

---

## Study design and target claims

The live Conjecture #43 page (`https://conjectures.claude.com/genome-gazing/43`, API version `v1`, released `2026-12-17T16:19:13Z`) was archived verbatim in `data/conjecture_43_snapshot_2026-12-26.txt`. Work was partitioned into four independent pillars using Apple Silicon (`Darwin 24.6.0 arm64`, 8 cores, 8 GB RAM, Python 3.13.12, `uv`, `HMMER 3.4`, `DIAMOND 2.1.23`, `MAFFT`, `IQ-TREE 3`, `ViennaRNA 2.8.0`, `minimap2`, `samtools`). Pillar 2 used strict disk-bounded stdin-pipe streaming (peak `/tmp/c43_cache` = 92 MB; zero full raw FASTQ files written to disk).

---

## Public datasets and sequence retrieval

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| Target conjecture | `conjectures.claude.com/genome-gazing/43` (`v1`) | Reference claims, thresholds, 16 branch GCAs, prior-art links | `data/conjecture_43_snapshot_2026-12-26.txt` |
| GTDB r232 `o__TANB77` & outgroups | 145 genomes (P1), 80 genomes (P3), 103 genomes (P4); all 16 listed `CAG-465` branch GCAs (`GCA_017534305.1`–`GCA_051886195.1`); all 9 `f__RGIG9151` | Family census, tRNA anatomy, core/proteome frameshift discovery, MGE & MTase scans | `data/p1_genome_trna_catalog.tsv`, `data/p4_mge_firewall_catalog.tsv` |
| Rfam & structural references | `RF00005` (tRNA CM), `PDB: 4YVI` (*H. influenzae* `TrmD`), *E. coli* `GCF_000005845.2`, *C. difficile* `GCF_000009205.2`, *B. subtilis* `GCF_000009045.1` | tRNA scanner benchmark, `TrmD` pocket contacts, zero-circularity 7,296-protein DB | `data/p1_trna_anatomy_summary.tsv`, `data/p1_trna_gly_sequences.fna` |
| Mouse-gut tRNA-seq | `PRJNA1390215` (9/10 LIME-seq runs, 70M reads), `PRJNA391174` (6 matched mouse `-DM/+DM` AlkB pairs, 70.88M `-DM` + 68.41M `+DM` reads) | Direct in vivo `m¹G37` modification, RT-stop, `3'-CCA`, and expression audit | `data/p2_rnaseq_metadata.tsv`, `data/p2_trna_pos37_modifications.tsv` |
| Mouse fecal RNA-seq | `SRR29839726`, `SRR29839737`, `SRR29839744` (`PRJNA1131817`; 24M primary R1 reads + 3 Logan S3 pipes) | `C`-retention vs. `-1` `C`-deletion transcriptional slippage audit | `data/p2_mrna_c_retention.tsv` |
| Native animal ONT runs | `PRJNA1070000` (`SRR27871424`, `30`, `31`, `36`), `PRJNA607328` (`SRR30663423`), `PRJNA1183628` (`SRR31374169`, `70`), `PRJNA1279271` (`SRR34056050`, `53`) | Library prep / native PCR-free verification (109.723 Gb) | `data/p4_ont_metadata.tsv` |
| Prior art & public repos | `10.5281/zenodo.19323489`, `10.1073/pnas.2610659123`, `10.64898/2026.11.10.764470`, `ry-xu/genome-research` (`dece576`), `shirishpothi/orphan-codon-screen` | Novelty, timeline, and post-hoc threshold matrix | `data/p4_prior_art_and_thresholds.tsv` |

---

## Analytical pipelines

### 1. Family census, `G37` tRNA anatomy, and `TrmD` pocket (`audit_p1_trna_cag465_trmd.py`)
- **De novo tRNA scanning & benchmark:** `RF00005` `nhmmer` combined with a cloverleaf stem-loop solver achieved 85/85 (100.0%) standard tRNA recall on *E. coli* MG1655 (16/16 Gly/Arg/Pro) and 84/87 (96.55%) on *C. difficile* 630 (15/15 Gly/Arg/Pro, 84/84 anticodon-exact). Exhaustive multi-family `blastn-short` sweeps confirmed 0 hidden `G37` or `Arg(CCG)` genes in the 16 `CAG-465` branch genomes.
- **Structure, energetics & phylogeny:** Anticodon stem base pairs (29:41, 30:40, 31:39), GlyRS identity elements, and `ViennaRNA 2.8.0` unmodified MFEs and partition-function `bpp` / unpaired probabilities were measured across 102 `G37` and 125 `A37` sequences. `IQ-TREE 3` (`-m MFP -B 1000`, 105 unique tips) tested monophyly both unmasked and with column 37 deleted. `TrmD` orthologs (n = 142, >=170 aa) were aligned with `MAFFT` and mapped to `<=4.0 Å` contacts in `PDB: 4YVI` Chain A.
- **Core-gene frameshift self-test:** Synthetic forward and reverse-strand tests confirmed `DIAMOND 2.1.23` (`-F 15`) CIGAR orientation (`\` = +1 insertion, `/` = -1 deletion) to exact 0-nt error before scanning 35 universal core proteins across 145 genomes.

### 2. Disk-bounded streaming tRNA-seq and mouse fecal RNA-seq (`audit_p2_trnaseq_rnaseq.py`)
- **Competitive mature tRNA panel:** 303 unique mature tRNAs combined curated `TANB77` sequences from `data/p1_trna_gly_sequences.fna` (62 unique `G37`, 42 `A37`, 58 `Pro(UGG)`, 5 non-7-nt) with 136 deduplicated gut-bacterial negative controls extracted from 10 RefSeq `*_rna_from_genomic.fna.gz` references. Pillar 1 exported positions 1–73 trimmed at discriminator `U73` (ending in `GCT` for 101/102 `G37` genes), so the mature `3'-CCA` tail (genomically encoded in 101/102 `G37` genes) was appended to construct the full-length 1–76 mature tRNA reference panel. Pairwise Levenshtein distance between mouse `G37` and all `A37` is 11–35 nt (median 18), and to all `Pro` is 25–46 nt (median 31); T-arm fragments `[44:]` alone differ by as little as 1 nt, so competitive mapping required strict strand verification (`LIME-seq` R1 antisense `flag&16==16`, `DM-tRNA-seq` R1 sense `flag&16==0`), `AS_best - AS_second_diff_class >= 2`, anticodon-spanning read-through (`>=6 bp` each flank, `NM<=5`), RT-stops strictly at `rpos` in `[p37+1, p37+3]` (`rend>=68`, `NM<=2`), and sequence/UMI deduplication without reference name in the key. Dual random UMIs in `PRJNA1390215` (5 nt R1 5' and 7–8 nt R1 3' before `AGATCGGAAG`) were accommodated via `soft<=10`.
- **RNA-seq `C`-retention:** 776 `±150 bp` `C-GGN` windows extracted from 9 mouse-gut `CAG-508` genomes were screened against 24M streamed R1 reads (`SRR29839726` 4M, `SRR29839737` 4M, `SRR29839744` 16M; `>=90 bp`, `<=5%` divergence, `>=10 bp` flank each side) plus zero-disk Logan S3 `.contigs.fa.zst` pipes (`asm5` and `asm20`), tallying intact `CGGN`, `-1` `C`-deletions, and matched non-break control `C`/`CGG` deletions in the exact same windows.

### 3. Codon-blind frameshift mechanism and Follow-up #1 (`audit_p3_frameshift_mechanism.py`)
- **Zero-circularity proteome scan:** 80 GTDB r232 genomes (`44` verified `G37+`, `16` listed `CAG-465 G37-`, `4` other no-`G37` MAGs, `9` `RGIG9151`, `7` *Oscillospirales*) were searched against all 7,296 proteins (`>=80 aa`) of *B. subtilis* 168 and *C. difficile* 630 via `diamond blastx --frameshift 15 --range-culling --strand both --more-sensitive`. Raw DIAMOND drifted `1\` 1–2 codons downstream in ~28% of `CGG`-containing breaks; this was corrected with codon-blind BLOSUM62 + stop-penalty local re-anchoring alongside a `±6`-codon unique-`CGG` anchor sensitivity view (`n = 42` in `CAG-465 G37-`). Exact reference amino acids were pulled directly from the FASTA.
- **Interaction & control tests:** Fourth-base (`A`/`T`/`C`/`G`), `-1` `xxC` / single-`C` / `G34`-box slippage, and `-1` `TCN`/`CTN`/`CCN` vs. synonymous `AGY`/`TTR` comparisons used exact Fisher tests, CMH stratification, Woolf ratio-of-ORs (conservative primary p-value avoiding statsmodels cluster-weight warnings), and site-deduplicated / 1-vote-per-genome sensitivities. Follow-up #1 audited all 23 raw `T-GGN`, 22 `A-GGN`, and 0 `G-GGN` calls against `93,841` unbroken `UGG` codons.

### 4. ONT metadata, MTases, Follow-up #2 MGE firewall, and prior art (`audit_p4_ont_mge_priorart.py`)
- **ONT & MTase audit:** Primary linked papers (PMIDs `40463435`, `32381611`, `42766649`, `42429762`) verified PCR-free native R9.4.1 prep across all 9 animal runs (using NCBI PMC fallback for `PMC12130029` after Europe PMC HTTP 500). Strict DNA MTase Pfam HMMs (`PF01555`, `PF00145`, `PF02384`, `PF05869`, `PF02086`; `PF13659` returned HTTP 410 obsolete and was tracked separately via `PF13649`/`PF12161`) required `Δbitscore >= +5.0` upon deleting `C` at in-frame `CGG`; broken MTases were mapped relative to Motif I, Motif IV, and downstream Shine-Dalgarno-backed start codons.
- **MGE firewall & rare `Arg` check:** 103 genomes (including all 6 rare non-`RGIG9151` `Arg:CCG`/`UCG` calls in `shirishpothi`'s 782-species table) were scanned with 44 deduplicated Pfam MGE HMMs (`--cut_ga`). Controlled OLS regressions (`log1p(rate) ~ is_main_tanb77 + log10(N50) + GC% + completeness`, HC3 robust SEs, n = 97) tested every MGE class alongside low-GC *Oscillospirales* sensitivity (`GC <= 42%`).
- **Prior art:** Direct GitHub API, CrossRef, and Europe PMC queries verified exact commit timestamps, DOIs, and content of `ry-xu/genome-research`, `shirishpothi/orphan-codon-screen`, Melnykov (2026) Zenodo/*PNAS*, and Kim et al. (2026) bioRxiv.

---

## Statistical analysis and modeling

All proportions report exact `k/n` and Wilson 95% confidence intervals. Group comparisons use two-sided Fisher exact, Mann-Whitney U, and Woolf ratio-of-ORs tests; controlled regressions use HC3 heteroskedasticity-consistent standard errors. All JSON outputs enforce strict RFC 8259 (`allow_nan=False`).

---

## Figure generation

All four figures (`figures/fig1` through `figures/fig4`, 300 DPI PNG and vector SVG) were produced cleanly from tracked `results/*.json` files via `scripts/make_figures.py` and `scripts/_pub_style.py` (`uv run --with matplotlib --with numpy`) with zero dependency on `C43_CACHE`, deterministic SVG hashing (`conjecture-43-pub`, `Date=None`), and programmatic `>= 11.8 pt` font validation.

---

## Session and computational telemetry

| Metric | Scientific investigation | End-to-end through publication prep |
|---|---|---|
| Session date (local / UTC) | 2026-12-26 | 2026-12-26 |
| Parallel pillar workers | 4 × Gemini Helium (XHigh) (`p1`–`p4`) | Pillar 2 resumed via disk-bounded streaming |
| Fresh-context QC/rigor verifier | Gemini Neon (XHigh) read-only loop | Rounds 1–2 resolved all Critical/Moderate findings; Round 3 `PASS` (0 Critical, 0 Moderate, 0 Minor) |
| Peak disk footprint (`C43_CACHE`) | Pillar 2 peak 92 MB (0 full FASTQs stored) | All ephemeral caches purged post-verification |

---

## Code, data manifest, and reproducibility

All scripts resolve external scratch caches through **one** environment variable (`C43_CACHE`) via `scripts/_paths.py` (`pillar_cache("<pillar>")`). `scripts/make_figures.py` runs from a clean checkout reading only tracked `results/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (27) | Portable path and single `C43_CACHE` resolver |
| `scripts/_pub_style.py` | Py (159) | Local publication figure style (`>= 11.8 pt` floor, deterministic SVG, dark ink) |
| `scripts/build_cache.sh` | Bash (30) | Fetches pinned metadata, `RF00005.cm`, and `4YVI.cif` into `C43_CACHE` |
| `scripts/audit_p1_trna_cag465_trmd.py` | Py (2,754) | Pillar 1: 145-genome tRNA census, `CAG-465` loss, stem anatomy, `IQ-TREE 3`, `TrmD` |
| `scripts/audit_p2_trnaseq_rnaseq.py` | Py (1,284) | Pillar 2: disk-bounded LIME-seq, DM-tRNA-seq (± AlkB), and fecal RNA-seq `C`-retention |
| `scripts/audit_p3_frameshift_mechanism.py` | Py (1,994) | Pillar 3: 80-genome non-circular frameshift scan, `CGGA`, `xxC`/`TCN`/`CTN`/`CCN`, `UGGA` |
| `scripts/audit_p4_ont_mge_priorart.py` | Py (2,570) | Pillar 4: 9 ONT runs, MTases, Follow-up #2 MGE firewall, rare `Arg`, prior art |
| `scripts/make_figures.py` | Py (473) | Clean-checkout 300-DPI PNG + SVG generator for Figs. 1–4 |

```bash
# 1. Populate C43_CACHE core pinned inputs and verify repository hygiene
export C43_CACHE=/tmp/c43_cache
bash conjecture-43-tanb77-quadruplet-trna/scripts/build_cache.sh
python3 scripts/verify_audit.py --strict conjecture-43-tanb77-quadruplet-trna

# 2. Regenerate figures from tracked results/ (zero external cache needed)
uv run --with matplotlib --with numpy python3 conjecture-43-tanb77-quadruplet-trna/scripts/make_figures.py
```
