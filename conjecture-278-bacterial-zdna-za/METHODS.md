# Online Methods: Computational Audit of Anthropic Claude Conjecture #278

**Target Conjecture:** [Claude Conjectures, Genome Gazing #278](https://conjectures.claude.com/genome-gazing/278) (*"Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA"*, archived verbatim in [`data/conjecture_278_snapshot_2026-12-22.txt`](data/conjecture_278_snapshot_2026-12-22.txt)).  
**Execution Date:** 2026-12-22 (deep domain-review extensions & revision 2026-12-23).  
**Reproducibility Policy:** Every metric, test statistic, and figure panel is computed deterministically from primary public structural, sequence, genomic-neighborhood, and phage/host datasets via `12` portable Python scripts under `scripts/` (zero hardcoded personal paths; external caches resolved via `C278_CACHE` in `scripts/_paths.py`).

---

## 1. Software Environment & Primary Public Datasets

### 1.1 Environment
- **OS & Hardware:** macOS (Apple Silicon `arm64`, M2 8 GB RAM; all scripts designed to stay `<1 GB` RAM and throttle NCBI E-utilities `≥0.4 s`).
- **Tools:** `python3` (`3.13`, Biopython, NumPy, SciPy, Matplotlib, Pillow), `pymol 3.1.0` (headless ray tracing), `hmmer` (`hmmsearch`, `hmmscan`, `hmmpress`), `mafft` (`--add`, L-INS-i), `iqtree3` (`Q.PFAM+G4`, 1,000 UFBoot/SH-aLRT, 10,000 RELL AU tests), `mmseqs`, `blastp`, `uv`.

### 1.2 Primary Public Datasets Audited

| Pillar / Dataset | Accessions / Source | Scale Audited | Role |
|---|---|---|---|
| **Experimental & AFDB 3D Structures** | RCSB `1QBJ`, `7C0J`, `2GXB`/`3EYI`, `1SFU`, `4KMF`, `9T6T` (ArsR B-DNA), `3Q5F`, `1H9T`, `1VTN`, `8R68` (*E. coli* ZorC cryo-EM), `8Q41`/`8Q3Y` (Can2); AlphaFold DB (`A0A6J6L6F9`, `A0A1V6HV79`, `A0A0K6ILA5`, `A6VE71`, `A0A3E5GQV8`, `A0A0R2BT23`, `A0A2U9NUF7`, etc.) | `40` audited domains (`8` pos. ctrl, `25` bact. `Triad+`, `5` B-DNA wHTH, `2` neg. ctrl) + `16` Foldseek PDB100 queries | Kabsch/TM superposition, 9-site contact & electrostatic audit, steric clashes (Z- vs. B-DNA), dark-nuclease resolution, ZorC cryo-EM mapping |
| **Pfam CL0123 HMM Library & Bacterial Corpus** | Pfam clan `CL0123` + `PF00035` (`dsrm`) + `PF02481` (`DNA_processg_A`); UniProt/InterPro/NCBI RefSeq bacterial candidates + eukaryotic/viral Zα controls + weak-match controls (`12–21` bits) | `832` HMMs; `1,028` raw → `530` curated non-IclR (`312` NR90) + `498` IclR ctrl + `47` Euk/Vir + `1,407` weak ctrl | Masked vs. unmasked HMM competition, arbitrary 3-residue triad control (`4,960` triples), entropy/site-wise conservation, IQ-TREE 3 phylogeny (`n=128`) |
| **Genomic Neighborhoods, Zorya & CapK** | NCBI IPG / GenBank slices (`±10` ORFs / `±15 kb`), curated `50`-Pfam defense/MGE HMM panel, UniProtKB `PF15611`, RefSeq `EH_Signature`, RefSeq PGAP ZorC, Type II Zorya (`ZorA2–B2–E`), *E. roggenkampii* / *P. columbae* CapK | `498` distinct `nr85` loci (`119 Triad+`, `93 mut.`, `286 noZα`) + `84` same-contig `CTRL` (`582` windows); `13,739` flanking proteins; `2,012` ZorC/ZorE survey entries | Family-stratified CMH defense-island & MGE enrichment, Zorya modular C-terminal cassette census, 240–270 aa Bacillota & CapK operon architecture |
| **Phages, Paired Hosts, Secretion & MAG Quality** | `144` complete RefSeq dsDNA phages (`7` host groups), `5` canonical hosts + `21` HMM-verified `Triad+`/`Triad−` complete-chromosome pairs, `172` `smallnuc` + `29` verified secreted/cytoplasmic nuclease benchmarks, NCBI Assembly/nuccore metadata | `9.392 Mb` phage DNA, `21` host pairs + `±10 kb` windows, `172` `smallnuc` + `213` UniProt Stage-2 carriers, `458` NCBI Union `Triad+` (`425` contig-resolved) | Follow-up #1 thermodynamic Z-DNA propensity & host avoidance; Follow-up #2 secretion/charge/Cys/operon compatibility; MAG & singleton-phylum assembly audit |

---

## 2. Pillar 1: 3D Z-DNA Interface, Sterics, Foldseek & Cryo-EM (`scripts/audit_3d_interface.py`, `scripts/render_3d_panels.py`)

1. **Cohort & Kabsch/TM alignment:** Aligned all `40` domains (`8` positive controls, `25` bacterial `Triad+`, `5` canonical B-DNA wHTHs, `2` negative controls) onto human ADAR1 Zα (`PDB: 1QBJ`, chain A) computing `n_aln`, Cα RMSD, `tm_norm_1QBJ`, and `tm_norm_query`.
2. **9-site contact, β-wing & electrostatic audit:** Evaluated all `9` canonical Z-DNA contacts (`K169, K170, N173, R174, Y177, T191, P192, P193, W195`), *cis/trans* `P192` peptide ω angle, wing span (`Y177→W195`), phosphate-ladder charge (`ladder3_net_charge` at `K169/K170/R174`), `6 Å` interface net charge, and presence of acidic (`D/E`) residues within `6 Å` of Z-DNA PO₄.
3. **Steric clash audit (`<2.2 Å` & `<2.5 Å`):** Superposed each domain (and full-length AlphaFold model) onto `1QBJ` Z-DNA and onto canonical B-DNA wHTH complexes (`ArsR 9T6T`, `MarR 3Q5F`, `GntR 1H9T`, `FoxA3 1VTN`). Group comparisons used two-sided Mann–Whitney U tests. Note that rigid-body cross-template clash counts reflect docking-angle differences across wHTH families (heterologous B-DNA wHTHs show `0–1` clashes on their cognate B-DNA vs. `7–21` on `9T6T`) and lack apo-to-holo side-chain repacking.
4. **Foldseek PDB100 & cryo-EM mapping:** Ran Foldseek API (`PDB100`) on `11` Zα-like queries (including `A0A0R2BT23` negative control) and `5` C-/N-terminal partner domains, resolving `A0A3E5GQV8` (`66–250`) against `8Q41`/`8Q3Y` CRISPR Can2 (active-site 16-Cα superposition; note `K173` `min_dist_to_8Q41_ssDNA_A = 3.24 Å` reflects backbone `K173.C–D:DA3.OP1`, while side-chain `K173.NZ` is `5.17 Å` from `D:DA3.OP2` and `3.63 Å` from `MN501`; `D158.OD2–MN501 = 2.28 Å`). Mapped *E. coli* WT (`A0A2J7KPZ2`), *M. fungiae* (`A0A0K6ILA5`), and PA7 (`A6VE71`) onto *E. coli* Type I Zorya ZorC cryo-EM (`8R68`). Note that `A0A6J6L6F9` (included in the `3/25` *cis*-P192 count) has borderline `ω_P192 = −18.4°` and `113` full-length Z-DNA backbone clashes.
5. **PyMOL 3.1 rendering:** Rendered 3 headless ray-traced panels (`ray=1`, white background, vermilion `#c85228` / teal `#0a8a76` / indigo `#4c5b8c`), staged via `/tmp/` and verified via `strings` to contain zero leaked personal/local paths in `.pse` binaries (`figures/panel_*_3d.png`, `figures/*.pse`, `figures/3d_anchors.json`).

---

## 3. Pillar 2: Masked Pfam CL0123 HMMs, Site Conservation & Phylogeny (`scripts/audit_hmm_convergence.py`)

1. **Corpus curation & global alignment fix:** Separated `498` off-target IclR regulators (`PF09339`/`PF01614`, `0/498` N–Y–W) from `1,028` raw hits to obtain `530` curated bacterial Zα-like domains (`312` MMseqs2 90%-ID NR90). Because local `PF02295.hmm` (`hmmsearch --max`) truncates before `W195` on `498/530 (94%)` domains, final residue mapping used global `MAFFT --add` against `PF02295_seed.sto` (`97.0–98.9%` agreement on α3 while recovering the β-wing). Edge cases: in the `A0A6J6L6F9` clade (`3` sequences: `A0A6J6L6F9`, `A0A6L6CWG0`, `A0A7K0VTI0`), adjacent `NN` in `KYEINNILY` causes `MAFFT --add` to shift `N173→N193`/`Y177→H197` (`NHW`, `triad_pos = False`), so `masked3` still masks 3 shifted residues (`N193`, `H197`, `W212`) while leaving true `N192` and `Y196` unmasked; additionally, `16` curated domains (`11` `CapK`/`GHKL` incl. `A0A5V6M4A7` + `5` `Other_Za_like`) were called `NY-` because `MAFFT --add` missed `W195` (none rank `PF02295` `#1` even unmasked).
2. **CL0123 HMM competition:** Built an `832`-HMM `hmmpress` database (`CL0123` + `PF00035` + `PF02481`) and scored bacterial `Triad+` (`n=165`, NR90 `n=106`), eukaryotic/viral Zα (`n=47`), and `A0A0R2BT23` with fixed `-Z 832 --domZ 832` (for cohort-comparable E-values) under (a) unmasked, (b) `masked3` (`N173/Y177/W195` → `X`), (c) `masked9` (all 9 contacts → `X`), plus a `masked3` `--max -Z 832` sensitivity pass (disabling MSV/Viterbi filtering: `1/165 = 0.61%` #1, median rank `#34`, Δbit `−11.8`).
3. **Arbitrary 3-residue control & entropy:** Tested all `4,960` triples across `32` aligned columns (NR90 `n=312`) against `1,407` weak controls (`12–21` bits) and `498` IclR controls using Laplace-smoothed independent site frequencies. Computed site-wise Shannon entropy vs. `1QBJ` solvent-exposed non-contact positions (one-sided Mann–Whitney U; overall `ALL_CURATED` *P* = `0.253`, `ZorC` *P* = `0.439`, `CapK` *P* = `0.164`, `Small_nuclease_like` *P* = `0.041`).
4. **Phylogeny & AU tests:** Aligned `128` taxa (`140` columns / `59.9%` gaps, `43` columns `<10%` gapped, MAFFT L-INS-i) across eukaryotic/viral Zα, bacterial `Triad+`/`Triad−`, and bacterial wHTH/IclR outgroups; inferred unmasked and `masked3` ML trees in `iqtree3` (`Q.PFAM+G4`, 1,000 UFBoot/SH-aLRT) and ran `10,000`-replicate RELL AU tests for (i) triad-only clustering (`EV_Za + BACT_triad_pos` apart from `BACT_triad_neg`, rejected *p*-AU = `1.43 × 10⁻⁷`) and (ii) deep homology (`EV_Za + BACT_all` vs. outgroups, unresolved *p*-AU = `0.383`).

---

## 4. Pillar 3: Expanded Defense-Island, Zorya, CapK & Bacillota Operon Audit (`scripts/audit_defense_islands.py`)

1. **Stratified genomic cohort:** Built `498` distinct `nr85` loci (`119 Triad+`, `93 Triad−_mutated`, `286 Triad−_noZa`) plus `84` same-contig shifted background `CTRL` windows (`±15 kb`, shifted `60 kb` upstream/downstream; `582` total windows).
2. **Dual classification & CMH statistics:** Scored `±10` flanking ORFs (with `±5` ORF and `±15 kb` sensitivities) via curated annotation regexes (with housekeeping exclusions) **∪** `hmmsearch` of `13,739` unique flanking proteins against a curated `50`-Pfam defense/MGE panel (`defense_mge_panel_clean.hmm`, `32` classical defense + `18` MGE Pfams, i-Evalue `≤1e-5`, domain score `≥25` bits; `797` hits; caveat: narrower than full 150+-system DefenseFinder/PADLOC catalogs for unannotated modern systems in INSDC MAGs). Self-operon components (`Zorya` for `ZorC`, `CapK_CapS` for `CapK`) were excluded from the primary defense-island metric. Computed per-family Fisher exact tests, paired McNemar (`n=84`), family-stratified Cochran–Mantel–Haenszel (CMH) odds ratios across `8` sensitivity specs, and a joint `(family × RefSeq/INSDC)` CMH control (`OR = 1.32`, 95% CI `0.78–2.24`, *P* = `0.36`, BD *P* = `0.22`) to account for source-database flank-length imbalance.
3. **Deep dives:** Quantified C-terminal domain architecture across UniProtKB `PF15611` (`n=525`), RefSeq `EH_Signature` (`n=559`), RefSeq PGAP ZorC (`n=728`), and Type II Zorya (`n=200`). Mapped immediate same-strand operon partners (`≤100 bp` intergenic gap) for `240–270 aa` Bacillota `Triad+` (`n=10`) and `CapK` (`n=113`) loci.

---

## 5. Pillar 4: Follow-up #1, Follow-up #2 & Taxonomic MAG Audit (`scripts/audit_followups.py`)

1. **Follow-up #1 (strand-symmetric Ho et al. 1986 Z-DNA propensity):** Computed sliding 12-mer `ΔG_BZ` (11 dinucleotide steps, strictly reverse-complement symmetric `CC=GG=(2.40,4.00)` and `AA=TT=(3.90,5.90)`, verified `0.00` max revcomp discrepancy; `z12`/`z15`/`z18`) plus `(RY)≥10/12`, `(CG)≥8`, and `(CA/TG)≥8` counts across `144` complete dsDNA phages (`9.392 Mb`, 7 host groups), normalized against exact Altschul–Erickson dinucleotide-preserving shuffles (`n=15`/phage), plus exact per-interval dinucleotide-preserving shuffles (`n=5`/interval over contiguous intervals `≥12 bp`) matched to wholly interior tracts (`np.all(mask[st:st+12])`) for phage IG vs. CDS (`38.3%` vs. `44.2%` GC). Re-scored all `5` canonical hosts and `21` HMM-verified `Triad+` vs. `Triad−` same-genus complete-chromosome pairs under the identical symmetric model (Wilcoxon signed-rank *P* = `0.71`; GC-matched `|ΔGC|≤0.03`, `n=15`, *P* = `0.85`), plus `±10 kb` flanking windows normalized to local dinucleotide bias (median per-locus O/E `0.488` vs. `0.456`, *P* = `0.52`; pooled `0.577`).
2. **Follow-up #2 (Biofilm / extracellular compatibility):** Replaced `3` misannotated cached UniProt accessions (`Q65HC0`, `Q9A1Y2`, `Q99XW7`) and `Q2FZB2` (toxin) with `4` verified secreted bacterial nucleases (`14` extracellular / `12` secreted vs. `15` cytoplasmic controls). Ran an upgraded Sec (standard + Gram-positive)/Tat/lipobox detector (`75.0%` sensitivity, `6.7%` FPR), TM helix detector (`KD₁₉ ≥ 1.6`), LPXTG scan, pI/net charge (`pH 5.5, 7.0`), cysteine parity (binomial), and cleaned `45`-locus neighborhood audit (`0` prophage/holin/biofilm-DNase false positives).
3. **Taxonomic & MAG quality:** Joined `smallnuc` (`172`), NCBI Union `Triad+` (`458`; `425` contig-resolved), and UniProt Stage-2 (`213`) hits to NCBI Assembly/nuccore metadata to separate complete chromosomes (`≥500 kb`), long contigs (`≥100 kb`), plasmids, MAGs, and `<10 kb` singletons.

---

## 6. Visualization, Font Verification & Independent QC

- **Figures (`scripts/make_figures.py`):** Figures 0–4 and 3S use `scripts/_pub_style.py` (`#FFFFFF` background, dark ink `#111827`/`#000000`, `0.95 pt` open axes, `#C2410C` vermilion / `#0F766E` teal / `#1D4ED8` indigo, `Arial` / `Helvetica` / `DejaVu Sans`), load values dynamically from `results/*.json`, pass programmatic `verify_min_font(fig, min_pt=11.8)`, and underwent direct visual inspection and layout polish across all panels.
- **Interactive Explainer (`explainer.html`):** Self-contained Tufte/*Nature* editorial supplement matching Conjecture #304's design system (`7` sticky tabs, KPI strip, interactive debrief switcher, sortable/filterable booktabs tables, collapsible Q&A, lightbox figures).
- **Independent Fresh-Context QC & Domain-Review Revision (`qc-c278-1`, `qc-c278-neon`, Expert Reviews #1–#2, & User Checks A–G):**
  - *`qc-c278-1` (Gemini Helium; 2 critical, 7 moderate, 4 minor, all resolved):* Fixed `explainer.html` phage vs. host-group count, `README.md` UniProt non-SF2-helicase class count (`n=135`), exact `K–K–R` (`1.2%`) vs. `3/3` basic `K/R` (`2.4%`), broad vs. strict aromatic wing, `n=160`/`172` & `sec_12`/`ext_14` denominators, `K173.C` vs. `K173.NZ` & `A0A6J6L6F9` caveats, dynamic `host_triad_pairs.csv` loading in `make_figures.py`, figure label polish, and removed `scripts/__pycache__/`.
  - *`qc-c278-neon` (Gemini Neon High, fresh context; all resolved):* Removed inverted `"acidic <6 Å"` deficit (`56.0%` vs. `62.5%`, *P* = `1.00`), reframed IQ-TREE AU tests (separating rejected triad-only transfer `1.43e-7` from unresolved deep homology `0.383`), enforced reverse-complement symmetry in `HO86_AS_SA`, harmonized `A0A009PSZ3` to `Other_Za_like`, standardized `hmmsearch -Z 832 --domZ 832` plus `--max` sensitivity (`1/165`, rank `#34`), added joint `(family × RefSeq/INSDC)` CMH (`OR = 1.32`, *P* = `0.36`), removed PA7 full-length static clash as steric barrier (`87`-aa disordered linker), and reframed Follow-up #2 secretion vs. lysis and pI (`5.13` overlapping `6/14` ext. DNases).
  - *Independent Expert Reviews #1 & #2 (`Gemini Neon XHigh`, fresh context; all resolved):* Reviewer #1 (Structural Biology & Evolution) caught the `A0A009PSZ3` phylogeny tip-ID desync (`group_counts` sum `129 → 128`, synced across all alignment/tree/metadata files), `fig1a` `100%100%` label collision, literal `` `1/165` `` backticks in `explainer.html`, `16/25` simultaneous zero-backbone-clash intersection, exact `A0A6J6L6F9` `N192`/`Y196` non-masking + `16` `NY-` total, `fig1c`/`fig1d` labels, dynamic `make_figures.py` counts, and entropy *P* = `0.253`. Reviewer #2 (Antiphage Defense, Genomics & Z-DNA Biophysics) caught stale pre-symmetry host scores in `host_zdna_results.json` (re-scored all `5` canonical hosts + `21` pairs + `±10 kb` windows under identical symmetric `HO86_AS_SA`), concatenation/boundary-straddling bias in `region_dinuc_exp` (replaced with exact per-interval dinucleotide shuffles on wholly interior tracts, updating IG O/E to `1.199` at `z15` and `0.820` at `z18`), `"Unknown"` counted in NCBI phyla (`9/10` named phyla `≥100 kb` + `1` unclassified), `RefSeq PGAP ZorC` `7 (1.0%)` core-only entries in `fig3c`/`explainer.html`, non-standard `NaN` in `defense_island_audit.json` (now strict RFC 8259 JSON), and `fig4a` monotonic sorting / `fig4c` `+` sign polish. Zero leaked paths in `.py`, `.json`, or `.pse`.
  - *Domain-Review Extensions & Checks A–G (2026-12-23, `scripts/run_review_checks_{abc,de,fg}.py`, `results/review_checks_{abc,de,fg}.json`, `figures/fig3s_cmh_sensitivity.{png,svg}`):*
    - **Check B (de-duplicated positive controls):** Dropping `1QBJ` self-hit (`n=7` with `2GXB`), `7C0J` (`n=6`), and `A0A2Y9G3B4` (`n=5`) flips `iface_6A_net_charge` (*P* = `0.069` / `0.151` / `0.332` NS) and `arsr_bdna_all_clashes_lt22` (*P* = `0.060` / `0.102` / `0.179` NS) to non-significant; `tm_norm_1QBJ`, `n_exact_canon9`, `ladder3_net_charge`, and `wing_span_aa` stay significant, while `bdna_whth` TM (`0.711`) vs. `bact_triad` (`0.733`) is NS (*P* = `0.106`).
    - **Check C (PO₄ `K/R` patch & full `n=165` `ladder3`):** Bacteria do not add shifted `K/R` within 6 Å of Z-DNA PO₄ (med `1` vs `1`, *P* = `0.66`), while cognate B-DNA wHTHs (`n=4`: `9T6T`, `3Q5F`, `1H9T`, `1VTN`; `n=7` incl. `1Z9C`/`2UZK`/`4ON0`) pack *more* total `K/R` (`4` vs `3`) with indistinguishable PO₄ net charge (*P* = `0.84`). Across all `165` bacterial `Triad+` sequences, `ladder3 ≥ +2` is `84/165` (`50.9%`), driven by `Small_nuclease_like` (`24/28 = 85.7%`) and `Helicase_nuclease` (`32/38 = 84.2%`), vs. `ZorC` (`0/28 = 0.0%`), `GHKL` (`0/4`), Euk/Vir Zα (`37/39 = 94.9%`), and `Zβ` (`1/6 = 16.7%`).
    - **Check A (`45×45` pairwise TM-score matrix & UPGMA):** `24/25` bacterial `Triad+` (all `3` `cis`-PP and all `4` XPB) fall outside the smallest natural Zα clade, which instead interleaves binding-negative *Lactobacillus* `A0A0R2BT23` (`0.773`), triad-negative `IclR` (`1MKM`/`2G7U`, `0.762`), and `A0A7W4FGZ6` (`ladder3=0`).
    - **Checks D & E (known-defense base rates, truncation & solo context):** Under our `50-Pfam` ±10-ORF pipeline (all 582 cached slices; anchor-contig-biased upper bound on `P(in)`), `Zorya` `78.6%` in (`ZorC` no-Zα `86.4%`), `Wadjet` `80.0%`, `BREX` `65.0%`, `CBASS` `64.3%`, `Type I RM` `53.9%`, `RM_all` `54.8%`, `TA` `45.1%`, `CRISPR-Cas` `25.0%` vs. random `CTRL` `15.5%`. Pillar 3 `Small nuc` truncation is minimal (`9/10` `≥10` flanks, `0/9` defense; `4/4` mut., `0/4` defense). Pillar 4 `Small nuc` (`n=45`) has `14/45` (`31.1%`) `<10` flanks; re-scored with Pillar 3 `adi.annotate_text`, defense = **`4/45 (8.9%)`** all / **`4/31 (12.9%, CI 5.1–28.9%)`** `≥10` flanks (only `2/13` BER neighbors in `operon_partners`, both *Pol IV*; `0` CARF/Cas10 across all `59` loci; `1/45` paired Type II RM MTase `MIX4193309.1`).
    - **Checks F & G (promoter orientation, public datasets & RefSeq Viral screen):** `144` dsDNA phages (`n=10` per-interval Eulerian shuffles) show **no depletion** at divergent (`←|→`) intergenic regions (`z15`: div `2.00` vs. tan `1.06` vs. conv `1.08`; `z18`: div `1.15` vs. tan `0.84` vs. conv `0.65`, paired Wilcoxon *P* = `0.011`); `42` hosts match (`div > conv`, *P* = `0.001–0.019`). Paired `Triad+` vs. `Triad−` hosts (`n=21`; `n=20` chrom.-only dropping plasmid `NC_010404.1` `p3ABAYE`) show null divergent avoidance (*P* = `0.28–0.78`). **Public dataset correction:** Visser et al. (2022) *NAR* `Psora-seq` is **`PRJNA805241`** (44 raw SRA runs, no GEO bigWigs), whereas `PRJNA844206` = `GSE213028` (*E. coli* GapR/T7 RNAP/Hi-C); `0` phage-infection Z-DNA mapping datasets found. Full **RefSeq Viral (`722,823` proteins; `575,513` phage-named)** + `144` phages + `7,040` UniProt `Caudoviricetes` screen finds **`0` intact `NYW` phage proteins** (vs. `104/104` UniProt `PF02295` viral = pox/alloherpes; GenBank/TPA MAG keyword hits `XOR28284.1` = plasmid `p3ABAYE` BREX-1 island and `DAE18505.1` = truncated 3′ contig edge).
    - **Editorial & Figure Overhaul:** Removed all floating rounded callout boxes across `fig1`–`fig4`; redesigned `fig3b` to show per-family `Triad+` vs. `Triad−` ORs + pooled rows (moving the full 9-row CMH sensitivity forest plot to `fig3s_cmh_sensitivity.{png,svg}`); redesigned `fig4c` into 4 native-unit mini-panels (zero rescaling hacks); recalibrated headline verdict, Follow-up #1 framing (removed strawman + noted self-targeting gap), and Follow-up #2 framing (removed gut-anaerobe negative claim + lysis-neighbor caveat).

---

## 7. Code, Data Manifest, and Reproducibility

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (28) | Portable path & `C278_CACHE` resolver |
| `scripts/_pub_style.py` | Py (157) | Journal-grade publication figure style, deterministic SVG hashsalt, and `11.8 pt` font verifier |
| `scripts/audit_3d_interface.py` | Py (1,030) | Pillar 1 40-structure alignment, 9-site/electrostatics, clashes, Foldseek & `8R68` mapping |
| `scripts/render_3d_panels.py` | Py (453) | Headless PyMOL 3.1 ray-traced 3D panels (`PNG`, clean `.pse`, `3d_anchors.json`) |
| `scripts/audit_hmm_convergence.py` | Py (1,647) | Pillar 2 corpus curation, 832-HMM CL0123 masking, arbitrary triad & IQ-TREE 3 phylogeny |
| `scripts/audit_defense_islands.py` | Py (1,572) | Pillar 3 582-window CMH defense-island/MGE enrichment, Zorya/CapK/smallnuc deep dives |
| `scripts/audit_followups.py` | Py (1,213) | Pillar 4 Follow-up #1 Z-DNA, Follow-up #2 secretion/biofilm & MAG assembly audit |
| `scripts/run_review_checks_abc.py` | Py (1,187) | Domain-review Checks A, B & C (de-duplicated controls, PO₄ K/R patch, 165-domain ladder, 45×45 TM matrix) |
| `scripts/run_review_checks_de.py` | Py (1,156) | Domain-review Checks D & E (known-defense base rates, MAG truncation, Pillar 4 re-score, Fig 3b stats) |
| `scripts/run_review_checks_fg.py` | Py (1,099) | Domain-review Checks F & G (divergent/tandem/convergent promoters, dataset sweep, RefSeq Viral Zα screen) |
| `scripts/make_figures.py` | Py (797) | Generates verified `≥11.8 pt` Figures 0–4 + Supplementary 3S (`PNG` 300 DPI + `SVG`) |
| `scripts/extract_telemetry.py` | Py (115) | Reproducible extraction of session/subagent compute telemetry and LOC manifest |
| `explainer.html` | HTML/JS | Self-contained Tufte/*Nature* editorial interactive walkthrough (`7` tabs + lightbox) |

```bash
# 1. Clean-checkout figure replay (zero external cache needed; reads tracked results/ and panel renders)
uv run --with matplotlib --with numpy --with scipy --with pillow \
  python3 conjecture-278-bacterial-zdna-za/scripts/make_figures.py

# 2. Pillar audits and review extensions require pillar-specific C278_CACHE subdirectories
#    (audit_3d_interface.py downloads missing PDB/AFDB files into C278_CACHE;
#    hmm, defense, followups, and review_checks_* expect pre-populated caches,
#    because no single build_cache.sh wrapper is archived yet for those intermediate downloads).
C278_CACHE=/path/to/c278_cache/struct    python3 conjecture-278-bacterial-zdna-za/scripts/audit_3d_interface.py
C278_CACHE=/path/to/c278_cache/hmm       python3 conjecture-278-bacterial-zdna-za/scripts/audit_hmm_convergence.py
C278_CACHE=/path/to/c278_cache/defense   python3 conjecture-278-bacterial-zdna-za/scripts/audit_defense_islands.py
C278_CACHE=/path/to/c278_cache/followups python3 conjecture-278-bacterial-zdna-za/scripts/audit_followups.py
C278_CACHE=/path/to/c278_cache/struct        python3 conjecture-278-bacterial-zdna-za/scripts/run_review_checks_abc.py
C278_CACHE=/path/to/c278_cache/defense       python3 conjecture-278-bacterial-zdna-za/scripts/run_review_checks_de.py
C278_CACHE=/path/to/c278_cache               python3 conjecture-278-bacterial-zdna-za/scripts/run_review_checks_fg.py
```

---

## 8. Coded Compute Telemetry

Executed via **Antigravity CLI** (`Gemini Helium (High)`) resuming cleanly from cached pillar downloads after an earlier interrupted swarm session tripped a false-positive content filter (zero data lost; all prior worker processes cleanly terminated before resume). Extracted reproducibly via `scripts/extract_telemetry.py`:

| Coded Session | Role | Wall Time | Model Calls | Tool Calls | Uncached Input | Cache Reads (`Hit%`) | Output Tokens |
|---|---|---:|---:|---:|---:|---:|---:|
| `session-c278-main` | Coordinator + synthesis, figures, explainer & docs | 48.6 m | 64 | 92 | 870,674 | 6,738,648 (`88.56%`) | 67,723 |
| `worker-1-struct` | Pillar 1 3D verification, bug fixes & PyMOL panels | 3.2 m | 25 | 35 | 128,483 | 1,743,820 (`93.14%`) | 32,860 |
| `worker-2-hmm` | Pillar 2 832-HMM masking, entropy & IQ-TREE 3 | 41.4 m | 53 | 50 | 240,215 | 6,147,471 (`96.24%`) | 95,062 |
| `worker-3-defense` | Pillar 3 582-window CMH, Zorya, CapK & smallnuc | 7.8 m | 31 | 35 | 153,790 | 2,285,633 (`93.70%`) | 59,258 |
| `worker-4-followups` | Pillar 4 Follow-up #1/#2 & MAG assembly audit | 19.7 m | 42 | 39 | 218,361 | 4,545,122 (`95.42%`) | 104,628 |
| **5-Agent Resumed Total** | **Coordinator + 4 pillar workers (excl. QC)** | **48.6 m wall** | **215** | **251** | **1,611,523** | **21,460,694 (`93.02%`)** | **359,531** |
