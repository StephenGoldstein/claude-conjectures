# Stress Test: Anthropic Claude Conjecture #111 (Common Hippo Heavy-Chain-Only IgG)

**Date:** 2026-12-19  
**Target conjecture:** [Claude Conjectures: Genome Gazing #111](https://conjectures.claude.com/genome-gazing/111) (*"Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids"*, released 2026-12-17).  
**Interactive walkthrough:** [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-111-hippo-igg/explainer.html) ([source](explainer.html)) · **Full Methods & Telemetry:** [METHODS.md](METHODS.md)

---

## Background

Among mammals, heavy-chain-only IgG antibodies, which dispense with light chains by deleting the CH1 constant exon and remodeling the variable-domain (FR2) interface, were thought to be unique to camelids. Conjecture #111 proposes that the common hippopotamus independently evolved heavy-chain-only IgG via a CH1-deleted constant gene (`H1`) absent from its sister species, the pygmy hippo, while leaving open puzzles around an apparent 79% RNA-seq jump, hinge-less dimer stability, a second uncharacterized ΔCH1 gene, and split structural docking results.

## Verdict

**The core conjecture is strongly supported, and our audit uncovers four mechanistic features that solve Anthropic's open puzzles and reframe how these antibodies work.**

Re-analyzing the gap-free diploid common hippo IGH locus (`GCF_030028045.1`), 5 hippo WGS genomes, 60.47 million raw paired-end RNA-seq reads (`SRR2183469`), and 4 antibody crystal structures confirms that common hippos independently evolved an actively expressed, germinal-center-selected heavy-chain-only IgG (G3 / H1) alongside conventional four-chain IgGs (52–79% by marker across the multi-tissue RNA pool).

### What Anthropic Reported vs. What This Audit Resolves & Adds

| Question | What Anthropic Reported | What This Audit Resolves or Discovers |
|---|---|---|
| **1. H1 ΔCH1 gene & selection** | 1,091-bp CH1 deletion, `GT→AT` hinge loss, and `A93` marker in 5/5 common hippos (absent in pygmy hippo). | **Confirmed on gap-free diploid assembly:** Zero gaps and 0/4,000 bp haplotype divergence across H1 (homozygous/fixed), with strong purifying selection across CH2–CH3 (*dN/dS* = 0.17–0.30). |
| **2. Unexplained 79% RNA-seq jump** | H1 made up 27% at CH2 start (`A93`-linked), yet a `J→CH2` vs. `J→CH1` comparison jumped to 79%. | **Solved via HiSeq GC dropout:** Active hippo CH1 5′ ends average 71–73% GC (classic Illumina high-GC dropout) vs. 63% GC on H1 CH2 (where H1 sits at 21–36%). Also confirmed exact H1 membrane BCR (`CH3→M1`) splicing. |
| **3. Hinge-less neck & IgG4 arm-swapping (Follow-up #2)** | Assumed hinge-less H1 lacks inter-heavy-chain disulfides and asked if it swaps halves like human IgG4. | **Reframed + two discoveries:** H1 is *not* lower-hinge disulfide-free; it inherits ancestral `Cys232` (9.9 Å across the mobile `1HZH` neck), and it uniquely evolved FcγR/C1q-silencing `P329Q` while keeping FcRn intact. Better yet, 7.8% of H1 clones grow *de novo* somatic "neo-hinges" at `J→CH2` (5–9× over hinged IgG/IgM), proving live protein-level selection. |
| **4. Footnote "second ΔCH1 gene"** | Mentioned briefly as an uncharacterized second ΔCH1 gene predating the common/pygmy split. | **Characterized ancestral G1 (H2):** A second, older ≈2.2 kb ΔCH1 IgG with 4 tandem Cys-rich hinge exons (18 Cys), 100% CH2 nucleotide identity with pygmy hippo, present in 5/5 WGS genomes, and actively transcribed (`J→H3→H4→CH2`). Its FcRn loss (`H435P`) explains why H1 displaced it in common hippos. |
| **5. FR2 & inconclusive 2 vs. 2 docking** | Reported `E/D44` and `C47` in V lineages, but germline-filled ESMFold2 docking split 2 vs. 2 on VL pairing. | **Zero-hop FR2 proof + `7EO0` twist:** Single-molecule read pairs confirm 73.7% `E/D44` on H1 (including 5 purely somatic `Asp44` clones invisible to germline fill-ins) vs. 0% on conventional IgG/IgM (*P* = 2.2 × 10⁻⁷), plus 2× longer CDR3 (16 vs. 8 aa). Cattle Fab `PDB: 7EO0` already has a `Cys47–CDR3` disulfide while still binding VL, showing 44/45 polarity, not `Cys47` alone, ejects the light chain. |

---

## Key Findings

### 1. Common hippos encode two CH1-less IgGs with remodeled Fc motifs

- **Homozygous H1 under strong purifying selection:** Both haplotypes of the reference common hippo (`GCF_030028045.1` primary and `GCA_030028035.1` Hap2) have zero assembly gaps across the IGH locus and zero nucleotide differences across 4,000 bp of G3 (H1), confirming a fixed 1,091-bp CH1 deletion and hinge splice-donor inactivation (`GT→AT`). Across CH2–CH3, H1 evolves under purifying selection (*dN/dS* = 0.17–0.30 against conventional hippo IgGs, with zero nonsynonymous changes in CH3 relative to G4).
- **Exapted lower-hinge `Cys232` and unique Fc-silencing `P329Q`:** Unlike camelid heavy-chain-only IgGs, hippo H1 inherits an ancestral Cetartiodactyla lower-hinge cysteine (`ACETPGGP`, `Cys232`). Mapped onto intact human IgG1 (`PDB: 1HZH`), EU position 232 sits 9.90 Å apart across a highly mobile lower-hinge neck (where canonical `C229–C229` is 15.45 Å apart in the crystal), giving hinge-less H1 a built-in lower-hinge cysteine within disulfide reach. At the same time, H1 uniquely mutates the canonical FcγR/C1q Proline-sandwich site (`P329Q`, `GLQAP`) among all FcRn-intact hippo paralogs, silencing classical Fc effector binding while preserving FcRn serum recycling (`I253/H310/H435`) and `N297` glycosylation.
- **Ancestral G1 (H2) is a second, expressed CH1-less IgG:** Upstream of G2 sits a second ΔCH1 gene (≈2.2 kb deletion) that predates the common/pygmy hippo split. G1/H2 carries four tandem Cys-rich hinge exons (189 bp, 18 cysteines), shares 100% CH2 nucleotide identity with pygmy hippo (0/327 diffs vs. 1.6% intron divergence), appears in all 5 hippo WGS genomes, and produces productive in-frame `J → Hinge3 → Hinge4 → CH2` transcripts in `SRR2183469` (roughly 0.3% of IgG). Its loss of FcRn binding (`H435P`) explains why serum half-life would favor H1 once H1 evolved in common hippos.

![Figure 1: Gap-free hippo IGH locus, dual CH1-less architecture, EU Fc motif matrix, and PDB 1HZH structural mapping](figures/fig1_igh_loci_and_fc_evolution.png)
*Figure 1. Gap-free common hippo IGH locus comparing conventional IgGs against both CH1-less genes (G3/H1 and ancestral G1/H2) (**A**); EU-numbered Fc motif matrix across hippos, dolphin, camel, and human (Pygmy G1/H2 scaffold `CAXKWH010064426.1`, 0/327 CH2 diffs vs. Common G1) (**B**); and `PDB: 1HZH` Fc dimer mapping `Cys232` (9.90 Å), `P329Q`, and `R409` (**C**).*

### 2. H1 drives somatic neo-hinges, longer CDR3s, and a GC-driven 79% jump

- **Explaining the 79% paradox and confirming membrane BCR splicing:** Across 67,366 deduplicated IG read pairs from `SRR2183469`, H1 accounts for 21.1% at CH2 `A93`, 36.2% at CH2 start, and 47.6% at `P329Q`, with 99.4% of `J→CH2` junctions linked directly to `A93` versus 0.27% for hinged junctions (*P* = 7.0 × 10⁻²⁷², ruling out exon skipping). The apparent jump to 78.5% in `J→CH2` vs. `J→CH1` counts is a textbook HiSeq 2000 high-GC bias: the 5′ 90-bp window of active hippo CH1 exons hits 71.1–73.3% GC versus 63.3% GC in H1 CH2, sitting right on the Illumina >70% GC dropout cliff. We also detect exact H1-specific `CH3→M1` membrane exon junctions (0/180 mismatches on spanning pair `SRR2183469.369325`), confirming H1 is expressed as a membrane B-cell receptor.
- **Somatic "neo-hinge" evolution at H1's hinge-less neck:** Anchoring strictly at the conserved `WGxG` J-segment motif and filtering out intron retention and stops, H1 `J→CH2` junctions carry a 5.2× to 9.4× excess of productive in-frame insertions (1–19 aa) compared to hinged IgG and IgM: 7.03% of pairs (96.4% in-frame, *P* = 2.7 × 10⁻⁸⁰) versus 1.34% in conventional IgG and 0.75% in IgM, holding identically after collapsing by CDR3 clone (7.83% across 39 distinct motifs vs. 1.44% and 1.38%). Comparison to genomic haplotypes proves these inserts are 100% somatic, generated either by tandem `VTVSS` duplications or AID-mediated templated insertions across the J exon–intron boundary, providing direct *in vivo* proof of B-cell selection for steric flexibility at H1's hinge-less neck.
- **Doubled CDR3 length and 11× lone-cysteine enrichment:** Unique H1 CDR3 loops average twice the length of conventional antibodies (median 16 aa vs. 8 aa in both conventional IgG and IgM, *P* = 1.4 × 10⁻¹¹) and carry an unpaired cysteine (`1-Cys`) in 24.4% of clones versus 2.2% in conventional IgG (*P* = 8.5 × 10⁻⁵), mirroring the classic camelid VHH strategy of folding an extended, disulfide-tethered CDR3 over the vacated light-chain interface.

![Figure 2: SRR2183469 H1 share and HiSeq GC bias, somatic neo-hinge evolution, and CDR3 lengthening](figures/fig2_repertoire_and_neohinge.png)
*Figure 2. H1 transcript share across four `SRR2183469` markers showing CH1 high-GC dropout (71.1–73.3% vs. 63.3% H1 CH2) and 99.4% `A93` linkage (**A**); in-frame vs. frameshift `J–C` insertions across pairs (190/197 = 96.4%) and CDR3-collapsed clones (44/46 = 95.7%) proving H1-specific somatic neo-hinge selection (**B**); and unique CDR3 length distributions (16 vs. 8 aa) and `1-Cys` frequencies (24.4% vs. 2.2%) across H1, conventional IgG, and IgM (**C**).*

### 3. Germline `Cys47` expansion and somatic `Glu/Asp44` explain VL ejection

- **A 20× common-hippo-specific germline `Cys47` expansion:** Across 131 functional VH genes from six Cetartiodactyla species, `Cys47` is a rare ancestral allele (11.1% in cattle, 6.7% in pygmy hippo, 0% in dolphin, camel, and pig) that expanded to 37.7% (20/53 VH genes, *P* = 1.2 × 10⁻⁷) specifically in common hippo, alongside 3 camelid-like `F37+G47` VH genes. Uncollapsed WGS depth across 5 hippos rules out assembly artifacts (`VH_C47 / TMEM121` measures 18–34× in common hippos vs. 0.0× in deep pygmy hippo WGS).
- **Zero-hop single-molecule FR2 remodeling and germinal-center selection:** Restricting strictly to zero-hop physical read pairs (linking a clone's `J→C` or CDR3 directly to FR2 on the opposite mate with zero assembly hops) cleanly separates all three isotypes. H1 clones (`n = 19`) carry 73.7% hydrophilic `Glu/Asp44` (including 5 purely *de novo* somatic `Asp44` mutants from zero germline `Asp44` genes) and 68.4% `Cys47`, compared to 0/13 `E/D44` and 0/13 `Cys47` in conventional IgG and 0/10 `E/D44` in IgM (pooled *P* = 2.2 × 10⁻⁷). Codon-aligned somatic hypermutation confirms the mechanism: conventional IgG strongly purifies FR2 (*R/S* = 0.20) to keep VL docking intact, whereas H1 relaxes/remodels FR2 (*R/S* = 1.00, *P* = 0.049) while maintaining intense CDR2 affinity maturation (*R/S* = 3.38).
- **Why cattle Fab `PDB: 7EO0` solves the 2 vs. 2 docking puzzle:** Anthropic's own structural control (`PDB: 7EO0`) already contains `H:Cys47` disulfide-bonded (2.04 Å) to CDR-H3 `Cys106` while still pairing normally with VL (63 heavy-atom contacts) via hydrophobic `H:Leu45`/`H:Met44` packing against `VL:Phe102`. Thus `Cys47` stabilizes the long CDR3 without ejecting VL on its own; it is H1's strong selection for charged `Glu/Asp44` (often introduced somatically and therefore missed by germline fill-ins) that disrupts VL packing.

![Figure 3: Comparative VH Cys47 expansion, uncollapsed WGS copy number, zero-hop FR2/SHM audit, and PDB 7EO0 3D interface](figures/fig3_vh_evolution_fr2_and_3d.png)
*Figure 3. Germline VH `Cys47` expansion across six Cetartiodactyla species (**A**); zero-hop single-molecule 3-isotype FR2 remodeling (0/53 germline `Asp44`) (**B**); cattle Fab `PDB: 7EO0` showing an intact `Cys47–Cys106` disulfide alongside normal VL pairing (63 contacts ≤ 4.5 Å; FR2 44/45 polarity disrupts `L:Phe102`) (**C**); uncollapsed 5-genome WGS copy depth (Common #2 `SRR14572852` omitted because `TMEM121` = 0, raw `VH_C47` = 109.7 ka) (**D**); and codon-aligned FR2 vs. CDR2 *R/S* selection (**E**).*

---

## Remaining Open Caveats

1. **Single-animal bulk RNA-seq (`SRR2183469`):** All expression, neo-hinge, CDR3, and FR2 metrics come from one adult female common hippo tissue pool (the other three public hippo RNA-seq runs are skin or cell lines lacking B-cell transcripts). Replicating in spleen/PBMC RNA-seq from a second common hippo (and a pygmy hippo to test G1/H2 directly) would eliminate single-animal risk.
2. **No direct serum proteomics yet:** Computational data prove heavy-chain-only transcript maturation, somatic FR2 remodeling, CDR3 lengthening, and `J→CH2` neo-hinge selection, but cannot directly measure circulating serum H1 dimer mass, `Cys232` disulfide occupancy, or light-chain absence on native protein (especially for the ≈26% of H1 clones retaining `Gly44`).
3. **Long-read full-length repertoire needed for 2×2 `Cys47` × `1-Cys` pairing:** Because H1's 16-aa CDR3 pushes FR2 ≈205 bp upstream of `J→CH2` (slightly past the 198-bp median insert size of `SRR2183469`), PacBio or Nanopore full-length IGH sequencing is needed to directly count `Cys47` + `1-Cys` CDR3 co-occurrence on single molecules.

---

## Repository Contents

- [`explainer.html`](explainer.html) ([live page](https://stephengoldstein.github.io/claude-conjectures/conjecture-111-hippo-igg/explainer.html)): Self-contained interactive HTML walkthrough with an Anthropic debrief, IgG architecture switcher, 17-gene EU-Fc matrix, GC-dropout viewer, neo-hinge browser, zero-hop FR2 explorer, and lightbox figures.
- [`METHODS.md`](METHODS.md): Full Online Methods: accessions, diploid locus and EU-Fc pipelines, WGS probes, raw paired-end and zero-hop FR2 algorithms, 3D structural audit, QC revisions, replay commands, and session compute telemetry.
- [`figures/`](figures/): Publication-grade 300-DPI PNG and editable SVG Figures 1–3 (minimum font ≥ 11.8 pt verified) plus PyMOL crystal sessions (`1hzh_h1_fc.pse`, `7eo0_cys47_fr2.pse`).
- [`data/`](data/): Archived conjecture snapshot, 6-species germline VH sequences, 17-gene hippo Fc CDS, 5-genome WGS audit, and zero-hop / neo-hinge clone tables.
- [`results/`](results/): Machine-readable JSON/TSV outputs driving all figures.
- [`scripts/`](scripts/): 4 C extractors/scanners (284 LOC), `build_cache.sh`, and 9 portable Python scripts (3,039 LOC).
