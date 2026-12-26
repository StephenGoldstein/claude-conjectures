# Cross-Conjecture Rigor Evaluation

**Date:** 2026-12-26  
**Scope:** Ten independent primary-data audits completed in this repository (#4, #29, #31, #43, #68, #111, #216, #278, #304, #312), including all three patent-flagged conjectures evaluated in December 2026 (#29, #31, #43) and Anthropic's audited pre-launch wet-lab entry (#31, one of four pre-launch wet-lab entries #31–#34).  
**Purpose:** Separate *biological signal* (whether an interesting natural phenomenon is real in public data) from *evidentiary rigor* (whether controls, statistics, data availability, prior art, and experimental proofs meet standard peer-review benchmarks).

> **Editorial note:** Ratings evaluate the *public conjecture pages and linked technical preprints* as published, using explicit rubric anchors below. Credits are given equally for strong discoveries and honestly disclosed caveats. This document reflects computational and literature re-analysis only, not independent wet-lab replication.

---

## Executive Takeaway

Anthropic's agentic discovery pipeline is **genuinely strong at surfacing overlooked sequence and proteomic anomalies** in public databases: 3 of 10 audited conjectures (#4, #111, #304) survived rigorous independent tests and grew stronger under deeper re-analysis, while 5 others (#29, #31, #43, #216, #312) contain real underlying biology worth studying.

However, **evidentiary and reporting rigor falls below standard peer-review expectations across four recurring areas**:

1. **Insufficient controls on the audited pre-launch wet-lab claim (#31):** Yoon et al. (2026) demonstrates active-site-dependent dsDNA cleavage on 4 of 24 unnamed homologs, yet omits every control required to show *RNA-guided programmability* (no minus-RNA control, no guide-swap reprogramming, no single-mismatch target, and no cut-site sequencing ladder), alongside post-hoc lane assignment across separate gels and an unexplained bottom-strand uncut doublet.
2. **Withheld sequences, run lists, and threshold definitions limit replication (#31, #29, #43, #216, #312):** Opacity is sharpest on patent-flagged #31 (1/5, withholding 42 of 43 complete genomes and all 4 active enzyme sequences) and persists across patent-flagged #29 and #43 (2/5) as well as unpatented metagenome-wide screens (#216, #312, 2/5), contrasting with well-pinned genome/transcriptome audits (#4, #111, #304, 4/5).
3. **Prior-art omissions and unvetted precedent (#43, #216, #29):** Audits uncovered missed direct 2026 predecessors and a miscited GitHub commit (#43), uncredited public virus databases (#216), and uncritical reliance on heavily self-cited, experimentally unvalidated precedent (#29).
4. **Uncaught confounding, clustering, and structural-control gaps (#29, #68, #278, #312):** Unconditioned bulk RNA mixtures (#68), carrier-family defense-island confounding and B-DNA winged-helix overlap (#278), high-copy tandem-array DNA bias (#312), and clonal geographic clustering plus readthrough-permissive `+4 = C` context (#29) repeatedly weakened headline interpretations (even where Anthropic candidly disclosed other caveats such as DNA-as-`RNA-Seq` mislabeling on #29).

---

## Scoring Rubric (1 to 5)

| Dimension | 1 (Weak) | 3 (Mixed / Partial) | 5 (Strong) |
|---|---|---|---|
| **Data Transparency** | Core genomes, sequences, or run lists withheld; claims largely unreplayable externally | Named example runs allow partial replay, but full discovery lists, thresholds, or code are unpinned | Primary sequences, accessions, parameters, and scripts sufficient for full independent replay |
| **Controls & Confounds** | Missing critical negative/specificity controls; major mixture, family, or artifact confounds uncaught | Some useful controls included, but key alternative explanations or specificity checks remain unaddressed | Comprehensive negative, matched-null, and artifact controls rule out major confounds cleanly |
| **Stats & Pre-Registration** | Brittle small-sample stats, undisclosed tuning, or sharp discovery-to-validation drop without adjustment | Limitations partly noted, yet multiplicity, clustering, or post-hoc threshold details stay incomplete | Properly powered, independent-unit inference with transparent thresholds and calibrated effect sizes |
| **Prior Art & Calibration** | Omits direct predecessors and miscites commits/DOIs, or misstates core prior work | Key background cited, though adjacent datasets are missed or headline framing runs ahead of caveats | Direct prior art accurately credited and headline framing matches evidentiary weight |
| **Wet-Lab Proof** *(if claimed)* | Claims mechanism without causal, specificity, or reprogramming controls | Demonstrates partial biochemical phenotype; key mechanistic controls missing | Replicated activity with full ablation, mismatch, swap, and direct product-mapping controls |

---

## Ten-Conjecture Scorecard

*Ordered by patent/lab status first, then by biological-support tier (ascending conjecture ID within each tier). Outcome labels match Anthropic's published conjecture pages; `N/A` denotes purely computational conjectures with no claimed wet-lab validation.*

| ID | Topic (Plain English) | Patent / Status | Biological Support | Data Transp. | Controls | Stats / Pre-reg. | Prior Art | Wet-Lab Proof | Primary Rigor Concern |
|---:|---|---|---|---:|---:|---:|---:|---:|---|
| **#31** | FRIDGE phage nucleases using paired 5-nt RNA guides at 8-bp DNA sites | Patent filed · *Experimentally supported* | **Strong (bioinfo) / Unproven (tool)** | 1/5 | 2/5 | 3/5 | 3/5 | **2/5** | 42/43 genomes & 4/4 active sequences withheld; PURExpress gels lack RNA-dependence, guide-swap, mismatch, and cut-site controls; 0 guide-RNA peaks across 154/155 runs in 4 cited RNA-seq BioProjects |
| **#43** | `TANB77` gut-bacteria `G37` glycine tRNA possibly reading 4-base codons | Patent filed · *Being tested by Anthropic* | **Real biology / Mechanism open** | 2/5 | 3/5 | 2/5 | **1/5** | N/A | Omits Melnykov (2026) Zenodo/*PNAS*; miscites `ry-xu` commit (`0eae3c7` vs. `dece576`); details of 6/8 amended thresholds undisclosed; 3 human ONT studies & 16 genome IDs withheld |
| **#29** | Viral two-looped tRNAs possibly reading 8–16 nt as a single codon | Patent filed · *Open* | **Real DNA/RNAs / Main claim unproven** | 2/5 | 2/5 | 2/5 | **2/5** | N/A | 0 genuine RNA-seq runs in named BioProjects (>300 RNA runs unpinned); independent 446-run groundwater/spring RNA sweep finds 26 viral transcripts (2 uninterrupted hotspot-spanning lineages) but 0 insert mRNAs & 0 five-arm RNAs; 15/22 items unpinned; filter drops 1-loop Arg tRNAs; 1/6 validation vs. 9/9 discovery; clonal Lake Matano clustering & `+4 = C` confound; severe `PDB: 7K00` clashes; 52–91% self-cited precedent |
| **#4** | Soil bacteria reassigning `GAA` to homocysteate (23rd amino acid) | Open | **Strongly supported** | 4/5 | 4/5 | 4/5 | 4/5 | N/A | Minor open items only (2-lineage anomaly solved; MetM2 keeps `Y218`, so recombinant enzymology still needed) |
| **#111** | Common hippos evolving heavy-chain-only IgG independently of camelids | Open | **Strongly supported** | 4/5 | 4/5 | 4/5 | 4/5 | N/A | Single-animal bulk RNA-seq; HiSeq high-GC dropout explained the 79% jump; docking split resolved via `PDB: 7EO0` and somatic `E/D44` |
| **#304** | ADAR RNA edits inherited as permanent `A→G` changes in retrocopies | Grant in review | **Strongly supported** | 4/5 | 4/5 | 4/5 | 4/5 | N/A | Human signal real and catalytically ADAR1-dependent (`ADAR1-E912A-KI`), yet concentrated in ≈10 two-arm parent genes; one-arm hairpins null |
| **#216** | Sediment dsRNA viruses possibly infecting Asgard archaea (SOKP01) | Open | **Split (L1 strong lead / L2 unreplicable)** | 2/5 | 3/5 | 3/5 | **2/5** | N/A | Omits LucaProt `Supergroup025`, PalmDB, and Urayama (2018); L2 unreplicable across 621 *Durnavirales* contigs and shattered Aarhus unitigs; `GGTGA` non-specific across `Supergroup025` |
| **#312** | Hundreds of single-gene plankton RNAs forming a giant RNA genome | Open | **Split (replicons strong / RdRp unconfirmed)** | 2/5 | 3/5 | 3/5 | 3/5 | N/A | High-copy tandem arrays deflate DNA-depletion headline; Arctic depletion collapses; split-RdRp chimera contig IDs unpublished; proposed **A\|B** split mismatches authentic **B\|C** *Splipalmiviruses* |
| **#68** | Freshwater T4-like phages supplying 16S rRNA to host ribosomes | Open | **Largely refuted (assembly claim)** | 3/5 | **1/5** | 2/5 | 3/5 | N/A | Unconditioned bulk `U1498` methylation maps exclusively to co-occurring cellular `TAGCC` sisters, not unmethylated phage `TAGGG` (+24 nt arrest); reference MAG `CBBGJA` is a chimera |
| **#278** | Bacterial defense proteins using ADAR1-like Zα domains to sense Z-DNA | Grant in review | **Inconclusive / Enrichment fails** | 3/5 | **2/5** | 2/5 | 3/5 | N/A | Defense-island enrichment tracks carrier families (OR = 0.88, *P* = 0.68); fold overlaps B-DNA winged helices (TM 0.733 vs. 0.711) and binding-negative `A0A0R2BT23` (0.829); `ZorC` 0/28 phosphate ladder; 0 bacterial domains assayed |

---

## Detailed Critique: Audited Wet-Lab & Patent-Flagged Conjectures

### 1. Conjecture #31 (FRIDGE Nucleases): Strong Bioinformatics Paired with Incomplete Wet-Lab Controls

Anthropic labels Conjecture #31 *"Experimentally supported"* and cites a companion technical paper (Yoon et al. 2026) alongside a patent filing (described in our #31 audit as provisional). That badge sets a higher evidentiary bar than an open bioinformatics hypothesis.

- **What earns credit:** In the sole publicly recoverable phage clade (*Microbacterium* Cluster GD1), the sequence evidence is compelling: 9 of 9 unique repeat loci show exact 2-nt Watson-Crick overlap at crossing DNA pairs (exact 9! permutation *P* = 6.61 × 10⁻⁵; all 7 RNA-facing pairs null), canonical 5+5 nt with 2-nt overlap beats all matched ≥7-bp rules in a 1,936-rule scan by six orders of magnitude, and owner 8-bp self-targets are completely purged (0 vs. 43.39 expected; single-mismatch positions 0.85–1.07; hosts 1.054). Our identity-by-descent analysis also explains Anthropic's puzzling 35% site density in close FRIDGE-negative sisters as pure 97–98% ANI ancestry.
- **Specific wet-lab control deficiencies (Yoon et al. 2026 Fig. 3e, Supp. Fig. 4e–f, Methods p. 34):**
  - *Missing minus-RNA control:* Without omitting the repeat RNA, cleavage cannot be attributed to RNA guidance rather than intrinsic protein specificity (for example, a homing endonuclease or restriction-like activity).
  - *Missing guide-swap reprogramming control:* Claiming a programmable nuclease requires changing the 5+5 nt guide sequence and showing redirected cleavage at a newly predicted 8-bp target.
  - *Missing single-mismatch specificity control:* No substrate tests whether single base substitutions inside the 8-bp site abolish cleavage, leaving the exact 8-bp recognition boundary unverified.
  - *Missing cut-site mapping ladder:* No runoff sequencing or marker ladder establishes where either strand is cut relative to the 8-bp duplex.
  - *Gel-handling and artifact issues:* Lanes were assigned post hoc by band pattern across separate gels, non-target control background differed 4× from target/mutant lanes, one homolog showed a 3.36% dust speck artifact (corrected to 1.06%), 1 of 24 homologs showing weak activity (matching the 5 active-site mutants cited on the page) was omitted from headline framing, and all 7 target/mutant lanes exhibit an unexplained 28.6–36.9% bottom-strand uncut doublet (vs. 10.7–12.4% non-target).
  - *Active-site constraint unaddressed:* Because each FRIDGE monomer carries one DEDD active site, cleaving both DNA strands across an 8-bp duplex (~27 Å) requires either a much tighter dimer than `TasR` (47.95 Å Mg–Mg) or `IS621` (48.68 Å), or sequential nicking.
- **Unreported negative RNA data & patent withholding:** None of the four environmental metatranscriptome BioProjects listed on the page (`PRJNA957733`, `PRJEB59221`, `PRJNA364805`, `PRJNA1115801`) had results reported. Scanning 154 of 155 non-amplicon runs (29.72 GB) recovered zero loci in 75 aquatic runs and 1 locus in 79 cryosphere runs (`SRR29193657_180196`), showing flat polycistronic readthrough with no discrete guide-RNA processing peaks (though the 241-bp insert size means dedicated small-RNA-seq is still needed to resolve ~56-nt processed guides). Withholding 42 of 43 complete genomes and all 4 active enzyme sequences blocks independent replication of both the family claims and the biochemical assay.
- **External cross-check:** Ricardo Pinho's hub ([`rpinho/claude-conjectures`](https://github.com/rpinho/claude-conjectures)) independently rated #31 `OVERSTATED_REVISED`, noting that the mutant-control panel reuses wild-type lanes from the main figure, that published gels do not independently verify RNA-guided 8-bp specificity, and that an 8-bp cutter occurs roughly once per 65 kb (limiting direct mammalian genome-editing utility). Sergei Kosakovsky Pond's EvoMeter scored #31 at 79% `FRESH` on computational grounds without auditing the missing gel controls.

### 2. Conjecture #43 (`TANB77` Four-Base Glycine tRNA): Honest Caveats, Missed Prior Art, and Opaque Threshold Amendments

- **What earns credit:** Conjecture #43 openly states that +1 ribosomal skipping is more likely than four-base decoding and discloses that 6 of 8 preset statistical thresholds were amended post hoc. Our audit adds strong new biology: `G37 tRNA-Gly(UCC)` carries a fixed `C31→G31` stem remodeling, genuinely escapes bacterial `TrmD` `m¹G37` methylation in vivo (0/55 untreated reads vs. 41.9–64.9% mutation and 96.0% RT-stop on `TANB77` `Pro(UGG)`), keeps intact `3'-CCA` and `C-GGN` mRNA (16/16 reads), and its loss collapses `C-GGN` breaks 24.5-fold while erasing `CGGA` bias and an unreported `TCN`/`CTN`/`CCN` motif.
- **Specific rigor and prior-art deficiencies:**
  - *Omitted direct prior art and miscited commit:* The page omits Melnykov (2026) Zenodo (`10.5281/zenodo.19323489`, June 25, 2026; 175 days prior) and *PNAS* (`10.1073/pnas.2610659123`, September 8, 2026; 100 days prior), and miscites `ry-xu/genome-research` commit `0eae3c7` instead of `dece576` (November 16, 2026, which already held `G37` sequences in its `pig_trnascan` outputs and rejected the `G37` hypothesis). *(Whether those papers count as statutory patent prior art depends on Anthropic's undisclosed filing date.)*
  - *Opaque post-hoc amendments:* Disclosing that 6 of 8 thresholds were amended without publishing the 8 test definitions, original cutoffs, amended cutoffs, or individual outcomes prevents readers from gauging researcher degrees of freedom.
  - *Withheld primary inputs:* All 3 human nanopore studies, all 16 nanopore genome IDs, the methyltransferase motif table, and the 879-species and 129-species lists are unpublished.
  - *Baseline and mobile-element follow-up checks:* Baseline `UGGA` shows 0 conserved breaks (Follow-up #1; starvation-induced `UGGA` frameshifting remains untested), and mobile genetic elements are not excluded (OLS coef -0.121, *P* = 0.558; 35 confirmed `C-GGN` breaks inside mobile elements; Follow-up #2).

### 3. Conjecture #29 (Viral Two-Looped tRNAs): Striking Real Anomaly, Brittle Inference, and Unvalidated Precedent

- **What earns credit:** Conjecture #29 is unusually candid in its caveats, explicitly disclosing DNA-as-`RNA-Seq` mislabeling (`SRR39021949`, `SRR29948366`), likely duplicate runs between `PRJNA666620` and `PRJNA540674`, the whole-genome-amplified bacterial library (`ERR17500359`), manual curation on 8 of 47 contigs (3 lineages ≥8 nt), *P* = 0.20 ignoring the last nucleotide, 10- and 11-nt non-co-occurrence, chance-level matches under looser rules, and 1 of 6 pre-specified validation. Primary data confirm the DNA inserts (22/22 exact reads) and show stable 5-arm co-varying viral RNAs (4/5 *P* < 0.02 vs. 200 dinucleotide shuffles) resisting simple BHB/splicing/bypassing nulls (independently echoed by Bassem Abi-Farah, `10.5281/zenodo.25428437`, 0/3 BHB).
- **Specific rigor deficiencies:**
  - *Zero transcript evidence in named BioProjects or independent public groundwater/spring RNA:* None of the cited BioProjects contains a genuine freshwater viral metatranscriptome (even `SRR8996944` `RNA_V3` is `V3_DNA`), and the ">300 freshwater RNA runs" noted on the page are unpinned. Independently streaming 446 genuine public groundwater and spring metatranscriptomes via Logan S3 (182 BioProjects, 390.8M contigs, 47.83 Gb RNA; 100% positive-control recall) detected 26 viral transcripts including 7 contigs (2 lineages: East River CO `PMID: 34022966` and S. Glens Falls NY `PMID: 30051558`) spanning canonical hotspots uninterrupted, yet found 0 insert-retaining mRNAs and 0 confirmed five-arm viral RNAs across 197,656 `blastn` hits, leaving insert retention, tRNA expression, and `3'-CCA` addition unresolved without matched insert-habitat RNA.
  - *Constructed filter asymmetry & brittle multiplicity:* Filtering for stop-type first loops or *only two-looped* arginine-type first loops excludes single-looped arginine tRNAs by construction. Exact 3'-end ties (`CGUU`, `CGUU`, `CGUA`, `GGUC`) explain *P* = 0.03 jumping to 0.20; just *M* = 2 effective tests push *P* = 0.03 above 0.05 (*M* = 5–6 for *P* = 0.01094 / 0.009). Pre-specified validation (1/6, CI 0.4–64.1%) diverges sharply from 9/9 discovery (*P* = 0.0020).
  - *Clonal pseudoreplication, `+4 = C` confound & unmodeled ribosome clashes:* Ten of 20 cited 8-nt runs are Lake Matano (all 9 recovered strict-filter assemblies share one 50-bp junction), all 10 focal stop inserts carry `+4 = C` (vs. 0/3 controls, confounding loop-1 pairing with leaky termination), `t390`/`t175` share 86.4% capsid identity (non-independent + mosaic), and `PRJNA666620`/`PRJNA540674` share 3 exact-count duplicate run pairs with rewritten metadata (none among the 5 named Manatee Springs runs). Fitting "nine solved ribosome states" is reported without PDB IDs, RMSDs, or clash counts; inside `PDB: 7K00`, a second 7-nt loop produces 10–102 heavy-atom clashes <2.2 Å (+4 to +12 nt; 0/60 clash-free shell directions at 12–16 Å), and Type II variable arms sit roughly twice too far (43.9–48.6 Å) for the 21.7–22.3 Å A↔P step.
  - *Unvalidated precedent:* Although all 20 cited references verify cleanly, Seligmann's "pocketknife tRNA" and expanded-codon papers are 51.6–90.9% self-cited (18 of 30 "independent" citations of Seligmann 2013 are unrelated 2024 Russian conference abstracts) with zero wet-lab replications; Hirose et al. (2015) explicitly cautions that no direct evidence exists; and Anderson et al. (2002) failed at 6-base codons. Fifteen of 22 discovery/code items are unpinned.

---

## Systemic Patterns Across All Ten Audits

1. **What Anthropic's pipeline does reliably well:** Finding genuinely surprising sequence, structural, and proteomic outliers across vast public archives (#4, #111, #304, and the real core sequences of #29, #31, #43, #216, #312), catching subtle archive errors in some entries (such as mislabeled DNA viromes on #29), and writing thoughtful internal limitation sections inside conjecture pages.
2. **Where independent review consistently catches problems:**
   - *Headline inflation over body caveats:* Caution buried in Methods or Limitations frequently gets compressed into stronger headline claims or *"Experimentally supported"* badges.
   - *Unreported negative checks and missed prior art:* Unreported metatranscriptome scans (#31), missed direct 2026 predecessors (#43), missing `Supergroup025`/PalmDB context (#216), and unvetted self-cited precedent (#29).
   - *Under-controlled physical, mixture, and statistical nulls:* Unconditioned bulk mixtures (#68), carrier-family defense-island confounding and B-DNA fold overlap (#278), tandem-array DNA bias (#312), clonal clustering and constructed filter asymmetries (#29), and unpinned thresholds (#43).
   - *Opacity in patent-flagged and metagenome-wide entries:* Reproducibility drops to 1/5 on patent-flagged #31 (withholding active wet-lab sequences and 42/43 genomes) and 2/5 across both patent-flagged #29/#43 and unpatented metagenome-wide screens (#216, #312), versus 4/5 on well-pinned reference-genome audits (#4, #111, #304).

---

## Minimum Standards for Future AI-Generated Scientific Releases

To make future catalogs and companion lab papers immediately trustworthy and actionable for academic reviewers and funders:

1. **Pin every discovery input and threshold before publication:** Release complete accession/contig lists, exact active sequences (at minimum for any entry marked *"Experimentally supported"* or tied to grant calls), pre-registered vs. amended threshold tables, and executable scripts.
2. **Report null and negative dataset checks alongside positives:** When citing environmental RNA-seq BioProjects or ribosome-fitting runs, publish the coverage tables, PDB IDs, RMSDs, and clash counts even when results are null.
3. **Require minimal causal controls before using "Experimentally supported":** For RNA-guided nucleases, that means minus-RNA, guide-swap reprogramming, single-mismatch targets, cut-site sequencing ladders, matched lane backgrounds, and independent replicates on full gels.
4. **Audit metadata, duplicates, null controls, and citation independence automatically:** Check NCBI `DESIGN_DESCRIPTION` rather than `library_strategy` alone, deduplicate BioProjects by read/base counts, control for ANI/identity-by-descent, gene copy number, carrier-family baselines, and single-molecule allele linkage, and verify self-citation ratios and direct preprints/repositories before claiming novelty.

---

## Source Audits & External Comparisons

- Repository audits: [#4](conjecture-4-soil-23rd-aa/README.md) · [#29](conjecture-29-viral-twoloop-trnas/README.md) · [#31](conjecture-31-fridge-nucleases/README.md) · [#43](conjecture-43-tanb77-quadruplet-trna/README.md) · [#68](conjecture-68-phage-16s/README.md) · [#111](conjecture-111-hippo-igg/README.md) · [#216](conjecture-216-asgard-rna-viruses/README.md) · [#278](conjecture-278-bacterial-zdna-za/README.md) · [#304](conjecture-304-adar-retrocopies/README.md) · [#312](conjecture-312-plankton-rna-genome/README.md)
- External trackers cross-checked (2026-12-26): Ricardo Pinho ([`rpinho/claude-conjectures`](https://github.com/rpinho/claude-conjectures), [`10.5281/zenodo.25508590`](https://doi.org/10.5281/zenodo.25508590)), Sergei Kosakovsky Pond ([EvoMeter scorecard](https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html)), Bassem Abi-Farah ([`10.5281/zenodo.25428437`](https://doi.org/10.5281/zenodo.25428437)), and Melnykov (2026) ([`10.5281/zenodo.19323489`](https://doi.org/10.5281/zenodo.19323489), [`10.1073/pnas.2610659123`](https://doi.org/10.1073/pnas.2610659123)).
