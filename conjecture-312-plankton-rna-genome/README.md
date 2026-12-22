# Stress Test: Anthropic Claude Conjecture #312 (Giant Segmented Plankton RNA Genome)

**Date:** 2026-12-20  
**Target conjecture:** [Claude Conjectures — Genome Gazing #312](https://conjectures.claude.com/genome-gazing/312) (*"Hundreds of single-gene RNAs in plankton may form an RNA genome tenfold larger than any known"*, released 2026-12-17).  
**Interactive walkthrough:** [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-312-plankton-rna-genome/explainer.html) ([source](explainer.html)) · **Full Methods & Telemetry:** [METHODS.md](METHODS.md)

---

## Background

The largest known RNA virus genomes top out around 64 kb because error-prone RNA replication limits genome size. Conjecture #312 reports hundreds of single-gene RNAs sharing identical terminal motifs inside marine dinoflagellates — totaling ≈640 kb in the Arctic — that appear depleted in matched metagenomic DNA, carry abundant antisense transcripts, and are proposed to encode a split narnavirus-like RNA-dependent RNA polymerase (RdRp) across two segments.

## Verdict

**Split verdict: these genuinely look like actively replicating RNA replicons (strongly supported), but without a confirmed RdRp they lack the core requirement of an autonomous 640-kb RNA virus or genome (unconfirmed).** A trans-replicated satellite swarm or host-RdRP-amplified RNA system remains at least as plausible.

Our four-worker swarm audited 11 flagship ocean libraries (437.7M Logan unitigs, 12.6M raw stranded Arctic reads, 6.0M Atlantic pairs, 53 marine dsRNA-seq runs), 20 viral RdRp HMMs, 3,130 AA-shuffled controls, and AlphaFold 3 + Foldseek structures of 6 pan-oceanic dark-core proteins. Three empirical pillars hold up — often even more cleanly than originally reported — while the split-RdRp pillar breaks down:

### What Anthropic Reported vs. What This Audit Resolves & Adds

| Pillar | What Anthropic Reported | What This Audit Resolves or Discovers |
|---|---|---|
| **1. Hundreds of single-gene RNAs with shared ends** | ≈400 Arctic segments (627–647 kb), Stn 81 `CUCAAG…CUUGAG+poly(G)` ends, sparse 6-ocean core (9/1,054 families), and 5′ dinoflagellate spliced leaders (dinoSL). | **Confirmed & paralog inflation refuted:** Arctic 361 ORFs represent 325 distinct protein families (83.4% orphans); Stn 81 is 92/93 distinct (94.6% orphans). **Solved poly(A) capture:** 70.2% of Stn 81 segments carry an internal A-rich tract (≥10 A in 12 bp vs. 1.0% in host, *P* = 2.1 × 10⁻⁴⁰) right upstream of `CTTGAG+poly(G)`, plus post-poly(G) A tails. |
| **2. Metagenomic DNA depletion** | 31× DNA depletion at Tara Stn 67, near-zero reads at Stn 81, and 0/341 Arctic matches in Stn 201 DNA. | **Split result — copy-number trap exposed, yet strict South Atlantic depletion survives:** High-copy tandem dinoflagellate arrays inflate DNA/RNA 4.9× over single-copy nuclear BUSCOs, and **Arctic → Stn 201 depletion collapses completely** (*P* = 0.48). Yet strict South Atlantic segments still yield **0/62 non-repetitive DNA hits** — remaining 8–13× depleted against single-copy dinoflagellate BUSCOs (*P* = 8.4 × 10⁻⁵ Stn 81; *P* = 0.0041 Stn 67). |
| **3. Stranded antisense, SL cap-snatching & dsRNA** | 7–19% antisense (with the caveat that Arctic segments were pre-selected for reads on both strands); proposed host SL cap-snatching (Follow-up #2). | **Unbiased antisense & SL priming confirmed; dsRNA surprise:** Removing bidirectional pre-filtering gives 21.9% pooled / 17.9% median antisense across all 196 testable Arctic segments vs. 0.0% median on host mRNAs (*P* = 2.2 × 10⁻⁷⁴), with sense 5′ SL extension (8/57) vs. 0/14 on antisense 3′ ends and tight stoichiometry (IQR 1.4×). Surprisingly, 53 marine FLDS dsRNA-seq runs show 2.9–5.1× *depletion*. |
| **4. Split narnavirus-like RdRp (`F+A` & `B+C`)** | Two conserved segments proposed as split RdRp halves; ESMFold2 chimera Foldseek *E* = 6 × 10⁻⁶; blind motif scan failed. | **Unconfirmed:** 0/1,946 segment ORFs hit 20 viral/splipalmivirus RdRp HMMs; authentic fungal and 38 newly recovered marine *Splipalmiviruses* split at **B\|C** (not A\|B); blind motifs collapse vs. AA-shuffled controls (*P* = 0.19–0.81). **AlphaFold 3 + Foldseek on 6 pan-oceanic dark cores yields 0/6 RdRps** — cracking strict segment `1405350` as an **AlkB RNA repair enzyme** and exposing *Alexandrium* host spillover in non-strict `comp_shift` hits — while 136 viral RdRps (11/11 libs) and 39 host cellular RdRPs (9/11 libs) co-occur in the same water. |

---

## Key Findings

### 1. Segment Complexity Is Real, and Internal A-Rich Tracts Explain Poly(A) Capture

- **Refuting paralog or allele inflation:** Clustering 361 recovered Arctic ORFs with MMseqs2 and 4-iteration sensitive profiles (`E ≤ 10⁻⁵`) reduces them by only 10% — to 325 distinct protein families (83.4% Swiss-Prot orphans, largest family = 9 REXO4 exonucleases). Tara Stn 81 collapses by just 1.1% (92/93 families, 94.6% orphans), and our 6-ocean benchmark reproduces the sparse conserved core (9/1,156 families in ≥3 oceans).
- **Two terminal architectures and why oligo-dT captures non-poly(A) segments:** South Atlantic segments carry `5′ CTCAAG … CTTGAG` followed by a short poly(G) tail (mode 5 Gs; forming an exact 12-bp terminal panhandle on intact contigs), whereas Arctic segments end in a roughly 90-nt conserved 3′ UTR terminating in `A[CT]AAGCTTGAGC`. Across 660 host dinoSL mRNAs, `CTTGAG+poly(G)` never appears (0/660). Crucially, 70.2% of Stn 81 segments carry an A-rich tract (≥10 A's in 12 bp vs. 1.0% of host controls, *P* = 2.1 × 10⁻⁴⁰) immediately upstream of `CTTGAG+poly(G)` — plus explicit post-poly(G) A tails on several contigs — explaining how poly(A)-selected libraries capture non-polyadenylated RNAs.

### 2. The Dinoflagellate Copy-Number Trap Deflates the Headline, Yet Strict DNA Depletion Survives

- **Copy-number and unpaired-site bias:** Dinoflagellate nuclear genomes (3–250 Gb) store abundant housekeeping genes in massive tandem arrays, whereas single-copy nuclear genes sit at only ≈0.25–0.5× coverage in 30–43 Gb metagenomes. Across 269.6M Stn 81 unitigs (`ERR1726530`), high-copy tandem arrays sit 4.9× higher in DNA/RNA than GC-matched single-copy nuclear BUSCOs. Worse, on unpaired Arctic RNA vs. Station 201 DNA, Arctic host DinoSL controls hit DNA at 0–7.3% — statistically indistinguishable from Arctic segments (0–5.2%, *P* = 0.48), overturning the Arctic DNA depletion test. *(We also flagged an ENA metadata error: `ERR12258616`, `ERR12258617`, and `SRR34496505`, listed as Baltic DNA, are actually RNA-Seq runs.)*
- **Genuine DNA absence survives on strict South Atlantic segments:** Across 437.7M same-filter unitigs, strictly motif-verified Stn 81 `poly(G)` segments yield **0/54 non-repetitive DNA hits** (the 3 raw k-mer hits are simple tandem repeats), remaining 8.4–11.8× depleted in DNA/RNA even against GC-matched single-copy dinoflagellate nuclear BUSCOs (*P* = 8.4 × 10⁻⁵) with zero rescue from intron- or RNA-editing-aware scans. Strict Stn 67 motif/homolog segments similarly hit 1/14 (0/8 Stn 81 homologs) vs. 46.4% for single-copy BUSCOs (*P* = 0.0041, 12.7× depleted). By contrast, non-strict `comp_shift` candidates hit DNA at 39.9%, showing heavy host-mRNA spillover.

![Figure 1 — Terminal architecture, paralog-inflation refutation, and stratified dinoflagellate DNA null control](figures/fig1_segments_panhandle_and_dna_null.png)
*Figure 1. Terminal architectures and internal A-rich oligo-dT capture mechanism (**a**); MMseqs2 and 4-iteration profile clustering refuting paralog inflation on Arctic and Stn 81 vs. Baltic host spillover (**b**); and stratified DNA hit rates across Stn 67 (**c**) and Stn 81 vs. the collapsed Arctic → Stn 201 comparison (**d**).*

### 3. Unbiased Antisense, SL Cap-Snatching Asymmetry, Tight Stoichiometry — and the FLDS dsRNA Paradox

- **Arctic selection bias refuted:** Removing any bidirectional pre-filter across all 196 testable Arctic segments in `SRR39733258` still yields 21.9% pooled / 17.9% median antisense (89.3% of segments have ≥5% antisense, spanning all 10 transcript deciles) compared to 0.0% median across 373 Arctic host mRNAs (*P* = 2.2 × 10⁻⁷⁴). Native EXPORTS homologs of strict Stn 67 segments confirm 14.9× antisense enrichment (*P* = 0.0024).
- **Single-read evidence for host SL cap-snatching (Follow-up #2):** On Arctic segments, 5′ ends of sense reads extend upstream into the 22-nt dinoflagellate spliced leader in 8/57 cases (14.0%), whereas 3′ ends of antisense reads show 0/14 SL extensions — every antisense read stops cleanly at `CTCAAG`. At the opposite end, 7/7 antisense 5′ starts begin right at the 3′ terminus with zero poly(U), fitting an autonomous antigenome rather than RT template-switching.
- **Razor-tight stoichiometry vs. dsRNA-seq depletion:** Strict segments maintain remarkably uniform abundance across segments (IQR 1.38–1.45× in Arctic and Stn 81), consistent with a coordinated replicon system inside one host compartment. Yet scanning 53 marine dsRNA-seq (FLDS) runs (295,252 contigs) recovers zero `CTCAAG…CTTGAG` sets and finds segments 2.9–5.1× *depleted* compared to host controls (*P* ≤ 2.7 × 10⁻¹⁰) — suggesting either ssRNA/RNP packaging or coastal host mismatch in existing FLDS libraries.

![Figure 2 — Unbiased antisense distribution, 10-decile gradient, SL 5'/3' asymmetry, and marine FLDS dsRNA depletion](figures/fig2_antisense_sl_stoichiometry_and_dsrna.png)
*Figure 2. Unbiased per-segment antisense distribution in Arctic `SRR39733258` vs. host mRNAs (**a**); 10-decile full-body antisense profile with EXPORTS confirmation (**b**); single-read 5′/3′ spliced-leader asymmetry and unimodal stoichiometry (**c**); and segment depletion across 53 marine FLDS dsRNA-seq runs (**d**).*

### 4. Split-RdRp Falsification, Conserved RNA-Repair Core, and Co-Occurring Helper RdRPs

Because an autonomous RdRp is what separates a self-sufficient 640-kb RNA genome from a trans-replicated satellite or host-amplified RNA swarm, we tested every piece of Anthropic's split-RdRp argument:

- **Wrong split topology (`A|B` vs. authentic `B|C`):** Every known fungal *Splipalmivirus* — plus 38 bona fide marine *Splipalmivirus* contigs we recovered inside these exact ocean libraries (none carrying `CTCAAG…CTTGAG` ends) — splits between Motif B and Motif C (`F+A+B` vs. `C+D/E`), not between A and B (`F+A` vs. `B+C`).
- **Zero HMM support and compositional motif noise:** Zero of 1,946 pooled 9-ocean segment ORFs hit any of 20 viral or custom *Splipalmivirus* RdRp HMMs (even though those HMMs detect real marine *Splipalmiviruses* in the same libraries down to *E* = 10⁻⁸⁰). In blind scans, `GDD`, `Motif B+C`, and `Motif F+A` show zero enrichment over 5× AA-shuffled controls (*P* = 0.19–0.81) because elevated G-content (34–36%) inflates Gly/Asp/Arg residues. In addition, losing Motif A's second aspartate in the flagship Arctic set disrupts canonical rNTP `2′-OH` recognition (`PDB: 3MMP`), and an unpublished ESMFold2 chimera at Foldseek *E* = 6 × 10⁻⁶ is 89 orders of magnitude weaker than solved *Lenarviricota* RdRp.
- **AlphaFold 3 + Foldseek resolves strict-segment AlkB repair (`0/6` RdRps) and exposes host spillover:** Because Anthropic did not publish contig IDs for their candidate RdRp halves, we folded 6 pan-oceanic dark-core candidates with AlphaFold 3 and searched 5 Foldseek databases (`bfvd_v3`, `pdb100`, `afdb50`, `cath50`, `mgnify_esm30`). Zero folded as an RdRp. Instead, strict DNA-absent segment `ERR1740121_1405350` (`pTM` = 0.65) resolves cleanly as an **AlkB Fe(II)/2OG RNA repair dioxygenase** (276 viral `BFVD v3` hits down to *E* = 2.8 × 10⁻¹²), joining a conserved non-capsid RNA-metabolism toolkit (`KptA`, `REXO4`, `NPPF` MTase, `Viral_helicase1`, `NUDIX`). Two Stn 67 `comp_shift` candidates (`97028` GT-A transferase and DNA-positive `223169` LRR) turn out to be *Alexandrium* host dinoflagellate spillover, `824044` gives only a low-confidence (`pTM` = 0.36) exonuclease local hit, and two strict orphans (`415312`, `603261`) remain low-pTM unresolved folds. Meanwhile, the exact same libraries contain **136 conventional viral RdRps** (11/11 libraries) and **39 host eukaryotic cellular RdRPs** (`PF05183`, 9/11 libraries) capable of replicating these RNAs *in trans*.

![Figure 3 — Split-RdRp falsification, core dN/dS & AF3/Foldseek resolution, and helper RdRPs](figures/fig3_rdrp_split_core_proteome_and_helpers.png)
*Figure 3. Authentic *Splipalmivirus* `B|C` split vs. proposed `A|B` split (**a**); blind motif scans collapsing against 5× AA-shuffled controls (**b**); pan-oceanic core *dN/dS* and AlphaFold 3 + Foldseek resolutions alongside the conserved Pfam RNA-repair toolkit (**c**); and co-occurring viral and host cellular RdRPs across all 11 libraries (**d**).*

---

## Remaining Open Caveats

1. **No isolated host culture or single-cell sorting yet:** Even 8–13× DNA depletion against single-copy dinokaryote BUSCOs leaves narrow headroom if the exact uncultured host carries an extreme 100–250 Gb genome, though 0/62 non-repetitive DNA hits plus 18–22% unbiased antisense strongly favor RNA-only replication. Single-cell WGS + stranded RNA-seq on one sorted host cell is the decisive test.
2. **Polymerase identity remains open:** Neither HMM screens, shuffled motif controls, nor AlphaFold 3 + Foldseek folding of 6 pan-oceanic dark cores confirms a split RdRp, and Anthropic did not release the exact contig IDs or coordinates of their chimeric model. Releasing those IDs — alongside multimer folding of the remaining low-pTM orphans and biochemical tests — is needed to separate an ultra-divergent novel RdRp from trans-replication by host `PF05183` or co-infecting viral RdRps.
3. **Full-depth Cape Cod Bay bloom time-series:** Because Cape Cod Bay (`PRJNA1520463`) sits near Logan's `k = 31` assembly threshold, raw-read mapping across all 83 time-series runs is needed to test whether all ≈187 segments co-vary as one PCA cluster or 2–3 co-infecting sub-replicons.

---

## Repository Contents

- [`explainer.html`](explainer.html) ([live page](https://stephengoldstein.github.io/claude-conjectures/conjecture-312-plankton-rna-genome/explainer.html)) — Self-contained interactive editorial supplement with a 3-column Anthropic debrief, paralog explorer, stratified DNA null viewer, unbiased antisense & FLDS dsRNA browser, split-RdRp & AF3/Foldseek inspector, and lightbox figures.
- [`METHODS.md`](METHODS.md) — Full Online Methods: accessions, C/Python algorithms, AlphaFold 3 + Foldseek protocols, exact stats, 2-round QC log, replay commands, and 6-agent compute telemetry.
- [`figures/`](figures/) — Publication-grade 300-DPI PNG and editable SVG Figures 1–3 (minimum font ≥ 9.0 pt verified).
- [`data/`](data/) — Archived conjecture snapshot, oriented segment FASTAs (`segments_arctic/st81/st67/baltic.fna`), and `rdrp_halves.faa`.
- [`results/`](results/) — Machine-readable JSON outputs driving all figures.
- [`scripts/`](scripts/) — 3 C scanners (1,912 LOC), tiered `build_cache.sh`, and 8 portable Python scripts (4,618 LOC).
