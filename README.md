# Claude Conjectures — Computational Stress Tests

Audits of hypotheses from Anthropic's [Claude Conjectures](https://conjectures.claude.com/genome-gazing). Every audit re-evaluates claims from primary public sequencing, genomic, metatranscriptomic, and structural datasets, archiving reproducible scripts, publication-grade figures, detailed Methods, and session compute telemetry.

> **How these audits are made & open feedback:** Planning, computational execution, code, figure drafting, and fresh-context QC passes are performed primarily by **Gemini** (via Antigravity CLI, with full model and compute telemetry archived in each audit's `METHODS.md`), with human steering and review. I am not a domain specialist in most of the fields covered here, so errors or blind spots are possible — comments, critiques, and corrections from domain experts are warmly welcomed via [GitHub Issues](https://github.com/StephenGoldstein/claude-conjectures/issues) or pull requests.

---

## Conjecture Index

| ID | Conjecture | Track | Date | Verdict | Overview & Artifacts |
|---:|---|---|---|---|---|
| **#4** | [Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid](https://conjectures.claude.com/genome-gazing/4) | Genome Gazing | 2026-12-21 | **Core conjecture and Follow-up #1 (acid-proof permanent surface charge) strongly supported; 2-lineage anomaly and Follow-up #2 solved; recombinant MetM2/LeuRS2 biochemistry remains the decisive wet-lab test.** Across all 146 *Solirubrobacterales* genera (333 genomes), 9 target genera carry LeuRS2 + MetM2 + 96-nt tRNA(UUC) with 97.1% loss of canonical tRNA-Glu(UUC) and 50.6% soil small-RNA `3′-CC/CCA` maturation, while *Conexibacter* and *JAAYBF01* explain the non-MetM2 anomaly via a ≈200-nt giant tRNA + spare LeuRS2 and order-wide MnmE/MnmG loss reframes Follow-up #2. Exported mature domains reach 52.2% `GAA` (3.76× cytosolic), recruit 81.9% of conserved sites *de novo* from non-Glu ancestors, dominate acidic heath/forest/bog soils (OR = 3.88), and confine `GAA` to 3D outer surfaces across 65 AlphaFold structures (*P* = 2.6 × 10⁻⁵⁶). Blind 29-channel re-search of raw Swedish palsa MS/MS (`PXD009096`) recovers +35.967 Da at 0% FDR (6/0), rules out `E + HCl` (*P* = 6.2 × 10⁻⁶), maps 11/11 modified vs. 0/8 unmodified sites to `GAA`, detects real MS1 `³⁴S` scaling (+0.66 → +1.60 S, −3.4 mDa shift), and reads free homocysteate `y1` (+1.41 ppm) on a secreted *Palsa-744* peptide. Target LeuRS2 expands its pocket 2.23× with a conserved sulfonate triad and dead CP1/CTD; MetM2 loses MetO and doubles basic channel residues (3 → 6) while retaining `Y218`. | [Findings (`README`)](conjecture-4-soil-23rd-aa/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-4-soil-23rd-aa/explainer.html) · [Methods & Telemetry](conjecture-4-soil-23rd-aa/METHODS.md) · [Figures](conjecture-4-soil-23rd-aa/figures/) |
| **#68** | [Freshwater T4-like phages may supply their own 16S rRNA to host ribosomes](https://conjectures.claude.com/genome-gazing/68) | Genome Gazing | 2026-12-18 | **Genomic capture and transcription confirmed; functional hybrid-ribosome claim unsupported / largely refuted.** Phage `TAGGG` RNAs in German ponds show 0% `U1498` methylation and arrest with an uncut +24 nt RNase III trailer (85–100% vs. <0.02% in *Polynucleobacter hahnii*, zero spacer reads), whereas co-occurring cellular `TAGCC` sister bacteria carry the `U1498` methylation signal (15.5–43.6%), and phage bS21 shows zero co-mutation with remodeled helix 45. | [Findings (`README`)](conjecture-68-phage-16s/README.md) · [Methods & Telemetry](conjecture-68-phage-16s/METHODS.md) · [Figures](conjecture-68-phage-16s/figures/) |
| **#111** | [Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids](https://conjectures.claude.com/genome-gazing/111) | Genome Gazing | 2026-12-19 | **Core conjecture strongly supported, with four mechanistic discoveries.** Gap-free diploid IGH, 5 WGS genomes, 60.5M raw RNA-seq pairs (`SRR2183469`), and 4 crystal structures confirm homozygous H1 under purifying selection, reveal *de novo* somatic `J→CH2` neo-hinges (7.8% of clones, 95.7% in-frame, 5–9× over hinged IgG/IgM), exapted lower-hinge `Cys232` plus Fc-silencing `P329Q`, a second ancestral expressed CH1-less IgG (G1/H2, 18 hinge cysteines), zero-hop FR2 `E/D44` (73.7% vs. 0% in conventional IgG/IgM, *P* = 2.2 × 10⁻⁷), and intact VL pairing despite `Cys47–Cys106` in `PDB: 7EO0`. | [Findings (`README`)](conjecture-111-hippo-igg/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-111-hippo-igg/explainer.html) · [Methods & Telemetry](conjecture-111-hippo-igg/METHODS.md) · [Figures](conjecture-111-hippo-igg/figures/) |
| **#312** | [Hundreds of single-gene RNAs in plankton may form an RNA genome tenfold larger than any known](https://conjectures.claude.com/genome-gazing/312) | Genome Gazing | 2026-12-20 | **Split verdict — actively replicating RNA replicons strongly supported; autonomous split-RdRp giant RNA genome unconfirmed.** Audits across 437.7M Logan unitigs, stranded ocean RNA, 53 marine dsRNA runs, 20 RdRp HMMs, and AlphaFold 3 + Foldseek refute paralog inflation (325/361 Arctic families), explain oligo-dT capture via internal A-rich tracts (70.2% vs. 1.0% host), confirm unbiased full-body antisense (21.9% vs. 0% host, *P* = 2.2 × 10⁻⁷⁴) and 5′/3′ spliced-leader asymmetry, and verify 0/62 non-repetitive DNA hits on strict South Atlantic segments vs. single-copy dinoflagellate BUSCOs (while Arctic DNA depletion collapses, *P* = 0.48). However, 0/1,946 ORFs hit RdRp HMMs, authentic *Splipalmiviruses* split at B\|C (not A\|B), blind motifs match AA-shuffled noise, FLDS dsRNA runs are depleted 2.9–5.1×, and AlphaFold 3 + Foldseek finds 0/6 RdRps across 6 dark-core candidates (resolving strict segment `1405350` as an AlkB RNA repair enzyme and exposing *Alexandrium* host spillover) alongside 136 viral and 39 host cellular RdRPs in the same libraries. | [Findings (`README`)](conjecture-312-plankton-rna-genome/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-312-plankton-rna-genome/explainer.html) · [Methods & Telemetry](conjecture-312-plankton-rna-genome/METHODS.md) · [Figures](conjecture-312-plankton-rna-genome/figures/) |

---

## Repository Structure

```text
claude-conjectures/
├── LICENSE                         # MIT (code) + CC BY 4.0 (text and figures)
├── README.md                       # Master index and conventions (this file)
├── style/
│   └── figure_style.py             # Shared journal figure palette, typography, and SVG/PNG saver
├── _template/                      # Starter templates for new conjecture audits
│   ├── README.md                   # Concise findings overview template
│   └── METHODS.md                  # Detailed Online Methods + telemetry template
└── conjecture-<NN>-<short-slug>/   # One self-contained directory per audited conjecture
    ├── README.md                   # Executive verdict, embedded figures, concise findings & caveats
    ├── METHODS.md                  # Full datasets, algorithms, parameters, QC, manifest & telemetry
    ├── explainer.html              # Optional self-contained interactive walkthrough
    ├── figures/                    # Publication-grade PNG (300 DPI) + editable SVG figures
    ├── data/                       # Curated primary sequences, snapshots, and probe tables
    ├── results/                    # Machine-readable audit outputs (JSON/TSV)
    └── scripts/                    # Reproducible analysis, figure, and telemetry scripts
```

---

## Adding a New Conjecture Audit

1. **Create the directory:** Copy `_template/` to `conjecture-<NN>-<short-slug>/` and create `figures/`, `data/`, and `scripts/` subdirectories.
2. **Archive the primary snapshot:** Save a dated copy of the conjecture page text and input accessions in `data/conjecture_<NN>_snapshot_<YYYY-MM-DD>.txt`.
3. **Keep `README.md` concise and `METHODS.md` exhaustive:** Put the executive verdict, summary table, embedded figures, and open caveats in `README.md`; put exact accessions, software versions, parameters, statistical equations, QC bug notes, code/data manifests, and session telemetry in `METHODS.md`.
4. **Use the shared journal figure style:** Import `style/figure_style.py` in `scripts/make_figures.py` (`uv run --with matplotlib --with numpy`) so all conjectures follow consistent *Nature*/*Science* print conventions (pure white `#ffffff` background, hairline `0.85 pt` axes, `>= 9 pt` minimum font size, lowercase bold panel letters `a`, `b`, `c`, frameless legends, and locked `#0a8a76` teal, `#c85228` vermilion, `#4c5b8c` indigo).
5. **Update the index above:** Add one row to the Conjecture Index table linking directly to the new folder's `README.md`, `METHODS.md`, and `figures/`.
