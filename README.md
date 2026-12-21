# Claude Conjectures — Computational Stress Tests

Audits of hypotheses from Anthropic's [Claude Conjectures](https://conjectures.claude.com/genome-gazing). Every audit re-evaluates claims from primary public sequencing, genomic, metatranscriptomic, and structural datasets, archiving reproducible scripts, publication-grade figures, detailed Methods, and session compute telemetry.

> **How these audits are made & open feedback:** Planning, computational execution, code, figure drafting, and fresh-context QC passes are performed primarily by **Gemini** (via Antigravity CLI, with full model and compute telemetry archived in each audit's `METHODS.md`), with human steering and review. I am not a domain specialist in most of the fields covered here, so errors or blind spots are possible — comments, critiques, and corrections from domain experts are warmly welcomed via [GitHub Issues](https://github.com/StephenGoldstein/claude-conjectures/issues) or pull requests.

---

## Conjecture Index

| ID | Conjecture | Track | Date | Verdict | Overview & Artifacts |
|---:|---|---|---|---|---|
| **#68** | [Freshwater T4-like phages may supply their own 16S rRNA to host ribosomes](https://conjectures.claude.com/genome-gazing/68) | Genome Gazing | 2026-12-18 | **Genomic capture & transcription confirmed; functional hybrid-ribosome claim unsupported / largely refuted.** Phage `TAGGG` RNAs in German ponds show `0.0%` `U1498` methylation and arrest at `+24 nt` past `ATCACCTCCTTT` (`84.6–100%` uncut vs `<0.02%` in *P. hahnii*, `0` spacer reads), while clade-pure cellular `TAGCC` sister RNAs carry the `U1498` methylation signal (`15.5–43.6%`) and phage `bS21` shows zero co-mutation with remodeled `h45`. | [Findings (`README`)](conjecture-68-phage-16s/README.md) · [Methods & Telemetry](conjecture-68-phage-16s/METHODS.md) · [Figures](conjecture-68-phage-16s/figures/) |
| **#111** | [Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids](https://conjectures.claude.com/genome-gazing/111) | Genome Gazing | 2026-12-19 | **Core conjecture strongly supported, with four mechanistic discoveries.** Gap-free diploid `IGH` (`0` gaps), 5 WGS runs, `60.47M` raw `SRR2183469` pairs, and 4 crystal structures confirm homozygous `H1` (`dN/dS = 0.17–0.30`), reveal *de novo* somatic `J→CH2` neo-hinges (`7.03%` pairs [`96.4%` in-frame, *P* = `2.7 × 10⁻⁸⁰`] & `7.83%` clones [`95.7%` in-frame] vs `0.75–1.44%` in hinged IgG/IgM), exapted lower-hinge `Cys232` (`9.90 Å` in `1HZH`) + Fc-silencing `P329Q`, a second ancestral expressed CH1-less IgG (`G1/H2`, 4× hinge `18 Cys`), zero-hop `FR2` `E/D44` (`73.7%` vs `0%` Conv/IgM, *P* = `2.2 × 10⁻⁷`; `FR2 R/S` `1.00` vs `0.20`, *P* = `0.049`), and intact `VL` pairing despite `H:Cys47–H:Cys106` (`2.04 Å`) in `PDB: 7EO0`. | [Findings (`README`)](conjecture-111-hippo-igg/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-111-hippo-igg/explainer.html) · [Methods & Telemetry](conjecture-111-hippo-igg/METHODS.md) · [Figures](conjecture-111-hippo-igg/figures/) |
| **#312** | [Hundreds of single-gene RNAs in plankton may form an RNA genome tenfold larger than any known](https://conjectures.claude.com/genome-gazing/312) | Genome Gazing | 2026-12-20 | **Split verdict — actively replicating RNA replicon system strongly supported; autonomous split-RdRp giant RNA genome unconfirmed.** 4-worker swarm audit across `437.7M` Logan unitigs (`20.9 Gb`), `13.49M` stranded RNA pairs, `53` marine FLDS dsRNA runs, `20` RdRp HMMs, and **AlphaFold 3 + 5-DB Foldseek** refutes paralog inflation (`325/361` Arctic families, `92/93` Stn 81), solves oligo-dT capture (`70.2%` `≥10 A/12 bp` vs `1.0%` host, *P* = `2.1 × 10⁻⁴⁰`; `74.5%` `A6+` vs `7.0%`, *P* = `1.4 × 10⁻³²`), proves unbiased Arctic antisense (`21.9%` pooled / `17.9%` median vs `0%` host, *P* = `2.2 × 10⁻⁷⁴`) & 5′/3′ SL cap-snatching asymmetry (`8/57` sense vs `0/14` antisense SL), and confirms `0/62` non-repetitive DNA hits (`54` Stn 81 `poly(G)` + `8` Stn 67 `st81_homolog`; `1/68` incl. Stn 67 `end_motif`) vs single-copy dinoflagellate nuclear BUSCOs (*P* = `8.4 × 10⁻⁵` Stn 81; `0.0041` Stn 67) while Arctic→Stn 201 DNA collapses (*P* = `0.48`). However, **`0/1,946`** segment ORFs hit 20 viral/splipalmivirus RdRp HMMs, authentic *Splipalmiviruses* split at `B|C` (not `A|B`), blind motifs collapse vs 5× AA-shuffled controls (*P* = `0.19–0.81`), `53` FLDS dsRNA runs are depleted `2.9–5.1×`, and **AlphaFold 3 + Foldseek finds `0/6` RdRps** across our 6 pan-oceanic dark-core candidates (Anthropic did not publish candidate contig IDs) — resolving strict `end_motif_polyG` segment `1405350` (`0` DNA) as an `AlkB` RNA repair dioxygenase (`AFDB50 E = 9.96 × 10⁻¹⁹`, `276` viral `BFVD v3` hits `E = 2.82 × 10⁻¹²`), exposing Stn 67 `comp_shift` candidates `97028` (GT-A `GDD`, `56.5%` id to *Alexandrium*) and `223169` (LRR, DNA+) as *Alexandrium*-clade host spillover, and giving only a tentative low-pTM (`0.36`) exonuclease local hit on `comp_shift` `824044` alongside `KptA`, `REXO4`, `NPPF` MTase, `Viral_helicase1`, `NUDIX` (`0` capsids), `136` viral RdRps, and `39` host cellular (`PF05183`) RdRPs. | [Findings (`README`)](conjecture-312-plankton-rna-genome/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-312-plankton-rna-genome/explainer.html) · [Methods & Telemetry](conjecture-312-plankton-rna-genome/METHODS.md) · [Figures](conjecture-312-plankton-rna-genome/figures/) |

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
