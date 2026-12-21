# Claude Conjectures — Computational Stress Tests

Audits of hypotheses from Anthropic's [Claude Conjectures](https://conjectures.claude.com/genome-gazing). Every audit re-evaluates claims from primary public sequencing, genomic, metatranscriptomic, and structural datasets, archiving reproducible scripts, publication-grade figures, detailed Methods, and session compute telemetry.

> **How these audits are made & open feedback:** Planning, computational execution, code, figure drafting, and fresh-context QC passes are performed primarily by **Gemini** (via Antigravity CLI, with full model and compute telemetry archived in each audit's `METHODS.md`), with human steering and review. I am not a domain specialist in most of the fields covered here, so errors or blind spots are possible — comments, critiques, and corrections from domain experts are warmly welcomed via [GitHub Issues](https://github.com/StephenGoldstein/claude-conjectures/issues) or pull requests.

---

## Conjecture Index

| ID | Conjecture | Track | Date | Verdict | Overview & Artifacts |
|---:|---|---|---|---|---|
| **#68** | [Freshwater T4-like phages may supply their own 16S rRNA to host ribosomes](https://conjectures.claude.com/genome-gazing/68) | Genome Gazing | 2026-12-18 | **Genomic capture & transcription confirmed; functional ribosome claim downgraded to ~10–15%.** Phage `TAGGG` RNAs in German ponds show `0.0%` `U1498` methylation and arrest at `+24 nt` past `ATCACCTCCTTT` (`84.6–100%` uncut vs `<0.02%` in *P. hahnii*, `0` spacer reads), while clade-pure cellular `TAGCC` sister RNAs carry the `U1498` methylation signal (`15.5–43.6%`) and phage `bS21` shows zero co-mutation with remodeled `h45`. | [Findings (`README`)](conjecture-68-phage-16s/README.md) · [Methods & Telemetry](conjecture-68-phage-16s/METHODS.md) · [Figures](conjecture-68-phage-16s/figures/) |
| **#111** | [Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids](https://conjectures.claude.com/genome-gazing/111) | Genome Gazing | 2026-12-19 | **Core conjecture strongly confirmed (~85–90%), with four mechanistic discoveries.** Gap-free diploid `IGH` (`0` gaps), 5 WGS runs, `60.47M` raw `SRR2183469` pairs, and 4 crystal structures confirm homozygous `H1` (`dN/dS = 0.17–0.30`), reveal *de novo* somatic `J→CH2` neo-hinges (`7.03%` pairs [`96.4%` in-frame, *P* = `2.7 × 10⁻⁸⁰`] & `7.83%` clones [`95.7%` in-frame] vs `0.75–1.44%` in hinged IgG/IgM), exapted lower-hinge `Cys232` (`9.90 Å` in `1HZH`) + Fc-silencing `P329Q`, a second ancestral expressed CH1-less IgG (`G1/H2`, 4× hinge `18 Cys`), zero-hop `FR2` `E/D44` (`73.7%` vs `0%` Conv/IgM, *P* = `2.2 × 10⁻⁷`; `FR2 R/S` `1.00` vs `0.20`, *P* = `0.049`), and intact `VL` pairing despite `H:Cys47–H:Cys106` (`2.04 Å`) in `PDB: 7EO0`. | [Findings (`README`)](conjecture-111-hippo-igg/README.md) · [Interactive Explainer](https://stephengoldstein.github.io/claude-conjectures/conjecture-111-hippo-igg/explainer.html) · [Methods & Telemetry](conjecture-111-hippo-igg/METHODS.md) · [Figures](conjecture-111-hippo-igg/figures/) |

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
