# Claude Conjectures — Computational Stress Tests

Independent, purely computational audits of hypotheses from Anthropic's [Claude Conjectures](https://conjectures.claude.com/genome-gazing). Every audit re-evaluates claims from primary public sequencing, genomic, metatranscriptomic, and structural datasets, archiving reproducible scripts, publication-grade figures, detailed Online Methods, and session compute telemetry.

---

## Conjecture Index

| ID | Conjecture | Track | Date | Verdict | Overview & Artifacts |
|---:|---|---|---|---|---|
| **#68** | [Freshwater T4-like phages may supply their own 16S rRNA to host ribosomes](https://conjectures.claude.com/genome-gazing/68) | Genome Gazing | 2026-12-18 | **Genomic capture & transcription confirmed; functional ribosome claim downgraded to ~10–15%.** Phage `TAGGG` RNAs in German ponds show `0.0%` `U1498` methylation and arrest at `+24 nt` past `ATCACCTCCTTT` (`84.6–100%` uncut vs `<0.02%` in *P. hahnii*, `0` spacer reads), while clade-pure cellular `TAGCC` sister RNAs carry the `U1498` methylation signal (`15.5–43.6%`) and phage `bS21` shows zero co-mutation with remodeled `h45`. | [Findings (`README`)](conjecture-68-phage-16s/README.md) · [Methods & Telemetry](conjecture-68-phage-16s/METHODS.md) · [Figures](conjecture-68-phage-16s/figures/) |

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
    ├── figures/                    # Publication-grade PNG (300 DPI) + editable SVG figures
    ├── data/                       # Curated primary sequences, snapshots, and probe tables
    └── scripts/                    # Reproducible analysis, figure, and telemetry scripts
```

---

## Adding a New Conjecture Audit

1. **Create the directory:** Copy `_template/` to `conjecture-<NN>-<short-slug>/` and create `figures/`, `data/`, and `scripts/` subdirectories.
2. **Archive the primary snapshot:** Save a dated copy of the conjecture page text and input accessions in `data/conjecture_<NN>_snapshot_<YYYY-MM-DD>.txt`.
3. **Keep `README.md` concise and `METHODS.md` exhaustive:** Put the executive verdict, summary table, embedded figures, and open caveats in `README.md`; put exact accessions, software versions, parameters, statistical equations, QC bug notes, code/data manifests, and session telemetry in `METHODS.md`.
4. **Use the shared journal figure style:** Import `style/figure_style.py` in `scripts/make_figures.py` (`uv run --with matplotlib --with numpy`) so all conjectures follow consistent *Nature*/*Science* print conventions (pure white `#ffffff` background, hairline `0.85 pt` axes, `>= 9 pt` minimum font size, lowercase bold panel letters `a`, `b`, `c`, frameless legends, and locked `#0a8a76` teal, `#c85228` vermilion, `#4c5b8c` indigo).
5. **Update the index above:** Add one row to the Conjecture Index table linking directly to the new folder's `README.md`, `METHODS.md`, and `figures/`.
