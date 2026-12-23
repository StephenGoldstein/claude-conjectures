# Editorial and Figure Style Guide (`claude-conjectures`)

Concise house standard for all `README.md`, `explainer.html`, and figure files in this repository. Pair with `style/figure_style.py` for matplotlib typography and color rules.

## Prose and Headings

1. **No em-dashes (`—`).** Use periods, commas, semicolons, or parentheses. Break long sentences into two short ones instead.
2. **Short declarative headings and bullet lead-ins.** State the finding directly instead of stacking clauses after colons or using playful phrasing.
   - Avoid: `What the blindfold test does — and doesn't — prove`
   - Avoid: `Follow-up #1 — accurate framing, divergent promoters, and phage-encoded Zα`
   - Avoid: `3. Defense-Island Enrichment, Known-Defense Base Rates, ZorC, CapK, and Small Nuclease`
   - Prefer: `Triad masking eliminates bacterial PF02295 matches`
   - Prefer: `Phylogenetics rejects a recent triad-only transfer`
   - Prefer: `Defense-island enrichment tracks carrier families`
3. **Standard scientific terminology only.** Avoid casual metaphors or repo-internal slang (for example, write *triad-masked Pfam search*, not *blindfold test*). Briefly define niche protein systems on first mention (for example, *ZorC, a DNA-binding subunit of the Zorya antiphage system*).
4. **Separate distinct conjectures and follow-ups.** Give each Anthropic follow-up its own heading (`Follow-up #1`, `Follow-up #2`). Do not bundle unrelated extensions under a follow-up heading; place them in their own short section.
5. **Restrained inline code formatting.** Never wrap ordinary numbers, fractions, sample sizes, percentages, units, or p-values in backticks (or HTML `<code>` tags). Reserve inline code strictly for accessions, Pfam/PDB IDs, residue motifs, gene/protein IDs, file paths, and CLI flags.
6. **Keep `README.md` focused and `METHODS.md` exhaustive.** Put headline results, caveats, and clear biological takeaways in `README.md`. Keep script variable names, software flags, secondary breakdowns, and QC logs in `METHODS.md`.
7. **Fair framing and explicit uncertainty.** Report confidence intervals when sample sizes are small (for example, `2/8` rather than presenting `25%` as precise). Separate what computational data rule out from what remains experimentally untested. Avoid strawmanning the original conjecture.

## Figures

1. **No floating text boxes.** Place summary statistics in panel subtitles, direct axis/bar labels, or captions.
2. **Avoid crowded bar-top numbers.** When adjacent bars are narrow or nearly equal, omit redundant bar-top percentages and let the y-axis carry the reading.
3. **One unit per axis.** Do not rescale unrelated metrics onto a shared y-axis. Split into small multiples with native units instead.
4. **Make opaque IDs self-explanatory.** When plotting Pfam or PDB codes, include a short plain-language domain description next to the label or bar.
5. **Standard scientific labels.** Never put casual metaphors or raw script variable names (`ladder3`, `iface_6A`, `z15`, `z18`, `smallnuc`, `nr85`) on figure axes, titles, or legends.
6. **Halos only where needed.** When a reference line crosses text, apply a thin white text stroke (`path_effects.withStroke`) instead of a shaded box.
