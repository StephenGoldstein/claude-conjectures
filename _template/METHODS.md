# Methods

*Computational audit of Anthropic Claude Conjecture #<NN> ("<Exact conjecture title>").*  
**Date:** YYYY-MM-DD  
**Scope:** Purely computational re-analysis of primary public datasets.

---

## Study design and target claims

<Archive snapshot path, partition conjecture into independently testable claims, and state OS / hardware / exact compiler and runtime versions.>

---

## Public datasets and sequence retrieval

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| Target conjecture | `conjectures.claude.com/...` | Reference claims, inputs, and cutoffs | `data/conjecture_<NN>_snapshot_YYYY-MM-DD.txt` |

---

## Analytical pipelines

### 1. <Primary pipeline / algorithm>
<Exact parameters, thresholds, coordinates, reference versions, and QC controls.>

---

## Statistical analysis and modeling

<Exact test definitions, equations, sensitivity checks, and multiple-testing/mixture controls.>

---

## Figure generation

All publication figures (`figures/*.png` at 300 DPI and vector `figures/*.svg`) were generated programmatically from verified primary outputs using `scripts/make_figures.py` and the shared palette module `../style/figure_style.py` via `uv run --with matplotlib --with numpy`.

---

## Session and computational telemetry

| Metric | Scientific investigation | End-to-end through `METHODS.md` |
|---|---|---|
| Session window (UTC / local) | | |
| Wall-clock / Active agent time | | |
| LLM inference calls & models | | |
| Token usage (uncached / cache hit / output) | | |
| Tool invocations & data volumes streamed | | |

---

## Code, data manifest, and reproducibility

All scripts resolve external scratch caches through **one** environment variable (`C<NN>_CACHE`) via `scripts/_paths.py` (`pillar_cache("<pillar>")`). `scripts/make_figures.py` must run from a clean checkout reading only tracked `results/` and `data/`.

| File | Type (LOC) | Role |
|---|---:|---|
| `scripts/_paths.py` | Py (25) | Portable path and single `C<NN>_CACHE` resolver |
| `scripts/build_cache.sh` | Bash (12) | Fetches pinned public inputs into `C<NN>_CACHE` for clean-checkout replay |

```bash
# 1. Populate C<NN>_CACHE and verify repository hygiene
export C<NN>_CACHE=/path/to/c<NN>_cache
bash conjecture-<NN>-<slug>/scripts/build_cache.sh
python3 scripts/verify_audit.py conjecture-<NN>-<slug>

# 2. Regenerate figures from tracked results/ (zero external cache needed)
uv run --with matplotlib --with numpy python3 conjecture-<NN>-<slug>/scripts/make_figures.py
```
