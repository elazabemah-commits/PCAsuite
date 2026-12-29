# PCAsuite 2.4.0

Professional multivariate **PCA, PERMANOVA, and PERMDISP** suite with a Tkinter GUI for agricultural and plant-science data with Year / Treatment / Genotype designs.

## Features

**Interactive trait selection** — scrollable/filterable multi-selection; Ctrl+A / Ctrl+D / Ctrl+Z, rename-robust persistence, covariate selection, and complete presets. Year, Treatment, and Genotype must map to distinct columns. During execution, every setup control is disabled so the worker and manifest retain one immutable input identity.

**PCA pipeline** (group means or individual observations)
- Correlation PCA with numerical-rank filtering before scores, loadings, correlations, or figures.
- Scree plot, score plot, correlation circle, and harmonized biplot (scores/√λ, loadings×√λ). The displayed biplot is a rank-2 view; exact reconstruction uses all retained components.
- Group-mean PCA exports `Group_N`, reports replication, and warns when unequally replicated centroids receive equal weight.
- Constant traits and standardized duplicates—including positive affine copies—are dropped with structured warnings.
- Excel output includes display-suppressed `Loadings`, unsuppressed `Loadings_Full`, `Group_Colors`, and comprehensive Notes.
- Unambiguous labels distinguish missing values, literal `<Missing>` text, and delimiter-containing combinations. Repeated palette colors trigger a deterministic husl fallback.
- Leave-one-out Mahalanobis D² with an F reference, Bartlett/KMO diagnostics, Kaiser’s heuristic, and bootstrap loading stability with complete preprocessing refits.

**PERMANOVA and PERMDISP** (no external scikit-bio installation required)
- Unrestricted marginal and combined-group tests use the integrated **scikit-bio 0.7.4 computational core**, with matching pseudo-F, NumPy seed handling, free-label permutations, and fixed-denominator p-values.
- Restricted designs use PCAsuite’s within-block engine. Blocks restrict exchangeability but are not automatically added as fixed effects.
- Type I sequential multi-way terms use Anderson–Braak reduced-model residual permutations. Users can select main effects only, limit the highest interaction order, or allow all orders. A configurable **maximum multi-way terms** cap (default 255) stops accidental `2^k−1` workload explosions before design construction.
- Public cores validate square, finite, symmetric, non-negative distance matrices with zero diagonals, label lengths/missingness, and integer permutation counts.
- **Zero permutations** is an API-level observed-statistics-only mode: F/R² are returned when computable; p and p_min are NaN; requested/executed/finite-valid counts and the p denominator are zero. Report outcomes distinguish computable observed statistics from finite p-values instead of misclassifying observed-only runs as inapplicable. The GUI retains its 99–9999 permutation range.
- Reports distinguish requested, executed, finite-valid, and p-denominator counts. Integrated free one-way tests preserve scikit-bio’s `(extreme + 1)/(requested + 1)` rule; blocked, multi-way, and PERMDISP tests use `(extreme + 1)/(finite-valid + 1)`.
- Separate Benjamini–Hochberg families cover marginal location, multi-way sequential location, combined-group location, and PERMDISP dispersion.

**Parallel execution and cancellation**
- Multi-way process execution requires **n > 300**, **permutations >= 100**, and **multiple CPUs**. It uses up to four workers and per-permutation seeds that match serial results exactly.
- If pool creation or execution fails, a visible warning accompanies deterministic **serial fallback**; tests assert actual process execution rather than accepting fallback as parallel coverage.
- Serial loops check cancellation every 25 iterations. Parallel cancellation is honored **between completed chunks**: pending chunks are cancelled without waiting, while active chunks may finish in the background.

**Missing data, provenance, and workflow**
- Choose group-mean imputation or complete cases for PCA and PERMANOVA; optional complete-case sensitivity analysis is available with imputation.
- Metadata exclusions occur before imputation; trait selection is validated against the analyzed matrix.
- Every successful run writes a `run_manifest.json` with the frozen absolute path, SHA-256, parameters, seed, versions, timestamps, outcomes, and diagnostics.
- The input hash is checked before and after reading; a file changing during reading stops the run rather than mixing versions.
- Explicit `ok`, `ok_with_warnings`, `not_applicable`, cancellation, and error outcomes; report export and run-fresh plot preview.
- External scikit-bio is imported lazily only by validation tests, never at application startup or in production analysis.

## Installation

```bash
pip install .           # complete PCA + integrated PERMANOVA/PERMDISP
pip install ".[full]"   # optional scikit-bio 0.7.4 external validation reference
pcasuite
```

Or run directly: `python PCAsuite.py`.

## Testing

```bash
python PCAsuite.py --test
```

Runs **100 tests**: the original 53 statistical/property/GUI tests plus 47 independent remediation oracles. Coverage includes direct SVD and pivoted-QR references, 72 real scikit-bio comparisons across four metrics/two designs/three seed types, large blocked-design formatting, immutable-input race reproduction, malformed-input and zero-permutation contracts, randomized/extreme-scale/degenerate cases, interaction/workload controls, genuine process-pool assertions, and full GUI integration.

Test 68 runs the R/vegan/permute oracle only when all are installed. R exports an already standardized analyzed matrix, and Python compares both free and genuinely blocked observed df/SS/R²/F. Test 94 requires the optional external scikit-bio reference. GUI tests require a display. Every unavailable test is registered as a skip and excluded from the passed count.

## Input format

One `.xlsx`, legacy `.xls`, or `.csv` file with N leading metadata columns followed by numeric traits. Extensions are case-insensitive. The required `openpyxl` and `xlrd>=2.0.1` readers are declared in `pyproject.toml`; UTF-8 is used for application-owned text reports, settings, presets, and exports. Select a permutation-block column only when its levels define legitimate exchangeability restrictions.

## Continuous integration

- `.github/workflows/tests.yml`: all 100 tests on Linux, Windows, and macOS, with the integrated core on Python 3.9 and the external scikit-bio reference on Python 3.12.
- `.github/workflows/parallel.yml`: forced process-pool and serial-equivalence checks.
- `.github/workflows/r-oracle.yml`: R, vegan, and permute installation followed by the complete suite, including free and blocked vegan comparisons.

## Citation

If you use PCAsuite in your research, please cite:

Elazab, A. (2026). PCAsuite: Professional multivariate PCA, PERMANOVA, and PERMDISP suite for agricultural and plant-science data (Version 2.4.0) [Computer software]. https://github.com/elazabemah-commits/PCAsuite
