# From coupled QNM searches to a spectral bound

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · 17 December 2026

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](https://github.com/Tihulu/400-Project-METU/tree/main/walkthroughs/) · [Environment](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *Filter choices and gate costs*, open the [notebook](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/pilots/Kerr-Newman-Filters.ipynb) or the [Python source](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/pilots/Kerr-Newman-Filters.py).

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/) · [Five-page paper](../../spectral-barriers/Spectral-Barriers.pdf) · [Full study and reproducibility instructions](../../spectral-barriers/)

These dated notes record the sequence of experiments. Statements about publication status or planned experiments in the individual logs refer to the time each entry was written. We retain the original text to distinguish prospective decisions from later interpretation.

1. [Complex residuals and the coupled pilot](LAB-NOTES.md) describe what the classical Schur step contributes.
2. [Removing the Schur solve](SCHUR-FREE.md) tests whether count-based probes can guide the local search.
3. [Filter design](FILTERS.md) compares clock, polynomial and rational constructions with explicit encoding costs.
4. [Radial discretization](DISCRETIZATION.md) separates changes of basis from changes of projection and records the held-out comparison.
5. [Spectral bounds](../../spectral-barriers/PROOFS.md) extend the single-direction argument to a weighted nodal input at fixed probability contrast. [Numerical verification](../../spectral-barriers/VALIDATION.md) covers all 288,000 recorded count groups. [Related work](../../spectral-barriers/RELATED-WORK.md) documents the separated equations and comparison with published numbers.

The integrated release contains the last experiment and its input tables. Earlier pilot runs remain separate. The gate savings are conditional on the specified representation, filter and weighting. No hardware run or end-to-end quantum advantage is claimed.
