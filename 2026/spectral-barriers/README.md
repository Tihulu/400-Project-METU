# Spectral Resolution and State Overlap as Barriers to Quantum Advantage in Black Hole Quasinormal Mode Computations

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · 17 December 2026

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/) · [Paper](Spectral-Barriers.pdf) · [LaTeX](Spectral-Barriers.tex) · [Executed notebook](Spectral-Barriers.ipynb) · [Full archive](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

## What limits the search?

A black hole with angular momentum and charge has oscillations in which gravitational and electromagnetic perturbations interact. We use a separated Kerr–Newman formulation at $Q/M=0.4$, $\ell=m=2$ and spin description $-1$. We seek a frequency $z=M\omega$ and separation constant $\lambda$ that make two operators singular. The branch labels refer to the gravitational-led and electromagnetic-led families.

The filter responds to every singular direction according to its weight in the prepared state. At a 1% complex frequency offset and radial size 256, degree scaling increased the median smallest encoded value from $1.98\times10^{-7}$ to $1.34\times10^{-3}$ across 12 cases. Its median weight fell from 0.737 to $4.21\times10^{-13}$. Singular values alone can give a misleading estimate of the cost of a search.

The [proofs](PROOFS.md) give an $\Omega(n^{5/2})$ signal-call lower bound for fixed probability contrast with a uniform input, a response equal to one at zero signal and unit-row first-kind nodal collocation. The specified unpruned dense row encoder costs $2n(n-1)$ CNOTs per call. This gives $\Omega(n^{9/2})$ logical CNOTs for that test. We also evaluate a finite-size bound using both weighted spectra for 288 pairs of trials. All 6,912 scanned contrasts obeyed the bound. The floor is necessary and may be loose. An adaptive search using many weak tests or a different construction is outside this argument.

## What happened on new spins?

We used 1,728 exploratory searches to choose the radial schedules, then held the policies fixed across 1,152 searches on six other spins. Each used ten rounds, 100 probes and 64 ideal simulated shots per probe. The angular and radial matrices are both 8 × 8. The optimizer uses the integer counts. Reference roots enter scoring only. The larger matrix sizes in the spectral scans were never used in a full quantum search.

| Family | Policy | Joint hits ≤1% | Joint hits ≤0.1% | Logical CNOTs per search |
|---|---|---:|---:|---:|
| Gravity | Nodal | 269/288 | 32/288 | 486,763,520 |
| Gravity | Scaled, shorter filter | 254/288 | 48/288 | 146,017,280 |
| Electromagnetic | Nodal | 255/288 | 42/288 | 584,184,320 |
| Electromagnetic | Modal projection | 282/288 | 94/288 | 584,184,320 |
| Both | Nodal | 524/576 | 74/576 | 535,473,920 |
| Both | Branch-specific | 536/576 | 142/576 | 365,100,800 |

A hit requires the intended nearer frequency and both relative complex errors within tolerance. The mean CNOT count fell **31.82%** with equal weighting. Gravity lost 15 primary hits, while the electromagnetic family gained 27 at unchanged gate cost. The pooled primary change was +2.08 percentage points, with an approximate 95% interval of [−1.00, +5.17]. The strict change was +11.81 points [+7.38, +16.23]. [Validation](VALIDATION.md) also gives simultaneous conservative intervals, counts of failures and the exact scope of the comparison.

The classical banded solver reached both tolerances on all twelve configurations. Its median warmed time was 5.42 ms in this environment. A fixed-bandwidth radial solve scales linearly at fixed precision, excluding angular work and root iterations. Quantum counts are logical estimates that omit routing, coefficient generation, noise and fault tolerance. **No end-to-end quantum advantage was established.** This study used no quantum hardware or detector strain. It did not solve the original coupled partial differential equations directly. The [literature comparison](RELATED-WORK.md) identifies related work and checks four reference roots against a preprint table. No priority claim is made.

## Reproduce

Download and extract the [complete ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip) or use this directory in a checkout. For offline use open [Spectral-Barriers.html](Spectral-Barriers.html). All chart data and held-out click records are embedded. The download links use the companion files or the hosted release. Use Python 3.12 and verify the snapshot before regenerating files.

```sh
sha256sum -c SHA256SUMS
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python verify_results.py --resample
(cd crosscheck && python validate.py)
(cd crosscheck/modal && python test_modal.py)
python weighted_bound.py --out weighted-rerun.csv
python literature_check.py --out literature-rerun.csv
python boundary_check.py
jupyter nbconvert --to notebook --execute Spectral-Barriers.ipynb --output rerun.ipynb --ExecutePreprocessor.timeout=600
```

[Original experiment instructions](crosscheck/REPRODUCE.md) cover high-precision checks, solver and filter regeneration. Keep the archived inputs separate from new runs. The [stored logs](crosscheck/data/) include exploratory and transfer records. Join each runs CSV to its counts CSV by id within the same batch. The [OpenQASM examples](crosscheck/circuits/) are separate gate-level checks. The [experiment log](crosscheck/DISCRETIZATION.md) and earlier notes describe project status at the time of those experiments. The present paper and supplements give the updated bounds.

For a page rebuild and browser tests, use the commands below. Set the CHROMIUM environment variable to an installed Chromium executable to skip installing a browser. Compile the article twice with pdfLaTeX, using a TeX Live distribution with PGFPlots.

```sh
python website/build.py
python -m playwright install chromium
python website/test_page.py
pdflatex -halt-on-error Spectral-Barriers.tex
pdflatex -halt-on-error Spectral-Barriers.tex
```

The [earlier ringdown study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) and [circuit crossover study](https://tihulu.github.io/400-Project-METU/2026/crossover/) concern uncharged Kerr geometry. The [lab record](https://github.com/Tihulu/400-Project-METU/tree/main/2026/research-notes/2026-12-17/) traces the development from coupled examples to the filter tests.

The [project license](LICENSE) covers original contributions under AGPL-3.0-only. Cited articles, external data and third-party software retain their own terms.
