# A two-qubit search for Kerr ringdown modes

Çağıl Benibol · University of Cologne · December 2026

**English** · [Türkçe](README.tr.md) · [Interactive study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip)

After a merger, how fast does the remnant oscillate, and how long does each oscillation survive? Here I use gravitational Kerr perturbations with a future horizon and outgoing waves at infinity. There is no reflecting cavity.

- Open [Ringdown.html](Ringdown.html) in a browser to change the mass and spin, compare three observational analyses, and try the high-spin branch switch. The page works offline and contains the paper and numerical summaries.
- Read [Ringdown.pdf](paper/Ringdown.pdf) for the physics, methods, measurement experiment and limitations. The [LaTeX source](paper/Ringdown.tex) and vector figures are included.
- Open [Ringdown.ipynb](Ringdown.ipynb) to work through the equations and run the two event searches. The notebook has saved outputs. Run it from this directory so that its imports and data files resolve.

An optimizer can find an accurate root and still follow the wrong mode. [Try the spin step](https://tihulu.github.io/400-Project-METU/2026/ringdown/#tracking) from 0.85 to 0.90, then insert 0.875. The solution changes from 222 to the intended 221.

## Choosing the mode and measuring the residual

Two qubits encode the first four complex amplitudes of the Leaver expansion. A classical continued fraction accounts for the remaining terms. The search minimizes the expectation of $T(\omega)^\dagger T(\omega)$. Two different physical modes can both have nearly zero residual, so the branch label needs its own check.

[At 36,864 shots per candidate](https://tihulu.github.io/400-Project-METU/2026/ringdown/#shots), we ranked two fixed candidates in 100 paired trials. One had a 5% higher frequency at the same decay rate.

| Readout | 220 correct rankings | 221 correct rankings | CX gates per circuit |
|---|---:|---:|---:|
| Two qubits, Pauli | 53/100 | 47/100 | 6 |
| Three qubits, ancilla | 100/100 | 98/100 | 24 |

These counts describe the ordering of two candidates under ideal gates. They do not estimate the probability of detecting a mode in an observation.

## The physical comparison

At redshifted remnant mass 68.4 solar masses and spin 0.68, one detector-frame mass unit is 0.336904 ms. For the complex dimensionless frequency Ω = u − iv, the conversion is f = u/(2πtM), γ = v/tM and τ = 1/γ. Only the frequency conversion includes 2π.

|Mode|Kerr frequency|Two-qubit frequency|Kerr lifetime|Two-qubit lifetime|
|---|---:|---:|---:|---:|
|220|247.528470 Hz|247.528470 Hz|4.133146 ms|4.133146 ms|
|221|241.843568 Hz|241.843567 Hz|1.366590 ms|1.366590 ms|

The digits above show numerical agreement. The physical inputs have much less precision. All six point predictions lie within the corresponding published marginal intervals in [observations.csv](data/observations.csv). The rows reuse one event and cannot be combined as independent measurements.

- [LVK 2025, PRL 135, 111403](https://doi.org/10.1103/kw5g-d732), pp. 3–5. I used the rounded reference clock and spin, the late single-mode estimate at 10.5 mass times, and the 221 estimate at 6 mass times from a common-Kerr two-mode fit. Decay rates quoted in Hz are recorded as inverse seconds.
- [LVK 2026, PRL 136, 041403](https://doi.org/10.1103/6c61-fm1n), p. 5. The pSEOBNR analysis uses the full signal and reconstructs the dominant frequency and damping time from a parametrized model.
- The six rows are hand-transcribed numerical summaries. The bounds are the central values minus and plus the published uncertainties. No detector strain or posterior samples were refitted. Unit-amplitude curves are theoretical illustrations.

## Reproduce the calculations

Use Python 3.12. Run these commands from the extracted directory. The first import of qnm may take a little time to compile numerical kernels. No IBM credentials, QPU or external mode cache are needed.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export QISKIT_PARALLEL=FALSE
python verify.py
```

For the notebook, select this virtual environment as the kernel in your editor, or install JupyterLab with `python -m pip install jupyterlab` and run `python -m jupyterlab Ringdown.ipynb`.

To recompute the saved runs, work in a copy. The following commands overwrite the generated tables, figures and web export. They leave the source observations untouched.

```bash
python study.py
python readout.py
python verify.py
python figures.py
(cd paper && tectonic Ringdown.tex)
python build_site.py
```

The paper requires a LaTeX installation such as Tectonic. An existing PDF is included for users without LaTeX. The web builder embeds that PDF, the figures are generated from CSV data, and the manuscript text summarizes this specific run. If you change parameters, revise those fixed descriptions, the graph ranges and validation checks too.

## What runs where

1. [ringdown.py](ringdown.py) uses the angular solver and radial coefficients in [qnm](https://doi.org/10.21105/joss.01683). The continued fraction accounts for the higher series coefficients through the last diagonal element of a four-row block. The gravitational boundary conditions follow [Leaver](https://doi.org/10.1098/rspa.1985.0119) and [Cook and Zalutskiy](https://doi.org/10.1103/PhysRevD.90.124021).
2. [study.py](study.py) starts at spin zero, prepares the first four amplitudes on two qubits, and searches jointly over six gate angles and two frequency coordinates. Every objective call uses a Qiskit statevector. Gradients use classical access to amplitudes and a two-sided derivative of the radial matrix. The continued-fraction reference is computed separately with shared coefficient routines.
3. For each of two modes, measure an optimized state and a state at a frequency 5% too high with the damping rate held fixed. The latter is the best singular vector for that trial and is supplied classically. The two-qubit experiment uses nine Pauli bases. [readout.py](readout.py) adds a third qubit to measure the squared residual through an 8 × 8 unitary. Each candidate gets 2,304, 9,216, 36,864 or 147,456 shots per repetition, with 100 repetitions per setting. The two experiments together contain 156,672,000 simulated shots. The short notebook measurements are separate.
4. [verify.py](verify.py) reconstructs all Pauli estimates from their count records, checks the ancillary outcomes, validates the gradients and matrices, compares both branches with the reference and checks the event intervals.

## Data map and limitations

|CSV in data/|Contents|
|---|---|
|modes|46 retained fits, starting guesses, BFGS status, counts of function calls, errors, angles and detector-frame values. The last six columns u,v,w,p,q,r are angles in radians named a,b,c,p,q,r in the paper. Frequency components carry the suffix ref or vqe.|
|branches|Direct step from 0.85 to 0.90 and the final step via 0.875. The direct step selected 222. Both outcomes are retained.|
|convergence|Classical determinant roots for changes in radial and angular cutoff at three spins.|
|trace, pauli|Optimization histories and final observable coefficients at spin 0.68. Trace cost is a signed floating-point sum and can show roundoff close to zero. The final loss in modes is computed directly as a squared norm.|
|observations|Published intervals, units, model, onset, article DOI and page.|
|counts, sampling, ordering|Raw Pauli basis counts by bit string, seeds and statistics, and counts of correct orderings. The shots column is per basis.|
|ancilla_counts, ancilla|Ancilla bit counts, probabilities, seeds, compilation counts and summary statistics. The budget column is the total per candidate.|

Six of 46 BFGS searches returned SciPy status 2 (precision loss). All retained solutions passed independent residual and branch checks. The extra midpoint was chosen after seeing a branch switch. Changes in numerical libraries can affect local optimization and the coarse step. Compare numerical tolerances and branch labels before interpreting a different answer. The simulation includes no gate noise. The sampling exercise concerns two fixed states and is separate from the ideal optimization. It makes no claim of quantum speedup.

At 36,864 shots the 220 and 221 Pauli readouts ordered the candidates correctly in 53 and 47 pairs out of 100. The extra qubit yielded 100 and 98 wins. At 2,304 shots it yielded just 24 wins for 221 because ties count as failures. Near a 50% win probability, 100 trials give a standard error of roughly five percentage points. The all-to-all transpilation used 6 controlled-X gates for the Pauli circuits and 24 for the ancillary ones. Compiling a dense unitary can become costly as the problem grows.

A follow-up could propagate joint remnant posterior samples, reanalyze strain over a range of start times, and benchmark a fully shot-driven frequency search on a noisy device.

## What distinguishes this calculation?

[Leaver’s method](https://doi.org/10.1098/rspa.1985.0119) and the [classical qnm solver](https://doi.org/10.21105/joss.01683) provide the spectral framework. [Xie et al.](https://doi.org/10.1007/s11467-023-1382-3) use a related squared residual for non-Hermitian eigenproblems. [qnmlab 0.1.1](https://pypi.org/project/qnmlab/0.1.1/) describes a variational search for singular Leaver matrices in Schwarzschild spacetime.

Here we follow two **rotating Kerr** branches, retain the failed coarse step and compare two ways to measure the residual at a fixed shot budget. These are reproducible case studies. They establish neither priority nor quantum speedup.

### Check the records without installing Qiskit

Run `python3 check_records.py` with Python 3.10 or later in this directory. The [standalone check](check_records.py) reconstructs the angular and radial equations, residuals, branch labels and measurement statistics from the archived data using the standard library. It does not rerun BFGS. The full Qiskit check is `python verify.py`.

The late 220 damping rate is **221 (+39, −32) s⁻¹**, giving [189, 260] s⁻¹ ([LVK 2025, p. 4](https://doi.org/10.1103/kw5g-d732)). This corrects the lower bound in the initial offline edition. No fitted frequencies or counts changed.

See the [repository license scope and third-party credits](https://github.com/Tihulu/400-Project-METU/blob/main/Reference.md#license). Each observational summary identifies its source by DOI.
