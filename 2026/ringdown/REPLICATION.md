# What made the Kerr searches work?

[Interactive comparison](https://tihulu.github.io/400-Project-METU/2026/ringdown/#replication) · [Endpoint table](replication/summary.csv) · [All trajectories](replication/history.csv) · [Fixed circuits](gates/README.md) · [Full searches with noisy gates](GATE_RUNS.md)

## Design

The initial 240 runs identified a promising setting and a sensitivity to readout noise. We then held the higher budget, starting points, stopping rule and gains fixed and generated a separate set of 480 searches. These results extend one simulation study. They do not constitute an independent replication by another group.

The two physical targets are $(2,2,0)$ and $(2,2,1)$ at spin 0.68. The initial dimensionless frequencies are $0.50-0.08i$ and $0.50-0.24i$. The same short recurrence supplies the initial circuit state for every arm within a target. Each trajectory ends after ten updates. Each update uses 16 measured probes and one fresh monitor. These 170 calls each spend 9,216 shots. The Pauli estimator divides that count between nine bases. No monitor selects a best iterate. The classical root and closest branch are evaluated after the search.

The replication cohort comprises 48 seed labels (301–348) for each of five conditions and two modes. [replicate.py](replicate.py) assigns each Aer job a separate 256-wide block above all seed blocks used in the original campaign. The seed labels are an indexing convention. No two arms reuse a simulated measurement stream. The count archive includes all 81,600 objective values, their parameters, measurement settings and seeds. Each arm uses 150,405,120 shots across both modes for a total of 752,025,600. Timing controls, fixed-state calculations, test reruns and notebook examples are separate.

## Final performance

Success requires the target to be the nearest of 220, 221 and 222 and the relative complex error to be at most 1%. Counts use 48 trials per cell and the percentages in the last two columns are median errors. No trajectory was discarded. None ended nearest to one of the other two labels. This check is local and has no power to rule out branch switching elsewhere in spin.

| Readout and classical step | 220 hits | 221 hits | 220 error | 221 error |
|---|---:|---:|---:|---:|
| Ancilla, QR, ideal | 32 | 28 | 0.891% | 0.831% |
| Pauli, QR, ideal | 2 | 3 | 4.720% | 3.490% |
| Ancilla, identity, ideal | 0 | 0 | 4.443% | 2.261% |
| Ancilla, QR, 1% readout flips | 3 | 2 | 3.425% | 3.450% |
| Three-bit vote, QR, 1% readout flips | 27 | 12 | 0.967% | 2.126% |

For the uniform ideal ancilla, the median absolute frequency errors were 1.265 and 1.396 Hz. The median absolute lifetime errors were 0.0854 and 0.0183 ms. Thirty-six overtone runs reached the threshold at some checkpoint. Eight of these ended outside it. Among 36 overtone runs with zero measured ancilla-zero outcomes at the final monitor, 15 missed the target.

### What changes in each control?

1. **Readout.** The Pauli and ideal ancilla searches share the same QR-based paired update and shot budget. For 220 the success difference was +62.5 percentage points (95% interval +45.3 to +74.5). For 221 it was +52.1 points (+34.5 to +65.5). Pauli measurements and ancilla measurements differ in circuit cost and shot variance.
2. **Classical information.** The identity control replaces the inverse triangular factor of the real residual Jacobian with the identity. Chart, gain schedule, perturbation formula, limits and number of probes stay fixed. Removing QR changes the orientation and scale of effective parameter steps. The 0/48 outcomes show the importance of this classical guidance under these settings. A separately tuned derivative-free method could behave differently.
3. **Measurement error.** Every measured bit flips independently with probability $e=0.01$ in the two noisy arms. The unprotected ancilla records $p'=e+(1-2e)p$ when $p=C/4$. Differencing cancels the constant bias in expectation. It does not remove random fluctuations from the added background.
4. **Readout protection.** Two additional CX operations correlate the ancilla's computational-basis value with two fresh qubits. Zero wins for 000, 001, 010 and 100. One shot supplies one logical bit. With ideal gates the majority bit has effective error $3e^2-2e^3=0.000298$. The cost estimator remains four times the observed logical zero fraction. The approach follows [Hicks et al., Phys. Rev. A 105, 012419 (2022)](https://doi.org/10.1103/PhysRevA.105.012419). Its cost is five qubits, three measured bits and 26 CX at the start, compared with three qubits, one measured bit and 24 CX for single readout. The extra qubits partially restore performance. In a separate [fixed-circuit noise check](gates/README.md), even small two-qubit depolarization substantially reduced separation of fitted and detuned states. That calculation uses exact density matrices. In a [separate set of 480 searches](GATE_RUNS.md) we tested noisy compiled gates at every step.

### Uncertainty

We use Wilson score intervals for each success proportion. In order 220, 221, the ideal ancilla rates are 66.7% (52.5–78.3%) and 58.3% (44.3–71.2%). The two vote improvements over unprotected readout were +50.0 points (32.5–63.7) and +20.8 points (6.8–34.9). For independent proportions $p,q$ with Wilson endpoints $[l_p,u_p]$ and $[l_q,u_q]$, the interval for $d=p-q$ is

$$
\left[d-\sqrt{(p-l_p)^2+(u_q-q)^2},\quad d+\sqrt{(u_p-p)^2+(q-l_q)^2}\right].
$$

See [Newcombe, Statistics in Medicine 17, 873–890 (1998), method 10](https://pubmed.ncbi.nlm.nih.gov/9595617/). The [ten contrasts](replication/contrasts.csv) use pointwise 95% intervals without a multiple-comparison adjustment. They describe sampling uncertainty at these specific starts, separately from any observational error. Small changes in success rates cannot be ranked reliably.

## How much classical work is needed?

[benchmark.py](benchmark.py) solves $\mathrm{Re}\det T=\mathrm{Im}\det T=0$ by a classical hybrid root finder and repeats the two-qubit Qiskit Statevector BFGS search from the identical frequency guesses. Both use the same normalized radial block. After one warm-up per mode and method we alternate order for 20 repeats, clearing the matrix cache before each call. The results are in [timings.csv](replication/timings.csv) and [classical.csv](replication/classical.csv).

| Mode | Direct root median | Direct evaluations | BFGS median | BFGS objective calls |
|---|---:|---:|---:|---:|
| 220 | 3.24 ms | 14 | 272.10 ms | 84 |
| 221 | 2.21 ms | 12 | 77.46 ms | 37 |

A direct evaluation builds a determinant. A BFGS evaluation estimates an expectation with an exact statevector, and the algorithm also uses separate classical derivatives. The direct absolute complex errors versus qnm were below $10^{-15}$. Repeated timings measure machine variability for a deterministic numerical calculation. The sampled searches used multiple worker processes and native simulator unitaries. These timings cannot predict the throughput of a physical processor. The classical solution is inexpensive at dimension four and there is no evidence for quantum advantage.

## Reproduction and data dictionary

Run the following in a working copy. See [setup](README.md#run-and-verify) for the environment and all validation commands.

```bash
python replicate.py --workers 7
python score_replication.py
python benchmark.py
python -m unittest discover -s tests -p 'test_replication*.py' -v
```

[score_replication.py](score_replication.py) reads all completed jobs, attaches reference errors and produces the following tables. Legacy tables remain in [experiments/](experiments/).

- `replication/counts-{arm}.csv.gz` stores a row per query. Keys are arm, mode, seed and query. Each row gives the ordered probe or monitor, cumulative step, u, v and six angles in radians, job seed, index within the job, shot total, estimate and raw counts. The Pauli file has nine four-bin histograms. The vote file retains all eight three-bit bins in addition to the logical majority counts. For single readout, k and one are measured zero and one counts.
- [history.csv](replication/history.csv) includes step zero and all ten checkpoints for each trajectory. [runs.csv](replication/runs.csv) contains every endpoint and a flag for crossing and losing the threshold. [convergence.csv](replication/convergence.csv) describes all runs at each checkpoint.
- [resources.csv](replication/resources.csv) lists start-state depths and CX counts under the same compiler settings as the original study. [Device probes](gates/qasm/) are unexecuted OpenQASM 2 exports for the start and two fixed candidates. No real quantum jobs or hardware calibrations were used.
