# Circuit costs in Kerr ringdown searches

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · December 2026

[Six-page paper](paper/Crossover.pdf) · [Interactive comparison](Crossover.html) · [Executed notebook](Crossover.ipynb) · [Earlier ringdown study](https://tihulu.github.io/400-Project-METU/2026/ringdown/)

Does a larger quantum register make it faster to find a Kerr quasinormal frequency? We found a crossover between two circuit constructions. The full search showed no speed advantage over the classical continued fraction on this problem. This supplement preserves the previous study and reports a separate set of simulations.

## Which size changes the physics?

For a gravitational perturbation with spin weight −2 and ℓ = m = 2, the radial recurrence couples only adjacent coefficients. The black hole has spin 0.68 and detector-frame mass 68.4 solar masses. We use $z=M\\omega=u-iv$ in geometrized units and fix the angular cutoff at 12. The local guesses are $0.50-0.08i$ for 220 and $0.50-0.24i$ for 221. No strain data or measured frequencies enter the search.

* $N$ is the final radial index. The finite system contains $N+1$ equations with the next coefficient set to zero.
* $d=2^q$ is the number of coefficients retained in the quantum state. At fixed $N=192$, elimination of the remaining equations changes the last retained diagonal. Provided the eliminated block is invertible, the reduced and full systems have the same roots. A larger $d$ increases the number of variables learned by the optimizer.
* The separate full-matrix experiment fixes $N=d-1$. Increasing $d$ now also improves the radial truncation. No row beyond the register enters the calculation.

The direct solver streams the continued fraction with $O(N)$ work and constant radial workspace per residual evaluation at fixed angular cutoff. It needs no dense eigendecomposition. The angular calculation and nonlinear root search are timed. At $N=7$ both modes already meet the 1% criterion at these starts. At $N=192$ the median times over 41 warmed solves were 1.047 and 0.952 ms. The reference package shares coefficient routines with the solver, so numerical agreement does not independently establish physical accuracy.

## Two circuits for one measured probability

For row-normalized tridiagonal $T$, both circuits have designated event probability $p=\\|T\\psi\\|^2/4$. The dense circuit only needs the singular values and right singular vectors. Its classical SVD already gives the optimal state at each fixed frequency. The sparse circuit prepares a literal $T/2$ block directly from the bands and uses one extra flag. See [the dense readout](DENSE.md), [the band construction](SPARSE.md) and [the Aer checks](ANCHORS.md).

| Retained rows | System qubits | CX, dense | CX, sparse | Depth, dense | Depth, sparse | 220 hits | 221 hits |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 7 | 32 | 32 | 92 | 34/48 | 31/48 |
| 8 | 3 | 27 | 68 | 127 | 186 | 1/48 | 5/48 |
| 16 | 4 | 111 | 132 | 461 | 362 | 1/48 | 3/48 |
| 32 | 5 | 455 | 248 | 1,765 | 704 | 0/48 | 6/48 |
| 64 | 6 | 1,847 | 464 | 6,917 | 1,380 | 0/48 | 2/48 |

The circuit columns measure encoder compilation at the two trial frequencies with Qiskit 2.2.3, optimization level 1, seed 19, unrestricted connectivity and RZ, SX, X and CX gates. They exclude preparation, routing, readout and hardware errors. Total wires equal $q+1$ or $q+2$. The compiled sparse count follows $6d+2q^2+2q-4$ on this grid. Angle data still grow with $d$. No extrapolated gate counts enter the table.

The hit columns report one common ideal count law at 1,566,720 simulated shots per search. A hit means the **last** iterate has relative complex error at most 1% and lies closest to the requested root among 220, 221 and 222. Proximity is a scoring rule and does not prove a branch identity. No primary endpoint was nearest a different root in this local test. The earlier spin-continuation problem is distinct. At 0/48 the pointwise Wilson 95% upper endpoint is 7.4%.

## What the simulator did

The host extends the first four recurrence amplitudes at the supplied guess. Each iteration constructs a state tangent basis, finite differences of the matrix in both frequency coordinates and a real residual Jacobian. QR and triangular solves precondition the search. This implementation uses dense $O(d^3)$ work and $O(d^2)$ memory per step for that part alone. For $2d$ directions, the simulator returns two counts per direction, followed by one independent monitor after the update. The monitor cannot select or stop a step. Only integer counts from the simulator contribute to the sampled cost difference. Exact probabilities are confined to the sampler or separately labeled diagnostics. Reference roots are used for scoring.

| Experiment | Independent searches or circuits | Flag counts sampled | Simulated shots |
|---|---:|---:|---:|
| Primary search at fixed radial cutoff | 864 | 945,600 | 5,034,147,840 |
| Exploratory radius test for 221 | 96 | 246,720 | 2,273,771,520 |
| Full finite matrices with no exterior rows | 480 | 480,960 | 752,025,600 |
| Fixed uniform states in Qiskit Aer | 20 | 20 histograms | 1,310,720 |

The first three rows use NumPy binomial draws from the ideal Born probabilities. Counts represent the sufficient statistic for the flag event. Individual bit strings were never generated in these rows. Only the last row executes compiled gate sequences in Aer. Its exact predictions fall inside 19 of 20 pointwise Wilson intervals. The missed interval is retained. The simulations used no physical quantum processor.

The primary search compares 9,216 shots per probe with a fixed total budget. Both policies use ten updates and 9,216 monitoring shots per update. At $d=4$ the two policies coincide and use the same runs, counted once. At $d=64$ fixed shots per probe require 23,685,120 shots per run. Increasing the budget this way did not restore reliable convergence.

### Distinguishing optimizer error from truncation error

* For 221 at $d=64$, the exact-probability endpoint error fell from 11.346% to 0.109% when we divided each positive and negative probe offset by eight. The offset determines where the cost is sampled. The update gain and caps stayed fixed. With fresh finite counts the two groups had 3 and 2 hits out of 48. This exploratory comparison shows no clear improvement.
* With only four equations and no exterior tail, the finite 221 root differs by 2.156% from the qnm reference. Of 48 trials, 31 ended within 1% of the finite root and one within 1% of the reference. The two acceptance discs are disjoint. With 64 equations the truncation error is about $5.30\\times10^{-10}$ in relative terms, yet none of 48 runs met either target. Increasing radial accuracy cannot by itself resolve the optimizer's failure.

### What would count as a speedup?

A useful comparison needs the same output, error tolerance and probability of success. Include preprocessing, state preparation, execution, repetitions, classical feedback and verification. Under a deliberately optimistic serial model with all other costs set to zero, a **single** fixed-budget search would need less than 0.668 ns per shot for 220 or 0.608 ns for 221 to beat the measured $N=192$ solve. These are break-even ceilings. They predict no device runtime. Parallel execution or a different number of shots would change them.

We also timed the actual host code while replacing the sampler with preloaded counts. The median of paired host-to-direct ratios ranged from 18.82 to 55.32 across ten settings with 21 pairs each. This is specific to the implementation and shared CPU. The experiment does not bound every possible solver. The next comparison should reduce the number of parameters that have to be resolved from noisy differences and keep the streaming classical baseline.

## Reproduction

Open the HTML directly or read the executed notebook without running code. Extract the entire archive before executing the notebook. The code imports local modules and uses the data directory. Python 3.12.16 on Linux x86-64 was used for the archived numbers. Node.js is needed only for the HTML tests. The TeX build used Tectonic 0.17.0.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 QISKIT_PARALLEL=FALSE
python -m unittest discover -s tests -v
KERR_FULL_REPLAY=1 python -m unittest discover -s tests -v
node explorer/check.cjs
```

The second test command regenerates all primary and full-matrix count streams independently. The default tests check the recorded budgets, root labels and summaries and regenerate one trajectory per setting. The pilot tests replay the recorded trajectories and regenerate all their draws using a separately assembled matrix. The full package snapshot is in `requirements-lock.txt`. For the complete software environment use that file in place of `requirements.txt`. Version changes in BLAS, compiler, Aer or NumPy can change seeded draws or gates. Timings always vary. The first call to qnm may build a sequence locally.

To regenerate data, work on a copy. The following commands overwrite the corresponding tables. Use an otherwise idle machine when collecting timings. For a document-only rebuild from the archived data, run only the last four Python/Node commands and the TeX command supplied below.

```bash
python classical.py
python dense_encoder.py
python sparse_encoder.py
python sample_anchors.py
python search.py
python score.py
python host_timing.py
python diagnostics.py
python radius.py
python followup.py
python unreduced.py
python build_explorer.py
node explorer/check.cjs
python build_notebook.py
python paper/paper_assets.py
(cd paper && tectonic Crossover.tex)
```

The report text records the original experiment. After measuring on another host, compare the regenerated figures with the original narrative before reusing the text.

## Data map

| Files under `data/` | Contents |
|---|---|
| `platform.txt`, `timings.csv`, `classical.csv`, `roots.csv` | Host, 984 raw solve times, cutoff summaries, reference roots |
| `dense.csv`, `sparse.csv`, `anchors.csv` | Compiled resources, residual checks and Aer histograms with seeds |
| `counts.csv.gz`, `paths.csv` | All primary paired counts, monitor counts, frequencies and cumulative shot budgets |
| `endpoints.csv`, `search.csv` | Final errors in Hz, ms and complex frequency, Wilson intervals, wrong-mode and lost-hit counts |
| `host_timings.csv`, `host.csv` | Interleaved raw pairs for seed 1001 and paired ratio summaries |
| `first_step.csv`, `exact.csv`, `radius.csv` | Unclipped first-step signal to noise, exact-probability traces and radius sweep |
| `pilot_counts.csv.gz`, `pilot_runs.csv`, `pilot.csv` | Fresh radius comparison, two groups of 48 |
| `unreduced_counts.csv.gz`, `unreduced_runs.csv`, `unreduced.csv` | Finite section histories and results for both scoring targets |

In each count row, split `k_probes` on spaces. Consecutive pairs give the positive and negative counts in column order. The last two pairs are the frequency coordinates. `k_monitor` is separate. All run times are milliseconds. Identical run times on successive steps describe one whole trial and must not be summed. Seed labels 1001–1048 and 3001–3048 use namespace 720260 and include mode, system qubits and policy index. Pilot labels 2001–2048 use 720261 and the arm index.

The optional `repeats99` column substitutes the observed hit fraction into an independent-repeat model with a perfect verifier. It gives no confidence guarantee. Empty fields for zero hits indicate that the plug-in model cannot produce a finite estimate. A real verification strategy would require separate evidence and resources.

## Provenance

This is a numerical supplement to [A Two-Qubit Search for Kerr Ringdown Modes](https://github.com/Tihulu/400-Project-METU). The archive retains the source study's [license text](LICENSE). The [paper](paper/Crossover.pdf) gives references and the compiler assumptions. The radial construction follows [Leaver](https://doi.org/10.1098/rspa.1985.0119), [Cook and Zalutskiy](https://doi.org/10.1103/PhysRevD.90.124021) and [Stein's qnm implementation](https://doi.org/10.21105/joss.01683). The [dense](DENSE.md) and [sparse](SPARSE.md) notes explain how the readout maps differ.
