# Original 240-run design and reproducibility notes

See [the 480-run replication](REPLICATION.md) for controls with ideal gates, [the compiled search](GATE_RUNS.md) for noise during optimization and [the exploratory fit](PROFILE.md) for the separate detector analysis.

## Objective and updates

The full formulas, units and conventions appear in the [paper](paper/Ringdown.pdf) and [notebook](Ringdown.ipynb). The implementation separates sampling in [optimize.py](optimize.py) from error calculation in [analyze.py](analyze.py). No target values from qnm, observed frequencies or stored trajectories enter the sampled optimizer. The two starting points reflect a prior expectation of where the fundamental and overtone lie. The exact Statevector calculation and classical roots are comparison cases.

The paired method makes eight symmetric perturbations in a local chart with six real tangent coordinates and two frequency coordinates. We QR-factor the real residual Jacobian and take the pseudoinverse of its triangular factor, with relative cutoff $10^{-8}$. This preconditioner can give strong classical guidance. The sampled difference divided by $4h$ estimates one half of a directional cost derivative for a squared norm. Decreasing gain and trust limits control noise-driven jumps. A local derivative of the residual is available even though a noiseless value of the objective is never queried. The chart uses known state amplitudes from the preparation angles and would need reconsideration for a large ansatz.

The SPSA control uses fixed coordinate scales, no QR of the residual and no residual derivatives. Its perturbations and all changes in the descent signal depend on the random signs and measured costs. Both optimizers use the same normalized state chart, broad bounds and starting preparation. The comparison does not isolate a single change between paired and SPSA. In particular, SPSA receives eight times as many updates, with the same number of sampled objective values. The cleaner readout comparison uses uniform paired Pauli and uniform paired ancilla.

Ten blocks each contain 16 probes plus an independent monitor. For uniform allocation, every objective receives 576 or 9,216 shots. Pauli divides this total evenly between nine bases. For adaptive ancilla, the remaining budget in sets of 17 shots is split using base weights $(i+1)^{0.65}$ for zero-based block $i$. After the first block, the current weight is multiplied by $\operatorname{clip}(\sqrt{2/(k_{i-1}+0.5)},0.85,1.35)$ using the previous monitor. Allocation rounds to an integer, reserves at least one set for each later block and exhausts the balance in block ten. This heuristic intentionally gives more weight to late steps and to rare zero events. The experiment does not separate those two effects. No variance optimality is assumed.

## Optimizer literature and controls

- BFGS uses smooth exact expectations and classical derivatives for the noiseless baseline. Its termination and line search can consume a varying number of queries. Treating its iterations as a shot budget would be misleading.
- [Spall (1992)](https://doi.org/10.1109/9.119632) motivates the two-probe simultaneous perturbation control. The scale, gains and retraction here are choices for this problem.
- [Kübler et al. (2020)](https://doi.org/10.22331/q-2020-05-11-263) study how to allocate shots to individual gradient components. Our count-responsive block schedule is simpler. It does not implement iCANS.
- [COBYLA](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-cobyla.html) builds local linear approximations with a trust region. It is a useful candidate for a subsequent comparison with a stated resampling and early-stop policy. We kept both sampled update rules at exactly 160 probes and ten monitors per seed.
- [Gacon et al. (2021)](https://doi.org/10.22331/q-2021-10-20-567) use simultaneous perturbations to estimate the quantum Fisher information. In our parametrization changing frequency alone changes the encoded operator while leaving the circuit state fixed. A metric based only on the prepared state would have null frequency directions. A separate frequency metric and accounting for overlap circuits would be needed. We did not benchmark COBYLA or QN-SPSA here.

## Seeds, exclusions and limitations

Exploratory runs including labels 7 and 11 informed the decreasing paired step sizes and bounds after late excursions. They are outside the final comparison. Final tuning was held fixed for all twelve labels 101–112. The comparison is exploratory at a single spin with two prescribed starts. It is not a blind test across remnant populations.

Each seed sequence also includes mode, budget, algorithm index and readout noise in parts per million. One descendant chooses job blocks, the other supplies SPSA signs. A 256-wide block reserves space for all circuits in a batch. During a pre-scoring seed audit, seven of 8,160 job identifiers repeated across runs. We assigned later repeats to fresh blocks beginning at 8,000,000 in configuration order and recomputed those seven trajectories before scoring. The published schedule encodes this rule. Selection used seed identity alone. The raw archive contains every final run, including failures, with distinct job seeds. Repeated seed labels between methods indicate matched replication counts, not shared shot realizations.

The intervals on success are two-sided 95% Wilson score intervals for twelve Bernoulli outcomes per setting. Quartiles describe variation among seeds. The observational intervals summarize published posterior distributions and have a different meaning. We did not combine observational methods or infer an astrophysical likelihood. A physical measurement error bar cannot validate a particular stochastic optimizer.

The simulator samples generic unitaries. We transpile example circuits separately to count gates. Classical construction of the angular eigenvalue, tail, dense square roots and optional metric all cost work. A direct classical solve is entirely practical at this size. No hardware throughput or quantum advantage follows from these experiments.
