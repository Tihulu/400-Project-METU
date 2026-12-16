# GW150914 • Fundamental quadrupole mode

The broadband [strain check](strain/README.md) is a separate analysis. A second event lets us check the conversion to detector units at a different mass and spin. We compute one Kerr mode, $(\ell,m,n)=(2,2,0)$, using the classical solver and the original two-qubit statevector algorithm. This calculation uses zero shots. The finite-shot optimizer study is confined to the GW250114 reference configuration.

## Which quantities come from observations?

A. Ghosh, R. Brito and A. Buonanno, [“Constraints on quasinormal-mode frequencies with LIGO-Virgo binary–black-hole observations,” *Physical Review D* **103**, 124041 (2021)](https://doi.org/10.1103/PhysRevD.103.124041). See the [accepted manuscript, Table II, first row](https://link.aps.org/accepted/10.1103/PhysRevD.103.124041#page=12) and the discussion of the waveform in Secs. I and II.

* The first pair of estimates gives the frequency and decay time inferred by fitting a parameterized inspiral–merger–ringdown waveform (pSEOBNR) to the full signal. Its merger–ringdown model sets the transition internally. A freely chosen delay after the peak would describe a different analysis.
* The last pair gives the detector-frame remnant mass, $67.3^{+2.7}_{-2.6}\,M_\odot$, and dimensionless spin, $0.67^{+0.03}_{-0.04}$. These come from numerical-relativity fits applied to SEOBNR parameter estimates. The mass already contains the redshift factor.
* The middle pair comes from inverting the measured complex mode. Using those quantities to predict that same mode would be circular. We use only the last pair of medians as fixed inputs.

## Results

| Observable | pSEOBNR median | Marginal 90% credible interval | Kerr reference | Two-qubit BFGS |
|---|---:|---:|---:|---:|
| Frequency (Hz) | 257.6 | 244.8 – 274.6 | 249.596446760 | 249.596446665 |
| Decay time (ms) | 4.49 | 3.54 – 5.58 | 4.050152200 | 4.050152195 |

The extra digits show numerical agreement. The physical predictions are conditional on rounded mass and spin inputs. Both estimates lie inside the respective intervals. The two waveform analyses use the same event, and our calculation neither propagates the remnant posterior nor evaluates a joint likelihood. We used published summaries without refitting strain. This comparison provides no independent test of general relativity.

## Numerical check

With $t_M=G M_{\mathrm{det}}/c^3$ and $z=t_M\omega$, the unit conversions are

$$
f=\frac{\mathrm{Re}\,z}{2\pi t_M},\qquad
\tau_{\mathrm{ms}}=\frac{1000\,t_M}{-\mathrm{Im}\,z}.
$$

We initialize at $z=0.5-0.085i$. The first three recurrence equations supply the initial circuit angles. BFGS updates the frequency and all six angles using Qiskit Statevector Pauli expectations. Classical derivatives use analytic state derivatives and central differences of the radial matrix. The algorithm takes 60 iterations and 66 objective calls. The reference mode from `qnm` is evaluated after the search. The difference in dimensionless complex frequency is $2.22\times10^{-10}$. A separate determinant solve with radial index 256 and angular cutoff 16 in place of 192 and 12 agrees with the reference to within $10^{-12}$. Both solvers share the Kerr kernels, so this is a numerical consistency check.

Run from the directory containing `ringdown.py`.

```bash
python second_event.py
python second_event.py --history > experiments/second_event_history.csv
```

The first command writes [the summary](experiments/second_event.csv). The two rows describe one fit. Columns `u_ref`, `v_ref`, `u_vqe` and `v_vqe` store the real and negative imaginary parts of $z$. The last six columns store circuit angles in radians. The optional second command prints the initial state and each accepted BFGS iterate. Near a zero, cancellation in the Pauli sum can give a signed energy of order $10^{-16}$. The summary evaluates the final loss as $\lVert T\psi\rVert^2$ to avoid that cancellation.
