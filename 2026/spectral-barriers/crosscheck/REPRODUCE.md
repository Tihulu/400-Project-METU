# Radial representation audit and repeatable experiments

Read DISCRETIZATION.md and Summary.png first. The log matches the 2026 branch of Tihulu/400-Project-METU, commit e1265ba8c22e9739a613362c243a6c30b7a23d92. The archived derivation is in PREVIOUS.md. The new proof, independent numerical implementation and projected radial derivation are in auditproof.md, precision/REPORT.md and modal/MODAL.md. These checks are internal to this project. They are not independent peer review.

## Reproduce

Tested with Python 3.12.16 on Linux. Use a copy when regenerating outputs. CPU timings, archive hashes after regeneration and rare floating-point decisions can vary across environments. First validate the delivered copy.

```sh
sha256sum --check SHA256SUMS
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python validate.py
(cd modal && python test_modal.py)
```

To regenerate the derived results, run from the extracted top-level folder.

```sh
(cd precision && python highprecision.py && python check.py)
(cd modal && python modal.py && python witness.py && python test_modal.py)
python basis.py
python contrast.py
python precision_contrast.py
python trial.py
python transfer.py
python classical.py
python exports.py
python overview.py
python validate.py
```

The previous Kerr-Newman-Filters study provided study.py, search.py, operators.py, compare.py, circuits.py, compile_kn.py, data/kn.csv, data/extra_kn.csv and data/scaling.csv. Use these as imported modules or input tables only. Executing older study scripts directly may run unrelated jobs or overwrite results. The modal folder has its own copies of the shared inputs. The precision folder is standalone. Its two frequency inputs at spin 0.4 are retained as decimal strings. The extra grid wins at overlapping spins to match the archived lookup.

## Radial coordinates

The base matrix is obtained by applying the regularized radial differential expression to Lagrange cardinal polynomials on the first-kind nodes. The orthogonal control uses normalized discrete cosines. The scaled basis divides the kth Chebyshev polynomial by max(1,k)². The integrated basis retains 1 and x and fills its other columns with twice-integrated Chebyshev modes after removing the constant and linear Chebyshev coefficients. All use unit Euclidean row norms. The latter two transformations can change both singular values and overlaps but preserve the exact finite-dimensional null-frequency condition. Fixing a different row scale changes the behavior of the classical nonlinear algorithm even when the exact roots agree.

For the projected method, seven fixed Chebyshev samples interpolate the polynomialized coefficients in the fast assembly. This short interpolation uses the known degree bound, with pretabulated basis transformations. The banded solver in classical.py and the finite-count simulator use this shortcut. It is tested against direct symbolic polynomial arithmetic in modal/modal.py. The main and modal classical controls use fixed initial guesses. The additional reference grid uses spin continuation on collocation and a separate fixed-start projected solve.

## How to read the data

- basis_scan.csv stores the two smallest singular values, the largest value, probability weight on the smallest right singular vector, and angle-based conditional bounds. The diagnostic uses the second value at the reference and the smallest after multiplying both parts of Mω by 1.01. The stored overlap always refers to the smallest. basis_roots.csv records every attempt, including failures.
- Historical columns in data/scaling.csv, precision/results.csv and modal/data/modal_scaling.csv retain the weaker Bernstein prefactor 1−1/√2. The newer data/basis_scan.csv uses π/4. Use the same prefactor before comparing lower bounds. The ratios of encoded singular values are unaffected. No cost floor is an actual large circuit execution.
- weights.csv and contrast.csv.gz use the whole singular spectrum in an offline SVD. At each of the two known frequencies the initial state weights the squared fixed-point filter responses. Degree m runs over 2^k−1 for k = 2,…,25. The signed difference is P(reference)−P(offset). The first tested degree above a threshold need not be the minimum possible. Degrees need not be monotone in performance. The λ parameter is recomputed at each frequency. Singular vectors with nearly coincident values can exchange labels. The full weighted response is more informative than individual weights.
- precision_contrast.py checks the improved half-angle evaluation at 65 digits on fixed scalar probes. At very high degree the naive formula can round a number close to one before applying arccos. The stable identity uses (1−y²)/(1+y), with 1−y² formed directly from the singular value and sinh. The archived contrast table uses the stable version. This issue did not affect the short finite-count search, which uses a separate doubling recurrence.
- For main and transfer, id joins runs to counts within its own batch. Every row of counts.csv.gz records one probe and its actual aggregate simulated click count. All 2,880 searches used 100 probes of 64 shots. Both variables are complex. Columns re, im, lr, li are the real and imaginary parts of Mω and λ. The sign is +1 for gravity and −1 for electromagnetic, distinct from the fixed negative spin description. Each replicate uses a NumPy SeedSequence with both case and stream identifiers. The cells tables contain per-cell Wilson intervals. All fractional errors and CNOT totals are per search unless explicitly noted.
- The policy contains no knowledge of the solution frequency. Each of ten rounds updates λ and then Mω using a center and four axial probes. On a side win it moves to that probe. On a center win it uses two one-dimensional parabolic interpolants. Ties prefer center, +real, −real, +imaginary, −imaginary. Radii start at 0.16 and 0.04 and shrink by 0.68. The baseline filter length doubles every second round. The actual rounded odd polynomial degree is stored per probe. The right quantum input represents a constant radial polynomial. It is uniform in nodal coordinates or the first coefficient in the other bases. Angular component preparation is unchanged. The exact matrices, polynomial filter effects and Bernoulli probabilities belong to the simulator. The update receives integer counts only.
- Validation replays all decisions and scores, regenerates the first stream per cell, checks independence from linear or spectral solves during searches, and gate-simulates each of 12 OpenQASM 2 examples. Each example is one radial center probe at the initial z and spherical λ, spin 0.4. In the actual search λ is updated first. The examples demonstrate the encoders and are not an execution log. Accept a nonzero measurement string.
- The logical gate model counts 112 CNOTs per 8 × 8 row encoder and six between successive signal calls. It excludes coefficient generation, single-qubit rotation synthesis, noise, error correction and routing. No sparse quantum encoder is costed as a realized circuit. Timings in classical.csv are full local classical solves with only the assembly tables cached, one warm-up and five repetitions. They measure shared CPU execution, not quantum hardware.

This project studies numerical references within the same separated equations. It does not analyze detector strain or establish a quantum speedup.
