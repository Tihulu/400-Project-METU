# Dense singular-value readout

We compile a circuit that estimates the squared residual by reading one flag qubit. The input is the row-normalized tridiagonal matrix $T$ at spin 0.68, with angular cutoff 12 and last radial index 192. Increasing $q$ retains more recurrence rows, $d=2^q$, while keeping the same final radial index. The starting frequencies are $z=0.50-0.08i$ for mode 220 and $z=0.50-0.24i$ for mode 221. These are trial points.

## Normalization and construction

Row $j$ has unit norm and support within $j-1,j,j+1$. Taking $x_k=0$ outside the retained range, Cauchy–Schwarz gives

$$
\|T x\|_2^2 \leq \sum_{j=0}^{d-1}\sum_{k=j-1}^{j+1}|x_k|^2
\leq 3\|x\|_2^2.
$$

Thus $B=T/2$ is a contraction for every retained dimension. This bound uses tridiagonal structure. Row normalization alone would be insufficient for an arbitrary dense matrix.

For the classical decomposition $B=U\Sigma V^\dagger$, the circuit applies $V^\dagger$ to the system and a uniformly controlled $R_y(2\arccos\sigma_j)$ to a zero-initialized flag. Qiskit uses a half-angle convention. The flag is the most significant wire. The flag-zero amplitude map and probability for a normalized input are

$$
A=\Sigma V^\dagger,\qquad A^\dagger A=B^\dagger B,\qquad
P(0)=\|A\psi\|^2=\|T\psi\|^2/4.
$$

A literal block encoding would apply the final system rotation $U$, as in [Biswas, Vaidya and Mandayam, *Phys. Rev. Research* **6**, 043034 (2024), Appendix A, Lemma 4](https://doi.org/10.1103/PhysRevResearch.6.043034). We omit that rotation because the measured norm is invariant. The retained system vector generally differs from $B\psi$, so this circuit is unsuitable wherever subsequent operations require the actual block output.

## Compiled resources

The [complete sweep](data/dense.csv) uses Qiskit 2.2.3, unrestricted connectivity, optimization level 1, transpiler seed 19 and the basis RZ, SX, X and CX. Both starting frequencies gave the counts below. The one additional wire is the flag. Costs cover only the encoder, excluding preparation of the system, readout, voting, routing and noise.

| System qubits | Retained rows | Total qubits | CX | Single-qubit gates | Depth |
|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 3 | 7 | 41 | 32 |
| 3 | 8 | 4 | 27 | 173 | 127 |
| 4 | 16 | 5 | 111 | 625 | 461 |
| 5 | 32 | 6 | 455 | 2,393 | 1,765 |
| 6 | 64 | 7 | 1,847 | 9,385 | 6,917 |

Here “dense” describes the generic right singular-vector unitary, even though $T$ is tridiagonal. The earlier four-amplitude study called this same readout “compact” relative to a full unitary dilation. At larger sizes, the observed CX count roughly quadruples as the retained dimension doubles. The numbers characterize this particular synthesis and compiler. They are neither lower bounds nor hardware timings. The classical decomposition already supplies the minimum residual and optimizing state at each fixed frequency. These resource counts cannot establish a quantum speedup.

## Checks and reproducibility

The columns `gram_error` and `compiled_error` report $\|A^\dagger A-T^\dagger T/4\|_2$ before and after compilation, using the matrix spectral norm. The largest compiled residual was $1.06\times10^{-13}$ to three significant figures. The separate `phase_error` compares full unitaries $W$ and $W_c$ after removing a global phase,

$$
\|W-e^{-i\arg\operatorname{tr}(W^\dagger W_c)}W_c\|_2.
$$

The unit tests reconstruct the compiled matrix directly from elementary gates and independently align the phase using a large matrix element. The checks use exact simulator linear algebra with floating-point rounding. No shots enter this table. See [the separate measurement check](ANCHORS.md) for finite-sample behavior.

```bash
python dense_encoder.py
python -m unittest discover -s tests -p test_dense.py
```
