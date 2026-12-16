# Encoding a tridiagonal matrix with two flag qubits

A normalized row of the reduced Leaver matrix has at most three nonzero entries. The circuit uses their magnitudes and phases directly. It needs no singular values, singular vectors, matrix square roots or dense shift matrices. At 64 retained rows the encoder uses eight wires and 464 CX gates. This is a compilation and statevector check at two starting frequencies. It does not measure optimization performance.

## Construction

Let $d=2^q$ and let $T$ be a complex tridiagonal matrix whose rows have unit Euclidean norm. The system register occupies wires $0,\ldots,q-1$ with wire 0 least significant. The flag label $\ell=2h+l$ uses wires $q+1,q$ in that order. Write $\delta_\ell=l-h$ and define the band table by

$$
t_{\ell i}=
\begin{cases}
T_{i,i-\delta_\ell}, & \ell<3,\quad 0\le i-\delta_\ell<d,\\
0,&\text{otherwise}.
\end{cases}
$$

The labels $00,01,10$ select the diagonal, lower and upper bands. The $11$ component of every row preparation vanishes. The fourth label makes it possible to give all three bands equal input amplitude with just two Hadamards.

1. Prepare the flags in $H^{\otimes 2}|00\rangle$.
2. Apply $S|\ell,j\rangle=|\ell,(j+\delta_\ell)\bmod d\rangle$. In the Fourier basis without final swaps, system wire $k$ has relative phase $\pi j/2^k$. Apply controlled phase increments $+\pi/2^k$ and $-\pi/2^k$ from $l$ and $h$, then invert the transform. Both increments reduce to CZ at $k=0$.
3. For each resulting index $i$, apply $R_i^\dagger$ to the flags, where $R_i|00\rangle=\sum_\ell t_{\ell i}^*|\ell\rangle$. Conjugation matters because the amplitude in flag $00$ uses the corresponding bra.

For the resulting unitary $W$, projection on flag $00$ gives

$$
\langle 00,i|W|00,j\rangle
=\tfrac12\sum_{\ell=0}^3 t_{\ell i}
\,\mathbf{1}_{i=(j+\delta_\ell)\bmod d}
=\tfrac12 T_{ij}.
$$

The two wraparound contributions vanish since $t_{1,0}=t_{2,d-1}=0$. For any normalized $|\psi\rangle$ the probability of finding **both** flags zero is therefore

$$
P(00)=\frac{\|T\psi\|_2^2}{4}
=\frac{\langle\psi|T^\dagger T|\psi\rangle}{4}.
$$

The row indices keep the preparations distinct even when the row vectors overlap. A useful bound follows from Cauchy–Schwarz. Each squared output amplitude $|(T\psi)_i|^2$ is at most the sum of input probabilities on that row's support. Each input index occurs in at most three such supports, so $\|T\|_2\le\sqrt 3$ and $P(00)\le 3/4$. The factor 2 in the encoding comes from the two Hadamards and keeps the cost scale consistent across encoders.

## How the row rotations work

At fixed $i$, let $a,b,c$ be the magnitudes of the first three entries of the band table and $f_0,f_1,f_2$ their arguments. The code applies a system diagonal with phase $(f_1+f_2)/2$ on row $i$ and multiplexed $R_z$ rotations with angles $f_1-f_0$ and $f_2-f_0$ on $l,h$. Together they give phases $f_0,f_1,f_2,f_1+f_2-f_0$ in label order. Omitting the system diagonal would generally change relative phases between rows.

The low flag then rotates about $y$ by $-2\operatorname{atan2}(b,a)$ when $h=0$. The high flag rotates by $-2\operatorname{atan2}(c,\sqrt{a^2+b^2})$. These operations put the row $(t_{0i},t_{1i},t_{2i},0)$ in the first row of the flag unitary. If $a=b=0$, the low rotation is immaterial and the code sets its angle to zero.

## Reproduction and resource counts

Run from the study directory with its pinned dependencies.

```bash
python sparse_encoder.py
python tests/test_sparse.py -v
```

[The code](sparse_encoder.py) accepts either a dense matrix for verification through `encoder(T)` or three padded length-$d$ arrays through `encoder_bands(*kernel.bands(z,d))`. The latter is the synthesis path used here. Both inputs are checked for consistency. The classical calculation of the separation constant, continued-fraction tail and row normalization remains necessary at each frequency. The circuit takes $O(d)$ band data and uses $O(d+q^2)$ elementary gates with all-to-all connectivity. Loading an explicit table still costs exponentially in $q$.

[The CSV](data/sparse.csv) covers $z=u-iv=0.50-0.08i$ (220 start) and $0.50-0.24i$ (221 start), spin 0.68, angular cutoff 12 and inclusive radial cutoff 192. Both starts gave the same gate counts. Qiskit 2.2.3 compiled each encoder with basis `rz, sx, x, cx`, level 1, seed 19 and no coupling map. Depth includes all gates. Counts exclude system preparation, measurement, verification and routing.

| $d$ | System qubits | Total qubits | CX | Depth |
|---:|---:|---:|---:|---:|
| 4 | 2 | 4 | 32 | 92 |
| 8 | 3 | 5 | 68 | 186 |
| 16 | 4 | 6 | 132 | 362 |
| 32 | 5 | 7 | 248 | 704 |
| 64 | 6 | 8 | 464 | 1380 |

The measured counts follow $6d+2q^2+2q-4$ for these inputs. The Fourier pair contributes $2q(q-1)$ CX, the two phase increments per wire contribute $4(q-1)+2$, and the system diagonal and four multiplexed rotations together contribute $6d-2$. Special angles or another compiler can change the counts. The extra flag wire, readout of two bits, and any device routing would matter in a noisy implementation. Gate counts alone establish no quantum advantage.

## Numerical controls

Aer 0.17.2 statevector simulation reconstructs the complete block from a validation-only maximally entangled reference $d^{-1/2}\sum_j|j\rangle_{\rm ref}|00,j\rangle$. Multiplying its output amplitudes at flag $00$ by $\sqrt d$ gives every matrix element in one simulation. The $q$ reference wires are absent from the encoder. No global phase is fitted. Across all ten cases, the maximum Frobenius errors against $T/2$ were $6.24\times10^{-15}$ before basis compilation and $1.37\times10^{-13}$ afterwards. The two forbidden corner amplitudes stayed below $1.87\times10^{-15}$ in magnitude after compilation.

A second check uses Qiskit Statevector on the compiled encoder alone. Each case tests a normalized complex Gaussian vector (seed in the CSV), both endpoint basis states, their equal superposition with relative phase $i$, and a uniform phase ramp. The largest absolute probability error among these 50 vectors was below $1.28\times10^{-15}$. The columns `random_expected` and `random_observed` give the classical formula and simulated probability for the first vector. All entries use zero sampled shots. These errors quantify numerical agreement, with no estimate of noise or sampling uncertainty. Independent tests exercise complex tridiagonal matrices, zero entries, all four modular shifts in superposition and invalid inputs.

## Circuit references

- T. G. Draper, [Addition on a Quantum Computer](https://arxiv.org/abs/quant-ph/0008033) (2000).
- V. Bergholm et al., [Quantum circuits with uniformly controlled one-qubit gates](https://doi.org/10.1103/PhysRevA.71.052330), Phys. Rev. A **71**, 052330 (2005).
