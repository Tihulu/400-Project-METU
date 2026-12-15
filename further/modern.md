# Can four sine modes beat a search over sixteen positions?

[Türkçe](modern.tr.md) · [Shell derivation](hamiltonian.md) · [Python](modern.py) · [Sampling results](modern.csv) · [Tests](test_modern.py)

I started with a puzzle. The first sine mode of a flat box is already a good approximation to the ground state of my curved shell. Why does measuring that state 64 times and keeping every position I see give such a poor energy?

The reason is easiest to see on the grid. A missed point forces a zero in the trial wavefunction. Missing a point in the middle can split the box in two. A few smooth sine waves cover the whole box from the start.

**What I compare.** I approximate the lowest eigenvalue of a 16-site radial shell. The second derivative uses proper distance. I compare projection onto sine modes with selection of sites from samples. Here four qubits label positions. In Eq. 12 the same number of qubits carried three overlapping momentum blocks.

$$
H_{\rm shell}u=\frac{-u^{\prime\prime}+(M/R^3)u}{2m}
$$

[Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations) · [Methods and outputs](../docs/model.md#simulation-map)

## One Hamiltonian, two bases

I use a spinless test particle on a fixed spatial slice, in units $G=c=\hbar=1$. The particle mass is $m=1$, the source mass is $M=5$, and the radial wavefunction vanishes at the two walls $R/M=2.5$ and $6$. For angular momentum $\ell=0$ I write the radial part as $u(s)/R(s)$, where $s$ measures proper distance from the inner wall.

$$
ds=\frac{dR}{\sqrt{1-2M/R}},\qquad
Hu=\frac{1}{2m}\left(-u''+\frac{M}{R^3}u\right).
$$

With 16 interior sites and spacing $h$ equal to the proper width divided by 17, the only nonzero entries are

$$
H_{jj}=\frac{2/h^2+M/R_j^3}{2m},\qquad
H_{j,j+1}=H_{j+1,j}=-\frac{1}{2mh^2}.
$$

The reference is the lowest eigenvalue of **this 16-site matrix**, $E_0=0.007884175626$. Each four-qubit bitstring encodes one site. For example, `0101` is index 5 in Python, the sixth interior point. For one-based indices $j,k=1,\ldots,16$ the flat-box modes and the seed probabilities are

$$
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{\pi jk}{17},
\qquad p_j=|S_{j1}|^2 .
$$

## What the measurements leave out

I use the [sample-based quantum diagonalization](https://arxiv.org/abs/2405.05068) idea in its simplest form. The Qiskit circuit prepares $S_1$ with the shell VQE angle set to zero. I sample an ideal statevector in the position basis. Every bitstring is valid here. I keep all distinct sites in a set $A$ and solve for their coefficients classically.

$$
H_{AA}c=E_Ac,\qquad
u_A=c,\quad u_{\bar A}=0,\qquad
r=Hu-E_Au .
$$

I take the lowest eigenpair and normalize $c$. The variational bound gives $E_A\ge E_0$. Checking the residual only on $A$ would look excellent even with one site. The full norm $\lVert r\rVert_2$ exposes couplings to the sites I omitted.

For a second estimate I adapt [Miura’s active selection rule](https://arxiv.org/abs/2603.13536). After each solve I add the missing site with the largest score and diagonalize again. I stop after two additions or when no coupled sites remain.

$$
a_k=\frac{|r_k|^2}{\max(|H_{kk}-E_A|,10^{-12})},\qquad k\notin A.
$$

Both estimates use the same shots. The second pays for up to two extra classical solves. This short implementation uses NumPy for the small dense blocks. The [Qiskit SQD package](https://qiskit.github.io/qiskit-sqd/) also describes configuration recovery for noisy samples.

## What I got in 64 runs

I drew 2,048 samples per seed, numbered 400 through 463. Each smaller budget uses a prefix of that seed’s sequence. Errors are medians of $|E_A-E_0|$ in model units. “Full” counts runs that reached all 16 sites. Values below $10^{-14}$ are shown as ≈0.

| Shots | Sampled error | Full | After up to two additions | Full |
|---:|---:|---:|---:|---:|
| 16 | 0.03634 | 0/64 | 0.01046 | 0/64 |
| 32 | 0.007613 | 0/64 | 0.003475 | 3/64 |
| 64 | 0.003520 | 0/64 | ≈0 | 35/64 |
| 128 | 0.002075 | 16/64 | ≈0 | 59/64 |
| 256 | 0.0009365 | 31/64 | ≈0 | 64/64 |
| 512 | ≈0 | 52/64 | ≈0 | 64/64 |

At 64 shots the improved median hides a 90th-percentile error of 0.002075. And once I have all 16 sites, I am solving the full matrix again. The [CSV](modern.csv) includes all nine budgets. For both `sqd` and `active`, `dim`, `err` and `res` are median dimension, absolute energy error and full residual norm. `p90` is the 90th percentile of the error. `full` is a count.

## A better use of four qubits for this shell

In the sine basis the same initial state is just the first coordinate. As a classical check, applying the score above to $S^\mathsf{T}HS$ picks modes 2, 3 and 4 in that order. I can independently reconstruct the first four modes’ real symmetric block $B$ with Qiskit. Each energy is the ideal expectation of the same 31-term Pauli operator.

$$
\begin{aligned}
B_{ii}&=\langle S_i|H|S_i\rangle,\\
|v_{ij}\rangle&=(|S_i\rangle+|S_j\rangle)/\sqrt2,\\
B_{ij}&=\langle v_{ij}|H|v_{ij}\rangle-(B_{ii}+B_{jj})/2.
\end{aligned}
$$

Four individual modes and six pairs give ten statevector energy evaluations. This uses the interference idea behind [contracted VQE](https://arxiv.org/abs/1901.01234) with a fixed basis. I diagonalize $B$ directly. The table compares the resulting variational energies on the same grid.

| Subspace | Energy | Absolute error |
|---|---:|---:|
| First mode | 0.007885493339 | $1.32\times10^{-6}$ |
| Two-mode VQE | 0.007884229764 | $5.41\times10^{-8}$ |
| Three modes, classical projection | 0.007884182604 | $6.98\times10^{-9}$ |
| Four modes, circuit reconstruction | 0.007884176710 | $1.08\times10^{-9}$ |

The four-mode error is about 50 times smaller than the two-mode error. This measures the benefit of a larger, well-chosen subspace. The one-angle optimizer used 33 energy evaluations here. Neither count measures hardware shots or runtime. The dense sine gate and all the statevectors are simulated locally. For this tridiagonal matrix I would use the classical solver and [refine the grid](shell.csv) first. Going from 16 to 1,024 sites changes the reference by about $2.15\times10^{-5}$.

## Run it

From the repository root with Python 3.12. The script prints the mode comparison and writes `results/modern.csv`. It needs no device account.

~~~bash
python -m pip install -r reproduction/requirements.txt
python further/modern.py --out results
python -m unittest discover -s further -p test_modern.py
~~~

To inspect one sample, the following snippet prints the selected zero-based indices, their Ritz energy and the full residual norm before and after each addition. With seed 400 I missed both endpoints of the interior grid. Adding index 15 and then index 0 lowered the energy from 0.01000978 to 0.00882067 and finally 0.00788418.

~~~python
import numpy as np
from further import hamiltonian, modern

H, sine, exact = modern.shell_problem()
state = hamiltonian.trial(0, sine)
sites = modern.sample_sites(state, shots=64, seed=400)
for fit in modern.expand(H, sites):
    print(fit.indices, fit.energy, np.linalg.norm(fit.residual))
~~~
