# Quantum ground states in a Schwarzschild-inspired model

**[Türkçe](README.tr.md)** · **[Interactive experiment](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/)** · [Presentation](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#presentation) · [Executed notebook](notebooks/bases-to-device.ipynb) · [2022 archive](#the-2022-archive) · [Run locally](#reproduce-the-results)

**Çağıl Benibol** · Department of Physics, Middle East Technical University · PHYS 400 · 2022  
Project advisor · Dr. Osman Barış Malcıoğlu

**What changes when the radius changes?** In this model, all energies move together and the ground state stays the same. The 2022 project tested a variational quantum eigensolver (VQE) on a harmonic oscillator, then applied it to a finite Hamiltonian inspired by Schwarzschild geometry. The original plots raise a second question. Why did two scans return different energies at the *same* radius?

You can investigate both questions here. The original code, notebooks, [poster](Project%20poster%20400.pdf) and [18 slides](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) are preserved. The new, executed notebooks separate the physical assumptions, the qubit encoding and the numerical tests.

<a name="work-through-the-calculation-in-jupyter"></a>

## Choose a starting point

| To explore | Open |
| --- | --- |
| Change mass, radius and the number of qubits. Download the curve as CSV. | [Interactive model](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#model) · [Eight-slide talk](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#presentation) |
| Work from a position amplitude through a Fourier transform to a measured energy. | **[From bases to a device](notebooks/bases-to-device.ipynb)** · [Seven lessons with Python](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#guide) · [Runnable script](web/vqe_example.py) |
| Find out why a change of relative phase can leave position probabilities unchanged. | [Position and momentum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#step-2) · [Try all 16 X-basis outcomes](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#step-4) |
| Change the encoding and compare entanglement, spectra and VQE. | [Four to eight qubits](notebooks/variable-width.ipynb) · [Notebook index](notebooks/README.md) |
| Repeat the poster calculation and compare SLSQP with SPSA. | [Poster walkthrough](notebooks/VQE.ipynb) · [Original plots with a radius cursor](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#runs) |
| Inspect the assumptions or reuse the code. | [Derivation and references](docs/model.md) · [Python implementation](reproduction/) · [Website source and build](web/) |

<a name="what-the-model-predicts"></a>

## The physics and the encoding

The oscillator provides a known answer. In units where $\hbar=m=\omega=1$, the truncated operators give $H_1=(P^2+Q^2)/2$ with ground energy $1/2$. Two independent copies give $H_2=H_1\otimes I+I\otimes H_1$ with minimum $1$. The original notebook diagonalizes this $256\times256$ matrix classically. Its 256 basis states would fit on eight qubits.

For the radial problem the code uses a different representation. On an $n$-point grid the positive-sign Fourier transform takes position amplitudes to momentum amplitudes. The diagonal grid operator acts in momentum space. Transforming back gives its position-basis matrix.

$$
F_{jk}=\frac{e^{2\pi i jk/n}}{\sqrt n},\qquad
D_{jj}=\sqrt{\frac{\pi}{2n}}\left(j-\frac n2\right).
$$

$$
\psi_p=F\psi_x,\quad P_d=F^\dagger D F.
$$

Put $B=P_d^2$. The [original construction](hawkingrad.py#L22-L80) uses three overlapping tensor factors. In the poster example $n=4$ and the three copies of $B$ act on adjacent qubit pairs. The new width study keeps the identity factors fixed and sets $n=2^{q-2}$ for $q$ logical qubits.

$$
K_q=\frac12\left(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B\right).
$$

$$
H(r,M)=s(r,M)K_q,\qquad
s(r,M)=\frac12\left(1+\frac{M}{2r}\right)^{1/4}.
$$

In geometrized units the isotropic radius $\rho$ and areal radius $R$ satisfy $R=\rho(1+M/(2\rho))^2$. The fourth root in $s$ is a [model assumption, Eq. 5](https://arxiv.org/pdf/2112.15508#page=2). The slider uses $\rho=r$ to display the geometry alongside the model. The static eigenvalues are in model units. Inferring Hawking emission, information loss or an interior trajectory would require additional physics.

Since $s>0$, the same minimizing state works at every radius for fixed $q$. Varying $q$ changes the grid and the operator. **Four qubits are the poster example.** The new simulations cover 4–8 qubits. The number of nonzero Pauli terms grows from 8 to 568, and the five-qubit ground state already exhibits entanglement across the middle cut.

### From the Hamiltonian to counts

The trace inner product gives the coefficient of each Pauli string. VQE adjusts rotation angles to minimize the corresponding expectation value.

$$
K_q=\sum_{P\in\{I,X,Y,Z\}^{\otimes q}} c_P P,\qquad c_P=2^{-q}\operatorname{Tr}(P K_q).
$$

$$
E(\theta)=s\sum_P c_P\langle\psi(\theta)|P|\psi(\theta)\rangle.
$$

For $q=4$, the [eight nonzero terms](reproduction/reference/pauli.csv) contain only $I$ and $X$. Hadamards before measurement make a single setting sufficient. In Qiskit order $q_3q_2q_1q_0$, the ground state $|{+}{-}{+}{-}\rangle$ produces `0101`. Each measured 1 on an $X$ factor contributes a minus sign. Average the signed sums over all shots and multiply by $s$.

| Checkpoint | Result |
| --- | ---: |
| Exact $E_0(K_4)$ | $\pi/16 \simeq 0.196349541$ |
| Exact $E_0(H)$ at $M=5$, $r=1$ | 0.134281723 |
| New noiseless VQE · SLSQP at the same point | 0.134281723 |
| Seeded ideal sampler for the optimized circuit | 4,096 of 4,096 outcomes were `0101` |

This product-state solution provides a direct check on VQE. The new notebook also tests the compiled circuit with an asymmetric state that distinguishes all 24 permutations of the readout bits.

## Reproduce the results

Use Git and Python 3.12. The following commands start a fresh environment on Linux or macOS. If you have a checkout, start in its root and skip the first two commands.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/bases-to-device.ipynb
```

On Windows PowerShell, create the environment with `py -3.12 -m venv .venv` and activate it with `.\.venv\Scripts\Activate.ps1`. Choose **Kernel → Restart Kernel and Run All Cells** in JupyterLab. After installation, the default path runs locally without an account. Each of the 21 code cells follows its mathematical explanation. The saved figures and tables are available without rerunning anything.

For a terminal run, use the same environment in the repository root. The final command verifies the website’s cached minima, original figures and Python examples.

```bash
python web/vqe_example.py
python reproduction/test_model.py -v
python reproduction/run.py
python web/source/verify.py
```

<a name="check-your-results"></a>

The six tests cover the oscillator, Pauli coefficients, spectrum and scan. The comparison writes to `reproduction/output/`. Check the [39 radii](reproduction/reference/radius.csv), [evaluation history](reproduction/reference/evaluations.csv) and [reference figures](reproduction/reference/). The [CPU-only package list](reproduction/requirements.txt) suffices for the reproduction scripts alone.

![Exact radial energies under three scaling rules and convergence of the two optimizers on a fixed operator](reproduction/reference/comparison-en.svg)

**A** compares the minima for a fresh matrix, doubled coefficients and the cumulative loop. **B** tracks the best energy error on $K_4$ during a new noiseless comparison. Starting at the same 16 angles (seed 50), SLSQP reached 0.196349541 in 561 energy evaluations and SPSA reached 0.197972053 in 2,051, including calibration. Optimization paths and final digits can vary across platforms.

### Optional IBM Quantum run

[Section 9 of the notebook](notebooks/bases-to-device.ipynb) compiles and checks the measured circuit offline. The optional [IBM environment](notebooks/README.md#ibm) uses a separate dependency set. Configure your account outside the notebook and check usage limits and costs before enabling `SEND_TO_QPU`. Only the fitted circuit is submitted. Retain the backend, job ID, layout, counts and shot count. The examples on this page used local simulation.

<a name="reading-the-2022-plots"></a>
<a name="explore-the-project"></a>

## The 2022 archive

**[Poster](Project%20poster%20400.pdf) · [Original presentation](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [File-by-file guide](docs/model.md#archive-guide) · [Six scans and fit](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#runs)**

In the [oscillator notebook](workingcopyofharmonicosc.ipynb), Aer returned 0.8623046875 with SPSA and 7.7734375 with SLSQP. Evaluating the latter angles ideally gives about 7.71793. **Reoptimizing** from those angles on a statevector produced 0.500000093 after 282 evaluations. This distinction matters when comparing sampled and exact expectations.

In the [radial notebook](hawkingradipytsim.ipynb), the blue reference starts from `HmtrxP` at each radius. The VQE operator `Hp` begins at twice that matrix and each iteration reuses the already scaled operator. In a fresh forward pass its exact minimum at step $j$ is therefore $(\pi/8)\prod_{i=1}^{j}s_i$. The two SLSQP statevector plots provide a check at $r=1$.

| First radius | Red point read from the saved image | Predicted loop minimum | Fresh reference |
| ---: | ---: | ---: | ---: |
| 0.1 | ≈ 0.0445 | 0.044639 | 0.134282 |
| 1.0 | ≈ 0.269 | 0.268563 | 0.134282 |

The loop explains the dependence on the starting point. The variational bound compares energies for the **same operator**. Pixel readings are approximate. See the [archived sweep and the fit on slide 15](docs/model.md#the-archived-sweep).

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![SLSQP estimates with a high peak at small radius](reproduction/reference/archive-slsqp.png) | ![SPSA estimates approaching zero](reproduction/reference/archive-spsa.png) |

These two saved **Aer** plots have different vertical scales. The archived jobs identifiable from the notebooks use simulators. The available records do not establish which physical processor or how many physical qubits may have been used in other experiments.

For the original implementations, see the [Pauli decomposition notebook](Qiskit-Pauli_decomposing.ipynb), [trace calculation](harmonicoscilatordeneme.py), [Pauli coefficients in the VQE script](runhamiltonian.py#L26-L45) and [alternative circuit](hawkingrad.py). The presentation credits Osman Barış Malcıoğlu for supervision, Sadi Turgut for help with the Pauli decomposition and Bayram Tekin for discussions on energy eigenvalues.

## License

Copyright © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)).

The original contributions by Çağıl Benibol in the files below are licensed under the [GNU Affero General Public License, version 3 only](LICENSE) (`AGPL-3.0-only`). The grant is limited to rights held by the author. The license includes a disclaimer of warranty.

| Files | Covered material |
| --- | --- |
| `harmonicoscilatordeneme.py`, `targethamiltonian.py`, `tensor const.py`, `untitled4.py` | Original Python code |
| `hawkingrad.py`, `runhamiltonian.py`, `hawkingradipytsim.ipynb`, `workingcopyofharmonicosc.ipynb` | Original project code and modifications to examples |
| `Estimatıng Hamiltonian in a 3+0 Schwarzchild Metric with.pdf`, `Project poster 400.pdf` | The author's original text and figures in the presentation and poster |

The new reproduction code, [Jupyter walkthroughs](notebooks/) and documentation are also available under `AGPL-3.0-only`. The original [website code and illustration](web/) are covered by the same license. The archived images retain the scope of their source materials. The [bundled fonts and third-party libraries](web/licenses.txt) retain their own licenses.

## Third-party material

The following material is outside this grant. Its existing terms and copyright notices remain in effect.

- **Qiskit.** The VQE scripts and notebooks adapt the initial-point and simulator examples from [Advanced VQE usage](https://github.com/Qiskit/qiskit-tutorials/blob/e0d553f110eeb6779f0a4d23e7d3ac59863e0a96/tutorials/algorithms/04_vqe_advanced.ipynb) for the project Hamiltonians. The original Qiskit code is © IBM 2017, 2021 and is licensed under the [Apache License 2.0](LICENSES/Apache-2.0.txt).
- **Other contributions.** `Qiskit-Pauli_decomposing.ipynb` and `.idea/` were contributed by [osbama](https://github.com/osbama).
- **Reference code.** The [SC18 project directory](simulating-mss-qc-on-quantum-computers-master/) and `matmetcode.txt` are excluded. The code in `matmetcode.txt` matches the examples in the [Mathematica notebook](simulating-mss-qc-on-quantum-computers-master/mathematica_code/save_hamiltonian_clean.nb) in that directory.
- **Embedded material.** Third-party examples, including the underlying curve-fitting example in `hawkingradipytsim.ipynb`, and third-party figures, quotations, templates and logos in the PDFs are excluded.

Where no separate license is stated, this notice grants no permission to reuse excluded material.
