# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md) · [Home](../README.md)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *Ground-state energy at fixed radius*, open the [notebook](../walkthroughs/study/Ground-State-Energy.ipynb) or the [Python source](../walkthroughs/study/Ground-State-Energy.py).

[Interactive study](https://tihulu.github.io/400-Project-METU/#study) · [Paper (PDF)](paper/Ground-State-Energy.pdf) · [LaTeX source](paper/Ground-State-Energy.tex) · [Executed notebook](Ground-State-Energy.ipynb)

## Why does the ground energy stay above zero?

A particle with zero momentum in all three directions would have zero kinetic energy. On a four-qubit register, two neighbouring momentum components compete for the same qubit. The notebook shows exactly where this restriction enters.

1. **Start with one direction.** On a four-point grid, use the Fourier matrix $F$ to change the basis of the diagonal momentum matrix $D$, giving $P=F^\dagger D F$. Square it to get $B=P^2$. Two qubits hold this four-dimensional space.
2. **Combine three directions.** Place copies of $B$ on pairs $(q_3,q_2)$, $(q_2,q_1)$ and $(q_1,q_0)$. This defines the $16\times16$ kinetic energy matrix $K=(B_x+B_y+B_z)/2$.
3. **Read the Pauli terms.** For each four-qubit Pauli string $W$, compute its weight $\mathrm{Tr}(WK)/16$. Only eight weights survive. Every term uses just the identity and $X$, so a single choice of measurement basis suffices.
4. **Find the minimum.** A pair has zero cost only for the $X$ eigenvalues $(+1,-1)$. Two adjacent pairs would require opposite signs on their shared qubit. The pattern $(+1,-1,+1,-1)$ minimizes the total, giving $\lambda_{\min}(K)=\pi/16$. With three independent pairs the minimum would be zero.
5. **Change the radius.** Take $H=sK$ with $s=\frac{1}{2}(1+M/(2r))^{1/4}$. This choice of scale is a model assumption. Since $s>0$, all eigenvectors and the order of the energies stay the same.

$$
E_0(r,M)=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4}.
$$

## How do we test the formula?

Set $M=5$ and scan $r=0.1,0.2,\ldots,3.9$. One diagonalization would predict the whole curve. To test the circuit independently, we start a new variational quantum eigensolver (VQE) fit at each radius. The simulator evaluates mean energies directly from the statevector, without sampling noise.

The [saved calculation](../further/PHYS400-39-radius.csv) gives **0.134281723** at $r=1$ and a maximum absolute VQE error of $4.59\times10^{-13}$ in model units. Compare `dense` (diagonalization) with `vqe` (circuit minimum) and `abs_error` (their absolute difference). The final digits can vary with the numerical environment.

<a id="run"></a>

## Run the notebook

From the repository root, use Python 3.12. On macOS or Linux, run

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyter lab study/Ground-State-Energy.ipynb
```

On Windows, start PowerShell and replace the first two commands with `py -3.12 -m venv .venv` and `.\.venv\Scripts\Activate.ps1`. In JupyterLab, choose **Run → Run All Cells**. All computations run locally without a hardware account.

## What would we learn by moving two walls?

The energy depends only on the ratio $M/r$. Doubling the source mass has the same effect as halving the radius, and doubling both leaves the energy unchanged. To ask how a particle responds to its surroundings, we can let it explore different positions. In the [spherical shell](https://tihulu.github.io/400-Project-METU/lab/), the particle can occupy a range of radii. Its wavefunction must vanish at both walls. Try moving them together while preserving the proper distance between them.

[Shell notebook](../lab/walkthrough.ipynb) · [Field modes and rotation](../2026/README.md) · [Implementation checks](../2022/README.md)
