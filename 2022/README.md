# Rechecking the 2022 radius scan

**Çağıl Benibol** · MSc student in Physics, [University of Cologne](https://physik.uni-koeln.de/en/)

**English** · [Türkçe](README.tr.md) · [Project home](../README.md)

[Interactive walkthrough](https://tihulu.github.io/400-Project-METU/#corrected) · [Paper (PDF)](paper/Corrected-Radius-Scan.pdf) · [LaTeX source](paper/Corrected-Radius-Scan.tex) · [Executed notebook](../notebooks/normalization.ipynb) · [39 rows of results](../further/PHYS400-39-radius.csv)

**Should the energy at one radius depend on which radius came before it?** Each point in my 2022 project was a separate, static four-qubit calculation. Revisiting the same radius should therefore give the same answer. The 2026 reanalysis tests that prediction against the [archived script](../hawkingrad.py).

## 1. Visit the same radius twice

From the repository root, use Python 3.12 and the [notebook environment](../notebooks/README.md). On Linux or macOS, run

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
```

On Windows, create the environment with `py -3.12 -m venv .venv` and activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell. Use the same last two commands.

| Radius in visit order | Exact | VQE | Old operator minimum |
|---:|---:|---:|---:|
| 1 | 0.134281723 | 0.134281723 | 0.268563446 |
| 0.1 | 0.221688534 | 0.221688534 | 0.303221675 |
| 1 | 0.134281723 | 0.134281723 | 0.207370635 |

The [short example](../examples/phys400/hawkingrad.py) fits the base operator $K$ once. Each positive multiplier $s_i=\frac12(1+M/(2r_i))^{1/4}$ changes the energy without changing the minimizing state. The last column reconstructs the exact minimum of the old operator for this visit order.

## 2. Separate the two fixes

The archived Pauli sum represented $2K$. The loop also multiplied each new scale factor into the previous matrix. Halving the eight weights corrects the first problem. Starting each point from the same $K$ corrects the second. The target is $H_i=s_iK$.

To see each change separately, [compare the four operators](https://tihulu.github.io/400-Project-METU/#normalization) or open the [equation guide](../README.md#simulation-map). The [oscillator](../examples/phys400/runhamiltonian.py) has its own normalization check. For four qubits its Pauli traces require division by 16.

## 3. Refit all 39 radii

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

The [verification script](../further/hawkingrad_fixed.py) reads the archived coefficients as text. It checks reversed and repeated visits, then starts SLSQP from the same initial angles separately at each radius. Compare `results/PHYS400-39-radius.csv` with the [saved run](../further/PHYS400-39-radius.csv). The `fixed` and `dense` columns should agree to numerical precision. The saved noiseless simulation has a maximum absolute VQE error of $4.59\times10^{-13}$ in model units.

The fourth-root factor is an assumption of the poster model. The [spatial Hamiltonian](../notebooks/hamiltonian-check.ipynb) and [radiation spectrum](../notebooks/hawking-vqe.ipynb) require separate calculations. [Original poster and slides](../README.md#the-2022-archive) · [Source and licence notes](../examples/phys400/NOTICE.md)
