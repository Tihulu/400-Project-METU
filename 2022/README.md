# Implementation notes for the radius scan

**English** · [Türkçe](README.tr.md) · [Main study](../study/README.md) · [Paper (PDF)](../study/paper/Ground-State-Energy.pdf) · [LaTeX source](../study/paper/Ground-State-Energy.tex)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *The two 2022 programs revisited*, open the [notebook](../walkthroughs/examples/phys400/two-scripts.ipynb) or the [Python source](../walkthroughs/examples/phys400/two-scripts.py).

The [main notebook](../study/Ground-State-Energy.ipynb) builds the model from first principles. This optional note explains how to check the [archived 2022 script](../hawkingrad.py) against that model.

## Why repeat a radius?

The input $r$ specifies a static problem. Returning to the same radius must give the same minimum. After [installing the notebook environment](../study/README.md#run), run this command from the repository root.

```bash
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
```

| Radius in visit order | Exact | VQE | Minimum of archived operator |
|---:|---:|---:|---:|
| 1 | 0.134281723 | 0.134281723 | 0.268563446 |
| 0.1 | 0.221688534 | 0.221688534 | 0.303221675 |
| 1 | 0.134281723 | 0.134281723 | 0.207370635 |

The [short example](../examples/phys400/hawkingrad.py) fits $K$ once and rescales its minimum at each radius. The final column gives the exact minimum of the operator constructed by the archived code. Two details account for its different values.

- **Pauli coefficients.** The eight original weights represented $2K$. Halving them gives the kinetic matrix $K$.
- **Order of evaluation.** The original loop multiplied each new factor into the previous matrix. Forming $H_i=s_iK$ from the same $K$ each time makes the minimum independent of the order.

[Compare both effects](https://tihulu.github.io/400-Project-METU/reference.html#normalization) · [Check the coefficients](../notebooks/normalization.ipynb) · [Equation guide](../Reference.md#simulation-map)

## Reproduce the 39 independent fits

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

The [verification script](../further/hawkingrad_fixed.py) reads the archived coefficients as text, checks reversed and repeated visits and fits a new circuit at each radius. Compare `results/PHYS400-39-radius.csv` with the [saved run](../further/PHYS400-39-radius.csv).

The [oscillator example](../examples/phys400/runhamiltonian.py) has a separate normalization check. For four qubits its Pauli traces require division by 16.

[Original poster, slides and credits](../Reference.md#the-2022-archive) · [Source and license notes](../examples/phys400/NOTICE.md)
