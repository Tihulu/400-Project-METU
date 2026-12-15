# Source and licence record for the two PHYS 400 scripts

I wrote these scripts for my 2022 undergraduate project at Middle East Technical University. The following notice applies to **my original code, comments and modifications** in both files at commit [`add2ed1b980913eff8ef74ce39177acca4312e91`](https://github.com/Tihulu/400-Project-METU/tree/add2ed1b980913eff8ef74ce39177acca4312e91). It covers the rights I hold.

```text
Original contributions in hawkingrad.py and runhamiltonian.py
Copyright © 2022 Çağıl Benibol
GNU Affero General Public License, version 3 only (AGPL-3.0-only)
Distributed without warranty. See LICENSE for the full terms.
```

You may adapt and publicly redistribute my contributions under the [GNU AGPL v3](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/LICENSE). Please keep the applicable notices and include the licence text. For changed versions, identify your changes and their date and follow the licence terms for modified works. A project citation is useful for credit. The licence governs reuse.

## Which files?

| Recorded source | What I worked on | With the later notice |
| --- | --- | --- |
| [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py) | Position and momentum matrices, overlapping qubit pairs, the radius scan and energy comparison | [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/hawkingrad.py) |
| [runhamiltonian.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/runhamiltonian.py) | The oscillator Pauli sum and its use in a VQE exercise | [runhamiltonian.py](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/runhamiltonian.py) |

The two right-hand files add three comment lines and one blank line. Their remaining bytes match the recorded sources. The notice above documents the terms for the earlier files as well. The newer teaching examples in `examples/phys400/` are separate implementations.

SHA-256 of the original Git file contents, including the original line endings

```text
3694ef012cef2532383db75228012bbe9fd332b951836540e0b6eff7c357d4b8  hawkingrad.py
bafc02ca50acb5c927a76913b85d7e02bfb329981a93dcf2551be27e2b5b1c53  runhamiltonian.py
```

## Qiskit material to keep with the source

I adapted Qiskit examples for the VQE setup and simulator calls. The following snapshots match the material in the files. I did not record an exact tutorial checkout or package version in 2022. The line references below use the original files, before the headers were added.

- **[Advanced VQE usage](https://github.com/Qiskit/qiskit-tutorials/blob/e0d553f110eeb6779f0a4d23e7d3ac59863e0a96/tutorials/algorithms/04_vqe_advanced.ipynb)** — © Copyright IBM 2017, 2021. Apache-2.0. See the initial point and expectation examples. [runhamiltonian.py, lines 42–76](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/runhamiltonian.py#L42-L76) includes the Aer setup, SPSA and an inactive second example. [hawkingrad.py, lines 120–157](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py#L120-L157) adapts the two-stage optimization for the project circuit and operator.
- **[Simulating Molecules using VQE](https://github.com/qiskit-community/qiskit-textbook/blob/e404caaabe036fb77f4cc25f77a738827e5b1f1b/content/ch-applications/vqe-molecules.ipynb)** — [Copyright 2019 IBM and its contributors](https://github.com/qiskit-community/qiskit-textbook/blob/e404caaabe036fb77f4cc25f77a738827e5b1f1b/LICENSE.txt). Apache-2.0. The single-qubit example matches the inactive `get_var_form` fragment with a local edit in [hawkingrad.py, lines 96–109](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py#L96-L109).

These portions keep their [Apache License 2.0](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/LICENSES/Apache-2.0.txt) terms. The IBM 2018 notice in the separate SC18 directory concerns that bundled material. Other third-party rights stay with their holders.

## Suggested credit

Çağıl Benibol (2022). *Estimating Hamiltonian in a 3+0 Schwarzchild Metric with Quantum Computers Using VQE Algorithm*. PHYS 400, Department of Physics, Middle East Technical University, Ankara. [Poster](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/Project%20poster%20400.pdf) · [Slides](https://github.com/Tihulu/400-Project-METU/blob/e2c1e5105ac14215f7b6041208f05b9548d99e86/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Source revision](https://github.com/Tihulu/400-Project-METU/tree/add2ed1b980913eff8ef74ce39177acca4312e91)

I kept the spelling of the printed title for citation. The underlying physics reference is [Dhaulakhandi and Behera, arXiv:2112.15508](https://arxiv.org/abs/2112.15508). Please cite their work separately when discussing the model.
