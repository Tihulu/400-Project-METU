# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](bases-to-device.ipynb) · [Python source](bases-to-device.py) · [Environment](../requirements.txt)
#
#
# ## What changes with radius in my four-qubit Hamiltonian?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# 2022 graduation project advisor · Dr. Osman Barış Malcıoğlu
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/bases-to-device.tr.ipynb) · [My poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [Slides](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Derivation and archive](https://github.com/Tihulu/400-Project-METU/blob/main/docs/model.md)
#
# **What I measure here.** I use the Pauli strings of Eq. 12 with the weights of Eq. 5. I fit $K$, then multiply by $s$. The exact statevector and the sampled X outcomes estimate the same energy. The saved counts come from a simulator. The IBM submission cell is optional.
#
# $$
# E_5=s\sum_W c_W\langle W\rangle,\qquad c_W=\mathrm{Tr}(WK)/16
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# **How do the bits I measure tell me the lowest kinetic energy of a test particle?** In my 2022 project I chose a source mass $M$ and a radius $r$, then asked a variational quantum eigensolver (VQE) to minimize a finite Hamiltonian inspired by the Schwarzschild metric. The circuit prepares a trial state at those fixed inputs. I can vary $r$ and repeat the measurement. The resulting curve gives energy estimates, with no simulation of infall or Hawking emission.
#
# There is a puzzle in the plots on slide 14. At some radii my VQE points fall below the reference curve. For a fixed Hamiltonian no normalized trial state can have a lower mean energy than the ground state. Did I compare the same Hamiltonian on both sides?
#
# I start with the oscillator I used to test my code. I then follow one momentum matrix from a four-point grid to the actual Pauli coefficients in section 5 and the measured bits in section 8. In section 10 I return to my plots and run two scans that both pass through $r=1$. The exact solution in the $X$ basis and the checks below are new. I kept the original notebooks and their saved runs in the [archive](https://github.com/Tihulu/400-Project-METU/blob/main/README.md).
#
# > **Warning about the 2022 scan.** In [the original script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) my Pauli coefficients represented twice the reference kinetic matrix. Each step of the loop inherited the scale factors from all earlier radii. In [the corrected code](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) I start from the same matrix at every radius and multiply it once by that radius’s scale factor. [Compare both results](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb).
#
# **To reproduce this notebook** activate a Python 3.12 environment at the repository root. Run `python -m pip install -r walkthroughs/requirements.txt` followed by `python -m jupyterlab walkthroughs/notebooks/bases-to-device.ipynb`. Choose **Kernel → Restart Kernel and Run All Cells**. I saved local outputs. After installation the default path works offline. Section 9 includes an optional IBM Quantum job, disabled by default.

# %% [markdown]
# ## 0 · State vectors and energy
#
# For $q$ qubits I store a state as a complex vector of length $2^q$. Its components are amplitudes. They satisfy $\sum_j|\psi_j|^2=1$. For a Hermitian matrix $H$ the mean energy $\psi^\dagger H\psi$ is real. Here $\dagger$ means conjugate transpose.
#
# In NumPy, `@` multiplies matrices and `np.vdot(u, v)` evaluates $u^\dagger v$. I first check the norm of $(1,i)/\sqrt2$. I fix the random seed for initial angles and sampling. For matrix comparisons I use an absolute tolerance of $10^{-12}$ unless indicated otherwise.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "notebooks").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "notebooks"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01. Check a normalized complex state using a conjugating inner product. Keep version
# information with the simulated results.
# SPDX-License-Identifier: AGPL-3.0-only
import sys
from html import escape
from importlib.metadata import version
from functools import reduce
from itertools import product
import numpy as np
import matplotlib.pyplot as plt
from numpy.testing import assert_allclose
from IPython.display import HTML, display
# Preserve the numeric rows when the script runs without an HTML renderer.
if "get_ipython" not in globals():
    import re as _re
    from html import unescape as _unescape
    _render_object = display
    def display(value):
        if isinstance(value, HTML):
            rendered = value.data.replace("</tr>", "\n").replace("</th>", "  ").replace("</td>", "  ")
            print(_unescape(_re.sub("<[^>]+>", "", rendered)))
        else:
            _render_object(value)
from qiskit import QuantumCircuit
from qiskit.circuit.library import QFTGate, n_local
from qiskit.primitives import StatevectorEstimator, StatevectorSampler
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP

SEED, TOL = 50, 1e-12
probe = np.array([1, 1j])/np.sqrt(2)
assert_allclose(np.vdot(probe, probe), 1, atol=TOL, rtol=0)

def table(headers, rows):
    def row(items, tag):
        return "<tr>" + "".join(f"<{tag}>{escape(str(v))}</{tag}>" for v in items) + "</tr>"
    body = "".join(row(items, "td") for items in rows)
    display(HTML(f"<table><thead>{row(headers, 'th')}</thead><tbody>{body}</tbody></table>"))

teal, blue, rust, ink = "#007867", "#3856a6", "#b74721", "#18344b"
plt.rcParams.update({"figure.dpi": 112, "figure.facecolor": "white", "axes.titleweight": "bold",
                     "axes.spines.right": False, "axes.spines.top": False, "axes.titlepad": 11,
                     "axes.axisbelow": True, "grid.color": "#dfe8ef", "axes.titlesize": 11})
print("Python", sys.version.split()[0])
for name in ("numpy", "scipy", "matplotlib", "qiskit", "qiskit-algorithms"):
    print(f"{name:18s} {version(name)}")

# %% [markdown]
# ## 1 · Why I started with the harmonic oscillator
#
# In [my oscillator notebook](https://github.com/Tihulu/400-Project-METU/blob/main/workingcopyofharmonicosc.ipynb) I could check the result against a known energy before moving to the radial problem. In units $\hbar=m=\omega=1$ I kept the first 16 number states. The lowering matrix has $a_{j-1,j}=\sqrt j$ for $j=1,\ldots,15$ and zeros elsewhere.
#
# $$
# Q_{\rm osc}=\frac{a+a^\dagger}{\sqrt2},\qquad
# P_{\rm osc}=\frac{a-a^\dagger}{i\sqrt2},\qquad
# H_{\rm osc}=\frac{P_{\rm osc}^2+Q_{\rm osc}^2}{2}.
# $$
#
# Cutting off the ladder before squaring removes the transition from $15$ to $16$. This changes the top diagonal entry to $7.5$, leaving the minimum at $1/2$. For two independent oscillators, $H_{2D}=H_{\rm osc}\otimes I_{16}+I_{16}\otimes H_{\rm osc}$ has minimum $1$.
#
# The circuit caption on slide 13 refers to this oscillator example. I diagonalize both matrices below. Their dimensions correspond to four and eight qubits in a binary encoding. The saved two-dimensional calculation was a classical diagonalization. My one-dimensional statevector VQE refinement gave $0.500000093$.

# %%
# Step 02. Use a finite Fock basis to check the oscillator normalization and how independent
# tensor factors add energies.
a = np.diag(np.sqrt(np.arange(1, 16)), 1)
Qosc = (a + a.conj().T) / np.sqrt(2)
Posc = (a - a.conj().T) / (1j*np.sqrt(2))
Hosc = (Posc @ Posc + Qosc @ Qosc)/2
H2D = np.kron(Hosc, np.eye(16)) + np.kron(np.eye(16), Hosc)
minima = [np.linalg.eigvalsh(A)[0] for A in (Hosc, H2D)]
assert_allclose(Hosc[-1,-1], 7.5, atol=TOL, rtol=0)
assert_allclose(minima, [0.5, 1.0], atol=TOL, rtol=0)
table(["Oscillator", "Matrix", "E₀"],
      [("1D", "16 × 16", f"{minima[0]:.6f}"), ("2D", "256 × 256", f"{minima[1]:.6f}")])

# %% [markdown]
# ## 2 · Three meanings of radius in the project
#
# In [my abstract](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) I associated a vanishing wavefunction with the Schwarzschild radius. [Kohli’s paper](https://arxiv.org/abs/1110.6204) discusses the singularity at $R=0$. The horizon is at $R=2M$ in units $G=c=1$. These are distinct. Kohli also flags a limitation in applying the geometric argument to a Lorentzian spacetime.
#
# In [slides 7–9](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) I used the same letter for more than one coordinate. Here $R$ denotes **areal radius**, so a sphere has area $4\pi R^2$. The **isotropic radius** is $\rho=\sqrt{x^2+y^2+z^2}$. Rewriting the spatial metric in Cartesian form requires the radial change of variable too ([Brügmann, section 2](https://arxiv.org/pdf/gr-qc/9608050#page=4)).
#
# $$
# \Phi(\rho)=1+\frac{M}{2\rho},\qquad \gamma_{ij}=\Phi^4\delta_{ij},\qquad
# R=\rho\Phi^2,\qquad R-2M=\frac{(2\rho-M)^2}{4\rho}.
# $$
#
# For $M>0$ the minimum $R=2M$ occurs at the throat $\rho=M/2$. Both branches cover $R\ge2M$. For $M=5$, the points $\rho=1$ and $\rho=6.25$ give the same $R=12.25$. Lowering $\rho$ past $2.5$ on this slice never takes me into $R<10$.
#
# The third quantity, $r$, is the **number I pass to the code**. I set it externally along with the source mass $M$. The presentation says five solar masses. The script sets $M=5$ without a conversion, so I quote energies and distances in model units. My “3+0” calculation keeps a spatial slice and does not evolve it.
#
# ### Which factor multiplies momentum squared?
#
# Slide 9 starts from $\tfrac12\gamma^{ij}p_i p_j$ and ends with $+\tfrac12\Phi^{1/4}\hbar^2\nabla^2$. Two steps need care. Inverting the spatial metric gives $\gamma^{ij}=\Phi^{-4}\delta^{ij}$. Also, with $\nabla^2=\sum_i\partial_i^2$, the usual squared momentum is $-\hbar^2\nabla^2$. I use the positive semidefinite matrix $P^2$ below. I take the fourth root as a **model assumption** from [Dhaulakhandi and Behera, Eq. 5](https://arxiv.org/pdf/2112.15508#page=2).
#
# $$
# \begin{aligned}
# s(r,M)&=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\\
# K&=\frac{(p^d_x)^2}{2}+\frac{(p^d_y)^2}{2}+\frac{(p^d_z)^2}{2},\\
# H(r;M)&=H_5=s(r,M)K.
# \end{aligned}
# $$
#
# I use the two factors of $1/2$ in Eq. 5, my poster and the [dense reference calculation](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L164-L170). Section 5 checks the different normalization in my Pauli coefficients.
#
# ### Whose energy did I calculate?
#
# I read $K$ as a finite analogue of a free particle’s kinetic energy. In the notation $p^2/(2m)$ its coefficient corresponds to $m=1$ in model units. My code has no separate particle mass parameter. The source mass $M$ enters only through $s$, with $M\ge0$ and $r>0$. [Changing $M$ or $r$](https://tihulu.github.io/400-Project-METU/#model) rescales the same matrix. My result is its lowest eigenvalue $E_0(r;M)$. It gives neither the black hole’s total energy nor the energy of an emitted photon. [Dhaulakhandi and Behera](https://arxiv.org/abs/2112.15508) went on to estimate temperature and power. My 2022 calculation stopped at the energy curve. This eigenvalue alone gives no emission rate or Hawking spectrum.

# %%
# Step 03. Evaluate the model scale at the chosen mass and radius. This parameter is held fixed
# during each variational solve.
def scale(r, mass):
    r, mass = np.asarray(r, float), np.asarray(mass, float)
    if not (np.all(np.isfinite(r) & (r > 0)) and np.all(np.isfinite(mass) & (mass >= 0))):
        raise ValueError("Use finite r > 0 and M ≥ 0.")
    return 0.5 * (1 + mass/(2*r))**0.25

mass, r = 5.0, 1.0
rho = np.array([1.0, mass/2, mass**2/4])
areal = rho * (1 + mass/(2*rho))**2
assert_allclose(areal - 2*mass, (2*rho - mass)**2/(4*rho), atol=TOL, rtol=0)
assert_allclose(areal, [12.25, 10.0, 12.25], atol=TOL, rtol=0)
table(["ρ", "R", "R − 2M"],
      [(f"{u:.2f}", f"{v:.2f}", f"{v-2*mass:.2f}") for u, v in zip(rho, areal)])
print(f"M = {mass:g}   r = {r:g}   s(r,M) = {scale(r,mass):.9f}")

# %% [markdown]
# ## 3 · Position and momentum
#
# ### 3.1 · The sign of the Fourier transform
#
# I switch from oscillator number states to the position basis on [slide 12](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf). In [my Python script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L24-L39), the labels of a single four-point grid are $00,01,10,11$. I used the same numerical levels $d_j$ for position and momentum in this finite model.
#
# $$
# d_j=\sqrt{\frac{\pi}{2N}}\,(j-N/2),\quad N=4,\qquad
# D=\operatorname{diag}(d_0,d_1,d_2,d_3),\quad
# F_{kj}=\frac{1}{\sqrt N}\exp(2\pi i k j/N).
# $$
#
# The exponent in my code has a plus sign. For the state, $\psi_p=F\psi_x$ and $\psi_x=F^\dagger\psi_p$. For an observable, $A_p=FA_xF^\dagger$. Applying these rules to position and momentum gives
#
# | Basis | Position $Q$ | Momentum $P$ |
# |---|---|---|
# | Position | $Q_x=D$ | $P_x=F^\dagger D F$ |
# | Momentum | $Q_p=F D F^\dagger$ | $P_p=D$ |
#
# The subscript on $P_x$ identifies the basis. I check $F^\dagger F=I_4$, $P_x^\dagger=P_x$ and $F P_x F^\dagger=D$. On a finite grid $[Q,P]=iI$ cannot hold exactly, since a matrix commutator has zero trace.

# %%
# Step 04. Construct the discrete Fourier transform with unitary normalization. Keep the sign
# convention explicit when changing basis.
N = 4
j = np.arange(N)
grid = np.sqrt(np.pi/(2*N)) * (j - N/2)
D = np.diag(grid)
F = np.exp(2j*np.pi*np.outer(j, j)/N) / np.sqrt(N)
Fdag = F.conj().T
Qx, Px = D, Fdag @ D @ F
Qp, Pp = F @ D @ Fdag, D

assert_allclose(Fdag @ F, np.eye(N), atol=TOL, rtol=0)
assert_allclose(Px.conj().T, Px, atol=TOL, rtol=0)
assert_allclose(F @ Px @ Fdag, Pp, atol=TOL, rtol=0)
with np.printoptions(precision=3, suppress=True):
    print("D =", D, "F =", F, "P_x =", Px, sep="\n")

# %% [markdown]
# ### 3.2 · Two states, each written twice
#
# In the first row I put the particle at grid index $1$. Its position amplitudes form the unit vector $e_1$. Its momentum amplitudes are the second column of $F$, so all four probabilities equal $1/4$. For the second row I choose a definite momentum $d_3$, giving position amplitudes $F^\dagger e_3$.
#
# $$
# \Pr(x_j)=|(\psi_x)_j|^2,\qquad \Pr(p_k)=|(\psi_p)_k|^2,\qquad
# \langle A\rangle=\psi_x^\dagger A_x\psi_x=\psi_p^\dagger A_p\psi_p.
# $$
#
# I keep the phases when I transform the state. I square the magnitudes only to draw the bars. For a given state the two columns in the table must agree for each observable $Q$, $P$ and $P^2$.

# %%
# Step 05. Transform each state and each observable together. Equal expectations in both bases
# catch an accidental conjugation.
eye = np.eye(N)
examples = [("Sharp position", eye[:, 1]),
            ("Sharp momentum", Fdag @ eye[:, 3])]
fig, axes = plt.subplots(2, 2, figsize=(8.8, 4.3), layout="constrained")
rows = []
for i, (name, psi_x) in enumerate(examples):
    psi_p = F @ psi_x
    assert_allclose(Fdag @ psi_p, psi_x, atol=TOL, rtol=0)
    for label, Ax, Ap in [("Q", Qx, Qp), ("P", Px, Pp), ("P²", Px @ Px, Pp @ Pp)]:
        mx, mp = np.vdot(psi_x, Ax @ psi_x), np.vdot(psi_p, Ap @ psi_p)
        assert_allclose(mx, mp, atol=TOL, rtol=0)
        rows.append([name, label, f"{mx.real:.6f}", f"{mp.real:.6f}"])
    for ax, psi, label, color in zip(axes[i], [psi_x, psi_p], ["x", "p"], [teal, blue]):
        probabilities = np.abs(psi)**2
        assert_allclose(probabilities.sum(), 1, atol=TOL, rtol=0)
        ax.bar(j, probabilities, color=color, width=.6)
        ax.set(xticks=j, yticks=[0, .25, .5, 1], ylim=(0, 1.07), ylabel=f"Pr({label})")
        ax.set_xticklabels([f"{label}[{k}]" for k in j])
        ax.grid(axis="y")
    axes[i, 0].set_ylabel(name + "\nPr(x)")
axes[0, 0].set_title("Position basis")
axes[0, 1].set_title("Momentum basis")
plt.show()
table(["State", "A", "ψₓ† Aₓ ψₓ", "ψₚ† Aₚ ψₚ"], rows)

# %% [markdown]
# ### 3.3 · Checking phases in a two-qubit circuit
#
# A probability plot would miss the difference between $+i$ and $-i$. I flip $q_0$ to prepare $|01\rangle$ and apply [Qiskit’s QFT gate](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.QFTGate). For my sign convention I expect
#
# $$
# F|01\rangle=\tfrac12\left(|00\rangle+i|01\rangle-|10\rangle-i|11\rangle\right).
# $$
#
# I compare both the amplitudes and the full gate matrix with $F$. I use a separate basis rotation for the energy measurement in section 8.

# %%
# Step 06. Encode a sharp position state and inspect the complex amplitudes after a two-qubit
# QFT, including their phases.
qft = QFTGate(2)
demo = QuantumCircuit(2)
demo.x(0)
demo.append(qft, [0, 1])
out = Statevector(demo).data
assert_allclose(Operator(qft).data, F, atol=TOL, rtol=0)
assert_allclose(out, np.array([1, 1j, -1, -1j])/2, atol=TOL, rtol=0)
print("F |01⟩ =", np.round(out, 3))
display(demo.draw("mpl", scale=.82))

# %% [markdown]
# ## 4 · Why three terms fit on four qubits
#
# Squaring the momentum matrix gives one block. The two middle Fourier factors cancel because $FF^\dagger=I$.
#
# $$
# B=P_x^2=F^\dagger D^2F=\frac{\pi}{16}
# \begin{pmatrix}3&2&1&2\\2&3&2&1\\1&2&3&2\\2&1&2&3\end{pmatrix}.
# $$
#
# In [my code](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L52-L80) I put copies of $B$ on $(q_3,q_2)$, $(q_2,q_1)$ and $(q_1,q_0)$, in Qiskit’s printed order. These are the three terms I called `Px2_`, `Py2_` and `Pz2_`. Their half sum is `HmtrxP`.
#
# $$
# K=\frac{B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B}{2}.
# $$
#
# $$
# H(r;M)=\frac14\left(1+\frac{M}{2r}\right)^{1/4}
# \left(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B\right).
# $$
#
# The middle qubits each belong to two pairs. That overlap explains the $16\times16$ matrix. Three independent four-point axes would require $4^3=64$ states, hence six qubits. Here I preserve the original overlap and compare the matrices directly. I explore [other register sizes](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/variable-width.ipynb) separately.

# %%
# Step 07. Square the transformed momentum and place the block on overlapping pairs. Check grid
# dimensions before summing.
B = Px @ Px
assert_allclose(B, Fdag @ (D @ D) @ F, atol=TOL, rtol=0)
I2, I4 = np.eye(2), np.eye(4)
blocks = [np.kron(B, I4), np.kron(np.kron(I2, B), I2), np.kron(I4, B)]
K = sum(blocks)/2
H = scale(r, mass) * K
assert K.shape == (16, 16)
assert_allclose(H, H.conj().T, atol=TOL, rtol=0)
spectrum = np.linalg.eigvalsh(K)
k0 = spectrum[0]
print("16 B / π")
print(np.round(np.real_if_close(16*B/np.pi), 4))
print(f"E₀(K) = {k0:.12f}    E₀(H) = {np.linalg.eigvalsh(H)[0]:.12f}")
fig, axes = plt.subplots(1, 4, figsize=(9.6, 2.45), layout="constrained")
for ax, matrix, label in zip(axes, [b/2 for b in blocks] + [K],
                            ["(B ⊗ I₄)/2", "(I₂ ⊗ B ⊗ I₂)/2", "(I₄ ⊗ B)/2", "K"]):
    im = ax.imshow(matrix.real*32/np.pi, cmap="Blues", vmin=0, vmax=9)
    ax.set(title=label, xticks=[], yticks=[])
    ax.set_frame_on(False)
fig.colorbar(im, ax=axes, shrink=.75, label="× π/32")
plt.show()

# %% [markdown]
# ## 5 · From the matrix to Pauli coefficients
#
# ### 5.1 · Calculating the coefficient of $XXII$
#
# I used the position and momentum bases to represent states. I now need a basis for the **operators**. The four one-qubit Pauli matrices, including the identity, are
#
# $$
# I=\begin{pmatrix}1&0\\0&1\end{pmatrix},\quad
# X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
# Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
# Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
# $$
#
# I take a tensor product of $q$ of these matrices to form a Pauli string $S$. Writing $K=\sum_T c_T T$, multiplying on the left by $S^\dagger$ and taking the trace leaves just one coefficient because $\operatorname{Tr}(S^\dagger T)=2^q\delta_{ST}$.
#
# $$
# c_S=\frac{\operatorname{Tr}(S^\dagger K)}{2^q},\qquad
# c_{XXII}=\frac{\operatorname{Tr}[(X\otimes X\otimes I\otimes I)K]}{16}=\frac{\pi}{16}.
# $$
#
# This clarifies the notation on slide 13. I use tensor products to make $S$ and ordinary matrix multiplication inside the trace. The $1/16$ comes from trace orthogonality. I keep it separate from the factors of $1/2$ in the Hamiltonian.

# %%
# Step 08. Recover a Pauli coefficient by the trace inner product. Divide by the Hilbert-space
# dimension, not the qubit count.
sigma = {"I": I2, "X": np.array([[0, 1], [1, 0]]),
         "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}

def pauli_matrix(word):
    return reduce(np.kron, (sigma[symbol] for symbol in word))

# Pauli words are orthogonal with squared Hilbert–Schmidt norm 16 for four qubits.
def coefficient(A, word):
    S = pauli_matrix(word)
    return np.trace(S.conj().T @ A) / 2**len(word)

c_xx = coefficient(K, "XXII")
assert_allclose(c_xx, np.pi/16, atol=TOL, rtol=0)
print(f"Tr(XXII · K) = {16*c_xx.real:.9f}    c_XXII = {c_xx.real:.9f}")

# %% [markdown]
# ### 5.2 · Where the factor of two enters
#
# For four qubits there are $4^4=256$ strings. I calculate every trace, check the imaginary parts and keep $|c_S|>10^{-12}$. I reconstruct $K$ and compare it with `SparsePauliOp.from_operator`. The coefficients for my reference scan are $c_S(H)=s(r,M)c_S(K)$.
#
# $$
# K_{\rm rebuilt}=\sum_S c_S(K)\,S,\qquad
# \max_{ij}|(K_{\rm rebuilt}-K)_{ij}| < 10^{-12}.
# $$
#
# The last column comes from the eight numbers I typed into [`Hp` in 2022](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L80-L89). I compare them **before the loop**. The source paper’s [Eqs. 11–12](https://arxiv.org/pdf/2112.15508#page=3) omit the inner $1/2$ in Eq. 5. [With the same momentum matrix and qubit layout](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb), that change doubles all energy levels while leaving the eigenstates intact. I see the same factor in my script.
#
# Take $s=s(r,M)$ and $B_i=P_i^2$ for the three adjacent pairs.
#
# $$
# \begin{aligned}
# H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
# H_{11}&=s(B_x+B_y+B_z)=2sK.
# \end{aligned}
# $$
#
# **Equation 12.** I collected the twelve terms into eight distinct strings. Read from $q_3$ to $q_0$, $I$ leaves a bit alone and $X$ flips it. For instance, $\mathrm{XXII}=X\otimes X\otimes I\otimes I$.
#
# $$
# \begin{aligned}
# H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\
# &+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
# &+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\
# &+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big].
# \end{aligned}
# $$
#
# To reproduce the poster with this same Pauli sum, halve every coefficient, including that of the identity. For example, $c_{\mathrm{IIII}}(H_5)=9\pi s/32$.
#
# The comparison in the next cell takes out the common scale $s$.
#
# $$
# \texttt{HmtrxP}=K,\qquad \texttt{Hp}_{\rm initial}=2K,\qquad
# c_{XXII}(K)=\pi/16,\quad c_{XXII}(\texttt{Hp}_{\rm initial})=\pi/8.
# $$
#
# I check all eight values against $2c_S(K)$ and reconstruct the full matrix from those numbers. This also catches a reversed order of qubit labels.

# %%
# Step 09. Scan all four-letter strings and rebuild the matrix. Use the independent
# reconstruction to locate a factor-of-two error.
words = ["".join(w) for w in product("IXYZ", repeat=4)]
raw = {w: coefficient(K, w) for w in words}
assert max(abs(c.imag) for c in raw.values()) < TOL
terms = {w: float(c.real) for w, c in raw.items() if abs(c) > TOL}
assert len(terms) == 8 and all(set(w) <= {"I", "X"} for w in terms)
rebuilt = sum(c * pauli_matrix(w) for w, c in terms.items())
op = SparsePauliOp.from_operator(Operator(K), atol=TOL, rtol=0)
assert_allclose(rebuilt, K, atol=TOL, rtol=0)
assert_allclose(op.to_matrix(), K, atol=TOL, rtol=0)
assert_allclose(scale(r, mass) * rebuilt, H, atol=TOL, rtol=0)
hp_coeff = {
    "XIII": 0.19634954084936204, "IIIX": 0.3926990816987241,
    "IIXX": 0.3926990816987241,  "IXXI": 0.39269908169872414,
    "XXII": 0.39269908169872414, "IIXI": 0.5890486225480861,
    "IXII": 0.5890486225480861,  "IIII": 1.7671458676442584,
}
assert terms.keys() == hp_coeff.keys()
for w, c in terms.items():
    assert_allclose(hp_coeff[w], 2*c, atol=TOL, rtol=0)
hp_initial = sum(c * pauli_matrix(w) for w, c in hp_coeff.items())
assert_allclose(hp_initial, 2*K, atol=TOL, rtol=0)
table(["q₃ q₂ q₁ q₀", "32 c(K) / π", "c(K)", "c(H)", "c(Hp)"],
      [(w, round(32*c/np.pi), f"{c:.9f}", f"{scale(r,mass)*c:.9f}", f"{hp_coeff[w]:.9f}")
       for w, c in terms.items()])
print(f"max |ΔK| = {np.abs(rebuilt-K).max():.2e}")

# %% [markdown]
# ## 6 · The ground state hiding in the eight coefficients
#
# I can solve this instance exactly because every nonidentity factor is $X$. I label the four qubits $q_3 q_2 q_1 q_0$ from left to right, so $X_j$ acts on $q_j$. Collecting terms gives
#
# $$
# \frac{32K}{\pi}=9I_{16}+X_3+3X_2+3X_1+2X_0+2(X_3X_2+X_2X_1+X_1X_0).
# $$
#
# The eigenstates are $|\pm\rangle=(|0\rangle\pm|1\rangle)/\sqrt2$. I replace each $X_j$ by its eigenvalue $x_j=(-1)^{b_j}$. For example, $IXXI$ contributes $c_{IXXI}x_2x_1$. This gives one energy for each of the 16 strings.
#
# $$
# e(b)=\sum_S c_S \prod_{j:\,S_j=X}(-1)^{b_j},\qquad
# e(0101)=\tfrac{\pi}{32}(9+1-3+3-2-6)=\tfrac{\pi}{16}.
# $$
#
# The unique minimum belongs to $|g\rangle=|{+}{-}{+}{-}\rangle$. In the computational basis **every** $z$ has $|\langle z|g\rangle|^2=1/16$. In the $X$ basis only $0101$ occurs. Those are two measurement distributions for the same normalized state. The 16 labels are register indices, separate from the radius values in my scan.
#
# **Where does the nonzero energy come from?** I evaluate the three blocks from section 4 in $|g\rangle$, in the order `Px2_`, `Py2_`, `Pz2_`. The two outer pairs have signs $(+,-)$ and the middle pair has $(-,+)$. I check each contribution before applying the factor $1/2$.
#
# $$
# \left(\langle B_{32}\rangle_g,\langle B_{21}\rangle_g,\langle B_{10}\rangle_g\right)
# =(0,\pi/8,0),\qquad \langle K\rangle_g=\tfrac12(0+\pi/8+0)=\pi/16.
# $$
#
# The shared qubits prevent all three pairs from taking the zero-momentum state at once. In [the independent six-qubit calculation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.ipynb) all three can, and the minimum falls to zero. This energy floor depends on how I encoded the model.

# %%
# Step 10. Translate readout bits to X eigenvalues. Search the full truth table for the minimum
# of the commuting Pauli terms.
# All surviving X strings are compatible with one joint measurement.
def one_shot(bits):
    signs = [(-1)**int(bit) for bit in bits]
    return sum(c * np.prod([x for symbol, x in zip(w, signs) if symbol == "X"])
               for w, c in terms.items())

scores = {f"{i:04b}": one_shot(f"{i:04b}") for i in range(16)}
winner = min(scores, key=scores.get)
label = winner.translate(str.maketrans("01", "+-"))
ground = Statevector.from_label(label)
assert_allclose(sorted(scores.values()), spectrum, atol=TOL, rtol=0)
assert_allclose(ground.probabilities(), np.full(16, 1/16), atol=TOL, rtol=0)
assert winner == "0101" and spectrum[1] > k0 + TOL
assert_allclose(K @ ground.data, k0 * ground.data, atol=TOL, rtol=0)
block_means = np.array([np.vdot(ground.data, matrix @ ground.data) for matrix in blocks])
assert_allclose(block_means, [0, np.pi/8, 0], atol=TOL, rtol=0)
assert_allclose(block_means.sum()/2, k0, atol=TOL, rtol=0)
print("⟨B₃₂⟩, ⟨B₂₁⟩, ⟨B₁₀⟩ =", np.rint(8*block_means.real/np.pi).astype(int), "× π/8")
print("P(z) =", ground.probabilities())
print(f"{winner}   ↔   |{label}⟩    E₀(K) = π/16 = {k0:.12f}")

# %% [markdown]
# ## 7 · Can VQE recover that state?
#
# ### 7.1 · The circuit I chose
#
# I used $R_y$ rotations and controlled-Z gates in [my radial notebook](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb). The separate [Python script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L125-L159) also tried $R_x$ and $R_z$ rotations and changed the entangling gate in the refinement. I follow the notebook here.
#
# $$
# R_y(\theta)=\begin{pmatrix}\cos(\theta/2)&-\sin(\theta/2)\\
# \sin(\theta/2)&\cos(\theta/2)\end{pmatrix},
# \qquad CZ=\operatorname{diag}(1,1,1,-1).
# $$
#
# Four rotation layers have $4\times4=16$ angles. The three intervening CZ layers couple every pair, giving $3\binom42=18$ gates. This circuit can create entanglement, but $|g\rangle$ is a product state. I can prepare it by setting all angles to zero except the last four, ordered as $q_0,q_1,q_2,q_3$. The choice $(-1,1,-1,1)\pi/2$ should give $|\langle g|\psi\rangle|^2=1$. I use these angles only to check that the circuit can represent the solution.

# %%
# Step 11. Check that the ansatz can prepare the target without relying on the optimizer to find
# it first.
ansatz = n_local(4, "ry", "cz", entanglement="full", reps=3)
assert ansatz.num_parameters == 16 and ansatz.count_ops()["cz"] == 18
check_angles = np.zeros(16)
check_angles[-4:] = np.pi/2 * np.array([-1, 1, -1, 1])
check_state = Statevector(ansatz.assign_parameters(check_angles))
assert_allclose(abs(ground.inner(check_state))**2, 1, atol=TOL, rtol=0)
display(ansatz.draw("mpl", fold=-1, scale=.63))

# %% [markdown]
# ### 7.2 · What an optimizer step means
#
# In [VQE](https://arxiv.org/abs/1304.3061) I prepare a trial state $|\psi(\theta)\rangle=\sum_n a_n |E_n\rangle$ and evaluate its mean energy. With $\sum_n|a_n|^2=1$ this is a weighted average of eigenvalues.
#
# $$
# E(\theta)=\langle\psi(\theta)|K|\psi(\theta)\rangle
# =\sum_n |a_n|^2 E_n\ge E_0(K),\qquad
# \theta_* \approx \arg\min_{\theta}E(\theta).
# $$
#
# Here $E_n$ refers to $K$. Multiplying all energies by $s>0$ preserves the minimizer. The classical optimizer chooses new angles and the circuit prepares a new trial state. The evaluation count on my plot is an optimization index. I never apply $e^{-iHt/\hbar}$ to evolve a state in physical time.
#
# I draw the initial angles in $[-\pi,\pi]$ with a fixed seed. SLSQP uses local gradient information and can ask for multiple energy evaluations per iteration. I log the statevector expectations and recompute the energy and fidelity $|\langle g|\psi(\theta_*)\rangle|^2$ at the returned angles. I introduce sampling only in the next section.

# %%
# Step 12. Record the cost after each estimator call. Only scale the optimized kinetic energy
# after the parameter search.
initial = np.random.default_rng(SEED).uniform(-np.pi, np.pi, ansatz.num_parameters)
trace = []

def record(count, parameters, value, metadata):
    trace.append(float(value))

solver = VQE(StatevectorEstimator(), ansatz, SLSQP(maxiter=1000, ftol=1e-12),
             initial_point=initial.copy(), callback=record)
solution = solver.compute_minimum_eigenvalue(op)
trial = ansatz.assign_parameters(initial)
bound = ansatz.assign_parameters(solution.optimal_point)
fitted = Statevector(bound)
k_vqe = float(np.vdot(fitted.data, K @ fitted.data).real)
assert_allclose(k_vqe, solution.eigenvalue, atol=1e-11, rtol=0)
assert k_vqe >= k0 - TOL
print(f"Energy evaluations = {len(trace)}")
print(f"VQE(K) = {k_vqe:.12f}    ΔE = {k_vqe-k0:.3g}    "
      f"F = {abs(ground.inner(fitted))**2:.10f}")
print(f"VQE(H) = {scale(r,mass)*k_vqe:.12f}")

# %% [markdown]
# ## 8 · From a detector bit to an energy
#
# ### 8.1 · Measuring $X$
#
# The detector reads $Z$ in the computational basis. I put a Hadamard gate $W$ just before each measurement. Since $W^\dagger ZW=X$, the outcome now gives the sign of $X$.
#
# $$
# W=\tfrac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
# W|+\rangle=|0\rangle,\qquad W|-\rangle=|1\rangle .
# $$
#
# I measure the initial and optimized circuits with [StatevectorSampler](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.primitives.StatevectorSampler), drawing $L=4096$ independent samples per circuit from ideal probabilities. Qiskit prints $b_3 b_2 b_1 b_0$. An outcome of `0101` means $+,-,+,-$ in the $X$ basis. For this operator I can estimate all eight terms from **one measurement setting** because every factor is $I$ or $X$.

# %%
# Step 13. Rotate into the X basis before measurement. Retain the full joint bit string since
# several terms share the same shot.
SHOTS = 4096

def measure_x(circuit):
    qc = circuit.copy()
    qc.barrier()
    qc.h(range(qc.num_qubits))
    qc.measure_all()
    return qc

measured = measure_x(bound)
sampler = StatevectorSampler(seed=SEED)
sample_job = sampler.run([measure_x(trial), measured], shots=SHOTS)
start_counts, final_counts = [pub.data.meas.get_counts() for pub in sample_job.result()]
assert sum(start_counts.values()) == sum(final_counts.values()) == SHOTS
print("Most frequent initial outcomes",
      sorted(start_counts.items(), key=lambda p: -p[1])[:4])
print("Fitted circuit", final_counts)
display(measured.draw("mpl", fold=-1, scale=.54))

# %% [markdown]
# ### 8.2 · Energy and sampling error
#
# For each outcome $b$ I use the energy $e(b)$ from section 6. If I observe it $n_b$ times, the sample mean estimates $\langle K\rangle$ and its estimated standard error is
#
# $$
# L=\sum_b n_b,\qquad \bar e=\frac{\sum_b n_b e(b)}{L},\qquad
# \widehat{\mathrm{SE}}=\sqrt{\frac{\sum_b n_b[e(b)-\bar e]^2}{L(L-1)}} .
# $$
#
# I assign one energy to the whole string. This keeps the correlations between the eight terms measured in the same shot. I multiply both numbers by $s$ for $H$. A zero estimated error means that all recorded scores agree. This says nothing about systematic errors in a physical processor.

# %%
# Step 14. Compute a score for every observed bit string, then estimate the uncertainty of the
# mean from the score distribution.
def energy(counts):
    L = sum(counts.values())
    if L < 2:
        raise ValueError("Use at least two shots.")
    mean = sum(n*scores[b] for b, n in counts.items()) / L
    ss = sum(n*(scores[b]-mean)**2 for b, n in counts.items())
    return float(mean), float(np.sqrt(ss/(L*(L-1))))

rows = []
for label, qc, counts in [("Initial", trial, start_counts),
                          ("Fitted", bound, final_counts)]:
    ideal = Statevector(qc).expectation_value(op).real
    mean, se = energy(counts)
    rows.append([label, f"{ideal:.9f}", f"{mean:.9f}", f"{se:.6f}",
                 f"{scale(r,mass)*mean:.9f}", f"{scale(r,mass)*se:.6f}"])
table(["State", "Ideal K", "Sample K", "SE(K)",
       "Sample H", "SE(H)"], rows)
assert_allclose(energy({"0101": SHOTS}), [k0, 0], atol=TOL, rtol=0)

# %% [markdown]
# ### 8.3 · Which measurements changed?
#
# On the left I plot the smallest error among the first $m$ evaluations, $\Delta_m=\min_{i\le m} E_i-E_0(K)$. I use a floor of $10^{-14}$ on the logarithmic axis. On the right I plot the frequencies $n_b/L$. The initial state has several likely outcomes. For the optimized state I recorded $0101$ on every shot in this local run.

# %%
# Step 15. Compare the sampled distribution before and after the variational update. Watch for
# concentration on the expected outcome.
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.4), layout="constrained")
gaps = np.minimum.accumulate(trace) - k0
ax.semilogy(np.arange(1, len(gaps)+1), np.maximum(gaps, 1e-14), lw=2, color=teal)
ax.set(title="Best error so far",
       xlabel="Energy evaluations", ylabel="Δ")
positions = np.arange(len(scores))
for offset, counts, name, color in [(-.2, start_counts, "Initial", blue),
                                    (.2, final_counts, "Fitted", rust)]:
    bx.bar(positions+offset, [counts.get(b, 0)/SHOTS for b in scores], width=.4,
           label=name, color=color)
bx.set(title="X measurements", ylabel="Frequency", xticks=positions)
bx.set_xticklabels(list(scores), rotation=65, fontsize=8)
bx.legend()
for panel in (ax,bx):
    panel.grid(axis="y")
plt.show()

# %% [markdown]
# ## 9 · From a logical circuit to a processor
#
# A processor supports specific gates on specific pairs of qubits. I use Qiskit to compile my circuit to the target instruction set (ISA) and route interactions through the available connections. To see the effect on depth, I simulate a [five-site line](https://quantum.cloud.ibm.com/docs/en/api/qiskit/2.2/qiskit.providers.fake_provider.GenericBackendV2) locally. The measured register still has four bits.
#
# Let $p_j$ denote the site measured into classical bit $c_j$. Routing can change $p_j$ while preserving the meaning of $c_j$. For example, the outcome of an $X$ measurement on logical qubit $j$ is $(-1)^{c_j}$. I read the map $j\mapsto p_j$ directly from the final measurement instructions. A site may also be used for routing without being measured.

# %%
# Step 16. Transpile against a synthetic device. A layout changes physical wire labels, so
# record the classical readout mapping.
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import CouplingMap, generate_preset_pass_manager

# Track which physical qubit is read into each classical slot after routing.
def compile_for(target, logical):
    pm = generate_preset_pass_manager(
        backend=target, optimization_level=1, seed_transpiler=SEED
    )
    isa = pm.run(logical)
    readout = {isa.find_bit(i.clbits[0]).index: isa.find_bit(i.qubits[0]).index
               for i in isa.data if i.operation.name == "measure"}
    assert sorted(readout) == list(range(logical.num_qubits))
    assert len(set(readout.values())) == logical.num_qubits
    return isa, [readout[j] for j in range(logical.num_qubits)]

line = GenericBackendV2(num_qubits=5, coupling_map=CouplingMap.from_line(5),
                        seed=SEED, noise_info=False)
demo, wires = compile_for(line, measured)
print("Readout sites for c₀, c₁, c₂, c₃", wires)
print("Depth before and after compilation",
      measured.depth(), "→", demo.depth())
print(demo.count_ops())

# %% [markdown]
# ### How I check the order of the four bits
#
# I temporarily remove the final measurements from these **small local circuits**. Let $z$ denote a bit string over the five sites. Summing over the unmeasured site must recover each four-bit probability.
#
# $$
# P_{\mathrm{logical}}(c)=
#   \sum_{z:\, z_{p_j}=c_j\;\forall j} P_{\mathrm{ISA}}(z).
# $$
#
# **Why test two states?** The optimized circuit almost always returns $0101$. Swapping $c_0$ with $c_2$ or $c_1$ with $c_3$ leaves that string unchanged. I compile the initial trial circuit separately and use its asymmetric distribution as a second check. For a proposed list of readout sites $w$, let $P_w$ denote the marginal above and define
#
# $$
# \Delta(w)=\max_{c\in\{0,1\}^4}|P_w(c)-P_{\mathrm{trial}}(c)|.
# $$
#
# The correct order must match all 16 probabilities to $10^{-10}$. As a control, I try all $4!-1=23$ other orders. Every one should give a detectable discrepancy for this trial state.
#
# Finally, I sample the compiled **fitted** circuit with Qiskit's ideal local simulator. The sampler already returns bits in classical register order $c_3c_2c_1c_0$. Applying the physical permutation again can scramble the energy. The standard error scales as $\mathrm{SE}(H)=s(r,M)\,\mathrm{SE}(K)$.

# %%
# Step 17. Permute possible bit orders to identify the convention. The backend here samples a
# local simulator.
from itertools import permutations
from qiskit.primitives import BackendSamplerV2
from qiskit.providers.basic_provider import BasicSimulator
from qiskit.quantum_info import Statevector
from qiskit.transpiler.passes import RemoveFinalMeasurements

def ideal_probs(circuit, qargs=None):
    state = Statevector.from_instruction(RemoveFinalMeasurements()(circuit))
    return state.probabilities(qargs=qargs)

np.testing.assert_allclose(ideal_probs(demo, wires), ideal_probs(measured),
                           atol=1e-10, rtol=0)

# The asymmetric trial state helps identify the layout when the optimal bit string has repeated bits.
probe = measure_x(trial)
compiled_probe, probe_wires = compile_for(line, probe)
reference = ideal_probs(probe)
recovered = ideal_probs(compiled_probe, probe_wires)
np.testing.assert_allclose(recovered, reference, atol=1e-10, rtol=0)
wrong_gaps = [np.max(np.abs(ideal_probs(compiled_probe, list(order)) - reference))
              for order in permutations(probe_wires) if list(order) != probe_wires]
assert len(wrong_gaps) == 23 and min(wrong_gaps) > 1e-10
print(f"Correct order {probe_wires}    Δ = {np.max(abs(recovered-reference)):.2e}")
print(f"23 incorrect orders    min Δ = {min(wrong_gaps):.6f}")

# This sampler targets the local backend. The test stays independent of IBM credentials.
local_sampler = BackendSamplerV2(backend=BasicSimulator(), options={"seed_simulator": SEED})
local_counts = local_sampler.run([demo], shots=SHOTS).result()[0].data.meas.get_counts()
assert sum(local_counts.values()) == SHOTS
mean_k, se_k = energy(local_counts)
print("Local simulation", local_counts)
print(f"E₀(r) ≈ {scale(r, mass)*mean_k:.9f} ± {scale(r, mass)*se_k:.9f} (1 SE)")

# %% [markdown]
# ### Optional · Measure the fitted circuit on IBM Quantum
#
# For the optional run I keep the locally optimized angles $\theta_*$ fixed. One hardware job samples $N$ bit strings from the final circuit, giving $\widehat E(r)=s(r,M)\sum_c n_c\,k(c)/N$, where $n_c$ is the count of outcome $c$ and $k(c)$ its energy for $K$. A full hardware VQE loop would require repeated evaluations at different angles.
#
# **Default execution stays offline.** I ran the local simulation only. A live run consumes QPU time and may incur costs depending on your plan.
#
# 1. For hardware, create a separate Python 3.12 environment. From the repository root, install `python -m pip install -r notebooks/requirements-ibm.txt` alone. Launch `python -m jupyterlab walkthroughs/notebooks/bases-to-device.ipynb` in that environment and run the preceding cells.
# 2. In [IBM Quantum Platform](https://quantum.cloud.ibm.com/), check your instance, access and usage limits. Obtain your IBM Cloud API key and instance CRN using the [account guide](https://quantum.cloud.ibm.com/docs/en/guides/initialize-account). Enter them only at the hidden prompts in a trusted local session. Keep credentials out of notebook cells and outputs.
# 3. When you intend to submit, change `SEND_TO_QPU` to `True`, run the cell once and restore `False` before saving. Record the processor, readout sites and job ID privately. Running this cell again with `True` submits another job.
#
# The example uses Qiskit 2.2.3 and [IBM Runtime SamplerV2 0.47.0](https://quantum.cloud.ibm.com/docs/en/api/qiskit-ibm-runtime/0.47/sampler-v2). Always compile again for the selected processor.

# %%
# Step 18. Leave the submission flag off for every reproducible run. Hardware access is optional
# and carries separate resource costs.
SEND_TO_QPU = False
if SEND_TO_QPU:
    from getpass import getpass
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

    service = QiskitRuntimeService(
        channel="ibm_quantum_platform",
        token=getpass("IBM Cloud API key "),
        instance=getpass("IBM Quantum instance CRN "),
    )
    qpu = service.least_busy(operational=True, simulator=False,
                             min_num_qubits=measured.num_qubits)
    isa, readout = compile_for(qpu, measured)
    print(qpu.name, "Readout sites", readout)
    job = SamplerV2(mode=qpu).run([isa], shots=SHOTS)
    print("Job ID", job.job_id())
else:
    print("Offline. No hardware job submitted.")

# %% [markdown]
# ### Read the result without sending another job
#
# After submission, run the next cell in the same session while `SEND_TO_QPU` is still `True`. It waits for the existing job. The counts must sum to the requested shots, $\sum_c n_c=N$. A small sampling error does not exclude systematic effects from gate or readout errors. Compare the estimate with the local value at the same $r$ and $M$.

# %%
# Step 19. Only use an actual job object if a separate hardware run exists. The default output
# records that no job ran.
if SEND_TO_QPU:
    qpu_counts = job.result()[0].data.meas.get_counts()
    assert sum(qpu_counts.values()) == SHOTS
    qpu_k, qpu_se = energy(qpu_counts)
    print(qpu_counts)
    print(f"QPU   E₀(r) ≈ {scale(r, mass)*qpu_k:.9f} ± {scale(r, mass)*qpu_se:.9f} (1 SE)")
else:
    print("Only the local experiment has run.")

# %% [markdown]
# ## 10 · What the radius scan measured
#
# ### 10.1 · Changing $M$ and $r$
#
# If $K|u\rangle=k|u\rangle$, then $H(r;M)|u\rangle=s(r,M)k|u\rangle$. Since $s>0$ the energy ordering is unchanged. I can reuse the same angles and counts throughout the scan. For this four-qubit encoding I get
#
# $$
# E_0(r;M)=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4},
# \qquad E_0(2r;2M)=E_0(r;M).
# $$
#
# Only the ratio $M/r$ enters. For fixed $M>0$ the energy decreases smoothly towards $\pi/32$ as $r$ grows. I see no special point at $r=1$ in this expression.
#
# To try another pair, edit `test_mass` and `test_radius`. I compare diagonalization, the formula and the counts, then double both inputs. For all 39 radii of my $M=5$ scan I also test $H(r;M)|g\rangle=E_0(r;M)|g\rangle$ against independent diagonalizations.

# %%
# Step 20. Test mass and radius scaling without reusing an already scaled operator from a
# previous point.
test_mass, test_radius = 8.0, 1.0
rows = []
for M, radius in [(mass, r), (test_mass, test_radius), (2*test_mass, 2*test_radius)]:
    s = scale(radius, M)
    exact = np.linalg.eigvalsh(s*K)[0]
    analytic = np.pi/32 * (1 + M/(2*radius))**.25
    assert_allclose(exact, analytic, atol=TOL, rtol=1e-12)
    sampled = s * energy(final_counts)[0]
    rows.append([M, radius, M/radius, *(f"{v:.9f}" for v in (exact, analytic, sampled))])
table(["M", "r", "M/r", "Matrix", "Formula", "Counts"], rows)
radii = np.arange(1, 40)/10
factors = scale(radii, mass)
scan = factors[:, None, None] * K
direct = np.linalg.eigvalsh(scan)[:, 0]
assert_allclose(scan @ ground.data, direct[:, None]*ground.data, atol=TOL, rtol=0)
assert np.all(np.diff(direct) < 0)
assert_allclose(direct, factors*np.pi/16, atol=TOL, rtol=0)
print(f"{len(direct)} radii    max |ΔE| = {np.max(abs(direct-factors*np.pi/16)):.2e}")

# %% [markdown]
# ### 10.2 · Why did my two scans disagree at $r=1$?
#
# On slide 15 I drew attention to deviations at $r<1$. To check where they came from, I go back to [my radial notebook](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb) and [the loop in my script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L115-L121). I started from `Hp`, which already equals $2K$. Then I wrote `Hp = Hmtrxcm`. Each pass multiplied the previous operator by the next factor $s_i=s(r_i,M)$. In the reference calculation I rebuilt the matrix at each radius.
#
# $$
# H_i=s_iK,\qquad H_i^{\rm double}=2s_iK,\qquad H_i^{\rm loop}=2K\prod_{j=1}^i s_j .
# $$
#
# Starting at $0.1$ gives nine extra factors by the time I reach $1$. Starting at $1$ gives none. I reconstruct the **exact minima** for both histories below, using the matrix built from my original coefficients. I read about $0.045$ and $0.269$ from my saved SLSQP statevector plots. The Aer points in the poster also include optimization and sampling errors.

# %%
# Step 21. Run the old update in both orders. At a fixed radius the correct Hamiltonian cannot
# depend on the traversal direction.
def loop_minima(sequence):
    hp = hp_initial.copy()
    values = []
    for factor in sequence:
        hp = factor * hp
        values.append(np.linalg.eigvalsh(hp)[0])
    assert_allclose(values, 2*k0*np.cumprod(sequence), atol=TOL, rtol=0)
    return np.array(values)

cumulative = loop_minima(factors)
short = loop_minima(factors[9:])
table(["Start", "r", "Poster", "Double only", "Loop"],
      [(start, 1.0, f"{direct[9]:.6f}", f"{2*direct[9]:.6f}", f"{v:.6f}")
       for start, v in [(0.1, cumulative[9]), (1.0, short[0])]])
fig, ax = plt.subplots(figsize=(8.6, 3.6), layout="constrained")
ax.plot(radii, direct, color=teal, lw=2.4, label="Poster")
ax.plot(radii, 2*direct, color=blue, ls="--", label="Double only")
ax.plot(radii, cumulative, color=rust, label="Loop from 0.1")
ax.plot(radii[9:], short, color=ink, ls=":", lw=2.3, label="Loop from 1")
ax.scatter([1, 1, 1], [direct[9], cumulative[9], short[0]], color=[teal, rust, ink], zorder=5)
ax.axvline(1, color=ink, ls="--", alpha=.35)
ax.set(title="Same radius, different operators", xlabel="r", ylabel="E₀")
ax.legend(fontsize=9)
ax.grid(axis="y")
plt.show()

# %% [markdown]
# ## Back to my 2022 question
#
# At $M=5$ and $r=1$ I find $0.134282$ for the matrix on the poster. Changing only the Pauli coefficients doubles that to $0.268563$. Keeping the earlier factors from the scan starting at $0.1$ gives $0.044639$. The variational bound compares states **for one Hamiltonian**. My old comparison mixed different operators.
#
# The red curve can get very close to zero while the ground state still has norm one. In this model I can even write that state down, $|{+}{-}{+}{-}\rangle$, at every radius. The blue curve shows exact eigenvalues. The red points are variational estimates for the operator used at each step. It never gives me a wavefunction amplitude at the horizon. Neither a low energy nor a zero amplitude at one point would establish a loss of information. In 2022 I did not simulate the evolution of a field across the horizon or calculate a Hawking flux.
#
# I used four qubits for this example. The fact that I can solve it by assigning 16 sets of signs makes it a useful check on VQE. I have no evidence of a quantum speedup from this case.
#
# In the separate [Hawking radiation notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I supply the temperature $T_H=1/(8\pi M)$ and use VQE to prepare a truncated thermal state. I measure the mean occupation of a scalar field mode and include its transmission probability to estimate the flux at infinity.
#
# I follow up on the [radius scan](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.ipynb) and compare [optimizers and the Lanczos method](https://github.com/Tihulu/400-Project-METU/blob/main/further/README.md) separately. My [earlier fit](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/VQE.ipynb), [variable-width calculations](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/variable-width.ipynb), [2022 oscillator notebook](https://github.com/Tihulu/400-Project-METU/blob/main/workingcopyofharmonicosc.ipynb) and [reference values](https://github.com/Tihulu/400-Project-METU/blob/main/reproduction/reference/radius.csv) are available alongside the [project and license](https://github.com/Tihulu/400-Project-METU/blob/main/README.md#license).
