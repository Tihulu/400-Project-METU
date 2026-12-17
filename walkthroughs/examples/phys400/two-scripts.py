# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../../README.md) · [Notebook](two-scripts.ipynb) · [Python source](two-scripts.py) · [Environment](../../requirements.txt)
#
#
# *Annotated teaching edition · 17 December 2026 · AGPL-3.0-only. This edition adds code comments, local checks and a script equivalent to the notebook.*
#
# ### What did the two PHYS 400 scripts measure?
#
# **Çağıl Benibol · University of Cologne · Revisiting the 2022 undergraduate project**
#
# **What I measure here.** The oscillator checks the trace normalization of a four-qubit matrix. The particle example checks the factor of two between Eqs. 5 and 11 and the repeated multipliers in the old loop. It fits $K$ once, scales the energy at each radius and checks a repeated input against the same dense matrix.
#
# $$
# c_W=\mathrm{Tr}(WH)/16,\qquad H_5^{(d)}=H_{12}/2=sK
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# I used a harmonic oscillator to check my code before trying a finite model of a test particle near a black hole. In `hawkingrad.py` I supplied the source mass $M$ and radius $r$ and estimated the lowest kinetic energy of a static, Schwarzschild-inspired Hamiltonian. I stopped at that energy curve in 2022. The Hawking spectrum in section 5 is a separate calculation I added later.
#
# Before running either optimizer, I ask a simpler question. **What matrix would the circuit see if every gate and every measurement were perfect?**
#
# | 2022 file | First thing to check | Run today |
# |---|---|---|
# | [runhamiltonian.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/runhamiltonian.py) | Why does the lowest eigenvalue come out as 8 for an oscillator? | [Oscillator example](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/runhamiltonian.py) |
# | [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py) | Does the answer depend on which radius came first? | [Radius example](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) |
#
# **A warning about the 2022 files.** The oscillator Pauli sum was 16 times the intended Hamiltonian. For the particle, my Pauli sum was twice the dense reference, and I carried the previous radius factor into the next iteration. The code below corrects both calculations and reconstructs the old operators alongside them. The 2022 files remain intact.
#
# ### Running this notebook
#
# Keep the repository together. From its root, in a Python 3.12 environment, run `python -m pip install -r walkthroughs/requirements.txt` and then `python -m jupyterlab walkthroughs/examples/phys400/two-scripts.ipynb`. Choose **Restart Kernel and Run All Cells**. The cells work offline once the packages are installed. They use Qiskit statevectors and simulated samples, with no IBM account or device job.
#
# The original files depend on the older Qiskit `opflow` API and run optimizations when imported. I read them as data. For the licence, source hashes and Qiskit acknowledgements, see [the source record](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/NOTICE.md).

# %% [markdown]
# ## 1 · Read the two sums as written
#
# The old notation `c * X ^ I ^ I ^ I` means $c(X\otimes I\otimes I\otimes I)$. The rightmost letter acts on qubit 0. I check the SHA-256 hashes against the recorded revision, then extract the active assignments to `H2_op` and `Hp` from Python's syntax tree. Quoted examples stay out of the calculation.
#
# In modern Qiskit the same operator is stored as a list of pairs $(S,c_S)$, one label and one coefficient per term. The first step is to rebuild
#
# $$
# H_{\rm old}=\sum_S c_S^{\rm old} S
# $$
#
# using exactly the numbers I wrote down in 2022. I keep even the zero coefficients at this stage.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "examples/phys400").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "examples/phys400"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01 · Recover the two four-qubit sums as data. The original scripts never run.
from pathlib import Path
import sys
import hashlib
import numpy as np
import matplotlib.pyplot as plt
import qiskit, scipy
from qiskit.quantum_info import SparsePauliOp, Statevector, Pauli

# The historical and current scripts share filenames. Import the examples
# by their full package path so the original files stay untouched.
here = Path.cwd().resolve()
root = next(
    (p for p in (here, *here.parents) if (p / "examples/phys400/originals.py").is_file()), None
)
if root is None:
    raise FileNotFoundError("Open two-scripts.ipynb inside a checkout of 400-Project-METU.")
sys.path.insert(0, str(root))
from examples.phys400 import originals, runhamiltonian as osc, hawkingrad as rad

print(
    "Python",
    sys.version.split()[0],
    "  Qiskit",
    qiskit.__version__,
    "  NumPy",
    np.__version__,
    "  SciPy",
    scipy.__version__,
)
print("Recorded revision", originals.REVISION)
# Parse the top-level Pauli words after verifying the archived bytes and newline convention.
old = {}
for name in originals.SHA256:
    body = originals.source(name)  # Verifies this file before reading any coefficients.
    words = originals.pauli_terms(name)
    old[name] = SparsePauliOp.from_list(words)
    print(f"{name:20s} {len(body)} bytes, {len(words):2d} terms, SHA-256 verified")
    print(hashlib.sha256(body).hexdigest())

# %% [markdown]
# ## 2 · Start with a known energy
#
# In [the oscillator calculation](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/harmonicoscilatordeneme.py), I used $\hbar=m=\omega=1$. A four-qubit register labels $n=0,\ldots,15$. Truncate the ladder at 15, with $a|0\rangle=0$ and $a^\dagger|15\rangle=0$.
#
# $$
# a|n\rangle=\sqrt n\,|n-1\rangle,\qquad
# Q=\frac{a+a^\dagger}{\sqrt2},\qquad
# P=\frac{a-a^\dagger}{i\sqrt2},\qquad
# H_{\rm osc}=\frac{P^2+Q^2}{2}.
# $$
#
# The first level should be $1/2$. Look at the last entry too. The missing transition to level 16 gives $15/2$ at the upper edge when the ladder is truncated **before** squaring.

# %%
# Step 02 · Use a truncated oscillator to establish how the operator normalization affects its
# lowest energy.
# Truncation kills the raising transition from |15>. Multiply the truncated
# operators before comparing the highest level with the infinite oscillator.
lower = np.diag(np.sqrt(np.arange(1, 16)), k=1)
position = (lower + lower.T) / np.sqrt(2)
momentum = (lower - lower.T) / (1j * np.sqrt(2))
H = ((position @ position + momentum @ momentum) / 2).real
# Compare the explicit ladder construction with the reference implementation and the analytic
# diagonal.
np.testing.assert_allclose(H, osc.oscillator(), atol=1e-14)
print("Diagonal in number order", np.round(H.diagonal(), 2))
print("Lowest eigenvalue", round(np.linalg.eigvalsh(H)[0], 8))
np.testing.assert_allclose(H, np.diag([k + 0.5 for k in range(15)] + [7.5]), atol=1e-12)

# %% [markdown]
# ### Where the factor of 16 comes from
#
# For Pauli words $S,T$ on four qubits, $\operatorname{Tr}(S^\dagger T)=16\delta_{ST}$. Therefore
#
# $$
# H=\sum_S c_S S,\qquad c_S=\frac{\operatorname{Tr}(S^\dagger H)}{16}.
# $$
#
# **What went wrong.** I put the raw traces in `H2_op`. Every coefficient missed the same divisor. For example, the identity coefficient was 120. It becomes $120/16=7.5$. The name `H2_op` survived from the tutorial. The matrix here describes the oscillator. Checking **every entry** catches mistakes that comparing the two minima alone could miss.

# %%
# Step 03 · Audit the trace coefficient for a 16-state system.
old_osc = old["runhamiltonian.py"].to_matrix()
op = osc.pauli_operator()
np.testing.assert_allclose(op.to_matrix(), H, atol=1e-12)
# The legacy table contains raw traces. This test checks all entries of the resulting operator,
# including the anomalous upper level.
np.testing.assert_allclose(old_osc, 16 * H, atol=1e-12)
np.testing.assert_allclose(osc.pauli_operator(legacy=True).to_matrix(), old_osc, atol=1e-12)
print(f"{len(op)} nonzero Pauli terms after dropping roundoff")
print("             trace    coefficient")
for word in ("IIII", "ZIII", "ZZZZ"):
    trace = np.trace(Pauli(word).to_matrix() @ H).real
    print(f"{word:6s} {trace:11.4f} {trace / 16:13.4f}")
print(f"Minimum in the Python file {np.linalg.eigvalsh(old_osc)[0]:.6f}")
print(f"Minimum after normalization {np.linalg.eigvalsh(H)[0]:.6f}")

# %% [markdown]
# ### Run the variational calculation
#
# In the old file, `slsqp = SPSA(maxiter=100)` selects **SPSA**. The second assignment to `qi` selects Aer. Here I use a circuit of $R_y$ rotations and CZ gates with a local statevector. At each step SPSA chooses a random sign vector $\Delta$ and estimates all gradient components from two energies.
#
# $$
# E(\theta)=\langle\psi(\theta)|H|\psi(\theta)\rangle.
# $$
#
# $$
# \widehat g=\frac{E(\theta+c\Delta)-E(\theta-c\Delta)}{2c}\Delta,
# \qquad\theta\leftarrow\theta-\alpha\widehat g.
# $$
#
# All nonzero terms contain only $I$ and $Z$, so one batch of computational-basis samples estimates all terms together. A bit string with integer value $j$ contributes $H_{jj}$. `shots=0` uses exact probabilities. `shots=4096` samples each evaluation. The runs use the same starting angles and perturbations, then follow different paths. The gain schedule and starting distribution are new choices in [fit](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/runhamiltonian.py).

# %%
# Step 04 · Follow two-sided SPSA from the same starting angles with exact and sampled energies.
from qiskit.circuit.library import n_local
from qiskit import QuantumCircuit


# The oscillator Hamiltonian has no off-diagonal entries. One measured bit
# string selects an entry of its diagonal in the computational basis.
def pauli_operator():
    return op


def ansatz() -> QuantumCircuit:
    """Rebuild the original TwoLocal circuit with its final RY layer."""
    return n_local(4, "ry", "cz", entanglement="full", reps=3)


def fit(steps: int = 100, shots: int = 0, seed: int = 50) -> dict:
    """Minimize the normalized energy with two-sided SPSA.

    The starting distribution and fixed gain schedules below are choices for
    this example. They do not reconstruct an old optimizer trajectory.
    Each energy evaluation uses its own batch of shots, or the exact mean
    when shots=0. History includes the initial point and each updated point.
    A fresh final readout is kept separate from that training history.
    """
    if steps < 1 or shots < 0:
        raise ValueError("steps must be positive and shots must be nonnegative")
    # Separate random streams let us vary shots while keeping the same
    # starting angles and the same sequence of SPSA perturbations.
    rng, sampler = (np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2))
    circuit = ansatz()
    # Integer index i is the computational basis state |q3 q2 q1 q0⟩.
    energies = pauli_operator().to_matrix().diagonal().real

    def probabilities(theta):
        bound = circuit.assign_parameters(theta)
        return Statevector.from_instruction(bound).probabilities()

    def measure(probs):
        if shots:
            # Each sampled string labels one diagonal entry. Weight that
            # energy by its observed frequency, then sum over strings.
            counts = sampler.multinomial(shots, probs)
            return float(counts @ energies / shots), counts
        return float(probs @ energies), None

    def cost(theta):
        return measure(probabilities(theta))[0]

    # Training starts from Gaussian angles. Reuse the perturbation stream across the two
    # fits.
    angles = rng.normal(0, 0.5, circuit.num_parameters)
    history = [cost(angles)]
    for k in range(1, steps + 1):
        gain = 0.18 / (k + 10) ** 0.602
        c = 0.1 / k**0.101
        delta = rng.choice([-1, 1], size=angles.size)
        # Two energy evaluations estimate the slope along one random
        # direction. Multiplying by its signs updates all angles together.
        slope = (cost(angles + c * delta) - cost(angles - c * delta)) / (2 * c)
        angles -= gain * slope * delta
        history.append(cost(angles))  # Diagnostics only. SPSA uses the pair above.

    probs = probabilities(angles)
    readout, counts = measure(probs)
    return {
        "angles": angles,
        "energy": float(probs @ energies),
        "readout": readout,
        "history": np.asarray(history),
        "counts": (
            {} if counts is None else {f"{i:04b}": int(n) for i, n in enumerate(counts) if n}
        ),
    }


seed, shots = 50, 4096
# Zero shots requests the exact expectation at every training step.
ideal = fit(steps=100, shots=0, seed=seed)
sampled = fit(steps=100, shots=shots, seed=seed)
print("Gate counts", dict(ansatz().count_ops()))
print("               start      final state mean    fresh readout")
for label, result in [("ideal", ideal), ("sampled", sampled)]:
    # Check the prepared terminal state independently of the stochastic trajectory.
    state = Statevector.from_instruction(ansatz().assign_parameters(result["angles"]))
    np.testing.assert_allclose(state.expectation_value(op).real, result["energy"], atol=1e-12)
    print(
        f"{label:8s} {result['history'][0]:12.6f} {result['energy']:17.6f} {result['readout']:16.6f}"
    )
# Recompute the final readout from the saved bit-string counts.
counts = sampled["counts"]
assert sum(counts.values()) == shots
readout = sum(n * H[int(b, 2), int(b, 2)] for b, n in counts.items()) / shots
np.testing.assert_allclose(readout, sampled["readout"])
print(f"Ground-state outcomes in a fresh batch   {counts.get('0000', 0)}/{shots}")
# Compare with the maintained implementation under the same seed.
np.testing.assert_allclose(
    sampled["history"], osc.fit(steps=100, shots=shots, seed=seed)["history"], atol=1e-11
)

# %% [markdown]
# The excess $\langle H\rangle-E_0$ measures how far a state sits above the minimum. The sampled history adds finite-shot fluctuations. The orange dots are estimates collected during training. The final readout above uses a fresh batch.

# %%
# Step 05 · Plot the entire training history to reveal fluctuations that a final estimate
# conceals.
teal, amber, ink = "#00796E", "#BC5722", "#182D49"
fig, ax = plt.subplots(figsize=(8, 3.2), layout="constrained")
# Only the ideal curve uses a deterministic expectation at each iteration.
ax.plot(ideal["history"], color=teal, lw=2, label="Exact mean during training")
ax.plot(sampled["history"], "o", ms=3, color=amber, alpha=0.8, label="Sampled training")
ax.axhline(0.5, color=ink, linestyle="--", label="Oscillator ground energy")
ax.set(xlabel="SPSA update", ylabel="Energy in oscillator units", xlim=(0, 100))
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# ## 3 · Reconstruct the matrix in `hawkingrad.py`
#
# Now the four labels $j=0,1,2,3$ represent points on a finite grid. I used the positive Fourier phase in the original code. Applying $F$ changes the amplitudes to the momentum representation. Conjugating $Q$ gives the momentum operator in position coordinates.
#
# $$
# Q_{jj}=\sqrt{\pi/8}\,(j-2),\qquad F_{jk}=\tfrac12 e^{2\pi i jk/4},\qquad
# P=F^\dagger QF,\qquad B=P^2.
# $$
#
# A grid point needs two bits. The three copies of $B$ act on $(q_3,q_2)$, $(q_2,q_1)$ and $(q_1,q_0)$. These pairs share bits. Three independent four-point axes would need six qubits.
#
# $$
# K=\tfrac12(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B).
# $$
#
# ### Which matrix did I give the circuit?
#
# To read [Eq. 5](https://arxiv.org/pdf/2112.15508#page=2) and [Eqs. 11–12](https://arxiv.org/pdf/2112.15508#page=3) on the same grid, let $B_x,B_y,B_z$ be the three embedded copies of $P^2$ above. The source mass is $M$, $r$ is my scan parameter, and $G=1$. Both formulas use the factor
#
# $$
# s=\frac12\left(1+\frac{M}{2r}\right)^{1/4}.
# $$
#
# $$
# \begin{aligned}
# H_5&=s\left(\frac{B_x}{2}+\frac{B_y}{2}+\frac{B_z}{2}\right)=sK,\\[4pt]
# H_{11}&=s(B_x+B_y+B_z)=2sK.
# \end{aligned}
# $$
#
# To see where the Pauli coefficients come from, first apply the trace formula to the two-qubit block. Its dimension is four, so the divisor is four.
#
# $$
# B=\sum_{S\in\{I,X,Y,Z\}^{\otimes 2}}\frac{\operatorname{Tr}(S^\dagger B)}4 S
#  =\frac{\pi}{16}\left(3\,\mathrm{II}+\mathrm{XI}+2\,\mathrm{IX}+2\,\mathrm{XX}\right).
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
# **The factor of two enters before the Pauli expansion.** Each denominator of 2 inside the parentheses in $H_5$ is missing in $H_{11}$. That gives $H_{12}=H_{11}=2H_5$ for the same grid and radius. The eigenvalues double and the eigenvectors stay the same.
#
# In the 2022 script, `HmtrxP` is $K$. Before the first multiplication, `Hp` is $H_{12}/s=2K$. Multiplying it by $s$ once gives $H_{12}$.
#
# For a consistent comparison I use `HmtrxP` as the reference, compute its Pauli coefficients and apply the radial factor once. A change of basis alone preserves the spectrum.

# %%
# Step 06 · Build the momentum matrix by unitary conjugation. Verify the three overlapping
# embeddings.
j = np.arange(4)
Q = np.sqrt(np.pi / 8) * np.diag(j - 2)
F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
P = F.conj().T @ Q @ F
np.testing.assert_allclose(F.conj().T @ F, np.eye(4), atol=1e-14)
np.testing.assert_allclose(P, P.conj().T, atol=1e-14)
print("Grid", np.round(Q.diagonal(), 4))
print("P² in position coordinates")
print(np.round(np.real_if_close(P @ P), 4))
# Check the two-qubit block before embedding it three times.
block = SparsePauliOp.from_list([("II", 3), ("XI", 1), ("IX", 2), ("XX", 2)])
np.testing.assert_allclose(P @ P, np.pi / 16 * block.to_matrix(), atol=1e-12)
# The factors acting on different pairs share qubit positions. Preserve their order in each
# tensor product.
B = P @ P
Bx = np.kron(B, np.eye(4))
By = np.kron(np.kron(np.eye(2), B), np.eye(2))
Bz = np.kron(np.eye(4), B)
K = (Bx + By + Bz) / 2
np.testing.assert_allclose(K, rad.kinetic(), atol=1e-14)
k_op = rad.pauli(K)
# A factor-of-two error in every coefficient doubles the lowest energy even for a perfect state.
original_hp = old["hawkingrad.py"]
np.testing.assert_allclose(k_op.to_matrix(), K, atol=1e-12)
np.testing.assert_allclose(original_hp.to_matrix(), 2 * K, atol=1e-12)
print("word          K          old Hp")
for word, value in k_op.to_list():
    raw = dict(original_hp.to_list())[word]
    print(f"{word}    {value.real:10.7f}   {raw.real:10.7f}")

# %% [markdown]
# ### What does the minimum mean?
#
# In the $X$ basis, $B$ has diagonal entries $(\pi/2,0,\pi/8,\pi/8)$ in bit order `00, 01, 10, 11`, with `0` meaning $+1$ and `1` meaning $-1$. Three overlapping pairs cannot all read `01`. This forces a total cost of at least $\pi/8$. The string `0101` attains that bound with pairs `01, 10, 01`. Including the $1/2$ gives $E_0(K)=\pi/16$.
#
# I can check this by enumerating the 16 outcomes, then try VQE on the same operator. Every term contains only $I$ and $X$. Applying a Hadamard on every qubit before readout turns an $X$ measurement into a computational-basis measurement. For any measured word $b$, a Pauli term contributes $c_S(-1)^{\sum_{j:S_j=X}b_j}$.
#
# As a control, I prepare the minimum directly. The Hadamard gate $H_{\rm Had}$ takes $|0\rangle$ to $|+\rangle$ and $|1\rangle$ to $|-\rangle$. Flipping qubits 0 and 2, then applying four Hadamards, gives
#
# $$
# H_{\rm Had}^{\otimes4}|0101\rangle=|{+}{-}{+}{-}\rangle.
# $$
#
# This is a product state. The minimum in this model can be reached without entangling gates.

# %%
# Step 07 · Rotate every qubit into the X basis to diagonalize the eight commuting Pauli terms.
had = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
h2 = np.kron(had, had)
h4 = np.kron(h2, h2)
np.testing.assert_allclose(h2 @ P @ P @ h2, np.diag([4, 0, 1, 1]) * np.pi / 8, atol=1e-12)
energies_x = (h4 @ K @ h4).diagonal().real
k0 = np.linalg.eigvalsh(K)[0]
np.testing.assert_allclose(energies_x.min(), np.pi / 16)
print(f"Lowest X outcome {energies_x.argmin():04b}   exact E₀(K) = {k0:.12f}")

from qiskit import QuantumCircuit

control = QuantumCircuit(4)
# The X-basis minimizing outcome is 0101 in q3,q2,q1,q0 order. Prepare it as a control before the
# variational test.
control.x([0, 2])
control.h(range(4))
control_counts, control_k = rad.sample_x(control, shots=shots, seed=seed)
assert control_counts == {"0101": shots}
np.testing.assert_allclose(control_k, k0)
print("Direct preparation", control_counts, f"  sampled K = {control_k:.12f}")

# %% [markdown]
# ### Can VQE find that state on its own?
#
# The 2022 script used $R_x,R_y,R_z$ rotations, first with CZ on Aer and then with CX in a second statevector optimization. Those circuits can prepare different states with the same angles. Here SLSQP optimizes one $R_y$/CZ circuit from random angles. The number above is my independent check.
#
# $$
# E_{\rm trial}=\langle\psi(\theta)|K|\psi(\theta)\rangle\geq\frac{\pi}{16}.
# $$
#
# For the sampled estimate, I count the occurrences $n_b$ of each outcome $b$ and weight them by the corresponding energy $E_b$ in the $X$ basis.
#
# $$
# \widehat E = \frac{\sum_b n_b E_b}{\sum_b n_b}.
# $$

# %%
# Step 08 · Fit the unscaled kinetic Hamiltonian once and check it with an independent readout.
# Sample exactly the state optimized by SLSQP.
from scipy.optimize import minimize

trial_circuit = ansatz()
theta = np.random.default_rng(seed).uniform(-np.pi, np.pi, trial_circuit.num_parameters)


def kinetic_mean(x):
    psi = Statevector.from_instruction(trial_circuit.assign_parameters(x))
    return float(psi.expectation_value(k_op).real)


# A positive scalar changes the energies while leaving the minimizing angles available for every
# radius.
fit_K = minimize(kinetic_mean, theta, method="SLSQP", options={"maxiter": 1000, "ftol": 1e-12})
assert fit_K.success, fit_K.message
trial = rad.fit_vqe(seed=seed)
np.testing.assert_allclose(fit_K.fun, trial.energy, atol=1e-10, rtol=0)
# Check the observed energy by averaging the diagonal costs in the rotated basis.
x_counts, measured_k = rad.sample_x(trial.circuit, shots=shots, seed=seed)
print(f"SLSQP converged {trial.success}   calls {trial.calls}   VQE = {trial.energy:.12f}")
print("X counts", x_counts, f"  sampled K = {measured_k:.12f}")
np.testing.assert_allclose(
    measured_k, sum(n * energies_x[int(b, 2)] for b, n in x_counts.items()) / shots
)
assert trial.energy >= k0 - 1e-12

# %% [markdown]
# ## 4 · Visit the same radius twice
#
# The radius $r>0$ is an input to a family of matrices. I hold $M=5$ fixed in the first scan. The dense reference in the old file uses
#
# $$
# s(M,r)=\tfrac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad H(M,r)=s(M,r)K.
# $$
#
# I keep the fourth root to reproduce the 2022 reference. Inverting the spatial metric in Eq. 4 gives a factor $\Phi^{-4}$ for $\Phi=1+M/(2r)$. It does not explain $\Phi^{1/4}$. The [Hamiltonian check](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb) separates the choice of particle dynamics from this normalization test.
#
# $$
# \gamma_{ij}=\Phi^4\delta_{ij},\qquad \gamma^{ij}=\Phi^{-4}\delta^{ij},\quad \gamma^{ik}\gamma_{kj}=\delta^i{}_j.
# $$
#
# **The radius loop.** I updated `Hp` inside the old loop. This kept the factor from every previous point. For a fixed input $K$, the intended update and the historical one are
#
# $$
# H_i=s_iK,\qquad
# H_i^{\rm old}=s_iH_{i-1}^{\rm old},\quad H_0^{\rm old}=2K.
# $$
#
# A positive scalar rescales all energies and leaves the eigenstates unchanged. One fit for $K$ therefore suffices. Compare three ways to calculate a minimum at the same $r_i$.
#
# | Column | Matrix | Question |
# |---|---|---|
# | `exact` | $s_i K$ | What did the dense reference calculate? |
# | `doubled` | $2s_i K$ | What if I use the old Pauli table just once? |
# | `legacy_min` | $2K\prod_{j=1}^i s_j$ | What happens when [the old loop](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py#L111-L117) assigns `Hp = Hmtrxcm` at each step? |
#
# The values in `legacy_min` reconstruct the loop analytically, independent of how well the old optimizer performed. None of these three columns contains retrieved device measurements.

# %%
# Step 09 · Visit the same point twice, then reverse the full radius scan to detect a
# history-dependent matrix.
mass = 5.0
# An immediate check. The first and last radii are identical.
visits = rad.sweep([1, 0.1, 1], trial.energy, mass=mass)
print("Repeat r = 1")
for visit in visits:
    print(
        f"r = {visit['r']:3.1f}   VQE = {visit['vqe']:.9f}   old loop = {visit['legacy_min']:.9f}"
    )
assert visits[0]["vqe"] == visits[-1]["vqe"]

# Now use all 39 radii from the 2022 script, in both directions.
rows = rad.sweep(rad.RADII, trial.energy, mass=mass)
backwards = rad.sweep(rad.RADII[::-1], trial.energy, mass=mass)[::-1]


def column(data, key):
    return np.array([row[key] for row in data])


np.testing.assert_allclose(column(rows, "exact"), column(backwards, "exact"))
np.testing.assert_allclose(column(rows, "vqe"), column(backwards, "vqe"))
# Reconstruct the old matrix one multiplication at a time and verify
# every predicted legacy minimum independently by diagonalization.
# The following loop intentionally reproduces the old accumulation as a diagnostic only.
running = original_hp.to_matrix()
for row in rows:
    r = row["r"]
    running = rad.scale(r, mass) * running
    np.testing.assert_allclose(np.linalg.eigvalsh(running)[0], row["legacy_min"], atol=1e-13)
    np.testing.assert_allclose(np.linalg.eigvalsh(rad.hamiltonian(r, mass))[0], row["exact"])
print("     r       exact        VQE      doubled       old ↑         old ↓")
for i in [0, 2, 4, 9, 19, 38]:
    row = rows[i]
    print(
        f"{row['r']:6.1f} {row['exact']:11.7f} {row['vqe']:11.7f} {row['doubled']:11.7f}"
        f" {row['legacy_min']:12.5g} {backwards[i]['legacy_min']:13.5g}"
    )

# %% [markdown]
# In the full scan at $r=1$ the dense model gives about $0.13428$. The accumulated product gives $0.04464$ from the left and about $1.08\times10^{-7}$ from the right. Reversing the scan changes the product even with perfect arithmetic. The right panel uses a logarithmic scale so both directions remain visible.

# %%
# Step 10 · Separate the missing factor of two from the accumulated scaling error.
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
r = column(rows, "r")
a, b = axes
a.plot(r, column(rows, "doubled"), "--", color=amber, label="Old coefficients, once")
a.plot(r, column(rows, "exact"), color=ink, lw=2, label="Dense minimum")
a.plot(
    r[::2], column(rows, "vqe")[::2], "o", ms=5, mfc="none", color=teal, label="VQE, rescaled"
)
# A logarithmic scale exposes order dependence across many orders of magnitude.
b.semilogy(r, column(rows, "exact"), color=ink, label="Fresh matrix")
b.semilogy(r, column(rows, "legacy_min"), color=teal, label="Start at 0.1")
b.semilogy(r, column(backwards, "legacy_min"), color=amber, label="Start at 3.9")
for ax, title in zip(axes, ["Scale each matrix once", "Reuse the preceding matrix"]):
    ax.set(title=title, xlabel="Radius parameter r", ylabel="Energy in model units")
    ax.axvline(1, color=ink, alpha=0.25, ls=":")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
plt.show()

# %% [markdown]
# ## 5 · Why did I call it `hawkingrad.py`?
#
# The name came from [the paper I was reading](https://arxiv.org/abs/2112.15508). Section V uses fitted energy curves and a relation between mass and temperature. My script ends with a plot of **the lowest kinetic energy of the encoded test particle**. To see the distinction, double both $M$ and $r$. In natural units,
#
# $$
# H(2M,2r)=H(M,r),\qquad T_H(M)=\frac{1}{8\pi M},\qquad T_H(2M)=\tfrac12 T_H(M).
# $$
#
# Even the entire matrix cannot distinguish these two temperatures without an additional input. At fixed mass the Hawking temperature at infinity stays constant through the scan. Changing the parameter $r$ does not evolve a particle through a horizon or test loss of information.
#
# For a known fixed radius I can recover the *input* mass from the four-qubit energy. The last step supplies an independent temperature law.
#
# $$
# E_5=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4},\qquad M=2r[(32E_5/\pi)^4-1].
# $$

# %%
# Step 11 · Test whether the supplied mass and radius are separately identifiable from this one
# energy.
np.testing.assert_allclose(rad.hamiltonian(5, 5), rad.hamiltonian(10, 10))
print("    M     r      model E₀      supplied T_H")
# Keeping M/r fixed preserves the input Hamiltonian, whereas the supplied Hawking temperature
# changes with M.
for M, radius in [(5, 5), (10, 10), (5, 1)]:
    energy = np.linalg.eigvalsh(rad.hamiltonian(radius, mass=M))[0]
    # Inverting E recovers M only if we still know the radius.
    recovered = 2 * radius * ((32 * energy / np.pi) ** 4 - 1)
    np.testing.assert_allclose(recovered, M, atol=1e-12)
    print(f"{M:5} {radius:5} {energy:13.8f} {1/(8*np.pi*M):17.8f}")

# %% [markdown]
# ### A different observable, for comparison
#
# How many quanta reach infinity per unit time and frequency? For one massless scalar field I can use a separate semiclassical calculation. Supply [Hawking's thermal factor](https://doi.org/10.1007/BF02345020) and weight each angular mode by its transmission probability $\Gamma_\ell$. With $w=M\omega$, the first three partial waves give
#
# $$
# \frac{d^2N}{dt\,d\omega}\simeq\frac{1}{2\pi}\sum_{\ell=0}^2
# \frac{(2\ell+1)\Gamma_\ell(w)}{\exp(8\pi w)-1},\qquad
# M\frac{d^2E}{dt\,d\omega}=w\,\frac{d^2N}{dt\,d\omega}.
# $$
#
# This cell uses the [stored scattering probabilities](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.csv) and [spectrum code](https://github.com/Tihulu/400-Project-METU/blob/main/further/hawking.py). No VQE result enters. The peaks are grid points in a limited band. See [Harris & Kanti, Eqs. 2.5–2.8](https://arxiv.org/pdf/hep-ph/0309054#page=6) for the flux convention.
#
# For the four-dimensional scalar case, $A_\ell$ is a flux-normalized transmission amplitude. Its squared magnitude gives the transmission probability. The angular degeneracy $2\ell+1$ enters the partial cross section $\sigma_\ell$. The occupation $n_\omega$ sets the thermal weight.
#
# $$
# \begin{aligned}
# \Gamma_\ell&=|A_\ell|^2,\qquad \sigma_\ell=\frac{\pi(2\ell+1)}{\omega^2}\Gamma_\ell,\\
# T_H&=\frac1{8\pi M},\qquad n_\omega=\frac{1}{e^{\omega/T_H}-1},\\
# \frac{d^2N}{dt\,d\omega}&=\frac{\omega^2 n_\omega}{2\pi^2}\sum_{\ell=0}^\infty\sigma_\ell .
# \end{aligned}
# $$
#
# For the numerical sum I keep only $\ell=0,1,2$ as above.

# %%
# Step 12 · Construct a separate scalar radiation spectrum from the archived classical
# transmissions.
from further import hawking

flux = hawking.spectrum()
w = column(flux, "w")
transmission = hawking.read_transmissions(hawking.INPUT)
# Insert the semiclassical Bose factor. The integer 2ℓ+1 counts the degenerate azimuthal modes.
occupation = 1 / np.expm1(8 * np.pi * w)
number_flux = [
    n * sum((2 * ell + 1) * transmission[omega, ell] for ell in (0, 1, 2)) / (2 * np.pi)
    for n, omega in zip(occupation, w)
]
# Check both partial-wave summation and the extra energy weight in the power spectrum.
np.testing.assert_allclose(number_flux, column(flux, "number"), rtol=1e-12)
np.testing.assert_allclose(column(flux, "power"), w * column(flux, "number"))
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.1), layout="constrained")
for ax, key, label, colour in zip(
    axes,
    ("number", "power"),
    (r"$d^2N/(dt\,d\omega)$", r"$M\,d^2E/(dt\,d\omega)$"),
    (teal, amber),
):
    y = column(flux, key)
    peak = y.argmax()
    print(f"{key:7} peak on the grid at Mω = {w[peak]:.2f}")
    ax.plot(w, y, ".-", lw=1.6, color=colour)
    ax.plot(w[peak], y[peak], "o", color=ink)
    ax.set(xlabel=r"$M\omega$", ylabel=label)
    ax.ticklabel_format(axis="y", style="scientific", scilimits=(0, 0))
    ax.spines[["top", "right"]].set_visible(False)
plt.show()

# %% [markdown]
# ### Continue to the quantum calculation of a thermal mode
#
# In the [Hawking VQE notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb), I keep the variational workflow and change the Hamiltonian and observable. The Hawking temperature is an input. Two registers encode $D$ occupation levels with probability ratio $q=e^{-8\pi w}$ between adjacent levels. Measuring just one register gives the mean
#
# $$
# \bar n_D=\frac{\sum_{n=0}^{D-1}nq^n}{\sum_{n=0}^{D-1}q^n}
# =\frac{q}{1-q}-\frac{Dq^D}{1-q^D}.
# $$
#
# The second term tells us how much occupation we lose at the cutoff. The six-qubit example uses $D=8$ and compares its result with the semiclassical curve above.
#
# ## Try a change
#
# - In section 2, reduce `shots` to 256 and compare the last training estimate with the fresh readout. A sampled average can change even when the circuit stays fixed.
# - In section 4, change `mass` to 10. Run that section again. The plot moves, but the optimum state for $K$ still works. The numbers in the text describe the original choice of 5.
# - For a reproducible table, run `python examples/phys400/hawkingrad.py --mass 5 --out results/radial.csv` from the repository root. See [the command guide](https://github.com/Tihulu/400-Project-METU/tree/main/examples/phys400) to export the historical sources with both licences.
#
# [Project poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [Archived runs and the spike below 1](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.ipynb) · [Interactive spectrum](https://tihulu.github.io/400-Project-METU/#hawking) · [Licence and attribution](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/NOTICE.md)
