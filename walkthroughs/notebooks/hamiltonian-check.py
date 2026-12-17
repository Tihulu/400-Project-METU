# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](hamiltonian-check.ipynb) · [Python source](hamiltonian-check.py) · [Environment](../requirements.txt)
#
#
# ## Which Hamiltonian did I give the circuit?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# A check of the 2022 experiment.
#
# **What I measure here.** I compare matrices before optimization. Writing Eq. 11 as Pauli strings in Eq. 12 preserves its spectrum. The factor of two appears between 5 and 11. At $M=0$, a falling energy reveals a carried multiplier. The shell at the end uses a different, position-dependent operator.
#
# $$
# H_5^{(d)}=sK,\qquad H_{11}=H_{12}=2sK
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# I wanted to know how the lowest kinetic energy of a **test particle** would change with a radius parameter in a model inspired by the Schwarzschild geometry. I fixed the source mass $M$, changed $r$ by hand and used VQE to estimate a minimum at each point. I never evolved a particle across the horizon. The [Hawking spectrum](https://github.com/Tihulu/400-Project-METU/blob/main/further/hawking.py) is a later calculation with its own inputs.
#
# Here I take the optimizer out of the experiment. I can check the printed equations with a pencil, the original coefficients with NumPy and the loop by setting $M=0$. Then I return to the action and ask which energy the action defines.
#
# > **Warning about the 2022 scan.** In [the original script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) my Pauli coefficients represented twice the reference kinetic matrix. Each step of the loop inherited the scale factors from all earlier radii. In [the corrected code](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) I start from the same matrix at every radius and multiply it once by that radius’s scale factor. [Compare both results](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb).
#
# **Run all cells** from a checkout with [the notebook environment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md). Nothing here submits a job or executes a 2022 script. The numbers below are fresh calculations in model units. [Paper, v1](https://arxiv.org/abs/2112.15508v1) · [Poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [2022 Python](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) · [Interactive control](https://tihulu.github.io/400-Project-METU/#check)
#
# [**Five separate VQE targets**](radial-targets.ipynb) · [Compare them online](https://tihulu.github.io/400-Project-METU/#check)
#
# With $\psi_i=1+M/(2r_i)$, $s_i=\psi_i^{1/4}/2$ and $A_i=\prod_{j=1}^i s_j$, my original loop gave $2A_iK$. I now build $s_iK$ each time. The linked experiment also fits $2s_iK$, $A_iK$ and the spatial kinetic term $K/\psi_i^4$ at $m=1$. Each target has its own exact reference and independent sampled fit.

# %% [markdown]
# ## 1 · Does the Fourier transform change the normalization?
#
# I call the position matrix $D$ and the momentum matrix $P$. For an even number $N$ of points, use $j,k=0,\ldots,N-1$. [Equation 6](https://arxiv.org/pdf/2112.15508#page=2) places the coordinates on the diagonal of $D$. [Equations 7–8](https://arxiv.org/pdf/2112.15508#page=3) give the Fourier map that takes me between the two bases.
#
# $$
# \begin{aligned}
# (6)\quad D_{jk}&=\delta_{jk}\sqrt{\frac{\pi}{2N}}\left(j-\frac N2\right),\\
# (7)\quad P&=F^{-1}DF=F^\dagger DF,\\
# (8)\quad F_{jk}&=\frac{1}{\sqrt N}\exp(2\pi i jk/N).
# \end{aligned}
# $$
#
# For the four points in my code, $N=4$.
#
# $$
# (9)\quad D=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1).
# $$
#
# I enter the published momentum matrix independently as `P10`. I have factored a 2 out of its entries. A sign error shows up when I compare the matrices. A wrong overall scale also changes the trace of the square.
#
# $$
# (10)\quad P=\frac{\sqrt\pi}{4\sqrt2}
# \begin{pmatrix}
# -1 & -1-i & -1 & -1+i\\
# -1+i & -1 & -1-i & -1\\
# -1 & -1+i & -1 & -1-i\\
# -1-i & -1 & -1+i & -1
# \end{pmatrix} .
# $$
#
# $$
# P^2=F^\dagger D^2F,\qquad
# \operatorname{Tr}(P^2)=\operatorname{Tr}(D^2)=\tfrac{\pi}{8}(4+1+0+1)=3\pi/4.
# $$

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

# Step 01. Compare the Fourier matrix with its conjugate transpose. A unitary basis change
# preserves the spectrum and the trace.
from pathlib import Path
from itertools import product
from functools import reduce
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import eigh_tridiagonal

def check(a, b, tol=1e-13):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)

j = np.arange(4)
D = np.diag((j-2) * np.sqrt(np.pi/8))
F = np.exp(2j*np.pi*np.outer(j, j)/4)/2
P = F.conj().T @ D @ F
P10 = np.sqrt(np.pi)/(8*np.sqrt(2)) * np.array([
    [-2, -2-2j, -2, -2+2j],
    [-2+2j, -2, -2-2j, -2],
    [-2, -2+2j, -2, -2-2j],
    [-2-2j, -2, -2+2j, -2]])
B = P @ P
check(F.conj().T @ F, np.eye(4))
check(P, P10)
check(B, F.conj().T @ (D @ D) @ F)
check(np.trace(B), np.trace(D @ D))
print(f"max |P − P₁₀| = {np.max(abs(P - P10)):.2e}")
print("16 B / π")
print(np.rint(16 * B.real / np.pi).astype(int))

# %% [markdown]
# ## 2 · Track both halves
#
# Write $\psi=1+M/(2r)$, $s=\psi^{1/4}/2$ with $G=1$. The outer half belongs to $s$. There is another half **inside** [Eq. (5)](https://arxiv.org/pdf/2112.15508#page=2). For the four-qubit embedding in [Eqs. (11) and (12)](https://arxiv.org/pdf/2112.15508#page=3), $I=I_2$. The pairs overlap. Independent axes would require $4^3=64$ amplitudes.
#
# I call the squared momentum on each pair $B_i=P_i^2$ and their sum $\Sigma$.
#
# $$
# \Sigma=B\otimes I\otimes I+I\otimes B\otimes I+I\otimes I\otimes B,\quad K=\Sigma/2.
# $$
#
# $$
# \begin{aligned}
# H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
# H_{11}&=s(B_x+B_y+B_z)=s\Sigma=2sK.
# \end{aligned}
# $$
#
# Read off $B=\frac{\pi}{16}(3II+XI+2IX+2XX)$ from the matrix above. Below I transcribe all **twelve** terms of Eq. (12) in three lines, before collecting identical words. Use the tensor order $q_3q_2q_1q_0$ throughout. A trace check alone can rule out a change of basis as the cause of the factor.
#
# Let $A_i=16 B_i/\pi$. Each line acts on one of the three pairs, in the same order as in the code.
#
# $$
# \begin{aligned}
# A_x&=2\,\mathrm{XXII}+\mathrm{XIII}+2\,\mathrm{IXII}+3\,\mathrm{IIII},\\
# A_y&=2\,\mathrm{IXXI}+\mathrm{IXII}+2\,\mathrm{IIXI}+3\,\mathrm{IIII},\\
# A_z&=2\,\mathrm{IIXX}+\mathrm{IIXI}+2\,\mathrm{IIIX}+3\,\mathrm{IIII},\\
# H_{12}&=\frac{s\pi}{16}(A_x+A_y+A_z).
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

# %%
# Step 02. Assemble the kinetic matrix and the printed Pauli expression independently. Keep the
# external normalization outside both.
I = np.eye(2)
ops = {"I": I, "X": np.array([[0,1],[1,0]]),
       "Y": np.array([[0,-1j],[1j,0]]), "Z": np.diag([1,-1])}

def tensor(*factors):
    return reduce(np.kron, factors)

def word(label):
    return tensor(*(ops[c] for c in label))

sigma = tensor(B,I,I) + tensor(I,B,I) + tensor(I,I,B)
K = sigma / 2
eq12 = [
    ("XXII",2), ("XIII",1), ("IXII",2), ("IIII",3),
    ("IXXI",2), ("IXII",1), ("IIXI",2), ("IIII",3),
    ("IIXX",2), ("IIXI",1), ("IIIX",2), ("IIII",3)]
bracket12 = sum(n*word(w) for w,n in eq12)*np.pi/16
check(16*B/np.pi, 3*word("II")+word("XI")+2*word("IX")+2*word("XX"))
check(bracket12, sigma)
check(bracket12, 2*K)
print(f"Tr(K)/16      = {np.trace(K).real/16:.10f}   = 9π/32")
print(f"Tr(H₁₂/s)/16  = {np.trace(bracket12)/16:.10f}   = 9π/16")

# %% [markdown]
# ## 3 · Compare the active assignment in my 2022 script
#
# I use a [reader](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/originals.py) that checks the original file hash and extracts the coefficients in [the active `Hp` assignment](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L82-L89) without importing the old code. The list near the end of the file is in a quoted string. It never sets `Hp`.
#
# Project $K$ on all $4^4=256$ words using $c_W=\operatorname{Tr}(W^\dagger K)/16$. Compare the surviving terms **before** multiplying by $s$. The tolerance applies to the absolute matrix entry error.
#
# In the 2022 script, `HmtrxP` is $K$. Before the first multiplication, `Hp` is $H_{12}/s=2K$. Multiplying it by $s$ once gives $H_{12}$.
#
# $$
# \frac{\operatorname{Tr} K}{16}=\frac{9\pi}{32},\qquad \frac{\operatorname{Tr}(H_{12}/s)}{16}=\frac{9\pi}{16}.
# $$

# %%
# Step 03. Read the archived coefficients as data, then project the reconstructed kinetic matrix
# onto every Pauli word.
here = Path.cwd().resolve()
root = next(p for p in (here, *here.parents) if (p / "examples/phys400/originals.py").exists())
sys.path.insert(0, str(root))
from examples.phys400 import originals
literal = originals.pauli_terms("hawkingrad.py")
Hp = sum(c*word(w) for w,c in literal)
raw = dict(literal)
coeff = {}
for letters in product("IXYZ", repeat=4):
    w = "".join(letters)
    c = np.trace(word(w).conj().T @ K)/16
    if abs(c) > 1e-13:
        coeff[w] = c.real
check(Hp, bracket12)
check(Hp, 2*K)
assert len(coeff) == 8 and coeff.keys() == raw.keys()
print("Pauli        K             Hp         Hp/K")
for w,c in coeff.items():
    check(raw[w], 2*c)
    print(f"{w}    {c:11.9f}    {raw[w].real:11.9f}    {raw[w].real/c:4.1f}")
print(f"max |Hp − 2K| = {np.max(abs(Hp - 2*K)):.2e}")

# %% [markdown]
# ### What does a factor of two change?
#
# All 16 eigenvalues double. A positive overall factor leaves the minimizing states and the exact variational optimum in parameter space unchanged. Absolute energy gaps double too. A practical optimizer can still respond differently to a change in objective scale.
#
# For $M=0$, $s=1/2$. In units with particle mass $\mu=1$, the conventional flat kinetic operator is $K$. Eq. (11) reduces to $K$ while Eq. (5) reduces to $K/2$. One could choose a different energy unit or particle mass. A consistent comparison would then convert **both** sides. I found no such conversion in the discretization. I keep (5) as my poster reference so that its blue curve remains reproducible.
#
# $$
# M=0\ \Longrightarrow\ s=\tfrac12,\qquad H_5=\tfrac12 K,\qquad H_{11}=H_{12}=K.
# $$

# %%
# Step 04. Compare eigenvectors by the squared modulus of the overlap, which removes an
# arbitrary global phase.
def scale(M, r):
    return 0.5 * (1 + M/(2*np.asarray(r)))**0.25

k0 = np.linalg.eigvalsh(K)[0]
check(k0, np.pi/16)
check(scale(0, 1)*bracket12, K)
check(scale(0, 1)*K, K/2)
s = scale(5, 1)
e5, u5 = np.linalg.eigh(s*K)
e12, u12 = np.linalg.eigh(s*bracket12)
check(e12, 2*e5)
check(abs(np.vdot(u5[:,0], u12[:,0]))**2, 1)
print(f"E₅ = {e5[0]:.10f}    E₁₁ = E₁₂ = {e12[0]:.10f}")
print(f"max |E₁₂ − 2 E₅| = {max(abs(e12 - 2*e5)):.2e}")
print(f"|⟨ground₅|ground₁₂⟩|² = {abs(np.vdot(u5[:,0], u12[:,0]))**2:.10f}")

# %% [markdown]
# ### A check against the published plot
#
# At the right edge of [Fig. 4(b)](https://arxiv.org/pdf/2112.15508#page=6), the red reference lies near 0.10 and the blue estimates near 0.20. The paper's colors are reversed relative to my poster. Taking the horizontal label literally, $x=r/(GM)$, gives $E_5(x)=\pi(1+1/(2x))^{1/4}/32$. At $x=10$ the two normalizations give the values below. A visual match is a clue. The authors' implementation and intent cannot be reconstructed from a plot.
#
# $$
# E_{11}(x)=E_{12}(x)=2E_5(x)=\frac{\pi}{16}\left(1+\frac{1}{2x}\right)^{1/4}.
# $$

# %%
# Step 05. Evaluate both conventions at the same dimensionless parameter to separate a plotting
# choice from an operator change.
x = 10
print(f"x = {x}    E₅ = {k0*scale(1,x):.6f}    E₁₂ = {2*k0*scale(1,x):.6f}")

# %% [markdown]
# ## 4 · Switch off the source
#
# In [my original loop](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L115-L121) the line `Hp = Hmtrxcm` feeds the last matrix into the next point. I start each reconstruction with the literal `Hp`. Denote the minimum of $K$ by $k_0=\pi/16$.
#
# $$
# E_i^{\rm fresh}=s_i k_0,\qquad
# E_i^{\rm once}=2s_i k_0,\qquad
# E_i^{\rm loop}=2k_0\prod_{j=1}^i s_j .
# $$
#
# Set $M=0$. An independent scan must give the same answer at every radius in **either** normalization. The old loop instead gives $2^{1-i}k_0$. This test also works by repeating the same input. It isolates the programming error from the normalization issue, the geometry and the optimizer.

# %%
# Step 06. Set the mass to zero. A residual radius trend in this control signals that the old
# loop has internal memory.
# The accumulated branch is included only to expose the historical loop error.
def scan(M, radii):
    s = scale(M, radii)
    previous = Hp.copy()
    history = []
    for factor in s:
        previous = factor * previous
        history.append(np.linalg.eigvalsh(previous)[0])
    check(history, 2*k0*np.cumprod(s))
    return np.column_stack((s*k0, 2*s*k0, history))

radii = np.arange(1,40)/10
flat = scan(0, radii)
check(flat[:, 0], np.pi/32)
check(flat[:, 1], np.pi/16)
check(flat[:, 2], k0*0.5**np.arange(39))
print("M = 0       r           E₅           E₁₂          loop")
for r, (a,b,c) in zip(radii[:5], flat[:5]):
    print(f"         {r:4.1f}   {a:12.9f}   {b:12.9f}   {c:12.9f}")

# %% [markdown]
# Now restore $M=5$ and reverse the scan. Reading the rows in the same order, $E_i^{\rm fresh}$ and $E_i^{\rm once}$ must agree with their reversed counterparts. The product depends on the points already visited. These are exact lower bounds for the given operators. The [saved red markers](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.ipynb) also include optimization and sampling effects.

# %%
# Step 07. Reorder the reversed results and compare repeated radii. Independent pointwise
# energies must agree in both orders.
forward = scan(5, radii)
reverse = scan(5, radii[::-1])[::-1]
check(forward[:,:2], reverse[:,:2])
i = list(radii).index(1)
check(forward[i], [0.1342817231, 0.2685634462, 0.04463914968], 5e-11)
print(f"M = 5, r = 1    E₅ {forward[i,0]:.10f}    E₁₂ {forward[i,1]:.10f}")
print(f"0.1 → 1    {forward[i,2]:.10f}     3.9 → 1    {reverse[i,2]:.10g}")
print(f"1 → 1      {scan(5, [1])[0,2]:.10f}")

# %% [markdown]
# A constant factor of two can never move the upper curve below the lower one. Only the history-dependent calculation crosses the fresh reference in this comparison. The first panel shows the first six steps at zero mass. The second keeps the poster's mass and uses a logarithmic energy scale.

# %%
# Step 08. Plot the normalization change and the accumulation error on the same input grid to
# see which changes the shape.
labels = ['Eq. 5', 'Eq. 12, once', 'Loop from 0.1', 'Loop from 3.9', 'Radius parameter', 'Energy', 'Step']
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), layout='constrained')
a, b = axes
for col, color, ls in [(0,'#1D3860','-'),(1,'#037F77','--'),(2,'#B94D17','-')]:
    a.plot(np.arange(1,7), flat[:6,col], marker='o', lw=2, ls=ls, color=color, label=labels[col])
    b.semilogy(radii, forward[:,col], lw=2, ls=ls, color=color, label=labels[col])
b.semilogy(radii, reverse[:,2], lw=2, ls=':', color='#75489A', label=labels[3])
a.set(title="M = 0", xlabel=labels[6], ylabel=labels[5], ylim=(-0.005,0.22))
b.set(title="M = 5", xlabel=labels[4], ylabel=labels[5])
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5,-0.23), ncol=2, fontsize=9)
plt.show()

# %% [markdown]
# ## 5 · Which power of the conformal factor?
#
# For the [static Schwarzschild exterior](https://arxiv.org/pdf/gr-qc/9608050#page=4), use $G=c=1$ and the isotropic radius $\rho>M/2$. Distinguish the areal radius $R=\rho\psi^2$ from $\rho$. The Cartesian change of angles in the preprint's Eq. (2) also needs this radial substitution to obtain Eq. (3).
#
# $$
# (x,y,z)=\rho\,(\sin\theta\cos\varphi,\sin\theta\sin\varphi,\cos\theta),\qquad R=\rho\psi^2.
# $$
#
# $$
# ds^2=-\alpha^2dt^2+\psi^4\delta_{ij}dx^idx^j,\quad
# \psi=1+\frac{M}{2\rho},\quad \alpha=\frac{1-M/(2\rho)}{\psi}.
# $$
#
# Inverting the spatial matrix means solving $\gamma^{ik}\gamma_{kj}=\delta^i{}_j$. It gives $\gamma^{ij}=\psi^{-4}\delta^{ij}$. The factor $\psi^{1/4}$ in Eq. (5) fails that test for $M>0$. The earlier [Kohli paper, Eqs. (8)–(11)](https://arxiv.org/pdf/1110.6204#page=3) also prints the fourth root. Isolating the Laplacian in its Eq. (10) would yield $\psi^{-1/4}$ on the right, whereas its Eq. (11) has $\psi^4$. I cannot tell which expression was intended.
#
# Here is Kohli’s sign convention in my notation, with $\psi=1+M/(2\rho)$ and $\nabla^2=\partial_x^2+\partial_y^2+\partial_z^2$. The minus sign on the spatial part of his spacetime metric carries through to $H_K$. Quantization substitutes $p_i=-i\hbar\partial_i$.
#
# $$
# \begin{aligned}
# (8)\quad d\ell_K^2&=-\psi^4(dx^2+dy^2+dz^2),\\
# (9)\quad H_K&=-\tfrac12\psi^{1/4}(p_x^2+p_y^2+p_z^2),\\
# (10)\quad \hat H_K&=+\tfrac12\psi^{1/4}\hbar^2\nabla^2 .
# \end{aligned}
# $$
#
# For a positive spatial metric I use $+\psi^4\delta_{ij}$. Its inverse carries $\psi^{-4}$ because $\psi^{-4}\psi^4=1$. The sign and the exponent are separate checks.
#
# Use $\chi$ for the wavefunction to keep it distinct from the metric factor $\psi$. The first line is Kohli’s printed (11). The second follows by dividing $\hat H_K\chi=E\chi$ by the factor in (10).
#
# $$
# \begin{aligned}
# (11)\qquad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{4}\chi,\\
# (10)\ \Longrightarrow\quad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{-1/4}\chi .
# \end{aligned}
# $$

# %%
# Step 09. Invert the spatial metric explicitly. Contravariant momentum contraction uses the
# inverse fourth power of the conformal factor.
M, rho = 5., 5.
psi = 1 + M/(2*rho)
alpha = (1-M/(2*rho))/psi
gamma = psi**4 * np.eye(3)
inverse = np.linalg.inv(gamma)
check(inverse @ gamma, np.eye(3))
check(inverse, psi**(-4)*np.eye(3))
print(f"ρ = {rho:g}     R = {rho*psi**2:.3f}     ψ = {psi:g}     α = {alpha:.6f}")
print(f"ψ⁻⁴ × ψ⁴ = {inverse[0,0]*gamma[0,0]:.9f}")
print(f"ψ^¼ × ψ⁴ = {psi**0.25 * gamma[0,0]:.9f}")

# %% [markdown]
# ## 6 · Start from the action
#
# Let $\mu>0$ denote the **particle** mass. $M$ is the source mass. Two questions lead to different Hamiltonians even before quantization. I write $p^2=\delta^{ij}p_i p_j$ for the squared Cartesian canonical momentum.
#
# For nonrelativistic motion on a **spatial manifold** with its own time parameter, $L_{\rm sp}=\mu\gamma_{ij}\dot x^i\dot x^j/2$ gives $H_{\rm sp}=\psi^{-4}p^2/(2\mu)$.
#
# For a **relativistic particle** use coordinate time $t$ in the exterior and $S=-\mu\int d\tau$. Taking $L=-\mu\sqrt{\alpha^2-\gamma_{ij}v^iv^j}$ gives
#
# $$
# p_i=\frac{\mu\gamma_{ij}v^j}{\sqrt{\alpha^2-\gamma_{kl}v^kv^l}},\qquad
# H_t=p_iv^i-L=\alpha\sqrt{\mu^2+\psi^{-4}p^2}.
# $$
#
# At low local momentum $H_t\simeq\alpha\mu+\alpha H_{\rm sp}$. The first term depends on position. Even Jacobi's construction at fixed conserved energy $E$ uses $j_{ij}=(E^2/\alpha^2-\mu^2)\gamma_{ij}$ in the allowed region. See [Gibbons, Eqs. (2.1)–(2.11)](https://arxiv.org/pdf/1508.06755#page=5).
#
# At fixed energy, solve the energy relation for the squared spatial momentum. This is the step that produces Gibbons’s Jacobi metric. I write his lapse as $\alpha$.
#
# I use $D=d\tau/dt$ and $v^i=dx^i/dt$. Here are the steps in (2.1)–(2.5) in the same notation.
#
# $$
# \begin{aligned}
# ds^2&=-\alpha^2dt^2+\gamma_{ij}dx^idx^j,\\
# D^2&=\alpha^2-\gamma_{ij}v^iv^j,\quad S=-\mu\int D\,dt,\\
# p_i&=\mu\gamma_{ij}v^j/D,\quad H_t=\mu\alpha^2/D.
# \end{aligned}
# $$
#
# For (2.6)–(2.10), $W$ is the spatial part of the Hamilton–Jacobi function. The optical metric is $f_{ij}$ with inverse $f^{ij}$.
#
# $$
# \begin{aligned}
# p_i&=\partial_i W,\quad f_{ij}=\alpha^{-2}\gamma_{ij},\\
# E&=\alpha\sqrt{\mu^2+\gamma^{ij}\partial_iW\partial_jW},\\
# f^{ij}\partial_iW\partial_jW&=E^2-\mu^2\alpha^2,\qquad
# \frac{f^{ij}\partial_iW\partial_jW}{E^2-\mu^2\alpha^2}=1.
# \end{aligned}
# $$
#
# This gives the Jacobi metric in (2.11).
#
# $$
# \begin{aligned}
# E^2&=\alpha^2(\mu^2+\gamma^{ij}p_i p_j),\\
# \gamma^{ij}p_i p_j&=E^2/\alpha^2-\mu^2,\\
# j_{ij}&=(E^2/\alpha^2-\mu^2)\gamma_{ij},\qquad j^{ij}p_i p_j=1 .
# \end{aligned}
# $$
#
# The inverse $j^{ij}$ here requires $E^2>\alpha^2\mu^2$.
#
# I test the Legendre transform at one exterior point using a timelike velocity. These classical values are independent of the four-qubit eigenvalues above.

# %%
# Step 10. Differentiate the point-particle action and carry out the Legendre transform. Keep
# the lapse separate from spatial curvature.
mu = 1.0
v = np.array([0.03, -0.02, 0.01])
rate2 = alpha**2 - v @ gamma @ v
assert rate2 > 0 and alpha > 0
L = -mu*np.sqrt(rate2)
p = mu*(gamma @ v)/np.sqrt(rate2)
H_space = (p @ inverse @ p)/(2*mu)
H_time = alpha*np.sqrt(mu**2 + p @ inverse @ p)
check(p @ v - L, H_time)
check(-(H_time/alpha)**2 + p @ inverse @ p, -mu**2)
print(f"H_sp = {H_space:.9f}    H_t = {H_time:.9f}    p·v − L = {p @ v - L:.9f}")

# %% [markdown]
# ## 7 · What changes if position is a coordinate in the wavefunction?
#
# As a separate example, I choose the spatial model, the scalar Laplace–Beltrami ordering, $\hbar=1$ and no extra curvature coupling. Other choices require their own physical justification. In isotropic Cartesian coordinates $\sqrt{\det\gamma}=\psi^6$, so
#
# $$
# \hat H_{\rm sp}f=-\frac{1}{2\mu\psi^6}\nabla\cdot(\psi^2\nabla f).
# $$
#
# Differentiating $\psi$ matters. Replacing the exponent in a scalar multiplier on a fixed matrix would miss that derivative and the integration measure. See [Mostafazadeh on operator ordering](https://arxiv.org/pdf/hep-th/9602095#page=2).
#
# **One shell, three coordinate grids.** The [companion calculation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian.ipynb) uses proper distance and areal radius. I add an independent grid uniform in isotropic radius. I keep the same Dirichlet walls at $R_a=12.5$ and $R_b=30$ for $M=5$, with $f=0$ at each wall. On the outer branch $\rho=(R-M+\sqrt{R(R-2M)})/2$. For the spherical $s$ wave the radial equation is
#
# $$
# -\frac{d}{d\rho}\left(\rho^2\psi^2\frac{df}{d\rho}\right)
# =2\mu E\,\rho^2\psi^6 f.
# $$
#
# Put $\rho^2\psi^2$ on the faces of the grid and the weight $W=\rho^2\psi^6$ at the nodes. Solve the symmetric problem $W^{-1/2} A W^{-1/2}$, where $A$ discretizes the left-hand side divided by $2\mu$. At $M=0$, $u=\rho f$ gives an independent answer $E_1=\pi^2/[2\mu(R_b-R_a)^2]$ at the same fixed areal radii. I compare the curved-space result with [two saved columns](https://github.com/Tihulu/400-Project-METU/blob/main/further/shell.csv). The flat check here keeps the areal walls fixed. The CSV’s flat comparison instead matches the proper length of the curved shell.

# %%
# Step 11. Discretize a finite shell with fixed exterior endpoints. Check the flat-space limit
# and the stored finite-grid values.
# Keep both walls outside the horizon so the spatial coefficients stay regular.
def shell(M, n, mu=1.0, Ra=12.5, Rb=30.):
    if not (0 <= 2*M < Ra < Rb and mu > 0 and n >= 3):
        raise ValueError("Check shell boundaries, particle mass and resolution")
    R = np.array([Ra, Rb])
    inner, outer = (R-M+np.sqrt(R*(R-2*M)))/2
    bounds = np.array([inner, outer])
    check(bounds*(1+M/(2*bounds))**2, R)
    h = (outer-inner)/(n+1)
    nodes = inner + h*np.arange(1,n+1)
    faces = inner + h*(np.arange(n+1)+0.5)
    w = nodes**2 * (1+M/(2*nodes))**6
    a = faces**2 * (1+M/(2*faces))**2 / (2*mu*h*h)
    diagonal = (a[1:]+a[:-1])/w
    off = -a[1:-1]/np.sqrt(w[1:]*w[:-1])
    return eigh_tridiagonal(diagonal, off, eigvals_only=True,
                            select="i", select_range=(0,0))[0]

saved = np.genfromtxt(root/"further/shell.csv", names=True, delimiter=",")
flat_exact = np.pi**2/(2*(30.-12.5)**2)
spread = []
print("   n      proper         areal       isotropic     max − min")
for row in saved:
    n = int(row["n"])
    levels = (row["proper"], row["areal"], shell(5,n))
    spread.append(np.ptp(levels))
    print(f"{n:4}   {levels[0]:.10f}   {levels[1]:.10f}   {levels[2]:.10f}   {spread[-1]:.2e}")
assert n == 1024 and abs(shell(0,n)-flat_exact) < 1e-7
assert np.all(np.diff(spread)<0) and spread[-1] < 2e-8
print(f"M = 0    grid {shell(0,n):.10f}    exact {flat_exact:.10f}")

# %% [markdown]
# The three grids converge to about **0.00790568** in model units. The shell has a **single** ground energy for its entire radial domain. The 2022 scan instead yields one minimum for each external $r$. The shell is an example of a different problem one can formulate after stating the geometry, observable and boundary conditions. It does not replace the poster curve or predict evaporation.
#
# **My conclusion.** Eq. (12) expands Eq. (11) correctly. Both are twice the discretized Eq. (5) with the same conventions. The assignment in my loop introduces a separate history dependence. The fourth root still needs an independent physical argument. For a faithful reproduction I keep Eq. (5), expand that very matrix and rebuild it at every radius. For a new physical prediction I must specify which dynamics I want.
#
# $$
# H_5=sK,\qquad H_{12}=H_{11}=2sK,\qquad H_i^{\rm loop}=2K\prod_{j=1}^i s_j .
# $$
#
# In the separate [Hawking radiation notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I supply the temperature $T_H=1/(8\pi M)$ and use VQE to prepare a truncated thermal state. I measure the mean occupation of a scalar field mode and include its transmission probability to estimate the flux at infinity.
#
# [Run VQE](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/bases-to-device.ipynb) · [Study the 2022 plots](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.ipynb) · [Sources](https://github.com/Tihulu/400-Project-METU/blob/main/further/sources.md)
