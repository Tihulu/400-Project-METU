# %% [markdown]
# # A Two-Qubit Search for Kerr Ringdown Modes
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../../README.md) · [Notebook](Ringdown.ipynb) · [Python source](Ringdown.py) · [Environment](../../requirements.txt)
#
# ## Can a third qubit guide the search from the first measurement?
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany · December 2026
#
# A black hole formed in a merger relaxes through damped gravitational waves. The 220 and 221 modes have nearly the same frequency at the reference parameters of GW250114. They lose amplitude on very different timescales. Can the measured residual of the wave equation identify both complex frequencies?
#
# This study continues a 2022 undergraduate project. The first open-boundary calculation optimized a statevector and measured selected states afterwards. Here we give a finite number of simulated measurements to the optimizer itself. The first 240 searches compare optimization and shot allocation. A separate set of 480 searches examines classical preconditioning, estimator choice and readout errors. We then compile each query in another 480 searches to study CNOT noise throughout optimization. A fourth campaign crosses two circuit designs with two ways of dividing the shots across probe directions, adding 320 searches. A separate 40-run follow-up isolates the role of the variance estimates. We compare calculated frequencies to published estimates, then inspect open detector strain and fit a single damped oscillation to GW250114 with a separate classical model.
#
# **Running this pair.** Use the complete project checkout or course archive. Install the common packages from `walkthroughs/requirements.txt`. The first cell resolves the original data directory. Exact noisy count replay depends on Qiskit 2.2.3 and Aer 0.17.2. Run the cells in order. The notebook rebuilds the operators, samples circuits and repeats selected optimizations, including complete five-qubit searches with gate and readout noise and an adaptive shot schedule. Keep the compressed counts in `gate_runs/` and `allocation/`. Local strain excerpts support an offline analysis without a data download. The full ensemble and the previous spin scan are read from the accompanying records. The checks do not overwrite the data. All quantum circuits run in simulation.
#
# ### 1 · A clock for the remnant
#
# We choose $e^{-i\omega t}$ and define $\gamma>0$. With $\omega=2\pi f-i\gamma$, the real signal from a single mode has the form
#
# $$
# h_n(t)=A_n e^{-\gamma_n t}\cos(2\pi f_n t+\phi_n),
# \qquad \tau_n=\frac{1}{\gamma_n}.
# $$
#
# The labels 220 and 221 stand for $(\ell,m,n)=(2,2,0)$ and $(2,2,1)$. The last digit distinguishes the fundamental from the first overtone. For detector-frame mass $M_z=(1+z)M_f$ and dimensionless spin $\chi=Jc/(GM_f^2)$,
#
# $$
# t_M=\frac{GM_z}{c^3},\qquad
# \Omega=t_M\omega=u-iv,\qquad
# f=\frac{u}{2\pi t_M},\quad
# \gamma=\frac{v}{t_M},\quad \tau=\frac{t_M}{v}.
# $$
#
# Only $f$ needs a factor of $2\pi$. We use $M_z=68.4\,M_\odot$ and $\chi=0.68$ as fixed reference values. The trial below is an illustration of the units.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "2026/ringdown").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "2026/ringdown"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Keep numerical kernels single-threaded so that local circuit jobs do not compete for
# cores.
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
import csv, sys, html, gzip
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
from IPython import get_ipython
from IPython.display import HTML, display
from scipy.stats import binomtest
import scipy, qnm, qiskit, qiskit_aer
from qiskit.quantum_info import Statevector, SparsePauliOp
from qiskit_aer import AerSimulator


import ringdown as rd
from readout import sqrt_psd
from verify import table, check

# Read the public tables as strings so missing fields remain distinguishable from zeros.
def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))

# Format the same values for interactive display or a text terminal.
def show_table(headers, records, caption=""):
    # Keep the console version readable without an HTML renderer.
    if get_ipython() is None:
        print(caption)
        print(*headers, sep=" | ")
        for record in records:
            print(*record, sep=" | ")
        return
    def cell(value, tag):
        return f'<{tag}>{html.escape(str(value))}</{tag}>'
    def row(values, tag="td"):
        return "<tr>" + "".join(cell(x, tag) for x in values) + "</tr>"
    body = "".join(row(r) for r in records)
    display(HTML('<div style="overflow-x:auto;margin-bottom:12px"><strong>' +
                 html.escape(caption) + '</strong><table cellpadding="5" ' +
                 'style="text-align:right;white-space:nowrap"><thead>' + row(headers, "th") +
                 '</thead><tbody>' + body + '</tbody></table></div>'))

# Share a palette and scale across the independent Monte Carlo campaigns.
teal, rust, blue, ink = "#00796C", "#BC4D1F", "#345AA1", "#172E40"
plt.rcParams.update({"figure.dpi":108, "figure.figsize":(9.2, 3.3), "font.size":10,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "axes.titleweight":"bold", "axes.titlepad":10,
                     "axes.labelcolor":ink, "axes.edgecolor":"#9AABB7", "text.color":ink,
                     "axes.axisbelow":True, "legend.frameon":False, "legend.fontsize":9,
                     "grid.color":"#DAE3EA", "grid.linewidth":.7})

# Multiply the solar-mass time by the detector-frame mass and check the millisecond
# conversion.
mass, chi = rd.MASS, rd.SPIN
tM = rd.T_SUN * mass
trial = .51 - .08j
f, gamma, tau_ms = rd.physical(trial)
assert np.isclose(tau_ms * gamma, 1000)
print("Python", sys.version.split()[0], "  qnm", qnm.__version__,
      "  Qiskit", qiskit.__version__, "  Aer", qiskit_aer.__version__, "  SciPy", scipy.__version__)
print(f"Detector clock {1e3*tM:.6f} ms  ·  spin {chi}")
print(f"Trial Ω = {trial}   →   {f:.3f} Hz,  {gamma:.3f} s⁻¹,  {tau_ms:.4f} ms")

# %% [markdown]
# ### 2 · The wave equation and the two open ends
#
# Use $G=c=M=1$ in the field equations. Separating a perturbation as $e^{im\varphi-i\Omega t}S(\vartheta)R(r)$ gives the radial Teukolsky equation for spin weight $s=-2$,
#
# $$
# \Delta^{-s}\frac{d}{dr}\left(\Delta^{s+1}\frac{dR}{dr}\right)
# +\left[\frac{K^2-2is(r-1)K}{\Delta}+4is\Omega r-\lambda\right]R=0,
# $$
#
# $$
# \Delta=r^2-2r+\chi^2,\qquad K=(r^2+\chi^2)\Omega-\chi m,\qquad
# \lambda=A+\chi^2\Omega^2-2\chi m\Omega.
# $$
#
# The angular eigenvalue $A$ depends on $\chi\Omega$. We use the angular spectral problem in [Cook & Zalutskiy](https://doi.org/10.1103/PhysRevD.90.124021) through [qnm](https://doi.org/10.21105/joss.01683). At each trial we choose the eigenvalue closest to $\ell(\ell+1)-s(s+1)=4$ in the spherical limit, with $\ell_{\max}=12$. The choice should be rechecked if the parameter range changes.
#
# The horizons are $r_\pm=1\pm\sqrt{1-\chi^2}$. With $dr_*/dr=(r^2+\chi^2)/\Delta$ and $\Omega_H=\chi/(2r_+)$, the boundary conditions are
#
# $$
# R \sim \Delta^{-s} e^{-i(\Omega-m\Omega_H)r_*} \quad (r\to r_+),
# \qquad
# R \sim r^{-2s-1}e^{+i\Omega r_*} \quad (r\to\infty).
# $$
#
# A wave enters the future horizon and escapes to infinity. The time dependence fixes the signs. The earlier reflecting walls play no role here.

# %%
# Fix the gravitational spin weight and angular cutoff before solving for the angular
# eigenvalue.
s, ell, m, L = -2, 2, 2, 12
bH = np.sqrt(1-chi**2)
rp, rm = 1+bH, 1-bH

# The generator of the outer horizon shifts the ingoing wave by m times its angular
# velocity.
omega_H = chi/(2*rp)
A0 = ell*(ell+1)-s*(s+1)

# Follow the angular branch nearest the spherical value and convert to the radial
# convention.
A = qnm.angular.sep_const_closest(complex(A0), s, chi*trial, m, L)
lam = A + (chi*trial)**2 - 2*chi*m*trial

# Test the two horizon identities and the exactly known nonrotating eigenvalue.
np.testing.assert_allclose([rp+rm, rp*rm], [2, chi**2])
assert np.isclose(qnm.angular.sep_const_closest(complex(A0),s,0j,m,L),4)
print(f"r+ = {rp:.7f}   r− = {rm:.7f}   ΩH = {omega_H:.7f}")
print(f"A = {A:.7f}   λ = {lam:.7f}   Ω − mΩH = {trial - m*omega_H:.7f}")

# %% [markdown]
# ### 3 · A Leaver series with the boundaries built in
#
# The dimensionless coordinate $x=(r-r_+)/(r-r_-)$ runs from zero to one. In [Leaver's approach](https://doi.org/10.1098/rspa.1985.0119), the chosen asymptotic factors multiply a series $\sum_{k\geq 0} b_k x^k$. For the convention used by `qnm`, set $d=\sqrt{1-\chi^2}$ and
#
# $$
# \sigma_\pm=\frac{2\Omega r_\pm-m\chi}{2d},\quad
# \zeta=i\Omega,\quad \xi=-s-i\sigma_+,\quad \eta=-i\sigma_-.
# $$
#
# The following intermediate quantities describe the radial recurrence. Subscript $c$ distinguishes them from the physical damping rate and the recurrence coefficients.
#
# $$
# \begin{aligned}
# p_c &=d\zeta, & \alpha_c &=1+2s+\xi+\eta-2\zeta,\\
# \gamma_c&=1+s+2\eta, &\delta_c&=1+s+2\xi,\\
# \mu_c&=(\gamma_c+\delta_c)/2, \\
# \sigma_c&= A+(\chi^2-8)\Omega^2+p_c(2\alpha_c+\gamma_c-\delta_c)
#   +(1+s-\mu_c)(s+\mu_c).
# \end{aligned}
# $$
#
# $$
# \begin{aligned}
# D_0&=\delta_c, &
# D_1&=4p_c-2\alpha_c+\gamma_c-\delta_c-2,\\
# D_2&=2\alpha_c-\gamma_c+2, &
# D_3&=\alpha_c(4p_c-\delta_c)-\sigma_c,\\
# D_4&=\alpha_c(\alpha_c-\gamma_c+1).
# \end{aligned}
# $$
#
# With $b_{-1}=0$, the recurrence is
#
# $$
# \alpha_k b_{k+1}+\beta_k b_k+\eta_k b_{k-1}=0,\qquad
# \begin{aligned}
# \alpha_k&=(k+1)(k+D_0),\\
# \beta_k&=k(-2k+D_1+2)+D_3,\\
# \eta_k&=(k-1)(k+D_2-2)+D_4.
# \end{aligned}
# $$
#
# We check the explicit expressions against the library implementation at the trial frequency.

# %%
# Put the outgoing behavior at infinity and the horizon exponents into the series
# prefactor.
zeta = 1j*trial
xi = -s - 1j*(2*trial*rp - m*chi)/(2*bH)
eta = -1j*(2*trial*rm - m*chi)/(2*bH)
pc = bH*zeta

# Collect terms so the radial equation couples only three neighbouring coefficients.
ac, gc, dc = 1+2*s+xi+eta-2*zeta, 1+s+2*eta, 1+s+2*xi
mu = (gc+dc)/2
sig = A + (chi**2-8)*trial**2 + pc*(2*ac+gc-dc) + (1+s-mu)*(s+mu)
D = [dc, 4*pc-2*ac+gc-dc-2, 2*ac-gc+2, ac*(4*pc-dc)-sig, ac*(ac-gc+1)]

# Compare every recurrence coefficient with the angular and radial conventions in qnm.
np.testing.assert_allclose(D, qnm.radial.D_coeffs(trial,chi,s,m,A), atol=1e-13, rtol=0)

# N is the inclusive upper index. Keep N + 1 coefficients until the tail elimination.
N = 192
k = np.arange(N+1)
upper = (k+1)*(k+D[0])
diagonal = k*(-2*k+D[1]+2)+D[3]
lower = (k-1)*(k+D[2]-2)+D[4]

# Check the finite recurrence against the library used by the search.
np.testing.assert_allclose([upper,diagonal,lower], rd.recurrence(trial,chi,N,L))
show_table(["k","αₖ","βₖ","ηₖ"], [[j, f"{upper[j]:.4f}", f"{diagonal[j]:.4f}",
                                    f"{lower[j]:.4f}" if j else "× b₋₁ = 0"] for j in range(4)],
           "First four recurrence rows")

# %% [markdown]
# ### 4 · Compress the radial tail
#
# Closing the finite recurrence with $b_{N+1}=0$ gives $d_N=\beta_N$. The continued fraction is the result of eliminating one coefficient at a time,
#
# $$
# d_k=\beta_k-\frac{\alpha_k\eta_{k+1}}{d_{k+1}},\quad k=N-1,\ldots,3,\qquad
# T_0=\begin{pmatrix}
# \beta_0&\alpha_0&0&0\\
# \eta_1&\beta_1&\alpha_1&0\\
# 0&\eta_2&\beta_2&\alpha_2\\
# 0&0&\eta_3&d_3
# \end{pmatrix}.
# $$
#
# The first four complex amplitudes remain. We divide each row by its Euclidean norm, $T_{ij}=(T_0)_{ij}/\|(T_0)_{i,:}\|_2$. This preserves the null space while changing the relative weight of the residuals away from a zero. The cutoff $N$ controls a series approximation. The physical domain still extends to infinity.

# %%
# Truncate the series at N and eliminate indices N through 4 in reverse order.
tail = diagonal[N]
for j in range(N-1,2,-1):
    tail = diagonal[j] - upper[j]*lower[j+1]/tail

# The eliminated tail changes only the last retained diagonal element.
raw = np.diag([*diagonal[:3],tail]) + np.diag(upper[:3],1) + np.diag(lower[1:4],-1)

# Unit row norms preserve the zero of the determinant and bound the operator norm.
T = raw / np.linalg.norm(raw, axis=1, keepdims=True)
np.testing.assert_allclose(T, rd.block(trial,chi,N,L), atol=1e-13)
print("Row-normalized matrix T")
print(np.round(T,4))
print("Row norms", np.linalg.norm(T,axis=1))

# %% [markdown]
# ### 5 · From the radial equations to 16 Pauli coefficients
#
# A nonzero vector in the kernel of $T(\Omega)$ represents a candidate mode. We measure the squared residual with a Hermitian observable,
#
# $$
# H(\Omega)=T^\dagger T,\qquad
# C(\Omega,\theta)=\langle\psi(\theta)|H(\Omega)|\psi(\theta)\rangle
# =\|T(\Omega)\psi(\theta)\|_2^2.
# $$
#
# At fixed $\Omega$, minimization over all normalized states gives $\sigma_{\min}(T)^2$. Searching over $\Omega$ makes this a nonlinear spectral problem. The cost is dimensionless. The measured value of $C$ is neither a particle energy nor the quasinormal frequency.
#
# For two qubits, $\operatorname{Tr}(P_iP_j)=4\delta_{ij}$, hence
#
# $$
# H=\sum_{P\in\{I,X,Y,Z\}^{\otimes 2}}c_P P,\quad
# c_P=\frac{\operatorname{Tr}(P H)}{4},\qquad c_{II}=1.
# $$
#
# The identity coefficient follows from $\operatorname{Tr}H=\|T\|_F^2=4$.

# %%
# Squaring the residual gives a Hermitian positive semidefinite observable.
H = T.conj().T @ T
# Project H on the orthogonal Pauli basis using Tr(P H) / 4.
from qiskit.quantum_info import Pauli
coeff = np.array([np.trace(Pauli(label).to_matrix() @ H).real/4 for label in rd.LABELS])
np.testing.assert_allclose(coeff, rd.pauli(T), atol=1e-14)
op = SparsePauliOp(rd.LABELS, coeff)

# Verify reconstruction of each matrix entry, including imaginary off-diagonal terms.
np.testing.assert_allclose(op.to_matrix(), H, atol=1e-13)
assert np.isclose(coeff[0],1) and np.linalg.eigvalsh(H).min() >= -1e-13
show_table(["q₁ / q₀",*"IXYZ"], [[p,*[f"{x:+.7f}" for x in row]]
                                 for p,row in zip("IXYZ", coeff.reshape(4,4))],
           "Pauli coefficients at the illustrative trial")

# %% [markdown]
# ### 6 · Encode a normalized complex vector
#
# Use the computational order $|q_1 q_0\rangle$. Four complex amplitudes have six independent real parameters after removing normalization and global phase. With $c_a=\cos a$ and $s_a=\sin a$,
#
# $$
# |\psi(a,b,c,p,q,r)\rangle=
# \begin{pmatrix}
# c_a c_b\\
# c_a s_b e^{ip}\\
# s_a c_c e^{iq}\\
# s_a s_c e^{ir}
# \end{pmatrix}.
# $$
#
# Set $b_0=1$ and use the first three recurrence equations at the trial $\Omega$ to initialize the other amplitudes. The last row generally remains unsatisfied. The statevector below checks the circuit against the formula. Its exact cost is confined to this illustration and the noiseless baseline.

# %%
# Start with amplitudes solving the first three recurrence equations at the trial
# frequency.
angles = rd.seed_angles(T)
a,b,c,p,q,r = angles
analytic = np.array([np.cos(a)*np.cos(b), np.cos(a)*np.sin(b)*np.exp(1j*p),
                     np.sin(a)*np.cos(c)*np.exp(1j*q), np.sin(a)*np.sin(c)*np.exp(1j*r)])

# Prepare the same six-angle state on a circuit and compare complex amplitudes.
# Use two conditional rotations to set the relative magnitudes in each branch.
qc = qiskit.QuantumCircuit(2)
qc.ry(2*a,1)
qc.x(1)
qc.cry(2*b,1,0)
qc.x(1)
qc.cry(2*c,1,0)
# The shared phase on |11> must compensate both single-qubit phase rotations.
qc.p(p,0)
qc.p(q,1)
qc.cp(r-p-q,1,0)
np.testing.assert_allclose(Statevector.from_instruction(qc).data,
                           Statevector.from_instruction(rd.circuit(angles)).data, atol=1e-13)
psi = Statevector.from_instruction(qc)
np.testing.assert_allclose(psi.data, analytic, atol=1e-13)
np.testing.assert_allclose((T@psi.data)[:3], 0, atol=1e-13)

# The residual identity gives an independent check of the Pauli ordering.
trial_cost = np.linalg.norm(T@psi.data)**2
np.testing.assert_allclose(psi.expectation_value(op), trial_cost, atol=1e-13)
print("Angles (rad)", angles.round(5))
print("Amplitude magnitudes", np.abs(psi.data).round(5))
print(f"Trial squared residual {trial_cost:.8g}")

# %% [markdown]
# ### 7 · Encode the residual in one auxiliary qubit
#
# Row normalization bounds $\|T\|_2\leq\|T\|_F=2$. The contraction $B=T/2$ admits the unitary dilation
#
# $$
# U=\begin{pmatrix}
#  B & (I-BB^\dagger)^{1/2}\\
#  (I-B^\dagger B)^{1/2} & -B^\dagger
# \end{pmatrix}.
# $$
#
# Initialize $q_2$ in $|0\rangle$. The two output blocks are $B|\psi\rangle$ and $(I-B^\dagger B)^{1/2}|\psi\rangle$. The first block has probability
#
# $$
# p_0=\Pr(q_2=0)=\|B\psi\|_2^2=C/4 .
# $$
#
# Computing the square roots and assembling the dense $8\times8$ unitary are classical operations. The two-stage diagram shows the six-angle preparation and one residual measurement. The open control denotes a rotation conditional on zero.

# %%
# Scale by the Frobenius norm bound to keep both matrix square roots real on the spectrum.
B = T / 2
I = np.eye(4)
U = np.block([[B, sqrt_psd(I-B@B.conj().T)],
              [sqrt_psd(I-B.conj().T@B), -B.conj().T]])

# Check unitarity and the top-left system block before measuring the flag.
np.testing.assert_allclose(U.conj().T @ U, np.eye(8), atol=1e-13)
np.testing.assert_allclose(U[:4,:4], B, atol=1e-13)

# Use the highest-index qubit as the flag in Qiskit's little-endian convention.
probe = qiskit.QuantumCircuit(3,1)
probe.compose(qc, [0,1], inplace=True)
probe.unitary(U, [0,1,2], label="U")
probe.measure(2,0)
print(f"Unitarity error in Frobenius norm {np.linalg.norm(U.conj().T@U-np.eye(8)):.3g}")

# Draw the state rotations and block encoding in the same order as the circuit.
fig, ax = plt.subplots(figsize=(9.5,2.9))
ax.set(xlim=(-1.1,10.3),ylim=(-.65,3))
ax.axis("off")
for qid in range(3):
    ax.plot([0,9.9 if qid==2 else 8.6],[qid,qid],lw=1.5,color="#758B98",zorder=0)
    ax.text(-.1,qid,fr"$q_{qid}\ |0\rangle$",ha="right",va="center",color=ink)
def gate(x,y,txt,w=1.08,h=.60,color=teal):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle="round,pad=.02,rounding_size=.07",
                                fc=color,ec="none",zorder=3))
    ax.text(x,y,txt,ha="center",va="center",color="white",fontsize=10,zorder=4)
for x,closed in [(2.1,False),(3.48,True),(6.35,True)]:
    ax.plot([x,x],[0,1],color=ink,zorder=1)
    ax.scatter([x],[1],s=56,edgecolors=ink,color=ink if closed else "white",zorder=2)
gate(.7,1,r"$R_y(2a)$")
gate(2.1,0,r"$R_y(2b)$")
gate(3.48,0,r"$R_y(2c)$")
gate(4.8,0,r"$P(p)$")

# The last conditional phase removes the two phases already applied to the double
# excitation.
gate(4.8,1,r"$P(q)$")
gate(6.35,0,r"$P(r-p-q)$",1.58)
gate(7.98,1,r"$U(\Omega)$",1.12,2.5,blue)
gate(9.42,2,"Count 0",1.33,.60,rust)
ax.text(3.65,2.57,"Two system qubits · state preparation",ha="center",weight="bold",color=teal)
ax.text(8.65,2.57,"Ancilla readout",ha="center",weight="bold",color=blue)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 8 · Compare two estimators at equal cost in shots
#
# For $S$ independent shots, $k\sim\mathrm{Binomial}(S,p_0)$ and
#
# $$
# \widehat C_{\rm aux}=\frac{4k}{S},\qquad
# \operatorname{Var}(\widehat C_{\rm aux})=\frac{16p_0(1-p_0)}{S},\qquad
# \Pr(k=0)=(1-p_0)^S .
# $$
#
# Even a nonzero residual can produce zero counts. The interval below is a two-sided 95% Clopper–Pearson interval for the probability of measuring zero, conditional on this circuit.
#
# The Pauli estimator instead divides $S$ among the nine joint bases $j\in\{X,Y,Z\}^2$. A term such as $XI$ is assigned to $XZ$ and ignores the second bit. For outcome $b=b_1 b_0$, let $n_{jb}$ denote its count. The parity weight and combined estimate are
#
# $$
# w_{jb}=\sum_{\substack{P\ne II\\j(P)=j}}c_P(-1)^{\sum_{d:P_d\ne I}b_d},
# \qquad
# \widehat C_{\rm P}=c_{II}+\frac{9}{S}\sum_{j,b} n_{jb}w_{jb}.
# $$
#
# Combining all terms from one circuit before averaging retains their covariance. Cancellation of noisy terms can yield negative estimates. Both samples below use the same trial state. These illustrative shots are outside the search budgets.

# %%
# Fix a shared shot budget and sample a single flag basis in the ancilla circuit.
S = 9*1024
backend = AerSimulator(method="statevector", max_parallel_threads=1)
aux = backend.run(probe, shots=S, seed_simulator=914).result().get_counts()
k0 = aux.get("0",0)

# Compute an exact binomial interval on the probability before multiplying by four.
ci = binomtest(k0,S).proportion_ci(confidence_level=.95, method="exact")

# For Pauli readout split the same budget equally among nine local Pauli bases.
meas = rd.measurement_circuits(angles)
hist = backend.run(meas, shots=S//9, seed_simulator=2718).result().get_counts()
array = np.array([[h.get(f"{bit:02b}",0) for bit in range(4)] for h in hist])
assert sum(aux.values()) == array.sum() == S

# Restore the identity coefficient once when combining the weighted histograms.
pauli_est = coeff[0] + np.sum(array*rd.outcome_weights(coeff))/(S//9)
print(f"Ancilla  ·  3 qubits  ·  k/S = {k0}/{S}  ·  95% interval for p₀ [{ci.low:.7f}, {ci.high:.7f}]")
print(f"C estimates   ancilla {4*k0/S:.6f}    Pauli {pauli_est:.6f}    exact trial check {trial_cost:.6f}")
show_table(["Basis", "00","01","10","11"], [[j,*h] for j,h in zip(rd.BASES,array)],
           "Aer · two system qubits · 1,024 shots in each basis")

# %% [markdown]
# ### 9 · What did the earlier readout experiment establish?
#
# At $\chi=0.68$, take a previously optimized state and a second state at $\Omega' = 1.05u-iv$. A classical singular-value decomposition supplies the minimum-residual vector at the detuned point. Each of 100 pairs compares their measured costs, with ties counted as failures,
#
# $$
# \widehat p_{\mathrm{order}}
# =\frac{1}{100}\sum_{j=1}^{100}
# \mathbf{1}\{\widehat C_j(\Omega')>\widehat C_j(\Omega)\}.
# $$
#
# Every sampled on-target ancilla cost happened to be zero. Thus in these records the order is correct whenever a zero bit occurs at least once for the detuned state. A budget of $S$ means $S$ shots **per state**, or $2S$ per pair. This ordering experiment makes no parameter updates. The audit reconstructs the earlier results from their stored counts and checks the physical conversions.

# %%
# Validate the earlier fixed-state tables independently of the optimizer trajectories.
check()
order = table("ordering")
auxiliary = table("ancilla")

# Match a 5% frequency offset and convert Pauli shots per basis into total shots.
Awin = {(int(r["mode"]),int(r["budget"])):int(r["positive"])
        for r in auxiliary if float(r["detune"])==.05}
Pwin = {(int(r["mode"]),9*int(r["shots"])):int(r["ordered"]) for r in order}
budgets0 = sorted({budget for mode,budget in Awin})

# Include all detunings when auditing the original sampling budget.
prior_A = sum(int(r["reps"])*int(r["budget"]) for r in auxiliary)
prior_P = sum(int(r["reps"])*9*int(r["shots"]) for r in table("sampling"))
print(f"Earlier fixed-state shots   Pauli {prior_P:,}   ancilla {prior_A:,}   total {prior_P+prior_A:,}")
show_table(["Shots per state","220 · Pauli","220 · ancilla","221 · Pauli","221 · ancilla"],
           [[f"{b:,}",*[f"{d[m,b]}%" for m in (220,221) for d in (Pwin,Awin)]] for b in budgets0],
           "Ordering a 5% frequency offset · Qiskit Aer · 100 pairs per entry")

# %% [markdown]
# ### 10 · Matched local starts and a noiseless reference
#
# For $x=(u,v,a,b,c,p,q,r)$ write $F(x)=T(\Omega)\psi(\theta)$. The original two-qubit statevector VQE minimizes the exact Pauli expectation using BFGS. It receives the classical gradient
#
# $$
# \partial_i C=2\operatorname{Re}\left[F^\dagger \partial_i F\right].
# $$
#
# The six angle derivatives are analytic. The two derivatives of $T$ use centered differences with step $2\times10^{-6}$. The finite-shot searches below do not call this gradient. They share the starting frequencies
#
# $$
# \Omega_{220}^{(0)}=0.50-0.08i,\qquad
# \Omega_{221}^{(0)}=0.50-0.24i
# $$
#
# and initialize angles from the first three recurrence equations. These are local searches with prior knowledge of the approximate frequency region and relative damping. Neither is a blind discovery of an unknown spectrum.
#
# This cell repeats the exact baseline from both starting points and then obtains the classical comparison with `qnm`. The classical root finder uses the same family of angular and radial kernels. Agreement checks the numerical search and embedding, with shared modeling assumptions.

# %%
# Build a noiseless reference with the same initial frequency and amplitudes as the noisy
# runs.
import optimize as opt
start = dict(opt.START)
modes = tuple(start)
exact, exact_paths, checks = {}, {}, []

# BFGS uses exact expectations only in this separately labelled baseline.
for mode,z0 in start.items():
    z,theta,loss,sol,path = rd.variational(chi, z0)
    np.testing.assert_allclose(path[0], opt.init(mode), atol=1e-14)
    exact[mode],exact_paths[mode] = z,path
    checks.append((mode,z,loss,sol))

# The unused 222 root serves as a label for overtone switches after each search.
ref = {m:rd.classical(chi,m-220) for m in (*modes,222)}
show_table(["Mode","Method","f (Hz)","γ (s⁻¹)","τ (ms)","|ΔΩ|","Iterations","Status"],
           [[m,method,*[f"{a:.7f}" for a in rd.physical(point)],
             f"{abs(point-ref[m]):.2e}" if code else "—",sol.nit if code else "—",sol.status if code else "—"]
            for m,z,loss,sol in checks
            for method,point,code in (("qnm",ref[m],False),("2q BFGS",z,True))],
           "Matched starts · Qiskit Statevector · no shots")
for m,z,loss,sol in checks:
    print(f"{m}   {sol.nfev} exact cost calls   C = {loss:.2e}   {sol.message}")

# %% [markdown]
# ### 11 · When a small residual finds the wrong overtone
#
# The earlier two-qubit study used the previous frequency as the starting point at the next spin. At $\chi=0$ it began near $0.39-0.09i$ for 220 and $0.355-0.28i$ for 221. A correct root can have the wrong physical label. We inspect the extra direct jump from $0.85$ to $0.90$ separately from the retained scan,
#
# $$
# d_n=\left|\Omega_{\rm BFGS}(0.90)-\Omega_{22n}^{\rm ref}(0.90)\right|,\qquad n=1,2.
# $$
#
# At the coarser step BFGS reaches 222. Inserting $0.875$ keeps the continuation on 221. Both final costs are tiny. The marker on the right shows the extra run, excluded from the count of 46 retained roots. Status 2 in SciPy BFGS flags loss of precision. We keep those records and examine their actual errors.
#
# We also check a separate classical numerical error by solving $\det T_{N,L}=0$ at different radial cutoffs $N$ and angular limits $L$. This probes discretization and solver accuracy separately from shot noise.

# %%
# Keep optimization failures and all 23 spin values when auditing continuation.
scan, branches, conv = table("modes"), table("branches"), table("convergence")
print(f"Retained {len(scan)} roots over {len(set(r['spin'] for r in scan))} spins."
      f"  Status counts {dict(Counter(int(r['status']) for r in scan))}."
      f"  Worst |ΔΩ| {max(float(r['abs_error']) for r in scan):.3g}.")

# Assign the nearest overtone by complex distance. A low loss alone cannot identify it.
show_table(["Last step in χ","C","d₁ to 221","d₂ to 222","Nearest"],
           [[f"{r['start']} → {r['end']}",*[f"{float(r[key]):.3e}" for key in
            ("loss","distance_221","distance_222")],
            min((221,222),key=lambda j:float(r[f"distance_{j}"]))] for r in branches],
           "An intentional change of continuation step")

# Vary radial and angular cutoffs at fixed spin before interpreting any branch
# discrepancy.
cuts = defaultdict(dict)
for r in conv:
    if float(r["spin"])==chi:
        cuts[int(r["N"]),int(r["L"])][int(r["mode"])] = float(r["error"])
show_table(["N","L","220 · |ΔΩ|","221 · |ΔΩ|"],
           [[*nl,*[f"{v[m]:.2e}" for m in modes]] for nl,v in cuts.items()],
           "Classical cutoff check at χ = 0.68")

# Plot both components of the frequency against the independently tabulated qnm values.
fig,axes = plt.subplots(1,2,figsize=(9.3,3.8),layout="constrained")
for m,color in zip(modes,(teal,blue)):
    seq = [r for r in scan if int(r["mode"])==m]
    for ax,key in zip(axes,("u","v")):
        xspin = [float(r["spin"]) for r in seq]
        ax.plot(xspin,[float(r[key+"_ref"]) for r in seq],color=color,lw=1.6)
        ax.scatter(xspin,[float(r[key+"_vqe"]) for r in seq],label=f"{m} BFGS",
                   edgecolors=color,facecolors="white",s=22,zorder=3)
        ax.set_xlabel("Dimensionless spin χ")
        ax.grid(axis="y")
for ax,key,label in zip(axes,("u","v"),("Oscillation  u","Damping  v")):
    ax.set_ylabel(label)
    # Mark the direct 0.85 to 0.90 jump. The intermediate 0.875 step stays on 221.
    ax.scatter(.9,float(branches[0][key]),color=rust,marker="x",s=88,lw=2,label="Jump to 222",zorder=4)
axes[1].legend(loc="center left")
fig.suptitle("23 spins · two-qubit statevector BFGS · no shots · lines join qnm references",weight="bold")
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 12 · What the classical code knows during a shot-based search
#
# The state is small enough to describe classically. Let $w=\psi(\theta)$ and let $V$ be three orthonormal complex columns spanning $w^\perp$. With $Q=[V,iV]$, the six real tangent coordinates $d_\psi$ change the amplitudes without an infinitesimal change in norm or global phase. The update map is
#
# $$
# \mathcal R_x(d)=
# \left(
# \operatorname{clip}((u,v)+d_\Omega),
# \operatorname{encode}\frac{w+Qd_\psi}{\|w+Qd_\psi\|}
# \right),\quad d=(d_\psi,d_\Omega).
# $$
#
# The frequency box is $0.25\le u\le0.80$, $0.025\le v\le0.65$. In what follows $\mathcal L_{A,F}(d)$ divides the entire vector by $\max(1,\|d_\psi\|/A,\|d_\Omega\|/F)$.
#
# **Paired finite differences.** Classical preprocessing builds a real Jacobian of the residual, with centered matrix differences of step $2\times10^{-6}$,
#
# $$
# J_c=[TQ,(\partial_uT)w,(\partial_vT)w],\qquad
# \begin{pmatrix}\Re J_c\\ \Im J_c\end{pmatrix}=Q_RR,\qquad L=R^+.
# $$
#
# The pseudoinverse discards singular values below $10^{-8}$ of the largest. This is substantial classical information. It makes the local response to steps in different directions more nearly uniform. It supplies neither the exact objective nor its gradient. For step $i=0,\ldots,9$, column $\ell_j$ of $L$ sets a pair of trial points,
#
# $$
# h_j=\min\left(0.033(0.94)^i,\frac{0.08}{\|\ell_{j,\psi}\|},\frac{0.012}{\|\ell_{j,\Omega}\|}\right),
# \quad
# g_j=\frac{\widehat C(\mathcal R_x(h_j\ell_j))-\widehat C(\mathcal R_x(-h_j\ell_j))}{4h_j}.
# $$
#
# Zero denominators in the step selection use a $10^{-12}$ floor. The difference estimates the derivative of $C/2$ in that column direction. The update is
#
# $$
# x^+=\mathcal R_x\left(\mathcal L_{A_i,F_i}\left[-\frac{0.53}{1+0.38i}Lg\right]\right),
# \quad A_i=\frac{0.095}{1+0.25i},\quad F_i=\frac{0.014}{1+0.29i}.
# $$
#
# **SPSA.** To remove the Jacobian, the simultaneous perturbation method uses two measured costs per update and a vector $\epsilon$ of independent random signs. In the same local coordinates use scales $D=\mathrm{diag}(0.055,\ldots,0.055,0.012,0.012)$ and iteration $j=0,\ldots,79$,
#
# $$
# \begin{aligned}
# c_j &= \frac{0.45}{(j+1)^{0.101}},&
# a_j &= \frac{0.12}{(1+j/5)^{0.70}},\\
# g&=\frac{\widehat C(\mathcal R_x(c_jD\epsilon))-\widehat C(\mathcal R_x(-c_jD\epsilon))}{2c_j}\epsilon,\\
# x^+&=\mathcal R_x\big(\mathcal L_{0.026,0.005}(-a_j Dg/0.055^2)\big).
# \end{aligned}
# $$
#
# SPSA uses no derivatives of $T$. It still uses the common classical initialization, state parametrization and circuit construction. The comparison changes both optimizer and preconditioning. A performance difference cannot be attributed to the Jacobian alone.

# %%
# Construct six state directions orthogonal to the current normalized amplitude.
def local_geometry(mode):
    x = opt.init(mode)
    w,Q = frame = opt.chart(x)
    np.testing.assert_allclose(w.conj()@Q, 0, atol=1e-14)
    np.testing.assert_allclose((Q.conj().T@Q).real, np.eye(6), atol=1e-14)
    # Inspect the classical QR preconditioner and the largest frequency perturbation.
    Lpre = opt.metric(x, frame)
    points,_ = opt.paired(x,0)
    excursions = np.stack([y[:2]-x[:2] for y in points])
    # The two real frequency variables bring the paired design to 2 × 8 probes.
    assert len(points)==16 and np.max(np.linalg.norm(excursions,axis=1)) <= .012+1e-12
    return (mode,complex(x[0],-x[1]),f"{np.linalg.cond(Lpre):.2f}",
            f"{np.max(np.linalg.norm(excursions,axis=1)):.6f}")
show_table(["Mode","Starting Ω","Condition number of L","Largest |ΔΩ| probe"],
           [local_geometry(m) for m in modes], "Local geometry at the first paired update")

# %% [markdown]
# ### 13 · Run two complete three-qubit searches
#
# A checkpoint costs 16 probes plus a fresh monitor measurement. This gives one paired step or eight two-query SPSA steps per checkpoint. The final state is always the last iterate. The monitor never selects a winning point. In the adaptive arm it informs the next shot allocation.
#
# $$
# S_{\mathrm{tot}}=\sum_{i=0}^{9}17S_i,\qquad
# S_{\rm uniform}=S_{\mathrm{tot}}/170\in\{576,\;9216\}.
# $$
#
# We execute the uniform ancilla algorithm at the smaller budget for seed 101. Qiskit Aer uses its statevector simulation engine to generate finite-shot counts. The optimizer receives only $4k/S_i$ from each circuit. It never requests a saved statevector or reference root. We independently reconstruct the first update from its 16 raw counts for each mode.

# %%
# Take the smaller study budget for a complete live ten-step trajectory per mode.
lo,hi = opt.BUDGETS
demo = {}
fields = ("u","v",*opt.ANGLES)
for m in modes:
    # Pass the initial mode label, budget and seed. The measurement routine returns
    # counts.
    history0,raw0,_ = opt.run("ancilla",m,lo,101)
    demo[m] = history0,raw0
    # Check every one of the ten batches of sixteen probes and one monitor.
    assert len(history0)==11 and len(raw0)==170 and history0[-1]["shots"]==lo
    assert all(r["cost"]==4*r["k"]/r["eval_shots"] for r in raw0)
    assert sum(r["eval_shots"] for r in raw0)==lo
    # Independently reconstruct the first accepted step from its measured fractions.
    points,apply_step = opt.paired(opt.init(m),0)
    np.testing.assert_allclose(points, [[r[q] for q in fields] for r in raw0[:16]])
    changed = apply_step([4*r["k"]/r["eval_shots"] for r in raw0[:16]])
    np.testing.assert_allclose(changed,[history0[1][q] for q in fields],rtol=0,atol=1e-14)

# Display monitor estimates at the new point, separate from the probes used to choose it.
def display_step(m,i):
    r = demo[m][0][i]
    return (f"{r['u']:.6f} − {r['v']:.6f}i",
            f"{r['k']}/{r['eval_shots']}" if i else "—",
            f"{r['cost']:.5f}" if i else "—")
show_table(["Step","Total shots","220 · Ω","k/S","Ĉ","221 · Ω","k/S","Ĉ"],
           [[i,f"{r['shots']:,}",*display_step(220,i),*display_step(221,i)]
            for i,r in enumerate(demo[220][0])],
           "Uniform paired updates · seed 101 · Aer · 3 qubits · 97,920 shots per mode · monitor counts")

# A second implementation exposes each step that converts measured counts to a new point.
# The matrix derivative changes the local coordinate system, never the observed loss.
def measured_step(x, counts, S, iteration):
    # Remove the normalized state and its overall phase from the four complex amplitudes.
    psi0 = opt.vector(x[2:])
    perpendicular = np.linalg.qr(psi0[:, None], mode="complete")[0][:, 1:]
    basis = np.column_stack((perpendicular, 1j * perpendicular))
    # Form six state columns and two frequency columns of the complex residual Jacobian.
    z = x[0] - 1j * x[1]
    eps = 2.e-6
    cols = [(rd.block(z+eps*j, chi)-rd.block(z-eps*j, chi)) @ psi0/(2*eps)
            for j in (1, -1j)]
    J = np.column_stack((rd.block(z, chi) @ basis, *cols))
    # Stack real and imaginary parts before QR since the eight parameters are real.
    R = np.linalg.qr(np.vstack((J.real, J.imag)), mode="r")
    L = np.linalg.pinv(R, rcond=1e-8)
    # Bound both state motion and frequency motion in every probe direction.
    h = np.minimum(.033*.94**iteration,
                   np.minimum(.08/np.maximum(np.linalg.norm(L[:6], axis=0), 1e-12),
                              .012/np.maximum(np.linalg.norm(L[6:], axis=0), 1e-12)))
    # Only measured flags contribute to the two-sided cost difference.
    estimates = 4*np.asarray(counts, dtype=float)/S
    delta = estimates[::2] - estimates[1::2]
    dx = -.53/(1+.38*iteration) * (L @ (delta/(4*h)))
    # Normalize the update to fit the same shrinking trust region as the campaign.
    dx /= max(1., np.linalg.norm(dx[:6])/(.095/(1+.25*iteration)),
              np.linalg.norm(dx[6:])/(.014/(1+.29*iteration)))
    trial_state = psi0 + basis @ dx[:6]
    state_angles = rd.encode(trial_state/np.linalg.norm(trial_state))
    # Keep damping positive and encode the new four-component state as six circuit angles.
    return np.r_[np.clip(x[:2]+dx[6:], [.25,.025], [.8,.65]), state_angles]


# Replay all steps, deliberately omitting the monitor query when choosing the next point.
for mode, (track, tape) in demo.items():
    for step in range(10):
        point = np.array([track[step][field] for field in fields])
        probes = tape[17*step:17*step+16]
        result = measured_step(point, [r["k"] for r in probes], probes[0]["eval_shots"], step)
        np.testing.assert_allclose(result, [track[step+1][field] for field in fields],
                                   atol=1e-11, rtol=0)
print("Reconstructed all twenty accepted updates directly from measured flag counts.")

# %% [markdown]
# ### 14 · The first 240 searches and adaptive shot allocation
#
# Each seed label from 101 through 112 is used for every treatment. The random stream also depends on method, mode, budget and readout noise. Matching labels balances replication without forcing distinct circuits to share the same random draws. We use 12 realizations per condition.
#
# For the adaptive ancilla run, $R_i$ is the remaining shot budget divided by 17 and $w_i=(i+1)^{0.65}$. Given the preceding monitor count $k_{i-1}$, the weighting and allocation are
#
# $$
# b_0=1,\quad b_i=\operatorname{clip}_{[0.85,1.35]}\sqrt{\frac{2}{k_{i-1}+0.5}},\qquad
# S_i=\operatorname{round}\left(R_i
# \frac{b_iw_i}{b_iw_i+\sum_{j>i}w_j}\right).
# $$
#
# The allocation leaves at least one shot per future query and uses the remainder at the last checkpoint. It responds to a count, which itself depends on the number of preceding shots. This is a heuristic.
#
# Across this campaign, scheduled Aer jobs use disjoint blocks of 256 seed values. Seven duplicate job IDs were reassigned deterministically and the affected runs repeated before scoring. The following audit checks every stored histogram for normalization, recovers every ancilla cost from $k$, checks the schedule and confirms that the two fresh search trajectories reproduce the archived counts. Each Pauli query contains nine histograms. Each ancilla query contains one.

# %%
# Read the recorded ensemble to evaluate every run, including failed searches.
exp = Path("experiments")
runs = rows(exp/"runs.csv")
histories = rows(exp/"history.csv")
summaries = rows(exp/"summary.csv")

# Include the random seed in the path identifier and drop it only for ensemble statistics.
def key(r):
    return r["method"],int(r["mode"]),int(r["budget"]),int(r["seed"]),float(r["noise"])
def group(r):
    return (*key(r)[:3],float(r["noise"]))
ledger = defaultdict(int)
query_counts = Counter()
monitors = {}
rawtotals = Counter()
replayed = Counter()
previous_k = {}
job_ids = set()

# Check that all scheduled settings are present before streaming compressed histograms.
expected = set(opt.configurations())
assert len(runs)==len(expected) and {key(r) for r in runs}==expected
with gzip.open(exp/"counts.csv.gz","rt",newline="") as src:
    for row in csv.DictReader(src):
        config = key(row)
        method,m,budget,seed,noise = config
        # Distinct Aer job identifiers reserve disjoint blocks of random seeds.
        if int(row["job_index"])==0:
            job = int(row["job_seed"])
            assert job%256==0 and job not in job_ids
            job_ids.add(job)
        shots,i = int(row["eval_shots"]),int(row["step"])-1
        query = int(row["query"])-1
        assert query==query_counts[config] and i==query//17
        # Verify the step budget using only information already available to the
        # optimizer.
        if method=="adaptive":
            pre = ledger[config] - (query%17)*shots
            assert shots==opt.allocation(i,(budget-pre)//17,previous_k.get(config))
        else:
            assert shots==budget//170
        # Pauli readout divides each cost query into nine independent settings.
        if method=="pauli":
            for basis in rd.BASES:
                assert sum(int(row[f"{basis}_{b:02b}"]) for b in range(4))==shots//9
        else:
            k0 = int(row["k"])
            assert k0+int(row["one"])==shots and float(row["cost"])==4*k0/shots
            if (method,budget,seed,noise)==("ancilla",lo,101,0):
                assert k0==demo[m][1][query]["k"]
                replayed[m] += 1
        if row["role"]=="monitor":
            monitors[config,i+1] = float(row["cost"])
            if method=="adaptive":
                previous_k[config] = k0
        ledger[config] += shots
        assert ledger[config]==int(row["shots"])
        query_counts[config] += 1
        rawtotals[method] += shots

# Match the total requested budget and every checkpoint to its actual monitored cost.
assert set(ledger)==expected and all(ledger[g]==g[2] and query_counts[g]==170 for g in expected)
assert all(replayed[m]==170 for m in modes)
assert len(monitors)==10*len(runs)
assert all(float(r["cost"])==monitors[key(r),int(r["step"])] for r in histories if int(r["step"]))
print(f"Verified {len(ledger)} searches, {sum(query_counts.values()):,} cost queries, "
      f"{sum(ledger.values()):,} shots. Replayed counts agree on all {sum(replayed.values())} queries.")
names = {"pauli":"Pauli · paired", "ancilla":"Ancilla · paired",
         "adaptive":"Ancilla · adaptive", "spsa":"Ancilla · SPSA"}
show_table(["Method","Runs","Cost queries","Basis circuits","Total shots"],
           [[names[m],sum(g[0]==m for g in ledger),sum(c for g,c in query_counts.items() if g[0]==m),
             sum(int(r["circuits"]) for r in runs if r["method"]==m),f"{rawtotals[m]:,}"]
            for m in opt.METHODS],
           "Optimization records including the readout stress test · demonstration replays counted once")

# %% [markdown]
# ### 15 · Score every final iterate after the search
#
# We measure oscillation-frequency error in Hz, damping-time error in ms, and dimensionless complex error,
#
# $$
# E_f=\frac{|u-u_*|}{2\pi t_M},\qquad
# E_\tau=10^3 t_M|v^{-1}-v_*^{-1}|,\qquad
# E_\Omega=|\Omega-\Omega_*|,\qquad e=E_\Omega/|\Omega_*|.
# $$
#
# The starred values correspond to the appropriate `qnm` reference. A success requires $e\le0.01$ and the nearest reference among 220, 221 and 222 to be the requested target. A wrong nearest label is only a warning. A point far from all three roots need not have converged to any branch. We also show the effect of relaxing the threshold to 2%.
#
# For $k$ successes in $n=12$ seeds, $\hat p=k/n$. The two-sided 95% Wilson score interval for a fixed condition is
#
# $$
# \frac{\hat p+z^2/(2n)\ \pm\ z\sqrt{\hat p(1-\hat p)/n+z^2/(4n^2)}}{1+z^2/n},
# \quad z=\Phi^{-1}(0.975).
# $$
#
# The intervals capture finite replication under the chosen simulation settings. The error columns give medians across **all** runs, including failures.

# %%
# Score saved trajectories only after the final decisions have been recorded.
from statistics import NormalDist
def score_check(r):
    m = int(r["mode"])
    z = complex(float(r["u"]),-float(r["v"]))
    f,g,t = rd.physical(z)
    f0,g0,t0 = rd.physical(ref[m])
    d = abs(z-ref[m])
    e = d/abs(ref[m])
    # A nearby unintended root is a failure even if its own residual is small.
    nearest = min(ref,key=lambda q: abs(z-ref[q]))
    observed = [float(r[q]) for q in ("f","gamma","tau","f_error","tau_error","abs_error","rel_error")]
    np.testing.assert_allclose(observed,[f,g,t,abs(f-f0),abs(t-t0),d,e],atol=2e-10,rtol=0)
    assert int(r["nearest"])==nearest and int(r["wrong"])==int(nearest!=m)
    assert int(r["success"])==int(nearest==m and e<=.01)

# Use a Wilson score interval for the binomial success probability, including zero wins.
def bounds(k,n):
    z = NormalDist().inv_cdf(.975)
    p = k/n
    offset = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return (p+z*z/(2*n)+np.array([-offset,offset]))/(1+z*z/n)
def col(rows0,field):
    return np.array([float(r[field]) for r in rows0])

# Validate both intermediate and terminal errors before pooling independent seeds.
for row in histories+runs:
    score_check(row)
sets = defaultdict(list)
for r in runs:
    sets[group(r)].append(r)

# Rebuild summary statistics from all runs and compare with the stored aggregate.
def group_stats(config):
    records = sets[config]
    win,n = int(sum(col(records,"success"))),len(records)
    assert sorted(int(r["seed"]) for r in records)==list(opt.SEEDS)
    archived = next(r for r in summaries
                    if (r["method"],int(r["mode"]),int(r["budget"]),float(r["noise"]))==config)
    ends = bounds(win,n)
    np.testing.assert_allclose(ends,[float(archived[q]) for q in ("ci_low","ci_high")],atol=1e-14)
    assert int(archived["wins"])==win
    # Use absolute errors in physical units alongside the relative complex error.
    columns = ("f_error","tau_error","abs_error","rel_error")
    medians = [np.median(col(records,q)) for q in columns]
    np.testing.assert_allclose(medians,[float(archived["median_"+q]) for q in columns])
    m,mode,_,_ = config
    wins2 = sum(float(r["rel_error"])<=.02 and not int(r["wrong"]) for r in records)
    f,t,d,e = medians
    return (mode,names[m],f"{f:.3f}",f"{t:.4f}",f"{d:.5f}",f"{100*e:.2f}%",
            f"{win}/{n}",f"{100*max(0,ends[0]):.0f}–{100*min(1,ends[1]):.0f}%",
            f"{wins2}/{n}",int(sum(col(records,"wrong"))))
headers = ["Mode","Method","E_f Hz","E_τ ms","E_Ω","e","≤1%","95% CI","≤2%","Wrong"]
for budget in (lo,hi):
    show_table(headers,[group_stats((method,m,budget,0)) for m in modes for method in opt.METHODS],
               f"Aer · {budget:,} shots per run · ideal readout · 2q Pauli or 3q ancilla")

# %% [markdown]
# ### 16 · Convergence, spread and shot efficiency
#
# A low measured cost can occur by chance. We therefore track the independently scored relative frequency error at each checkpoint. At checkpoint $i$ we plot
#
# $$
# X_i=\operatorname{median}_s\left[17\sum_{j=1}^{i}S_{s,j}\right],\qquad
# Y_i=100\operatorname{median}_s[e_{s,i}].
# $$
#
# Here $s$ indexes seeds, and the checkpoint sum starts at one. Bands span the 25th to 75th percentiles. Adaptive paths need different cumulative shots at the same checkpoint, so horizontal positions use the median spend. Lines connect checkpoints for readability. They add no intermediate trials.
#
# For shot accounting we report $\hat p_{\mathrm{success}}10^6/S_{\rm tot}$, the observed number of successful endpoints per million shots. This descriptive ratio can be quite unstable with 12 seeds.
#
# A trajectory may enter the tolerance band and leave it. We count a lost success when $\max_i I_i=1$ but $I_{10}=0$, with $I_i$ the success indicator at checkpoint $i$. Because the test uses the reference, an earlier visit is a retrospective diagnostic. It cannot serve as a stopping rule.

# %%
# Group trajectories by experimental setting and checkpoint while retaining the starting
# point.
colors = {"pauli":rust,"ancilla":teal,"adaptive":blue,"spsa":"#84528B"}
styles = {"pauli":"o","ancilla":"s","adaptive":"^","spsa":"D"}
segments = defaultdict(list)
for row in histories:
    segments[group(row),int(row["step"])].append(row)

# Keep a common denominator of twelve seeds, even for paths that later leave the target.
def checkpoint(method,m,budget,i):
    block = segments[(method,m,budget,0),i]
    assert len(block)==len(opt.SEEDS)
    return (np.median(col(block,"shots"))/1000,*np.quantile(100*col(block,"rel_error"),[.25,.5,.75]))

# Compare errors at cumulative shot counts, including the cost of each monitor.
fig,axes = plt.subplots(2,2,figsize=(10,6.6),dpi=99,sharey=True,layout="constrained")
for j,m in enumerate(modes):
    for i,budget in enumerate((lo,hi)):
        ax = axes[j,i]
        for method in opt.METHODS:
            x,y1,y,y3 = np.array([checkpoint(method,m,budget,t) for t in range(11)]).T
            ax.fill_between(x,y1,y3,color=colors[method],alpha=.10)
            ax.plot(x,y,marker=styles[method],color=colors[method],ms=4,lw=1.5,label=names[method])
        ax.axhline(1,ls="--",color=ink,lw=.9)
        ax.set_yscale("log")
        ax.set_title(f"{m}   ·   {budget:,} shots",loc="left",fontsize=11)
        ax.grid(axis="y")
        if not i:
            ax.set_ylabel("Relative error e (%)")
        if j:
            ax.set_xlabel("Cumulative shots (thousands)")
fig.suptitle("Qiskit Aer · ideal readout · 2q Pauli and 3q ancilla · 12 seeds · dashed line at 1%",weight="bold")
fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=4)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# Normalize the empirical success rate by total shots for each schedule.
def efficiency(m,b,method):
    group0 = sets[method,m,b,0]
    return np.mean(col(group0,"success"))*1e6/b
show_table(["Mode","Budget",*[names[m] for m in opt.METHODS]],
           [[m,f"{b:,}",*[f"{efficiency(m,b,method):.3f}" for method in opt.METHODS]]
            for m in modes for b in (lo,hi)],"Successful endpoints per million ideal shots")

# Count visits lost after an earlier success separately from terminal hits.
diagnostics = rows(exp/"diagnostics.csv")
visits = []
for r in diagnostics:
    method,m,budget,noise = r["method"],int(r["mode"]),int(r["budget"]),float(r["noise"])
    g = (method,m,budget,noise)
    ever = {int(h["seed"]) for i in range(1,11) for h in segments[g,i] if int(h["success"])}
    end = {int(h["seed"]) for h in sets[g] if int(h["success"])}
    assert end<=ever
    assert (len(ever),len(ever-end),len(end))==tuple(int(r[q]) for q in ("ever","lost","success"))
    if budget==hi and not noise:
        visits.append([m,names[method],len(ever),len(ever-end),len(end)])
show_table(["Mode","Method","Reached ≤1%","Lost by end","Final successes"],visits,
           "Ideal high budget · 12 trajectories per row · 10 monitored checkpoints")

# %% [markdown]
# ### 17 · Stress the readout
#
# In the high-budget stress test each measured bit flips with probability $\epsilon=0.01$ in either direction. A noisy ancilla zero has probability $p'_0=\epsilon+(1-2\epsilon)p_0$, so
#
# $$
# \mathbb E[\widehat C_{\rm aux}^{\,\prime}]=4\epsilon+(1-2\epsilon)C,
# \quad \operatorname{Var}(\widehat C_{\rm aux}^{\,\prime})=
# 16p'_0(1-p'_0)/S.
# $$
#
# Even where $C=0$, the expected estimate is 0.04. A common offset cancels in a paired difference, but the variance near a root increases. For a Pauli string of non-identity weight $w$, independent flips scale its mean by $(1-2\epsilon)^w$. This changes the relative weight of single-qubit and two-qubit terms.
#
# We report both affected methods without error mitigation. There are no gate errors, coherence times, leakage or correlated effects in this model. It is a sensitivity test.

# %%
# Compare paired estimates with the same high budget under independent 1% readout flips.
show_table(headers,[group_stats((method,m,hi,.01)) for m in modes for method in ("pauli","ancilla")],
           f"Aer · independent 1% readout errors · {hi:,} shots per search")

# Relate the residual floor to the observed fraction of clicks.
stats0 = []
for m in modes:
    for noise in (0,.01):
        subset = sets["ancilla",m,hi,noise]
        measured = col(subset,"final_k")/col(subset,"final_shots")
        counts = int((measured==0).sum())
        failed = int(((measured==0)&(col(subset,"success")==0)).sum())
        stats0.append((m,f"{100*noise:.0f}%",f"{np.median(measured):.6g}",counts,failed))
show_table(["Mode","Flip rate","Median k/S","k = 0","k = 0 and failed"],stats0,
           "3q uniform ancilla · 9,216 shots per final monitor · 12 seeds")

# %% [markdown]
# ### 18 · Circuit depth and computational cost
#
# We recompile the initial-point circuits with basis $\{R_z,\sqrt X,X,\mathrm{CX}\}$, optimization level 1, all-to-all connectivity and transpiler seed 19. Depth includes the final measurement. Each query uses either nine basis circuits or one dilation. With $G_j$ CNOT gates in a circuit, a rough execution cost is
#
# $$
# N_{\mathrm{CX}}\simeq \sum_j S_jG_j.
# $$
#
# This extrapolation assumes that the initial decomposition is representative. A dense dilation needs extra classical work at every trial. The first two search campaigns use a dense unitary instruction in Aer. Section 26 introduces a third campaign that compiles every query.
#
# The archived wall times include simulation, classical preprocessing and optimizer updates for each search. Compilation diagnostics are separate. Cache state, concurrent processes, start-up and simulator implementation all affect timings. In particular, `qnm` can construct and cache a whole mode sequence on first use. These figures do not measure quantum speedup.

# %%
# Compile the starting circuits before reading out their resource counts.
resources = rows(exp/"resources.csv")
def compile_start(m):
    x = opt.init(m)
    measurements = [("Z",opt.ancilla_circuit(opt.matrix(x),x[2:]))]
    measurements += list(zip(rd.BASES,rd.measurement_circuits(x[2:])))
    # Check recorded depth and entangling operations for each measurement setting.
    for basis,circuit in measurements:
        built = qiskit.transpile(circuit,basis_gates=["rz","sx","x","cx"],
                                 optimization_level=1,seed_transpiler=19)
        saved = next(r for r in resources if int(r["mode"])==m and r["basis"]==basis)
        assert [built.num_qubits,built.depth(),built.count_ops()["cx"]]==[
            int(saved[q]) for q in ("qubits","depth","cx")]
for m in modes:
    compile_start(m)

# Keep the cost of compiling distinct settings separate from repeated shot execution.
compilation = []
for m in modes:
    for kind in ("pauli","ancilla"):
        records = [r for r in resources if int(r["mode"])==m and r["readout"]==kind]
        depths = col(records,"depth").astype(int)
        gates = col(records,"cx").astype(int)
        assert len(set(gates))==1
        compilation.append((m,kind,records[0]["qubits"],len(records),"–".join(map(str,sorted(set([min(depths),max(depths)])))),
                            gates[0],f"{hi*gates[0]:,}"))
show_table(["Mode","Readout","Qubits","Settings","Depth range","CX/circuit","Est. CX at high budget"],
           compilation,"Resources at the common starting points")

# Contrast recorded solver wall times on the original machine, including simulator
# overhead.
times = []
for m in modes:
    for label,file in (("qnm","references"),("Statevector BFGS","baseline")):
        r = next(r for r in rows(exp/(file+".csv")) if int(r["mode"])==m)
        times.append((m,label,f"{float(r['seconds']):.3f}","—","—"))
    for name in opt.METHODS:
        def elapsed(b,eps):
            records = sets.get((name,m,b,eps),[])
            return f"{np.median(col(records,'seconds')):.3f}" if records else "—"
        times.append((m,names[name],elapsed(lo,0),elapsed(hi,0),elapsed(hi,.01)))
show_table(["Mode","Solver","Exact or 97,920","1,566,720","1,566,720 · 1% flips"], times,
           "Recorded seconds per search · single exact runs and medians for sampled searches")

# %% [markdown]
# ### 19 · A separate replication and three controls
#
# The first campaign used twelve random seeds per setting. We retain those results, then test the high-budget paired search with **48 new seeds per mode and condition**. We do not pool the two campaigns. The spin, detector-frame mass, starting points, end criterion, step schedule and shot budget remain fixed. All five methods take ten steps of sixteen probes and one monitor,
#
# $$
# N_{\mathrm{runs}}=2\times5\times48,\qquad
# N_{\mathrm{queries}}=170N_{\mathrm{runs}},\qquad
# N_{\mathrm{shots}}=9216N_{\mathrm{queries}}.
# $$
#
# The ideal **ancilla** and **Pauli** arms repeat the paired optimizer in section 12. The **identity** control replaces $L=R^+$ with $L=I_8$ in both the probes and the update. Thus $\ell_j$ is simply the $j$th unit vector. We leave the gains and limits unchanged. This tests the contribution of the preconditioner within this fixed procedure. It cannot determine the best performance after separately tuning the unpreconditioned method.
#
# The **flip** and **vote** arms apply 1% independent symmetric readout errors to each measured bit. Both use $L=R^+$. The former reads one bit. The latter uses three bits per shot and adds two qubits. Step decisions in every arm use only sampled costs. Inputs for calculating the preconditioner and the common local starting points have the same limitations as before.

# %%
# The replication uses five arms to isolate preconditioning, estimator and readout
# effects.
import replicate as rp
repdir = Path("replication")
armname = {"ancilla":"Ancilla", "pauli":"Pauli", "identity":"Identity",
           "flip":"Flip", "vote":"Vote"}
qubit_n = dict(ancilla=3, pauli=2, identity=3, flip=3, vote=5)
arm_label = {a:f"{qubit_n[a]}q {armname[a]}" for a in rp.ARMS}

# Check that replicated paths have the original high shot budget and disjoint random
# streams.
plan = set(rp.settings())
assert rp.BUDGET==hi and rp.Q==9216 and len(plan)==480 and set(rp.SEEDS).isdisjoint(opt.SEEDS)
fresh_jobs = {rp.seed_for(*cfg,j) for cfg in plan for j in range(20)}
assert len(fresh_jobs)==20*len(plan) and fresh_jobs.isdisjoint(job_ids)
assert all(j%256==0 for j in fresh_jobs)
print(f"New seeds {min(rp.SEEDS)}–{max(rp.SEEDS)} · {len(plan)} runs · "
      f"{170*len(plan):,} queries · {len(plan)*rp.BUDGET:,} simulated shots")

# Report the number of wires including both voting ancillas.
show_table(["Arm","Preconditioner","Settings/query","Bits/shot","Flip rate/bit"],
           [[arm_label[a],"Identity" if a=="identity" else "R pseudoinverse",
             9 if a=="pauli" else 1,{"vote":3,"pauli":2}.get(a,1),
             "1%" if a in ("flip","vote") else "0%"] for a in rp.ARMS],
           "Independent Aer jobs · 9,216 shots per query · 1,024 shots in each Pauli basis")

# %% [markdown]
# ### 20 · Run the five-qubit search and decode the measured bits
#
# Let $|\phi_0\rangle=B|\psi\rangle$ and $|\phi_1\rangle=\sqrt{I-B^\dagger B}|\psi\rangle$ be the unnormalized system vectors from the dilation. Two CNOT gates, controlled by $q_2$ and targeting fresh $q_3$ and $q_4$, extend the output to
#
# $$
# |000\rangle|\phi_0\rangle+|111\rangle|\phi_1\rangle .
# $$
#
# The three bits carry the same computational-basis outcome before readout. They are correlated and give one vote per shot. There is no copying of arbitrary states. For independent bit flips with probability $\epsilon$, a majority error requires at least two flips,
#
# $$
# \epsilon_{\rm maj}=3\epsilon^2(1-\epsilon)+\epsilon^3=3\epsilon^2-2\epsilon^3,
# \qquad
# p_{\rm decoded}=\epsilon_{\rm maj}+(1-2\epsilon_{\rm maj})C/4.
# $$
#
# For a histogram $n_b$ of three-bit strings, the optimizer receives
#
# $$
# k_{\rm maj}=n_{000}+n_{001}+n_{010}+n_{100},\qquad
# \widehat C_{\rm maj}=4k_{\rm maj}/S .
# $$
#
# At an ideal residual zero the expected number of decoded zero outcomes is $S\epsilon_{\rm maj}$. Voting reduces this floor for independent readout errors. An earlier error on the control can propagate to both targets. Ideal gates are assumed throughout the five-arm searches.
#
# We now run the overtone search with the first new seed and rebuild every vote from the eight bins. This repeats an archived configuration. The replay shots are excluded from the ensemble total.

# %%
# Decode all three measured bits. Majority zero means at most one observed one.
bitkeys = ["v"+format(i,"03b") for i in range(8)]
def vote_hist(r):
    bins = [int(r[q]) for q in bitkeys]
    assert sum(bins)==rp.Q
    k = sum(bins[j] for j in (0,1,2,4))
    assert k==int(r["k"]) and int(r["one"])==rp.Q-k and float(r["cost"])==4*k/rp.Q
    return bins

# Under independent flips the vote fails if exactly two or all three readouts flip.
flip_probability = .01
eff_flip = 3*flip_probability**2-2*flip_probability**3
print(f"Effective independent flip probability {eff_flip:.6f}  ·  "
      f"Expected k at C = 0  {rp.Q*eff_flip:.3f}  ·  Mean cost floor {4*eff_flip:.6f}")

# Simulate one complete 221 search and reconstruct its first update from the decoded
# counts.
live_vote = {}
for m in (221,):
    h5,r5,_ = rp.run("vote",m,min(rp.SEEDS))
    assert len(h5)==11 and len(r5)==170 and h5[-1]["shots"]==hi
    live_vote[m] = [vote_hist(r) for r in r5]
    _,first_update = opt.paired(opt.init(m),0)
    recovered = first_update([4*r["k"]/rp.Q for r in r5[:16]])
    np.testing.assert_allclose(recovered,[h5[1][k] for k in fields],atol=1e-14,rtol=0)

# Show how the eight-bin monitor changes over successive rounds.
show_table(["Mode","Step",*[k[1:] for k in bitkeys],"Majority 0"],
           [[m,i,*live_vote[m][17*i-1],sum(live_vote[m][17*i-1][q] for q in (0,1,2,4))]
            for m in live_vote for i in (1,5,10)],
           "5q vote · seed 301 · 1% errors per bit · 9,216 shots in each monitor batch")

# %% [markdown]
# ### 21 · Reconstruct the fresh outcomes
#
# One seed is a full trajectory. The 170 queries in that trajectory are dependent because each update changes the later states. The binary outcome for seed $s$ is
#
# $$
# I_s=\mathbf 1\{e_{s,10}\leq0.01\}
# \mathbf 1\{\mathrm{nearest}(\Omega_{s,10})=\mathrm{target}\},
# \qquad \widehat p=\frac{1}{48}\sum_{s=301}^{348} I_s.
# $$
#
# We score the last point against the references after each run. Medians include unsuccessful runs. The script below checks the records and all 170 histograms of the live replay. Wilson intervals describe the success probability across independent seeds for this fixed search.

# %%
# Join replication endpoints to the complete set of trajectories by arm, mode and seed.
new_runs = rows(repdir/"runs.csv")
new_steps = rows(repdir/"history.csv")
new_summary = rows(repdir/"summary.csv")
def new_key(r):
    return r["arm"],int(r["mode"]),int(r["seed"])
assert len(new_runs)==len(plan) and {new_key(r) for r in new_runs}==plan
assert len(new_steps)==11*len(new_runs)
new_groups,new_paths = defaultdict(list),defaultdict(list)
for r in new_runs:
    score_check(r)
    assert int(r["shots"])==hi and int(r["queries"])==170
    new_groups[new_key(r)[:2]].append(r)

# Sort each path by step and check the common initial coordinates and shot schedule.
for r in new_steps:
    new_paths[new_key(r)].append(r)
assert set(new_paths)==plan
for cfg,path in new_paths.items():
    path.sort(key=lambda r:int(r["step"]))
    assert [int(r["shots"]) for r in path]==[17*rp.Q*i for i in range(11)]
    np.testing.assert_allclose([float(path[0][q]) for q in fields],opt.init(cfg[1]),atol=1e-12)

# Verify that the fresh five-qubit replay reproduced every stored vote histogram.
rechecked = 0
with gzip.open(repdir/"counts-vote.csv.gz","rt",newline="") as src:
    for row in csv.DictReader(src):
        if new_key(row)==("vote",221,min(rp.SEEDS)):
            assert vote_hist(row)==live_vote[221][int(row["query"])-1]
            rechecked += 1
assert rechecked==170
print(f"Verified {len(new_runs)} endpoints, {len(new_steps)} checkpoints including starts,"
      f" and {rechecked} replayed three-bit histograms.")

# Compute errors and success intervals across all 48 independent seeds per cell.
def replication_metrics(arm,m):
    subset = new_groups[arm,m]
    record = next(r for r in new_summary if r["arm"]==arm and int(r["mode"])==m)
    wins = int(sum(col(subset,"success")))
    n = len(subset)
    assert n==48 and wins==int(record["wins"])
    ci = bounds(wins,n)
    np.testing.assert_allclose(ci,[float(record[q]) for q in ("ci_low","ci_high")],atol=1e-13)
    columns = ("f_error","tau_error","abs_error","rel_error")
    medians = [np.median(col(subset,q)) for q in columns]
    np.testing.assert_allclose(medians,[float(record["median_"+q]) for q in columns])
    f,t,d,e = medians
    return (m,arm_label[arm],f"{wins}/{n}",f"{100*wins/n:.1f}%",
            f"{100*max(0,ci[0]):.1f}–{100*min(1,ci[1]):.1f}%",
            f"{f:.3f}",f"{t:.4f}",f"{d:.5f}",f"{100*e:.3f}%",record["wrong"])
show_table(["Mode","Arm","Wins","Rate","95% CI","E_f Hz","E_τ ms","E_Ω","e","Wrong"],
           [replication_metrics(a,m) for m in modes for a in rp.ARMS],
           "New seeds only · 1,566,720 shots per run · median errors and nearest-label warnings")

# %% [markdown]
# ### 22 · Compare methods with independent simulation streams
#
# The replicate labels run from 301 to 348 in each arm, but individual simulation streams are independent across arms. For two success rates $\hat p_A,\hat p_B$ with Wilson intervals $[l_A,h_A]$ and $[l_B,h_B]$, the [Newcombe interval](https://pubmed.ncbi.nlm.nih.gov/9595617/) for $\Delta=\hat p_A-\hat p_B$ uses
#
# $$
# \begin{aligned}
# \Delta_{\rm low}&=\Delta-\sqrt{(\hat p_A-l_A)^2+(h_B-\hat p_B)^2},\\
# \Delta_{\rm high}&=\Delta+\sqrt{(h_A-\hat p_A)^2+(\hat p_B-l_B)^2}.
# \end{aligned}
# $$
#
# The sign follows the order in each row. Positive values favor the first arm. The intervals are marginal 95% intervals without adjustment across comparisons. They are descriptive and share some of their underlying runs. An interval crossing zero leaves the direction of the difference uncertain.

# %%
# Compute independent-arm contrasts, so matching seed labels do not imply paired samples.
contrasts = rows(repdir/"contrasts.csv")
def success_and_bounds(arm,m):
    samples = col(new_groups[arm,m],"success")
    return samples.mean(),*bounds(samples.sum(),len(samples))

# Combine opposing Wilson limits to get asymmetric uncertainty on a difference.
def contrast(a,b,m):
    pa,la,ha = success_and_bounds(a,m)
    pb,lb,hb = success_and_bounds(b,m)
    change = pa-pb
    return np.array([change,change-np.hypot(pa-la,hb-pb),change+np.hypot(ha-pa,pb-lb)])
pairs = [("ancilla","pauli"),("ancilla","identity"),("ancilla","flip"),("vote","flip"),("ancilla","vote")]

# Plot zero as the reference for no observed change in success rate.
fig,ax = plt.subplots(figsize=(9.5,4.0),dpi=96,layout="constrained")
for m,shift,color,mark in [(220,-.13,teal,"o"),(221,.13,blue,"D")]:
    for j,(a,b) in enumerate(pairs):
        point = contrast(a,b,m)
        stored = next(r for r in contrasts if (r["a"],r["b"],int(r["mode"]))==(a,b,m))
        np.testing.assert_allclose(point,[float(stored[q]) for q in ("delta","low","high")],atol=1e-13)
        delta,left,right = 100*point
        ax.errorbar(delta,j+shift,xerr=[[delta-left],[right-delta]],color=color,fmt=mark,
                    capsize=3,lw=1.8,ms=5,label=str(m) if not j else None)
ax.set(yticks=np.arange(len(pairs)),yticklabels=[f"{arm_label[a]}  −  {arm_label[b]}" for a,b in pairs],
       ylim=(len(pairs)-.5,-.5),xlabel="Difference in final success rates (percentage points)")
ax.grid(axis="x")
ax.axvline(0,color=ink,lw=1.1,ls="--")
ax.set_title("Paired updates · Aer · 48 seeds per arm · 1,566,720 shots per run",fontsize=11)
fig.legend(*ax.get_legend_handles_labels(),loc="outside lower center",ncols=2)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 23 · Follow success through the ten checkpoints
#
# At each step $i$ we count how many of the 48 trajectories fall inside the acceptance region,
#
# $$
# P_i=\frac{1}{48}\sum_s I_{s,i},\qquad
# N_{\mathrm{lost}}=\sum_s \mathbf 1\{\max_i I_{s,i}=1,\ I_{s,10}=0\}.
# $$
#
# Every method spends $17\times9216=156{,}672$ shots per step. Only the recorded checkpoints are evaluated. A useful search should both reach the region and remain there. The table also reports how often a final monitor returned $k=0$ despite a failed endpoint. Pauli estimates have no corresponding zero-bit variable.

# %%
# Compare the full time course of each estimator on the same checkpoint grid.
new_colors = {"ancilla":teal,"pauli":rust,"identity":"#687684","flip":"#96517B","vote":blue}
new_markers = {"ancilla":"o","pauli":"^","identity":"s","flip":"x","vote":"D"}
retained = []
fig,axes = plt.subplots(1,2,figsize=(10,3.8),dpi=96,sharey=True,layout="constrained")
for ax,m in zip(axes,modes):
    # Track the first entry and final state separately to count later departures.
    for a in rp.ARMS:
        paths0 = [new_paths[a,m,seed] for seed in rp.SEEDS]
        hits = np.stack([col(p,"success") for p in paths0]).astype(bool)
        current = hits[:,-1]
        visited = hits.any(axis=1)
        lost = visited & ~current
        record = next(r for r in new_summary if (r["arm"],int(r["mode"]))==(a,m))
        assert [int(record[k]) for k in ("ever","lost","wins")]==[visited.sum(),lost.sum(),current.sum()]
        zero_count = failed_count = "—"
        if a!="pauli":
            zero = np.array([int(p[-1]["k"])==0 for p in paths0])
            zero_count,failed_count = zero.sum(),(zero & ~current).sum()
        retained.append([m,arm_label[a],visited.sum(),lost.sum(),current.sum(),zero_count,failed_count])
        ax.plot(np.arange(11),100*hits.mean(axis=0),marker=new_markers[a],ms=4,color=new_colors[a],
                lw=1.6,label=arm_label[a])
    ax.set(title=f"Mode {m}",xlabel="Checkpoint",xticks=np.arange(11),ylim=(-3,103))
    ax.grid(axis="y")
axes[0].set_ylabel("Inside 1% region (%)")
fig.suptitle("Aer · paired updates · 48 fresh seeds · 156,672 shots per checkpoint",weight="bold")
fig.legend(*axes[0].get_legend_handles_labels(),loc="outside lower center",ncols=5)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# Tabulate terminal accuracy rather than selecting the best checkpoint retrospectively.
show_table(["Mode","Arm","Ever","Lost","Final","Zero count","Zero and failed"],retained,
           "Threshold crossings and final monitor counts · 48 runs per row")

# %% [markdown]
# ### 24 · Compare with direct solution of the reduced problem
#
# On a four-by-four matrix a practical classical baseline is the two-dimensional system
#
# $$
# \Re\det T(u-iv)=0,\qquad \Im\det T(u-iv)=0.
# $$
#
# We use the same frequency starts as the shot-based searches. The archived comparison measures twenty solves per method and mode with warmed kernels. It alternates method order and clears the matrix cache before each timing. Its two-qubit BFGS comparator also optimizes six state angles and uses the exact simulator gradient. The timings are local measurements of specific implementations. The spread in timings reflects repeat measurements on one machine.
#
# For the shot-based runs the initial compiled circuits show how costs differ even when $S_{\rm tot}$ agrees. Gate counts can change as the parameters change. Simulator time also depends on batching and CPU load.

# %%
# Solve the reduced scalar problem at the identical cutoff to check the classical
# baseline.
timing = rows(repdir/"classical.csv")
for m in modes:
    direct = rd.check_depth(chi,start[m],192,12)
    assert abs(direct-ref[m])<1e-10
show_table(["Mode","Method","Repeats","Median ms","Middle 50% ms","Calls","|ΔΩ|"],
           [[r["mode"],r["method"],r["n"],f"{float(r['median_ms']):.3f}",
             f"{float(r['q25_ms']):.3f}–{float(r['q75_ms']):.3f}",r["nfev"],f"{float(r['abs_error']):.2e}"]
            for r in timing],"Warm classical determinant and exact statevector searches · no shots")

# Separate circuit resources by readout. The classical preconditioner needs no extra
# qubit.
rsc = rows(repdir/"resources.csv")
def new_resources(arm):
    readout = arm if arm in ("pauli","vote") else "ancilla"
    group0 = [r for r in rsc if r["readout"]==readout]
    def distinct(field):
        return "–".join(str(k) for k in sorted({int(r[field]) for r in group0}))
    return [arm_label[arm],distinct("depth"),distinct("cx"),9 if arm=="pauli" else 1,
            *[f"{np.median(col(new_groups[arm,m],'seconds')):.3f}" for m in modes]]
show_table(["Arm","Depth range","CX/circuit","Settings","220 seconds","221 seconds"],
           [new_resources(a) for a in rp.ARMS],
           "Compiled start resources · median Aer search times across the 48 new seeds")

# %% [markdown]
# ### 25 · How well can a noisy circuit distinguish two fixed states?
#
# The five-arm optimizer comparison uses ideal gates. A separate density-matrix calculation examines **fixed circuits only**. Following each compiled CNOT on qubits $A,B$, we apply a two-qubit depolarizing channel
#
# $$
# \mathcal D_\lambda(\rho)=(1-\lambda)\rho+
# \lambda\left(\frac{I_{AB}}{4}\otimes\operatorname{Tr}_{AB}\rho\right).
# $$
#
# Qiskit Aer gives the output populations. We then apply independent readout flips analytically and decode the majority for the five-qubit circuit. Compare a BFGS solution with the best singular vector at $1.05u-iv$ as in section 9. With zero probabilities $p_f$ and $p_d$ for the fitted and detuned states, the table gives the modeled separation
#
# $$
# Z_S=\frac{p_d-p_f}
# {\sqrt{[p_f(1-p_f)+p_d(1-p_d)]/S}},\qquad S=9216 .
# $$
#
# This ratio uses the binomial standard deviation expected for that shot count. The underlying populations were calculated without sampling. It measures separation relative to sampling noise, with no hypothesis test. The two circuits can have different systematic biases. A larger raw gap might therefore coexist with poorer discrimination.

# %%
# Compare two fixed input states to isolate gate and assignment noise before optimizing.
stress = rows("gates/stress.csv")
def modeled_separation(r):
    pfit,pdet = float(r["p_fit"]),float(r["p_detuned"])
    # Add independent binomial variances to express separation in standard deviations.
    return (pdet-pfit)/np.sqrt((pfit*(1-pfit)+pdet*(1-pdet))/rp.Q)
for r in stress:
    assert np.isclose(modeled_separation(r),float(r["z_9216"]),rtol=1e-10)
def stress_value(m,readout,dep,flip):
    row = next(r for r in stress if (int(r["mode"]),r["readout"],float(r["dep"]),float(r["flip"]))
               ==(m,readout,dep,flip))
    return f"{modeled_separation(row):.3f}"

# Report both modes at matched per-CNOT and per-bit noise strengths.
show_table(["Per-CX λ","Per-bit ε","220 · 3q","220 · 5q","221 · 3q","221 · 5q"],
           [[f"{dep:.3f}",f"{error:.0%}",*[stress_value(m,a,dep,error) for m in modes
             for a in ("ancilla","vote")]] for error in (0,.01) for dep in (0,.001,.005)],
           "Aer density matrix · fixed states · modeled separation at 9,216 shots per candidate")

# %% [markdown]
# ### 26 · Compile and sample every query in a new search
#
# The fixed-state calculation cannot tell us how a noisy decision affects the next probe. We therefore repeat **the entire ten-step optimization** for 20 independent seeds in each combination of two modes, two readouts, three gate channels and two bit-flip probabilities,
#
# $$
# \lambda\in\{0,0.001,0.005\},\qquad \epsilon\in\{0,0.01\},\qquad
# N_{\mathrm{runs}}=2\cdot2\cdot3\cdot2\cdot20=480.
# $$
#
# The starts, classical QR preconditioner, query budget and endpoint rule are unchanged. Each circuit uses the same unrestricted-connectivity compiler as section 18. The density-matrix simulator applies the channel from section 25 after **every** CNOT, including both gates that distribute a vote. We then apply independent symmetric readout errors to each measured bit.
#
# Here $\lambda$ is [Aer's depolarization parameter](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.noise.depolarizing_error.html). A two-qubit realization as a Pauli mixture assigns $\lambda/16$ to each of the fifteen nonidentity Pauli products. Their total probability is $15\lambda/16$. The parameter is a model input. We use no hardware calibration, routing constraint, qubit relaxation, leakage or correlated readout model.
#
# **What is being minimized now?** Let $p_{\lambda,\epsilon}(x)$ denote the probability of a decoded zero after the noisy compiled circuit at parameters $x$. We use
#
# $$
# k\sim\operatorname{Binomial}(S,p_{\lambda,\epsilon}),\qquad
# \widehat C=\frac{4k}{S},\qquad
# \mathbb E[\widehat C]=4p_{\lambda,\epsilon},\qquad
# \operatorname{Var}(\widehat C)=\frac{16p_{\lambda,\epsilon}(1-p_{\lambda,\epsilon})}{S}.
# $$
#
# With noisy gates this mean can differ from the ideal squared residual, even after correcting a constant readout offset. An error before the vote can change all three measured bits together. The independent-flip expression in section 20 describes the readout part alone.
#
# We rerun the five-qubit 221 search for seed 501 at $\lambda=0.001$ and $\epsilon=0.01$. The simulator returns histograms. Each step uses the sixteen sampled probe costs, and the seventeenth query measures the new point without selecting it. The table shows these monitor batches. The repeated search is already counted once in the third campaign.

# %%
# Define the compiled-noise grid and check that no simulation stream overlaps the earlier
# runs.
import lzma
import gate_search as gs
gate_dir = Path("gate_runs")
gate_plan = set(gs.settings())
gate_jobs = {gs.seed_for(*cfg,j) for cfg in gate_plan for j in range(20)}
assert len(gate_plan)==480 and len(gate_jobs)==20*len(gate_plan)
assert gate_jobs.isdisjoint(job_ids | fresh_jobs) and all(j%256==0 for j in gate_jobs)

# Recompile and sample a complete five-qubit path under both gate and readout noise.
gate_demo = ("vote",221,.001,.01,501)
live_h,live_q,_ = gs.run(*gate_demo)
assert len(live_h)==11 and len(live_q)==170 and live_h[-1]["shots"]==hi
live_bins = [vote_hist(row) for row in live_q]

# For each round use only its 16 measured probes to reconstruct the next point.
for i in range(10):
    point = np.array([live_h[i][field] for field in fields])
    positions,rule = opt.paired(point,i)
    probes = live_q[17*i:17*i+16]
    np.testing.assert_allclose(positions,[[q[f] for f in fields] for q in probes],atol=1e-12,rtol=0)
    update = rule([4*q["k"]/gs.Q for q in probes])
    np.testing.assert_allclose(update,[live_h[i+1][f] for f in fields],atol=1e-12,rtol=0)
show_table(["Step","Total shots","u","v","k","4k/S","Depth","CX"],
           [[r["step"],f"{r['shots']:,}",f"{r['u']:.6f}",f"{r['v']:.6f}",r["k"],
             f"{r['cost']:.6f}",q["depth"],q["cx"]] for r,q in zip(live_h[1:],live_q[16::17])],
           "Compiled 5q vote · 221 · Aer density matrix · 9,216 shots per query · 10 verified updates")

# %% [markdown]
# ### 27 · Check all compiled histograms and resource counts
#
# The archive stores the depth and CNOT count of every compiled probe and monitor. For a circuit $j$ executed with $S_j$ shots, $b_j$ measured bits and $g_j$ CNOT gates, two distinct resource totals are
#
# $$
# B_{\rm bits}=\sum_j S_j b_j,\qquad
# N_{\mathrm{CX}}^{\rm nominal}=\sum_j S_jg_j.
# $$
#
# These counts describe the logical workload under repeated execution of the recorded circuits. They are not a measure of how many operations a classical density-matrix simulator performed internally. Every voter reads three bits and returns one decoded result per shot. The two readouts spend the same number of shots.
#
# We stream the two compressed tables, check the per-query costs and circuit seeds, and verify that the freshly simulated vote search gives the recorded eight-bin histograms. Separate tables retain the two earlier campaigns. The totals below exclude their earlier fixed-state readout study and all notebook replays. Section 31a also reports a separate first-step budget test.

# %%
# Index each raw query by noise level, readout design, target and seed.
def gkey(r):
    return r["readout"],int(r["mode"]),float(r["dep"]),float(r["flip"]),int(r["seed"])
gate_ledger = Counter()
gate_bounds = defaultdict(lambda:{"depth":Counter(),"cx":Counter()})
monitor_k = {}
first_counts = defaultdict(list)

# Stream each compressed ledger and verify the monitor position and simulator job
# metadata.
for a in gs.READOUTS:
    with lzma.open(gate_dir/f"counts-{a}.csv.xz","rt",newline="") as src:
        for record in csv.DictReader(src):
            cfg = gkey(record)
            assert cfg[0]==a and cfg in gate_plan
            q = int(record["query"])-1
            step,ordinal = divmod(q,17)
            is_monitor = ordinal==16
            assert q==gate_ledger[cfg] and step+1==int(record["step"])
            assert record["role"]==("monitor" if is_monitor else "probe")
            assert int(record["job_seed"])==gs.seed_for(*cfg,2*step+int(is_monitor))
            assert int(record["job_index"])==(0 if is_monitor else ordinal)
            # Recompute costs from the actual shot total. The majority decoder uses all
            # eight bins.
            k = int(record["k"])
            assert int(record["eval_shots"])==k+int(record["one"])==gs.Q
            assert float(record["cost"])==4*k/gs.Q
            if a=="vote":
                bins = vote_hist(record)
                if q<16 and cfg[2] in (0.,.001) and cfg[3]==.01:
                    first_counts[cfg[1],cfg[2],gs.Q,cfg[-1]].append(k)
                if cfg==gate_demo:
                    assert bins==live_bins[q]
            if is_monitor:
                monitor_k[cfg,step+1] = k
            for metric in ("depth","cx"):
                gate_bounds[cfg[:4]][metric][int(record[metric])] += 1
            gate_ledger[cfg] += 1

# Verify completeness before estimating total gate work from the occurrence counts.
assert set(gate_ledger)==gate_plan and set(gate_ledger.values())=={170}
assert len(monitor_k)==10*len(gate_plan)
gate_shots = gs.Q*sum(gate_ledger.values())

# Count every sampled circuit at its recorded depth and CNOT count.
def gate_resources(a):
    dist = {metric:sum((b[metric] for key,b in gate_bounds.items() if key[0]==a), Counter())
            for metric in ("depth","cx")}
    shots = sum(dist["cx"].values())*gs.Q
    cx_total = sum(k*n*gs.Q for k,n in dist["cx"].items())
    def span(metric):
        return "–".join(map(str,sorted({min(dist[metric]),max(dist[metric])})))
    return (arm_label[a],f"{shots//gs.Q:,}",span("depth"),span("cx"),f"{shots:,}",
            f"{shots*(3 if a=='vote' else 1):,}",f"{cx_total:,}")
show_table(["Readout","Queries","Depth","CX/circuit","Shots","Read bits","Nominal CX"],
           [gate_resources(a) for a in gs.READOUTS],"All compiled probes and monitors · both modes")

# Sum the first three primary ensembles separately from fixed-state probes.
cohorts = [("Initial searches",len(runs),sum(ledger.values())),
           ("Replication",len(new_runs),sum(int(r["shots"]) for r in new_runs)),
           ("Compiled searches",len(gate_ledger),gate_shots)]
cohorts.append(("Total",sum(n for _,n,s in cohorts),sum(s for _,n,s in cohorts)))
show_table(["Campaign","Searches","Queries","Simulated shots"],
           [[label,f"{n:,}",f"{n*170:,}",f"{shots:,}"] for label,n,shots in cohorts],
           "First three campaigns · independent optimizations")

# %% [markdown]
# ### 28 · Endpoints under compiled gate and readout noise
#
# The two readouts now have their own compiled **zero-noise controls** at $\lambda=\epsilon=0$. Sampling still uses 9,216 shots per query. We compare each noise condition with the corresponding control in this campaign. The seed labels 501–520 identify independent streams across conditions.
#
# For each of 24 conditions we compute the endpoint success rate and median relative error
#
# $$
# \widehat P=\frac{1}{20}\sum_s I_{s,10},
# \qquad \tilde e =\operatorname{median}_s \frac{|\Omega_{s,10}-\Omega_*|}{|\Omega_*|}.
# $$
#
# The 1% criterion and nearest-reference rule are those of section 15. Whiskers give marginal 95% Wilson intervals. With 20 independent searches a single success changes the estimate by five percentage points. For a condition with zero observed successes, the interval still has a positive upper endpoint. The two markers at each gate setting are separated horizontally for clarity.

# %%
# Keep the 480 compiled-search endpoints separate from earlier ideal-gate campaigns.
gate_runs = rows(gate_dir/"runs.csv")
gate_history = rows(gate_dir/"history.csv")
gate_summary = rows(gate_dir/"summary.csv")
gate_group,gate_path = defaultdict(list),defaultdict(list)
assert len(gate_runs)==len(gate_plan) and {gkey(r) for r in gate_runs}==gate_plan
for r in gate_runs:
    score_check(r)
    gate_group[gkey(r)[:4]].append(r)

# Match monitor counts to the history and retain the prescribed step-zero point.
for r in gate_history:
    cfg = gkey(r)
    step = int(r["step"])
    assert int(r["shots"])==step*17*gs.Q
    if step:
        assert int(r["k"])==monitor_k[cfg,step]
        assert float(r["cost"])==4*int(r["k"])/gs.Q
    gate_path[cfg].append(r)
assert set(gate_path)==gate_plan
for cfg,sequence in gate_path.items():
    sequence.sort(key=lambda r:int(r["step"]))
    assert [int(r["step"]) for r in sequence]==list(range(11))
    np.testing.assert_allclose([float(sequence[0][q]) for q in fields],opt.init(cfg[1]),atol=1e-12)

# Each compiled configuration has twenty independent streams.
def gate_ci(key):
    wins = col(gate_group[key],"success")
    assert len(wins)==20
    return np.array([wins.mean(),*bounds(wins.sum(),len(wins))])

# Verify Wilson limits, circuit complexity and median errors from the full set of
# outcomes.
def gate_result(key):
    a,m,d,e = key
    data = gate_group[key]
    p,low,high = gate_ci(key)
    saved = next(r for r in gate_summary if
                 (r["readout"],int(r["mode"]),float(r["dep"]),float(r["flip"]))==key)
    np.testing.assert_allclose([p,low,high],
                               [float(saved[q]) for q in ("success_rate","ci_low","ci_high")],atol=1e-14)
    for metric,dist in gate_bounds[key].items():
        assert (min(dist),max(dist))==(int(saved[metric+"_min"]),int(saved[metric+"_max"]))
    q = ("f_error","tau_error","abs_error","rel_error","final_cost")
    f,t,dz,rel,c_final = stats = [np.median(col(data,k)) for k in q]
    np.testing.assert_allclose(stats,[float(saved["median_"+k]) for k in q],atol=1e-12)
    return [arm_label[a],f"{d:.3f}",f"{e:.0%}",f"{round(20*p)}/20",f"{f:.3f}",
            f"{t:.4f}",f"{dz:.4g}",f"{100*rel:.2f}%",f"{c_final:.4g}",saved["wrong"]]
for m in modes:
    show_table(["Readout","λ","ε","Wins","E_f Hz","E_τ ms","E_Ω","e","Final Ĉ","Wrong"],
               [gate_result((a,m,d,e)) for e in gs.FLIP for d in gs.DEP for a in gs.READOUTS],
               f"Mode {m} · medians over all endpoints · final monitor costs include channel bias")

# Split the graph by mode and assignment error to compare changes in CNOT noise.
fig,axes = plt.subplots(2,2,figsize=(9,5.1),sharey=True,dpi=92,layout="constrained")
for i,m in enumerate(modes):
    for j,e in enumerate(gs.FLIP):
        ax = axes[i,j]
        for a,color,marker,shift in [("ancilla",teal,"o",-.09),("vote",blue,"D",.09)]:
            p,low,high = 100*np.stack([gate_ci((a,m,d,e)) for d in gs.DEP]).T
            ax.errorbar(np.arange(3)+shift,p,yerr=np.maximum(0,[p-low,high-p]),color=color,
                        capsize=4,fmt=marker,ms=5,lw=1.6,label=arm_label[a])
        ax.set(ylim=(-4,104),xlim=(-.48,2.48),xticks=[0,1,2],xticklabels=["0","0.001","0.005"])
        ax.set_title(f"{m}  ·  readout flips {e:.0%}",fontsize=10)
        ax.grid(axis="y")
        if not j:
            ax.set_ylabel("Success rate (%)")
        if i:
            ax.set_xlabel("Per-CX mixing parameter λ")
fig.suptitle("Compiled paired updates · Aer density matrix · 1,566,720 shots · 20 seeds",weight="bold")
fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=2)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 29 · Separate the effects of voting, CNOT noise and assignment errors
#
# Write $P_r(\lambda,\epsilon)$ for the probability of a successful endpoint with readout $r$. Within each mode we compute three types of difference,
#
# $$
# \begin{aligned}
# \Delta_{\rm vote} &= P_{\rm vote}(\lambda,\epsilon)-P_{\rm single}(\lambda,\epsilon),\\
# \Delta_{\rm CX}^{(r)} &= P_r(\lambda,\epsilon)-P_r(0,\epsilon),\\
# \Delta_{\rm flip}^{(r)} &= P_r(\lambda,\epsilon)-P_r(\lambda,0).
# \end{aligned}
# $$
#
# The independent-stream intervals use the same Newcombe construction as section 22. We report all 40 differences in percentage points with unadjusted 95% intervals. Entries marked with a dash would compare a group to itself. The comparisons share groups and are not simultaneous confidence statements.

# %%
# Identify each comparison by its two distinct noise and readout settings.
gate_comparisons = rows(gate_dir/"contrasts.csv")
def parse_contrast(r):
    a,m,d,e = r["readout"],int(r["mode"]),float(r["dep"]),float(r["flip"])
    first = (a,m,d,e)
    other = (r["other_readout"],m,float(r["other_dep"]),float(r["other_flip"]))
    return first,other
stored_diffs = {parse_contrast(r):r for r in gate_comparisons}
used_diffs = set()

# Subtract success proportions and propagate independent Wilson uncertainties.
def pp_difference(first,second):
    if first==second:
        return "—"
    p,lp,hp = gate_ci(first)
    q,lq,hq = gate_ci(second)
    delta = p-q
    low = delta-np.hypot(p-lp,hq-q)
    high = delta+np.hypot(hp-p,q-lq)
    r = stored_diffs[first,second]
    used_diffs.add((first,second))
    np.testing.assert_allclose([delta,low,high],[float(r[k]) for k in ("delta","low","high")],atol=1e-13)
    return f"{100*delta:+.0f} [{100*low:.1f}, {100*high:.1f}]"

# Compare voting with direct readout and isolate one source of noise at a time.
def difference_row(m,d,e):
    return [m,f"{d:.3f}",f"{e:.0%}",pp_difference(("vote",m,d,e),("ancilla",m,d,e)),
            *[pp_difference((a,m,d,e),(a,m,0,e)) for a in gs.READOUTS],
            *[pp_difference((a,m,d,e),(a,m,d,0)) for a in gs.READOUTS]]
diff_rows = [difference_row(m,d,e) for m in modes for d in gs.DEP for e in gs.FLIP]
assert used_diffs==set(stored_diffs) and len(used_diffs)==len(gate_comparisons)==40
show_table(["Mode","λ","ε","5q − 3q","CX · 3q","CX · 5q","Flips · 3q","Flips · 5q"],
           diff_rows,"Success-rate changes [95% interval] · percentage points · 20 seeds per condition")

# %% [markdown]
# ### 30 · Does the search improve on its starting frequency?
#
# To separate progress from the different starting distances of the two modes, we divide each median trajectory by its own initial error,
#
# $$
# R_i=\operatorname{median}_s \frac{|\Omega_{s,i}-\Omega_*|}{|\Omega_{s,0}-\Omega_*|}.
# $$
#
# Values below one indicate a smaller median error than at initialization. The required absolute changes differ by mode. The dashed 1% threshold therefore appears at $0.01/e_0$ in this plot. Each point summarizes measured trajectories at a checkpoint. Lines only connect these recorded points.
#
# Search time is the archived wall time for circuit construction, compilation, simulation and parameter updates. A full endpoint trial costs $1{,}566{,}720$ shots even if an earlier step has already entered the target region. An endpoint can improve on the start while missing that target.

# %%
# Read the ensemble curves and independently reduce the underlying paths.
gate_curves = rows(gate_dir/"convergence.csv")
curve_by_key = {(r["readout"],int(r["mode"]),float(r["dep"]),float(r["flip"]),int(r["step"])):r
                for r in gate_curves}
assert len(curve_by_key)==24*11

# Divide median error by its value at step zero. Values above one mean deterioration.
def gate_trace(a,m,d,e):
    paths = [gate_path[a,m,d,e,s] for s in gs.SEEDS]
    errors = np.stack([col(p,"rel_error") for p in paths])
    trace = np.median(errors,axis=0)
    recorded = [float(curve_by_key[a,m,d,e,i]["median_rel_error"]) for i in range(11)]
    np.testing.assert_allclose(trace,recorded,atol=1e-14)
    return trace/trace[0]

# Plot the normalized trajectories for each noise setting and readout strategy.
fig,axes = plt.subplots(2,2,figsize=(9.6,5.4),sharey=True,dpi=92,layout="constrained")
for i,m in enumerate(modes):
    start_error = abs(start[m]-ref[m])/abs(ref[m])
    for j,a in enumerate(gs.READOUTS):
        ax = axes[i,j]
        for d,color in zip(gs.DEP,(teal,blue,rust)):
            for e,marker,style in [(0,"o","-"),(.01,"s",":")]:
                label = f"λ {d:g} · ε {e:.0%}"
                ax.plot(np.arange(11),gate_trace(a,m,d,e),ls=style,lw=1.5,color=color,
                        marker=marker,ms=3,mfc="white" if e else color,label=label)
        ax.axhline(1,lw=.8,color="#899FAA")
        ax.axhline(.01/start_error,lw=1,ls="--",color=ink)
        ax.set_title(f"{m} · {arm_label[a]} · initial error {100*start_error:.2f}%",fontsize=10)
        ax.set_xticks(np.arange(11))
        if not j:
            ax.set_ylabel("Error / initial error")
        if i:
            ax.set_xlabel("Checkpoint")
fig.suptitle("Aer density matrix · paired updates · 156,672 shots per checkpoint · 20 seeds",weight="bold")
fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=3,fontsize=8)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# Count successful arrivals and losses alongside the measured simulation time.
def retention(m,a,d,e):
    subset = gate_group[a,m,d,e]
    return "/".join(str(int(sum(col(subset,q)))) for q in ("improved","ever","lost","success"))
def seconds(m,a,d,e):
    return f"{np.median(col(gate_group[a,m,d,e],'seconds')):.2f}"
show_table(["Mode","λ","ε","3q counts","5q counts","3q seconds","5q seconds"],
           [[m,f"{d:.3f}",f"{e:.0%}",*[retention(m,a,d,e) for a in gs.READOUTS],
             *[seconds(m,a,d,e) for a in gs.READOUTS]]
            for m in modes for d in gs.DEP for e in gs.FLIP],
           "Counts out of 20 in order of improved / ever reached / lost / final success · median time per run")

# %% [markdown]
# ### 31 · Can the first step resolve the direction of change?
#
# At a common start, all seeds use the same sixteen paired circuits for a given setting. A separate density-matrix diagnostic supplies exact decoded probabilities $p_j^+$ and $p_j^-$ **only for analysis**. The optimization has already used its finite-shot samples. The following calculation contributes no additional shots.
#
# For a pair of independent queries with $S=9216$ each,
#
# $$
# d_j=p_j^+-p_j^-,
# \qquad \sigma_j^2=\frac{p_j^+(1-p_j^+)+p_j^-(1-p_j^-)}{S}.
# $$
#
# The ratio $\mathcal R=\sqrt{\sum_j d_j^2/\sum_j\sigma_j^2}$ compares the size of the mean difference vector with its root-mean-square sampling fluctuations. Alignment with the ideal vector $d_0$ is $d^\mathsf{T}d_0/(\|d\|\,\|d_0\|)$. A direction can remain nearly unchanged on average while individual steps fluctuate substantially.
#
# For example, for 221 with voting and 1% readout errors, the first-step ratio falls from 0.470 at $\lambda=0$ to 0.112 at $\lambda=0.001$. The corresponding alignment remains about 0.999. The expected differences still point in nearly the same direction. Their uncertainty has grown. Later iterations change the state, frequencies and step sizes. This diagnostic explains a potential limitation at the first step and gives no guarantee about later convergence.

# %%
# Rebuild eight paired differences and the expected noise of each finite-shot estimate.
probe_records = rows("gates/probes.csv")
def probe_pair(r):
    p = np.array([[float(r[f"p{i}_{sign}"]) for sign in ("plus","minus")] for i in range(1,9)])
    delta = p[:,0]-p[:,1]
    uncertainty = np.sum(p*(1-p),axis=1)/gs.Q
    return delta,uncertainty

# Compare both the magnitude and alignment of the noisy and ideal directions.
def resolution(r):
    delta,var = probe_pair(r)
    baseline = next(q for q in probe_records if q["readout"]==r["readout"] and
                    q["mode"]==r["mode"] and float(q["dep"])==float(q["flip"])==0.)
    d0,_ = probe_pair(baseline)
    ratio = np.linalg.norm(delta)/np.sqrt(var.sum())
    cos_angle = delta@d0/(np.linalg.norm(delta)*np.linalg.norm(d0))
    np.testing.assert_allclose([ratio,cos_angle],[float(r["snr"]),float(r["alignment"])],atol=1e-12)
    return (int(r["mode"]),r["readout"],float(r["dep"]),float(r["flip"])),(ratio,cos_angle)

# Summarize the first probe batch without inferring end-to-end search performance.
probe_values = dict(resolution(r) for r in probe_records)
show_table(["Mode","λ","ε","3q ratio","5q ratio","3q alignment","5q alignment"],
           [[m,f"{d:.3f}",f"{e:.0%}",*[f"{probe_values[m,a,d,e][j]:.4f}"
            for j in (0,1) for a in gs.READOUTS]] for m in modes for d in gs.DEP for e in gs.FLIP],
           "Initial eight probe pairs · exact diagnostic populations · modeled precision for 9,216 shots")

# %% [markdown]
# ### 31a · How many extra shots would restore the initial precision?
#
# Keep the five-qubit vote and $\epsilon=0.01$ fixed. At a given start, the modeled ratio in section 31 scales as $\sqrt S$. For $\lambda=0.001$, we choose a new shot count per probe to match the ratio at $\lambda=0$,
#
# $$
# S_{\rm target}
# =\operatorname{round}\left[
# 9216\left(\frac{\mathcal R(0,0.01)}{\mathcal R(0.001,0.01)}\right)^2
# \right].
# $$
#
# This is a **model-informed first-step diagnostic**. Its allocation uses exact probabilities from the separate noise model. Those probabilities were unavailable to the full optimizers. The original 9,216-shot batches come from the compiled searches. For each mode the supplementary experiment samples the sixteen starting probes twenty more times at the new budget, with separate seeds 601–620. It stops before the first monitor.
#
# With $d_j(\lambda,\epsilon)$ fixed by the model and $\hat d_{sj}$ computed from shot counts, the empirical RMS deviation is
#
# $$
# \widehat \sigma_{\rm RMS}
# =\sqrt{\frac{1}{20\cdot8}\sum_{s=1}^{20}\sum_{j=1}^8
# (\hat d_{sj}-d_j)^2}.
# $$
#
# The final column measures the median cosine of the sampled difference vectors with the zero-gate-noise direction at the same readout error. A zero-length vector has no defined cosine. Restoring precision at the first probes need not remove a bias or improve the last point of a search.

# %%
# Sampling uncertainty falls as one over the square root of the number of shots.
def probe_budget(m):
    base = probe_values[m,"vote",0.,.01][0]
    noisy = probe_values[m,"vote",.001,.01][0]
    return round(gs.Q*(base/noisy)**2)
def expected_pair(m,d):
    record = next(r for r in probe_records if r["readout"]=="vote" and int(r["mode"])==m
                  and float(r["dep"])==d and float(r["flip"])==.01)
    return probe_pair(record)

# Verify the supplemental budget experiment independently of the search campaigns.
extra = rows("gates/budget_counts.csv")
batches = defaultdict(list,{key:vals.copy() for key,vals in first_counts.items()})
assert len(extra)==2*20*16 and len(batches)==80
for r in extra:
    m,S,seed = int(r["mode"]),int(r["shots"]),int(r["seed"])
    assert int(r["job_seed"]) not in gate_jobs and seed in range(601,621)
    assert S==probe_budget(m) and float(r["dep"])==.001 and float(r["flip"])==.01
    # Decode the same majority rule using the larger budget.
    counts = [int(r[q]) for q in bitkeys]
    k = sum(counts[i] for i in (0,1,2,4))
    assert sum(counts)==S and int(r["k"])==k and float(r["cost"])==4*k/S
    batch = batches[m,.001,S,seed]
    assert int(r["job_index"])==len(batch)
    batch.append(k)
assert len(batches)==120 and all(len(b)==16 for b in batches.values())

# Compare measured root-mean-square error and alignment with their predicted precision.
def precision_row(m,d,S):
    target,var = expected_pair(m,d)
    clean,_ = expected_pair(m,0.)
    data = np.array([b for key,b in batches.items() if key[:3]==(m,d,S)])/S
    assert data.shape==(20,16)
    sampled = data[:,::2]-data[:,1::2]
    error = np.sqrt(np.mean((sampled-target)**2))
    norms = np.linalg.norm(sampled,axis=1)
    # Exclude a zero-length direction only from the cosine, where normalization is
    # undefined.
    valid = norms>0
    alignment = (sampled[valid]@clean)/(norms[valid]*np.linalg.norm(clean))
    predicted = np.sqrt(np.mean(var)*gs.Q/S)
    return [m,f"{d:g}",f"{S:,}",f"{predicted:.3g}",f"{error:.3g}",
            int((~valid).sum()),f"{np.median(alignment):.3f}"]
print(f"Additional simulated shots {sum(int(r['shots']) for r in extra):,}  ·  no new search endpoints")
show_table(["Mode","λ","Shots/probe","Model RMS","Sample RMS","Undefined","Cosine"],
           [precision_row(m,d,S) for m in modes for d,S in ((0.,gs.Q),(.001,gs.Q),(.001,probe_budget(m)))],
           "5q vote · first step only · Aer density matrix · 1% readout errors · 20 batches per row")

# %% [markdown]
# ### 32 · Reduce the CNOT count using the measured observable
#
# The optimizer needs the probability of a zero on the flag. Must the circuit also produce the original four amplitudes in that branch? We first construct the literal block, then check what the readout alone requires.
#
# At each trial frequency, factor the contraction $B=T/2$ classically,
#
# $$
# B=U\Sigma V^\dagger,\qquad
# \Sigma=\operatorname{diag}(s_0,s_1,s_2,s_3),\quad 0\le s_j\le1.
# $$
#
# Apply $V^\dagger$ to the two system qubits. Use the resulting basis index $j$ to control a rotation $R_y(2\arccos s_j)$ of the flag. Its zero amplitude is $s_j$. The [uniformly controlled rotation](https://doi.org/10.1103/PhysRevLett.93.130502) realizes all four angles in one circuit. In flag-first block order the circuit is
#
# $$
# W_{\rm full}=
# (I_2\otimes U)
# \begin{pmatrix}
# \Sigma & -\sqrt{I_4-\Sigma^2}\\
# \sqrt{I_4-\Sigma^2}&\Sigma
# \end{pmatrix}
# (I_2\otimes V^\dagger).
# $$
#
# The upper-left block of $W_{\rm full}$ is $B$. Omitting the last system unitary gives $A=\Sigma V^\dagger$ in that block. The equality needed by the optimizer is
#
# $$
# A^\dagger A=V\Sigma^2V^\dagger=B^\dagger B,\qquad
# \Pr(0)=\|A\psi\|^2=\|B\psi\|^2=C/4 .
# $$
#
# This equality holds for every normalized input. The output system states generally differ. A later trace-preserving channel confined to the discarded systems cannot change the flag marginal. That observation does not imply equality of the noisy dense and compact circuits. They use different gates before the flag separates from the systems.
#
# The table compares the full three-qubit encoder with its readout-only version at each starting point. The supplementary fixed-state check compares both decompositions under the channels of section 25, including their effects on the fitted and detuned states. These are diagnostic circuit probabilities and do not influence any search.
#
# **Classical cost.** The singular-value decomposition already identifies the minimum fixed-frequency residual $4s_{\min}^2$ and a minimizing right singular vector. The compact encoder uses these factors only to synthesize gates. It returns a circuit, and neither the minimum nor a candidate vector is passed to the optimizer. This is substantial classical work, especially for such a small problem. Our comparison concerns circuit resources and robustness.

# %%
# Compare a dense dilation with two versions of a singular-value-based encoder.
import compact as cp
from qiskit.quantum_info import Operator
def compact_check(m):
    x = opt.init(m)
    T0 = opt.matrix(x)
    B0 = T0/2
    Id = np.eye(4)
    # Use the exact dense block as a reference only for this circuit identity check.
    dense = qiskit.QuantumCircuit(3)
    dense.unitary(np.block([[B0,sqrt_psd(Id-B0@B0.conj().T)],
                            [sqrt_psd(Id-B0.conj().T@B0),-B0.conj().T]]),[0,1,2])
    variants = [("Dense",dense,rp.vote_circuit(x)),
                ("Full SVD",cp.encoder(T0,full=True),cp.compact_circuit(x,full=True)),
                ("Readout SVD",cp.encoder(T0,full=False),cp.compact_circuit(x,full=False))]
    result = []
    for name,encoder,search in variants:
        W = Operator(encoder).data
        np.testing.assert_allclose(W.conj().T@W,np.eye(8),rtol=0,atol=2e-13)
        # A readout can preserve the Gram matrix even if its top-left block changes.
        A0 = W[:4,:4]
        gram = np.linalg.norm(A0.conj().T@A0-B0.conj().T@B0)
        if name!="Readout SVD":
            np.testing.assert_allclose(A0,B0,rtol=0,atol=2e-13)
        assert gram<2e-13
        # Check both encoder-only and full circuit costs after the same compilation
        # passes.
        block_c,whole = gs.compiler().run([encoder,search],num_processes=1)
        result.append([m,name,f"{np.linalg.norm(A0-B0):.2e}",f"{gram:.2e}",
                       block_c.count_ops()["cx"],whole.count_ops()["cx"],whole.depth()])
    return result
show_table(["Mode","Encoder","Block gap","Gram gap","Block CX","Total CX","Depth"],
           [r for m in modes for r in compact_check(m)],
           "Frobenius norms at both starts · totals include state preparation, vote and measurement")

# Use fixed-state controls to cross-check decoded probabilities independently.
control_data = rows("gates/compact_stress.csv")
controls_by_key = {(r["mode"],r["readout"],r["dep"],r["flip"],r["encoding"]):r for r in control_data}
differences = []
for key0,r in controls_by_key.items():
    if key0[-1]=="full":
        flag = controls_by_key[(*key0[:-1],"flag")]
        differences.extend(abs(float(r[k])-float(flag[k])) for k in ("p_start","p_fit","p_detuned"))
assert len(differences)==72 and max(differences)<1e-12
print(f"Maximum difference in decoded probability for full vs readout SVD across 72 checks {max(differences):.2e}")

# %% [markdown]
# ### 33 · Allocate shots within a step
#
# Section 14 adapted the **total** shots at each step from a preceding monitor. Here every step always spends 156,672 shots. A fresh monitor takes 9,216 shots and is excluded from all subsequent decisions. The two sides of direction $j$ each take $S_j$ shots, so
#
# $$
# 2\sum_{j=1}^8 S_j+9216=156672,\qquad
# \sum_{j=1}^8 S_j=73728 .
# $$
#
# Let $\ell_j$ be a QR preconditioner column from section 12 and define
# $D_i=\operatorname{diag}(A_i^{-1},\dots,A_i^{-1},F_i^{-1},F_i^{-1})$
# using six inverse state-step limits and two inverse frequency-step limits. With sampled proportions $\hat p_j^\pm$ and gain $a_i$, the proposed displacement **before** limiting and retraction is
#
# $$
# D_i d_i=-a_i\sum_j \frac{D_i\ell_j}{h_j}
# (\hat p_j^+-\hat p_j^-).
# $$
#
# For independent shot batches at the current point, write $v_j=p_j^+(1-p_j^+)+p_j^-(1-p_j^-)$. The trace of the conditional covariance is
#
# $$
# \operatorname{tr}\operatorname{Cov}(D_id_i)
# =a_i^2\sum_j\frac{\|D_i\ell_j\|^2v_j}{h_j^2S_j}.
# $$
#
# With known probabilities, continuous positive allocations and no floor, minimization at fixed total gives the [Neyman allocation](https://doi.org/10.2307/2342192) form
# $S_j\propto\|D_i\ell_j\|\sqrt{v_j}/h_j$.
# In practice we start uniformly, then estimate $v_j$ with the previous step's **probe** counts. For each sign we use
# $\tilde p=(k+1/2)/(S+1)$.
# A positive floor prevents starvation of any direction. With $w_j=\|D_i\ell_j\|\sqrt{\tilde v_j}/h_j$ the target is
#
# $$
# S_j^{\rm target}=2304+55296\,\frac{w_j}{\sum_k w_k}.
# $$
#
# We round down, then assign leftover shots to the largest fractional parts, breaking ties by direction index. The floor and lagged estimates make this a heuristic. Moving tangent directions and clipping can change which measurements are most useful. The allocator receives no ideal probabilities, depolarization parameter, reference roots or fit results.

# %%
# Hold total measurements fixed and allocate by estimated variance and local geometry.
import adaptive_search as ad
alloc_dir = Path("allocation")
alloc_plan = set(ad.settings())
assert len(alloc_plan)==320 and ad.BUDGET==hi and ad.Q==gs.Q
assert set(ad.SEEDS).isdisjoint(set(gs.SEEDS)|set(rp.SEEDS)|set(opt.SEEDS))
def manual_budget(x,i,previous):
    # No count history is available at step zero, so give all directions the same budget.
    if i==0:
        return np.full(8,9216,dtype=int)
    # Add a half-count to avoid treating zero observed clicks as certainty.
    smoothed = np.array([(k+.5)/(shots+1) for k,shots in previous])
    v = (smoothed*(1-smoothed)).reshape(8,2).sum(axis=1)
    # Compute the same geometry-dependent step caps used by the actual optimizer.
    L0 = opt.metric(x,opt.chart(x))
    h0 = np.minimum(.033*.94**i,
                    np.minimum(.08/np.maximum(np.linalg.norm(L0[:6],axis=0),1e-12),
                               .012/np.maximum(np.linalg.norm(L0[6:],axis=0),1e-12)))
    scales = np.array([.095/(1+.25*i)]*6+[.014/(1+.29*i)]*2)
    # Weight variance by the scaled length of each direction in the update.
    w = np.linalg.norm(L0/scales[:,None],axis=0)*np.sqrt(v)/h0
    target = 55296*w/w.sum()
    # Use largest remainders to distribute integer shots, preserving a floor in every
    # direction.
    units = np.floor(target).astype(int)
    order = sorted(range(8),key=lambda j:(units[j]-target[j],j))
    for j in order[:55296-sum(units)]:
        units[j] += 1
    return units+2304
print(f"{len(alloc_plan)} new searches · seeds {min(ad.SEEDS)}–{max(ad.SEEDS)} · 1% readout errors")
print(f"{8*ad.Q:,} shots per sign · {17*ad.Q:,} per step · {ad.BUDGET:,} per search")

# %% [markdown]
# ### 34 · Run a complete compact search with adaptive measurements
#
# For the new experiment we cross the **dense** or **compact** five-qubit vote circuit with **uniform** or **adaptive** allocation. Every combination starts at the same frequency and angles for its mode and uses the same ten paired updates. We repeat all four combinations for 220 and 221 at $\lambda=0$ and $0.001$, always with $\epsilon=0.01$. The dense uniform control is a fresh simulation.
#
# Below we repeat the compact adaptive 221 search at $\lambda=0.001$, seed 701. Each probe receives the decoded cost
#
# $$
# \widehat C_j^\pm=\frac{4k_j^\pm}{S_j},
# \qquad \widehat g_j=
# \frac{k_j^+/S_j-k_j^-/S_j}{h_j}.
# $$
#
# The first line of the output is uniform. Every later line is recomputed from earlier measured probes and the current classical geometry. The last column is a separate monitor count out of 9,216. This replay is included once in the study ledger.

# %%
# Simulate the compact encoder with adaptive counts at the noisy 221 setting.
adaptive_demo = ("compact","adaptive",221,.001,701)
h_ad,raw_ad,_ = ad.run(*adaptive_demo)

# Decode each histogram using its own shot count, which can differ between directions.
def decode_three(r):
    hist0 = [int(r[q]) for q in bitkeys]
    shots0 = int(r["eval_shots"])
    k0 = sum(hist0[j] for j in (0,1,2,4))
    assert k0==int(r["k"]) and k0+int(r["one"])==shots0==sum(hist0)
    assert float(r["cost"])==4*k0/shots0
    return hist0
demo_bins = [decode_three(r) for r in raw_ad]
assert len(raw_ad)==170 and len(h_ad)==11 and sum(r["eval_shots"] for r in raw_ad)==hi
previous = None
demo_schedule = []

# Recreate all ten decisions using only earlier measurements to allocate the next round.
for i in range(10):
    point = np.array([h_ad[i][q] for q in fields])
    positions,rule = opt.paired(point,i)
    pair_shots = manual_budget(point,i,previous)
    assert pair_shots.sum()==73728 and min(pair_shots)>=2304
    # Check the per-direction minimum and budget before reconstructing the step.
    probes = raw_ad[17*i:17*i+16]
    np.testing.assert_array_equal(np.repeat(pair_shots,2),[r["eval_shots"] for r in probes])
    np.testing.assert_allclose(positions,[[r[q] for q in fields] for r in probes],rtol=0,atol=1e-12)
    previous = [(r["k"],r["eval_shots"]) for r in probes]
    changed = rule([4*k/s for k,s in previous])
    np.testing.assert_allclose(changed,[h_ad[i+1][q] for q in fields],rtol=0,atol=1e-12)
    demo_schedule.append([i+1,*pair_shots,h_ad[i+1]["k"]])
show_table(["Step",*[f"S{j}" for j in range(1,9)],"Monitor k"],demo_schedule,
           "5q compact vote · Aer density matrix · 221 · λ = 0.001 · shots per sign")

# %% [markdown]
# ### 35 · Verify the 320 schedules and the four-campaign budget
#
# Each schedule contributes $10\times8$ direction counts. There must be $320\times80=25{,}600$ allocations, and the complete search contributes $320\times170=54{,}400$ three-bit histograms. We check the counts, independent Aer job seeds, cost estimates and compiled resources. For every checkpoint,
#
# $$
# S_{\rm probes}=2\sum_{j=1}^8 S_j=147456,\qquad
# S_{\rm monitor}=9216 .
# $$
#
# Circuit parameters for the probes are determined by the checkpoint and paired map in section 12. The sampled probabilities affect the size of the next batch but do not alter the probe coordinates at a given checkpoint. All budgets exclude the earlier fixed-state tests, the one-step diagnostic and notebook replays.

# %%
# Reconstruct each direction schedule and verify that no entry has been counted twice.
def alloc_key(r):
    assert float(r["flip"])==ad.FLIP
    return r["encoding"],r["allocation"],int(r["mode"]),float(r["dep"]),int(r["seed"])
directions = defaultdict(dict)
for r in rows(alloc_dir/"schedule.csv"):
    key0 = (alloc_key(r),int(r["step"]))
    j = int(r["direction"])
    assert j not in directions[key0]
    directions[key0][j] = int(r["shots"])
assert len(directions)==3200

# Check all 3,200 allocations, including the mandatory uniform first round.
for (cfg,i),t in directions.items():
    assert set(t)==set(range(1,9)) and sum(t.values())==73728 and min(t.values())>=ad.MINIMUM
    if i==1 or cfg[1]=="uniform":
        assert set(t.values())=={gs.Q}
allocation_shots,allocation_queries = Counter(),Counter()
allocation_monitors = {}
allocation_resources = defaultdict(Counter)
allocation_jobs = set()

# Reconcile actual histograms with the scheduled direction, batch and repeated seed
# blocks.
with lzma.open(alloc_dir/"counts.csv.xz","rt",newline="") as tape:
    for r in csv.DictReader(tape):
        cfg = alloc_key(r)
        assert cfg in alloc_plan
        q = int(r["query"])-1
        i,j = divmod(q,17)
        assert i+1==int(r["step"]) and q==allocation_queries[cfg]
        t = directions[cfg,i+1]
        # Identify the monitor separately because its fixed shot count is independent of
        # the schedule.
        qshots = gs.Q if j==16 else t[j//2+1]
        assert int(r["eval_shots"])==qshots
        assert r["role"]==("monitor" if j==16 else "probe")
        batch = 9 if j==16 else sorted(set(t.values())).index(qshots)
        job = ad.seed_for(*cfg,i,batch)
        assert int(r["job_seed"])==job
        if int(r["job_index"])==0:
            assert job not in allocation_jobs
            allocation_jobs.add(job)
        hist0 = decode_three(r)
        if cfg==adaptive_demo:
            assert hist0==demo_bins[q]
        if j==16:
            allocation_monitors[cfg,i+1] = int(r["k"])
        allocation_queries[cfg] += 1
        allocation_shots[cfg] += qshots
        allocation_resources[cfg[0]][int(r["depth"]),int(r["cx"])] += qshots
assert min(np.diff(sorted(allocation_jobs)))>=256

# Count CNOT executions weighted by the number of shots spent on each circuit.
assert min(allocation_jobs)-max(gate_jobs | fresh_jobs | job_ids)>=256
assert set(allocation_queries)==alloc_plan and set(allocation_queries.values())=={170}
assert set(allocation_shots.values())=={hi} and len(allocation_monitors)==3200
def circuit_cost(encoding):
    records = allocation_resources[encoding]
    return [encoding,", ".join(f"{d} / {cx}" for d,cx in sorted(records)),
            f"{sum(records.values()):,}",f"{sum(cx*n for (d,cx),n in records.items()):,}"]
show_table(["Vote encoder","Depth / CX","Shots","Nominal CX executions"],
           [circuit_cost(a) for a in ad.ENCODINGS],
           "Compiled resource audit · all 54,400 queries · 5 qubits · counts weighted by actual shots")
all_campaigns = cohorts[:-1]+[("Encoding and allocation",len(alloc_plan),sum(allocation_shots.values()))]
all_campaigns.append(("Total",sum(n for _,n,s in all_campaigns),sum(s for _,n,s in all_campaigns)))
show_table(["Campaign","Runs","Queries","Shots"],
           [[label,f"{n:,}",f"{n*170:,}",f"{shots:,}"] for label,n,shots in all_campaigns],
           "Four primary optimization campaigns · excludes the 40 exploratory runs in section 37a")

# %% [markdown]
# ### 36 · Compare the new endpoints and convergence paths
#
# We score all four combinations using the same final-iterate criterion. At each mode and channel setting, let $E_{b,r,i}$ be the relative complex error of a run for encoder $b$, rule $r$ and checkpoint $i$. We summarize the trajectory and final success rate over twenty independent seeds,
#
# $$
# \tilde e_{b,r,i}=\operatorname{median}_s E_{b,r,i}^{(s)},\qquad
# \widehat P_{b,r}=\frac{1}{20}\sum_s I^{(s)}_{b,r,10}.
# $$
#
# Tables report absolute frequency and damping-time errors, absolute and relative complex errors, Wilson intervals and wrong nearest labels. All medians include the failures. The curves join the eleven recorded points including the start. With a fixed budget per step, every method reaches each checkpoint after the same number of shots.

# %%
# Group the fourth campaign by encoder, allocation policy, mode and gate noise.
allocation_runs = rows(alloc_dir/"runs.csv")
allocation_history = rows(alloc_dir/"history.csv")
allocation_summary = rows(alloc_dir/"summary.csv")
allocation_group = defaultdict(list)
allocation_path = defaultdict(list)
assert len(allocation_runs)==len(alloc_plan) and {alloc_key(r) for r in allocation_runs}==alloc_plan
for r in allocation_runs:
    score_check(r)
    allocation_group[alloc_key(r)[:4]].append(r)
for r in allocation_history:
    cfg = alloc_key(r)
    i = int(r["step"])
    assert int(r["shots"])==i*17*ad.Q
    if i:
        assert int(r["k"])==allocation_monitors[cfg,i]
        assert float(r["cost"])==4*int(r["k"])/ad.Q
    allocation_path[cfg].append(r)
assert set(allocation_path)==alloc_plan
for cfg,sequence in allocation_path.items():
    sequence.sort(key=lambda r:int(r["step"]))
    assert [int(r["step"]) for r in sequence]==list(range(11))
    np.testing.assert_allclose([float(sequence[0][q]) for q in fields],ad.init(cfg[2]),atol=1e-12)
def policy_label(encoder,policy):
    return f"{encoder.title()} · {policy}"

# Rebuild the binomial uncertainty from the independent streams in each setting.
def alloc_ci(key):
    wins = col(allocation_group[key],"success")
    assert len(wins)==20
    return np.array([wins.mean(),*bounds(wins.sum(),len(wins))])
def allocation_result(key):
    a,b,m,d = key
    data = allocation_group[key]
    p,low,high = alloc_ci(key)
    saved = next(r for r in allocation_summary if
                 (r["encoding"],r["allocation"],int(r["mode"]),float(r["dep"]))==key)
    np.testing.assert_allclose([p,low,high],
                               [float(saved[q]) for q in ("success_rate","ci_low","ci_high")],atol=1e-14)
    # Compare absolute, relative and physical-unit errors using the same denominator.
    cols = ("f_error","tau_error","abs_error","rel_error")
    medians = [np.median(col(data,k)) for k in cols]
    np.testing.assert_allclose(medians,[float(saved["median_"+k]) for k in cols],atol=1e-12)
    f,t,dz,rel = medians
    return [policy_label(a,b),f"{d:g}",f"{round(20*p)}/20",f"{100*max(0,low):.1f}–{100*min(1,high):.1f}%",
            f"{f:.3f}",f"{t:.4f}",f"{dz:.4g}",f"{100*rel:.2f}%",saved["wrong"]]
policies = [(a,b) for a in ad.ENCODINGS for b in ad.POLICIES]
for m in modes:
    show_table(["Encoder · rule","λ","Wins","95% CI","E_f Hz","E_τ ms","E_Ω","e","Wrong"],
               [allocation_result((a,b,m,d)) for d in ad.DEP for a,b in policies],
               f"Mode {m} · 5q vote · 1% readout errors · median errors at 1,566,720 shots")

# Examine complete trajectories for signs of divergence after an initial improvement.
fig,axes = plt.subplots(2,2,figsize=(9,5.1),sharey=True,dpi=90,layout="constrained")
for i,m in enumerate(modes):
    for j,d in enumerate(ad.DEP):
        ax = axes[i,j]
        for (a,b),mark in zip(policies,("o","s","^","D")):
            paths0 = [allocation_path[a,b,m,d,seed] for seed in ad.SEEDS]
            curve = np.median(np.stack([col(p,"rel_error") for p in paths0]),axis=0)
            ax.plot(range(11),100*curve,marker=mark,ms=3.4,lw=1.6,
                    color=rust if a=="dense" else teal,ls="-" if b=="adaptive" else ":",
                    mfc="white" if b=="uniform" else None,label=policy_label(a,b))
        ax.axhline(1,ls="--",color=ink,lw=.9)
        ax.set_title(f"Mode {m}  ·  λ = {d:g}",fontsize=10)
        ax.set_xticks(np.arange(11))
        ax.grid(axis="y")
        if not j:
            ax.set_ylabel("Median error (%)")
        if i:
            ax.set_xlabel("Checkpoint")
fig.suptitle("5q vote · paired updates · Aer density matrix · 156,672 shots per step · 20 seeds",
             fontsize=11,weight="bold")
fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=4,fontsize=8)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 37 · Which change helped?
#
# For each mode and gate channel, compare the allocation rules **within the same circuit** and the circuits **within the same rule**. A fifth contrast compares the combined change with the dense uniform control,
#
# $$
# \begin{aligned}
# \Delta_{\rm rule}(b)&=P_{b,\rm adaptive}-P_{b,\rm uniform},\\
# \Delta_{\rm circuit}(r)&=P_{\rm compact,r}-P_{\rm dense,r},\\
# \Delta_{\rm both}&=P_{\rm compact,adaptive}-P_{\rm dense,uniform}.
# \end{aligned}
# $$
#
# The combined contrast cannot by itself identify which change helped. We give all twenty independent-stream Newcombe intervals in percentage points, without adjustment for multiple comparisons. A difference of five percentage points corresponds to one endpoint in twenty.
#
# A secondary check reports improvement on the starting point, visits to the 1% region, subsequent losses and final successes. Compilation and separate simulator batches for different integer shot counts can affect runtime.
#
# For each trajectory, the share allocated to the last two QR directions is
#
# $$
# F_{7,8}=\frac{\sum_{i=1}^{10}(S_{i,7}+S_{i,8})}
# {\sum_{i=1}^{10}\sum_{j=1}^8 S_{i,j}}.
# $$
#
# These directions correspond to the final two frequency columns of the original Jacobian. QR preconditioning can couple frequency and state changes. Uniform allocation gives 25%. The denominator excludes monitor shots.

# %%
# Compare controlled pairs to separate the effect of the shorter circuit from
# reallocation.
stored_changes = rows(alloc_dir/"contrasts.csv")
reviewed = set()
def pp_change(m,d,a,b,c,h):
    p,lp,hp = alloc_ci((a,b,m,d))
    q,lq,hq = alloc_ci((c,h,m,d))
    # Compute the absolute change in success probability before converting to percentage
    # points.
    value = p-q
    lower = value-np.hypot(p-lp,hq-q)
    upper = value+np.hypot(hp-p,q-lq)
    r = next(r for r in stored_changes if (int(r["mode"]),float(r["dep"]),r["encoding"],
             r["allocation"],r["other_encoding"],r["other_allocation"])==(m,d,a,b,c,h))
    reviewed.add((m,d,a,b,c,h))
    np.testing.assert_allclose([value,lower,upper],[float(r[k]) for k in ("delta","low","high")],atol=1e-13)
    return f"{100*value:+.0f} [{100*lower:.1f}, {100*upper:.1f}]"
def changes(m,d):
    return [m,f"{d:g}",*[pp_change(m,d,a,"adaptive",a,"uniform") for a in ad.ENCODINGS],
            *[pp_change(m,d,"compact",b,"dense",b) for b in ad.POLICIES],
            pp_change(m,d,"compact","adaptive","dense","uniform")]
matrix_changes = [changes(m,d) for m in modes for d in ad.DEP]
assert len(reviewed)==len(stored_changes)==20
show_table(["Mode","λ","Rule · dense","Rule · compact","Circuit · uniform","Circuit · adaptive","Both"],
           matrix_changes,"Success-rate differences [95% interval] · percentage points")

# Check whether gains translate into retained hits at the final step.
def diagnostics4(a,b,m,d):
    group = allocation_group[a,b,m,d]
    flags = "/".join(str(int(sum(col(group,q)))) for q in ("improved","ever","lost","success"))
    return f"{flags}  ·  {np.median(col(group,'seconds')):.2f} s"
show_table(["Mode","λ",*[policy_label(a,b) for a,b in policies]],
           [[m,f"{d:g}",*[diagnostics4(a,b,m,d) for a,b in policies]] for m in modes for d in ad.DEP],
           "Improved / ever reached / lost / final successes out of 20 · median seconds per run")

# Measure the share spent on the final two QR directions, which involve the frequency.
def share_last_two(cfg):
    total = sum(directions[cfg,i][j] for i in range(1,11) for j in (7,8))
    return total/(10*73728)
def allocation_overhead(a,b,m,d):
    group = allocation_group[a,b,m,d]
    share = [share_last_two(alloc_key(r)) for r in group]
    np.testing.assert_allclose(share,col(group,"spectral_share"),rtol=0,atol=1e-14)
    return f"{100*np.median(share):.1f}% · {np.median(col(group,'jobs')):g}"
show_table(["Mode","λ",*[policy_label(a,b) for a,b in policies]],
           [[m,f"{d:g}",*[allocation_overhead(a,b,m,d) for a,b in policies]]
            for m in modes for d in ad.DEP],
           "Median share for directions 7 and 8 · median Aer jobs per run")

# %% [markdown]
# ### 37a · Exploratory control for the role of previous counts
#
# The adaptive allocation in section 33 changes with both local QR geometry and the preceding probe counts. In a **post hoc control** we remove only the explicit variance weights,
#
# $$
# w_j^{\rm geom}=\frac{\|D_i\ell_j\|}{h_j},
# \qquad \Delta_{\rm lag}=
# P_{\rm compact,adaptive}-P_{\rm compact,geometry}.
# $$
#
# The proposal still uses new sampled costs. Their influence persists through later states and geometry. Both rules have a uniform first step, a 2,304-shot floor and identical step totals.
#
# The extra 40 complete searches use the compact circuit at $\lambda=0.001$, $\epsilon=0.01$ and independent seeds 801–820 for each mode. They are separate from the primary four-arm study. We compare them with the corresponding compact adaptive endpoints already reported above. The confidence intervals describe two exploratory contrasts. A separate local variance calculation in `gates/VARIANCE.md` evaluates hypothetical shot schedules at the same recorded probes. For observed counts at each point it estimates the variance of a decoded proportion's underlying Bernoulli variable with $k(S-k)/[S(S-1)]$. It then changes the hypothetical denominators in the section 33 covariance formula.
#
# Across the eight settings, the ratios of summed estimated variance traces were 0.344–0.442 for adaptive versus uniform allocation and 1.001–1.025 for adaptive versus geometry alone. Thus geometry accounted for nearly all the estimated local variance reduction on these paths. That calculation alone cannot predict a complete optimization trajectory.

# %%
# Keep forty exploratory geometry-only controls outside the original ensemble statistics.
geo_runs = rows("geometry/runs.csv")
geo_contrasts = rows("geometry/contrasts.csv")
assert len(geo_runs)==40 and len(geo_contrasts)==2
for r in geo_runs:
    score_check(r)
    assert alloc_key(r)[:2]==("compact","geometry") and float(r["dep"])==.001
    assert int(r["shots"])==hi and int(r["queries"])==170

# Compare the geometry-only rule against the count-responsive rule at matching gate noise.
def geometry_row(m):
    samples = [r for r in geo_runs if int(r["mode"])==m]
    assert sorted(int(r["seed"]) for r in samples)==list(range(801,821))
    main_key = ("compact","adaptive",m,.001)
    p,lp,hp = alloc_ci(main_key)
    wins = int(sum(col(samples,"success")))
    q = wins/20
    # Compute the independent-arm interval before interpreting the modest sample.
    lq,hq = bounds(wins,20)
    diff = np.array([p-q,p-q-np.hypot(p-lp,hq-q),p-q+np.hypot(hp-p,q-lq)])
    source = next(r for r in geo_contrasts if int(r["mode"])==m)
    np.testing.assert_allclose(diff,[float(source[k]) for k in ("delta","low","high")],atol=1e-13)
    main_error = np.median(col(allocation_group[main_key],"rel_error"))
    return [m,f"{round(20*p)}/20",f"{wins}/20",f"{100*main_error:.2f}%",
            f"{100*np.median(col(samples,'rel_error')):.2f}%",
            f"{100*diff[0]:+.0f} [{100*diff[1]:.1f}, {100*diff[2]:.1f}]"]
show_table(["Mode","Adaptive","Geometry","Adaptive e","Geometry e","Difference [95%]"],
           [geometry_row(m) for m in modes],
           "Post hoc · successes, median relative errors and adaptive minus geometry in percentage points")
print(f"Separate exploratory searches {len(geo_runs)} · {sum(int(r['shots']) for r in geo_runs):,} shots")

# %% [markdown]
# ### 38 · Compare with published ringdown estimates
#
# For GW250114, the [LVK ringdown analysis](https://doi.org/10.1103/kw5g-d732) reports one-mode 220 results at $10.5t_M$ after the reference peak and two-mode, shared-Kerr 221 results at $6t_M$. These estimates have different model assumptions and start times. The 220 damping rate is $221^{+39}_{-32}\,\mathrm{s}^{-1}$, or $[189,260]\,\mathrm{s}^{-1}$. This corrects the former transcription of the lower uncertainty as 38. The [full-signal analysis](https://doi.org/10.1103/6c61-fm1n) gives a separate pSEOBNR comparison for 220. We keep the original variables because $\tau=1/\gamma$ is nonlinear.
#
# For GW150914 we use [Ghosh, Brito & Buonanno, Table II](https://doi.org/10.1103/PhysRevD.103.124041). The full-signal pSEOBNR intervals are compared to a classical Kerr prediction and a two-qubit BFGS solution evaluated at the SEOBNR remnant medians $M_z=67.3\,M_\odot$ and $\chi=0.67$. There are no shot-based searches for this second event.
#
# For each reported parameter $x$ with observed median $m$ and 90% credible interval $[l,h]$ the figure shows
#
# $$
# D(x)=\frac{x-m}{h-l}.
# $$
#
# Zero is the published median. A unit on the horizontal axis is the full reported interval width. The vertical line marks the median even if the endpoints are asymmetric. The separate seed ranges show numerical scatter under ideal readout at fixed mass and spin. This comparison uses published summaries only. It does not propagate the remnant posterior, combine correlated analyses or test general relativity independently. Section 40 separately fits detector strain. The 12-seed results use the first campaign, with the 48-seed comparison shown separately. The later circuit-noise studies measure optimizer reliability at the same fixed remnant parameters.

# %%
# Load published intervals for GW250114 and GW150914 from the curated observation tables.
observations = table("observations")
second = rows(exp/"second_event.csv")
assert {r["low"] for r in observations if r["mode"]=="220" and r["quantity"]=="gamma"}=={"189"}
other = second[0]
mass2,chi2 = float(other["mass"]),float(other["spin"])
z02 = complex(float(other["seed_u"]),-float(other["seed_v"]))

# Solve the second event with a distinct remnant spin and mass and a fresh classical
# check.
z2 = rd.variational(chi2,z02)[0]
ref2 = rd.classical(chi2,0)
factors = {"f":0,"gamma":1,"tau":2}
symbol = {"f":"f (Hz)","gamma":"γ (s⁻¹)","tau":"τ (ms)"}
comparison,labels,plot = [],[],[]

# Match the event, mode, fit model and units before comparing any interval.
for j,r in enumerate(observations+second):
    event = r.get("event","GW250114")
    m,q = int(r["mode"]),r["quantity"]
    lower,med,upper = [float(r[k]) for k in ("low","median","high")]
    if event=="GW250114":
        class_x,bfgs_x = [rd.physical(z)[factors[q]] for z in (ref[m],exact[m])]
        triplet = np.quantile(col(sets["ancilla",m,hi,0],q),[.25,.5,.75])
        shot = f"{triplet[1]:.3f} [{triplet[0]:.3f}, {triplet[2]:.3f}]"
    else:
        class_x,bfgs_x = [rd.physical(z,mass2)[factors[q]] for z in (ref2,z2)]
        np.testing.assert_allclose([class_x,bfgs_x],[float(r["ref"]),float(r["vqe"])],rtol=0,atol=2e-6)
        triplet,shot = None,"—"
    model = r["model"] if r["model"]=="pSEOBNR" else ("1 mode" if m==220 else "2 modes")
    labels.append(f"{event}  ·  {m}  ·  {model}  ·  {symbol[q]}")
    comparison.append((event,m,model,symbol[q],f"{med:g} [{lower:g}, {upper:g}]",
                       f"{class_x:.5f}",f"{bfgs_x:.5f}",shot))
    def Dobs(vals):
        return (np.asarray(vals)-med)/(upper-lower)
    plot.append((Dobs([lower,med,upper]),Dobs(class_x),None if triplet is None else Dobs(triplet)))
show_table(["Event","Mode","Model","Quantity","Median [90%]","qnm","2q BFGS","3q ancilla [IQR]"],
           comparison,"Published intervals and calculated values · 1,566,720 shots per ancilla run")

# Display published uncertainty separately from spread over noisy optimizer runs.
fig,ax = plt.subplots(figsize=(10.5,5.1),layout="constrained")
for j,(obs,x0,sim) in enumerate(plot):
    def interval(vals,y,color,label,marker):
        x1,x2,x3 = vals
        ax.plot([x1,x3],[y,y],color=color,lw=3,solid_capstyle="round")
        ax.scatter(x2,y,marker=marker,color=color,s=35,label=label if not j else None,zorder=4)
    interval(obs,j-.11,blue,"Published median and 90% interval","o")
    ax.scatter(x0,j-.11,marker="|",s=230,color=ink,lw=2.3,zorder=5,label="qnm and 2q BFGS" if not j else None)
    if sim is not None:
        interval(sim,j+.17,rust,"3q ancilla median and IQR","D")
    ax.axhline(j+.5,color="#E0E6EB",lw=.8,zorder=-1)
ax.axvline(0,color="#7A909D",ls="--",lw=1,zorder=0)
ax.set(yticks=np.arange(len(plot)),yticklabels=labels,ylim=(len(plot)-.5,-.5),
       xlabel="Offset from the published median in units of the reported interval width")
ax.set_title("2q statevector BFGS · 3q Aer paired updates · 1,566,720 shots · 12 seeds",fontsize=11)
fig.legend(*ax.get_legend_handles_labels(),loc="outside lower center",ncols=3)
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# Compare both replicated readouts with published estimates without changing model
# parameters.
def fresh_physical(r):
    m,q = int(r["mode"]),r["quantity"]
    lower,upper = float(r["low"]),float(r["high"])
    results = []
    for arm in ("ancilla","vote"):
        vals = col(new_groups[arm,m],q)
        q1,q2,q3 = np.quantile(vals,[.25,.5,.75])
        results.append(f"{q2:.3f} [{q1:.3f}, {q3:.3f}]")
    return [m,r["model"],symbol[q],f"[{lower:g}, {upper:g}]",*results]
show_table(["Mode","Model","Quantity","Published 90%","3q ideal [IQR]","5q vote [IQR]"],
           [fresh_physical(r) for r in observations],
           "GW250114 · 48 new seeds · median and IQR · vote includes 1% readout errors")

# %% [markdown]
# ### 39 · A separate check with real detector strain
#
# This cell uses public data from the Gravitational Wave Open Science Center (GWOSC), supplied by the LIGO, Virgo and KAGRA collaborations. The included 16-second Hanford (H1) and Livingston (L1) excerpts are cut from the 4,096 Hz releases for [GW250114](https://doi.org/10.7935/1g4j-2028) and [GW150914](https://doi.org/10.7935/82H3-HH23). Data and derived traces are attributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code verifies the local excerpts by hash before filtering them. No network request is needed.
#
# For each detector, the outer four seconds at each end of the record estimate the noise power spectral density $\widehat S_h(f)$ by Welch averaging with 1-second Hann windows and 50% overlap. We form an approximate whitening filter,
#
# $$
# H(f)=W(f)/\sqrt{\widehat S_h(f)},\qquad
# W(f)=
# \begin{cases}
# 0,& f<35\ \mathrm{Hz}\ \text{or}\ f>350\ \mathrm{Hz},\\
# (f-35)/15,&35\le f<50,\\
# 1,&50\le f\le335,\\
# (350-f)/15,&335<f\le350.
# \end{cases}
# $$
#
# Here $f$ in the piecewise expression is in Hz. The symmetric impulse response is truncated at $\pm250$ ms, tapered with a Tukey window ($\alpha=0.25$) and adjusted for zero DC response. For filtered samples $y$ in a quarter-second window centered on the sample nearest the catalog time, we compute
#
# $$
# E_j=\frac{1}{1024}\sum_{a=1}^{1024}y_{j,a}^2,\qquad
# B_{\rm off}=\operatorname{median}_{j\in\mathrm{off}} E_j,\qquad
# R=\frac{E_{\rm on}}{B_{\rm off}}.
# $$
#
# The 22 comparison windows are centered at offsets of $\pm1.00,\pm1.25,\ldots,\pm3.50$ s. The traces show $y/\sqrt{B_{\rm off}}$ separately for each detector, without time shifts or sign alignment. Their windows contain the merger. The symmetric filter mixes earlier and later samples and can correlate adjacent control windows. These ratios cannot provide a false-alarm probability, a ringdown fit or a measurement of either mode.

# %%
# Inspect the stored detector time series independently of all quantum optimization.
from strain.check_strain import analyze as analyze_strain
measured,controls,traces = analyze_strain()

# Verify the measured and background summaries against the archived strain excerpts.
for name,records in [("summary",measured),("controls",controls),("trace",traces)]:
    archived = rows(Path("strain")/(name+".csv"))
    assert len(records)==len(archived)
    for field in records[0]:
        if isinstance(records[0][field],str):
            assert [r[field] for r in records]==[r[field] for r in archived]
        else:
            np.testing.assert_allclose(col(records,field),col(archived,field),rtol=1e-8,atol=1e-8)
show_table(["Event","Detector","GPS center (s)","On/off ratio","Controls ≥ on"],
           [[r["event"],r["detector"],r["gps"],f"{r['ratio']:.4f}",
             f"{r['exceedances']}/{r['controls']}"] for r in measured],
           "Real GWOSC strain · quarter-second mean squares · off-source median baseline")

# Keep detectors and events separate because arrival times and noise levels differ.
fig,axes = plt.subplots(2,2,figsize=(9.6,4.5),dpi=91,sharex=True,sharey=True,layout="constrained")
for j,event in enumerate(("GW250114","GW150914")):
    segment = [r for r in traces if r["event"]==event]
    for i,(detector,color) in enumerate((("H1",teal),("L1",blue))):
        ax = axes[i,j]
        y = col(segment,detector)
        record = next(r for r in measured if r["event"]==event and r["detector"]==detector)
        assert np.isclose(np.mean(y**2),record["ratio"])
        ax.plot(col(segment,"time_ms"),y,color=color,lw=.8)
        ax.axvline(0,color=ink,ls="--",lw=.8)
        ax.set_title(f"{event}  ·  {detector}  ·  R = {record['ratio']:.2f}",loc="left",fontsize=10)
        ax.grid(axis="y")
        ax.set_xlim(-125,125)
        if i:
            ax.set_xlabel("Time from catalog center (ms)")
        if not j:
            ax.set_ylabel("Filtered strain\n(off-source RMS)")
fig.suptitle("GWOSC detector data · 35–350 Hz taper · 4,096 samples per second",weight="bold")
if get_ipython() is not None:
    plt.show()
else:
    plt.close("all")

# %% [markdown]
# ### 40 · Fit one damped oscillation directly to GW250114
#
# We return to the **unfiltered calibrated samples**, so the symmetric display filter in section 39 never enters this fit. This is a separate classical analysis. The quantum searches and the `qnm` roots provide no grid points, priors or input frequencies.
#
# For H1 and L1 use the detector peak times from [LVK, extended manuscript, supplementary Table II](https://pure.mpg.de/pubman/item/item_3669008_2/component/file_3669009/2509.08054v1.pdf#page=29), respectively 0.2190118 s and 0.2165165 s after GPS 1420878141. Each window begins at the first sample on or after the peak plus $d\times0.337$ ms, with $d\in\{6,10.5,15,20\}$. The three window lengths are $N=64,128,256$ samples. At the nominal $10.5t_M$ delay our 4,096 Hz grid starts 0.22265625 s (H1) and 0.22021484375 s (L1) after the same GPS second. We share the nominal delay with the published comparison. Its sample alignment differs.
#
# For detector $j$, fit a shared frequency and damping rate with independent real quadratures,
#
# $$
# h_j(t)=e^{-\gamma t}\left[a_j\cos(2\pi ft)+b_j\sin(2\pi ft)\right].
# $$
#
# Apply a second difference $D x_i=x_{i+2}-2x_{i+1}+x_i$ within each window to suppress constant and linear trends. For each detector and length, the outer four seconds at each end supply overlapping off-source windows. Let $C$ be their mean outer product after differencing. We whiten with
#
# $$
# LL^\mathsf{T}=C+10^{-8}\frac{\operatorname{tr}C}{N-2} I,\qquad
# y_j=L_j^{-1} D x_j,\qquad
# Q_j=\operatorname{orth}(L_j^{-1}D X_{f,\gamma}).
# $$
#
# The columns of $X$ are the damped cosine and sine. Optimizing over the linear amplitudes reduces the whitened residual sum of squares by
#
# $$
# G(f,\gamma)=\sum_{j=\mathrm{H1,L1}}\left\|Q_j^\mathsf{T}y_j\right\|^2 .
# $$
#
# We maximize $G$ on a grid from 120 to 400 Hz in 2 Hz steps and from 50 to 800 $\mathrm{s}^{-1}$ in steps of 10 $\mathrm{s}^{-1}$. Each control is optimized on the same grid at the corresponding time offset. The two detector terms share only $f$ and $\gamma$. This simple sum allows independent phases and amplitudes and imposes no coherent sky-response model.
#
# For a sensitivity check, take the fitted signal at $N=128$ and delay $10.5t_M$ and add it to each off-source window, retaining the detector-specific fitted amplitudes. In whitened coordinates, the test input is $y_{j,k}^{\rm off}+Q_jQ_j^\mathsf{T}y_j^{\rm on}$ at the selected grid point. Search the same grid again. The recovery range is conditional on this one injected tone and these noise samples.
#
# The window choices overlap and are strongly correlated. The variation in the results diagnoses sensitivity to timing. It gives neither a posterior interval nor a calibrated significance. The fit assumes one damped sinusoid and does not resolve a 221 overtone.

# %%
# Profile over a classical damped sinusoid in a family of fixed post-peak windows.
import fit_strain as fs
from recovery import recovery
profiles,background = fs.analyze()

# Recheck the optimum for every archived window and both individual detectors.
for filename,records in [("profile",profiles),("profile_controls",background)]:
    archived = rows(Path("strain")/(filename+".csv"))
    assert [r["detector"] for r in archived]==[r["detector"] for r in records]
    for q in ("samples","delay","f","gamma","gain"):
        np.testing.assert_allclose(col(records,q),col(archived,q),rtol=1e-7,atol=1e-7)
assert len(profiles)==36 and len(background)==36*22

# Evaluate how changing the analysis start time changes the network estimate.
network = [r for r in profiles if r["detector"]=="network"]
def profile_row(r):
    return [r["detector"],f"{r['duration_ms']:g}",f"{r['delay']:g}",f"{r['f']:.0f}",
            f"{r['gamma']:.0f}",f"{r['tau']:.3f}",f"{r['gain']:.2f}",f"{r['largest_control']:.2f}"]
head = ["Detector","Window ms","Delay / tM","f Hz","γ s⁻¹","τ ms","Gain","Max control"]
show_table(head,[profile_row(r) for r in profiles if r["samples"]==128 and r["delay"]==10.5],
           "GW250114 · single oscillation · common frequency and damping · 31.25 ms window")
show_table(head,[profile_row(r) for r in network],
           "All twelve window choices · H1 and L1 summed profile · 22 off-source controls each")
print(f"Grid points per window {len(fs.F):,}   ·   Network fits at a grid boundary "
      f"{sum(r['edge'] for r in network)}/{len(network)}")

# Test recovery of a known injected tone separately from the astronomical event.
injections = recovery()
for field in ("f","gamma","injected_f","injected_gamma","offset_s"):
    np.testing.assert_allclose(col(injections,field),col(rows("strain/injection.csv"),field))
show_table(["Quantity","Injected","Minimum","Median","Maximum"],
           [[symbol[q],f"{injections[0]['injected_'+q]:g}",
             *[f"{v:g}" for v in np.quantile(col(injections,q),[0,.5,1])]] for q in ("f","gamma")],
           "22 conditional single-tone recoveries · observed ranges only")

# %% [markdown]
# ### 41 · Discussion and conclusions
#
# **An easier measurement problem can still leave a difficult search.** In the earlier experiment, 36,864 shots per fixed candidate gave the ancilla the correct ordering in 100/100 pairs for 220 and 98/100 for 221. In a search, each small cost difference must guide a move in eight variables. At 97,920 total shots, each uniform query gets only 576. Neither paired ancilla schedule produced a single 1% success for either mode at that budget. SPSA reached 3/12 on 221 there, but 0/12 at the larger budget. More shots cannot correct every limitation of the update rule.
#
# **Adaptive allocation across steps in the first campaign.** At 1,566,720 ideal shots, uniform paired ancilla updates reached 8/12 successes for 220 and 6/12 for 221. Their median relative errors were 0.762% and 1.016%. Adaptive allocation gave 6/12 for each mode and median errors of 0.969% and 0.924%. The adaptive schedule improved the median 221 error at the expense of the 220 median. Twelve seeds leave substantial uncertainty. With the same paired update, the two-qubit Pauli estimator reached 0/12 and 1/12. Each Pauli measurement circuit has fewer CNOT gates, while splitting a query among nine bases leaves the estimate sensitive to cancellation.
#
# **A zero count needs context.** At the higher ideal budget, 10 of 12 uniform ancilla searches for 221 reached the target band at a checkpoint. Four of them had drifted out by the final step. Eleven searches recorded no zero bit in the last monitor batch, yet five of those eleven missed the target. For 220, three of eight such zero-count runs missed the target. With a 1% bit-flip probability, uniform ancilla successes fell to 1/12 and 0/12. A deep circuit with realistic gate errors could behave differently again.
#
# **Branch tracking is a separate problem.** All final points in the initial 240 searches were nearest to their intended reference among the three checked roots. No inference about global branch stability follows. The retained BFGS continuation experiment directly exhibits a jump to 222. A small residual alone does not determine the overtone.
#
# **What replicated.** On fresh seeds the ideal ancilla search succeeded in 32/48 runs for 220 and 28/48 for 221. The Pauli search with the same preconditioner reached 2/48 and 3/48. The differences in success rates were 62.5 and 52.1 percentage points. Replacing the preconditioner with the identity produced zero final successes in both modes. The strong classical contribution matters when interpreting the three-qubit result. For 221, even with preconditioning, 36 ideal ancilla trajectories entered the 1% region and eight drifted out. Fifteen of the 36 searches with zero final counts missed the threshold.
#
# **Readout redundancy.** At 1% independent bit errors, voting changed the number of successes from 3 to 27 for 220 and from 2 to 12 for 221, out of 48 in each condition. Relative to the ideal three-qubit search, the 220 gap has a 95% difference interval spanning zero. That does not establish equivalence. For 221 the observed deficit is 33.3 percentage points with a 95% interval of 13.6 to 49.6 points. Voting spends two additional qubits, two additional CNOT gates and three measured bits per shot in total.
#
# **Circuit noise.** With 1% readout errors, the five-qubit fixed-circuit control gave modeled separation ratios of 1.105 for 220 and 0.380 for 221 with ideal gates. A depolarizing parameter of 0.001 per CNOT reduced the ratios to 0.284 and 0.084. These numbers concern two fixed candidates. The compiled searches in sections 26–30 test whether a comparable effect survives many optimization steps.
#
# **Full searches with CNOT noise.** In the new 20-seed groups with perfect readout, increasing $\lambda$ from zero to 0.001 changed 220 successes from 14 to zero with the single ancilla and from 12 to zero with voting. For 221 the counts changed from 9 to 3 and from 12 to zero. Eight of the latter 20 voting runs reached the 1% region on at least one checkpoint, but all eight left before the final point. A zero count of successes in 20 trials still has a Wilson upper bound of about 16%.
#
# At $\lambda=0.001$ with 1% readout errors, the two strategies tied at 4/20 for 220 and 1/20 for 221. Matching success counts concealed a difference in the median relative error for 220, at 3.85% with the single ancilla and 2.44% with voting. All eight vote-minus-single intervals at nonzero $\lambda$ include zero. For 221 with 1% readout errors, the vote count rose from 1 to 3 when $\lambda$ increased from 0.001 to 0.005. This small, nonmonotone change is weak evidence for any ordering. No endpoint in this cohort had a different nearest label. The main failure here was a loss of precision within the chosen neighborhood.
#
# The compiled simulations show why readout redundancy alone is insufficient in this model. It can reduce assignment errors but cannot undo noise introduced before the measurement, including faults on the two extra CNOT gates. The 48-seed replication and this 20-seed circuit-noise experiment have different simulation streams. Their estimates remain separate.
#
# **A first-step budget is a separate calculation.** At 1% readout errors and $\lambda=0.001$, matching the modeled initial contrast precision of the ideal-gate vote required 57,693 shots per probe for 220 and 161,872 for 221. In the 20 extra batches per mode, the median cosines with the clean-gate direction were 0.793 and 0.475. Those 70,260,800 additional shots cover just the starting probes. The first three campaigns used 1,739,059,200 shots in 1,200 complete optimizations. No full-search success rate is available at the enlarged budgets.
#
# **Compact circuit and classical work.** At both starting points the literal singular-value circuit uses 10 CNOT gates for the encoder and 18 for the full five-qubit query. Retaining only the measured flag reduces those figures to 7 and 15. The corresponding dense query uses 26. The compact circuit preserves the ideal cost for every input. Its synthesis also computes the full singular spectrum at every trial, enough information to minimize the cost classically at fixed frequency. A resource reduction in this circuit therefore cannot establish a computational speedup.
#
# **The crossed comparison.** At 1% readout errors with ideal CNOTs, adaptive allocation changed dense-circuit 220 successes from 6/20 to 16/20. The difference was 50 percentage points with a 95% interval of 19.2 to 69.5. Dense 221 successes stayed at 5/20. The median fraction of probe shots going to the two frequency-associated directions rose from 25% to 58–69% across settings. The median number of Aer jobs rose from 20 to 83 because the simulator groups circuits by shot count.
#
# With $\lambda=0.001$, the compact adaptive circuit reached 5/20 for 220, compared with 0/20 for dense uniform. The corresponding change was 25 points with a 95% interval of 3.8 to 46.9. For 221 the comparison went the other way, from 3/20 to 2/20. Nine compact adaptive 221 searches entered the target region and seven left it before the endpoint. All eight intervals for the circuit change alone include zero. The compact circuit saves CNOTs reliably in this compiler. Its effect on search accuracy is less certain.
#
# **The role of the variance estimates.** At $\lambda=0.001$ the compact geometry-only control gave 2/20 successes for 220 and 1/20 for 221. Adaptive minus geometry-only differences were 15 points for 220 and 5 for 221. Both intervals include zero. This exploratory result leaves the benefit of using lagged counts unresolved, even though changing the allocation away from uniform can matter.
#
# The four primary campaigns used 2,240,409,600 simulated shots across 1,520 complete searches. Including the 40 exploratory runs brings the total to 2,303,078,400 shots across 1,560 searches. The fixed-state experiments and the first-step supplement remain separate.
#
# **Physical interpretation.** The first campaign’s high-budget uniform ancilla medians lie inside the six marginal GW250114 intervals. Some are close to a boundary. For example, the median 220 frequency is about 246.72 Hz, compared with a pSEOBNR lower endpoint of 246.7 Hz. Individual runs can lie outside an interval. In the 48-seed replication, the median ideal ancilla frequency for 220 was 246.26 Hz. It falls below that full-signal interval while remaining inside the one-mode ringdown interval of 241–253 Hz. Model choice, start time and joint remnant uncertainty matter more to a physical interpretation than the precision with which a deterministic root is printed. The GW150914 comparison also uses published summaries from the same event as its remnant inputs.
#
# **The strain analysis asks a different question.** Both events have greater filtered mean square in the central quarter second than in any of the 22 comparison windows at either detector. The windows include the merger. For GW250114 the single-oscillation fit at a delay of 10.5 mass times and a duration of 31.25 ms gives a joint grid optimum of 248 Hz and 210 s⁻¹, or 4.76 ms. Over the four starts at that duration the frequency moves from 236 to 252 Hz and the damping rate from 200 to 240 s⁻¹. This variation makes it important to report the window along with the optimum. Adding the 248 Hz, 210 s⁻¹ tone to the 22 comparison windows gave recoveries from 242 to 256 Hz and 170 to 250 s⁻¹. These ranges depend on the assumed tone and noise excerpts. The fit neither identifies a second tone nor reproduces the published analysis.
#
# The calculation demonstrates a simulated measurement-driven update with a small classically constructed operator. The angular eigensolve, radial elimination, state preparation parameters, dilation and optional preconditioner still involve classical work. Direct classical solution of this four-dimensional residual required only 14 determinant evaluations for 220 and 12 for 221 from the same frequency starts. The experiment establishes no quantum advantage. A useful next test would vary the initial frequencies independently of optimizer tuning, then use measured device calibrations to study correlated errors and drift.
#
# ### Sources and data
#
# - [Teukolsky (1973)](https://doi.org/10.1086/152444), [Leaver (1985)](https://doi.org/10.1098/rspa.1985.0119), [Cook & Zalutskiy (2014)](https://doi.org/10.1103/PhysRevD.90.124021) and [Stein (2019)](https://doi.org/10.21105/joss.01683) provide the perturbation theory, continued fraction and numerical conventions.
# - [Spall (1992)](https://doi.org/10.1109/9.119632) describes simultaneous perturbation gradient estimation. The schedules and limits used here are study-specific.
# - [Hicks et al. (2022)](https://doi.org/10.1103/PhysRevA.105.012419) discuss active readout-error mitigation. [Newcombe (1998)](https://pubmed.ncbi.nlm.nih.gov/9595617/) gives the independent-proportions interval.
# - The GW250114 comparisons use [the ringdown results, p. 4](https://doi.org/10.1103/kw5g-d732) and [the full-signal test, p. 5](https://doi.org/10.1103/6c61-fm1n). The GW150914 comparison uses [Ghosh, Brito & Buonanno (2021), Table II](https://doi.org/10.1103/PhysRevD.103.124041).
# - `data/` contains the earlier spin scan, cutoff tests and fixed-state records. `experiments/` separates the new full-search counts, histories, resources and scores. `optimize.py` generates measurements. `analyze.py` scores stored trajectories. The independent 48-seed runs are in `replication/`. Fixed-circuit controls are in `gates/`. See `gates/PROBES.md` and `gates/BUDGET.md` for the separate first-step calculations. The third campaign stores all query histograms, compiled resource counts and independently scored trajectories in `gate_runs/`. The fourth campaign uses `compact.py` and `adaptive_search.py`. See `gates/COMPACT.md` for the circuit audit and `geometry/` for the post hoc control. Its schedules and raw counts are in `allocation/`. The `strain/` folder holds the GWOSC excerpts, source checksums, normalized display traces and profile results. See the accompanying README for the full rerun commands.
