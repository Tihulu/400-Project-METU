"""Build the English study notebook with all figures and measured outputs.

Run this file with the pinned Python environment from 2026/ringdown.
Uses in-process IPython, so execution does not require network sockets.
"""
from pathlib import Path
from textwrap import dedent
import sys
import os

import nbformat as nb
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook, new_output

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
cells = []


def section(key, prose, code=None):
    """One mathematical introduction per executable cell."""
    cells.append(new_markdown_cell(dedent(prose).strip(), id=key))
    if code is not None:
        cells.append(new_code_cell(dedent(code).strip(), id=key + "-code"))


section("frequencies", r"""
# A Two-Qubit Search for Kerr Ringdown Modes
## Can a third qubit guide the search from the first measurement?

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · December 2026

A black hole formed in a merger relaxes through damped gravitational waves. The 220 and 221 modes have nearly the same frequency at the reference parameters of GW250114. They lose amplitude on very different timescales. Can the measured residual of the wave equation identify both complex frequencies?

This study continues a 2022 undergraduate project. The first open-boundary calculation optimized a statevector and measured selected states afterwards. Here we also give a finite number of simulated measurements to the optimizer itself. We compare how close each search comes to its target, including runs that miss it.

**Running this notebook.** Extract `Kerr-Ringdown.zip`, install `requirements.txt` and open the notebook in `2026/ringdown` with that Python environment. Run the cells in order. The notebook rebuilds the operators, samples circuits and repeats selected optimizations. The full ensemble and the previous spin scan are read from the accompanying records. The checks do not overwrite the data. All quantum circuits run in simulation.

### 1 · A clock for the remnant

We choose $e^{-i\omega t}$ and define $\gamma>0$. With $\omega=2\pi f-i\gamma$, the real signal from a single mode has the form

$$
h_n(t)=A_n e^{-\gamma_n t}\cos(2\pi f_n t+\phi_n),
\qquad \tau_n=\frac{1}{\gamma_n}.
$$

The labels 220 and 221 stand for $(\ell,m,n)=(2,2,0)$ and $(2,2,1)$. The last digit distinguishes the fundamental from the first overtone. For detector-frame mass $M_z=(1+z)M_f$ and dimensionless spin $\chi=Jc/(GM_f^2)$,

$$
t_M=\frac{GM_z}{c^3},\qquad
\Omega=t_M\omega=u-iv,\qquad
f=\frac{u}{2\pi t_M},\quad
\gamma=\frac{v}{t_M},\quad \tau=\frac{t_M}{v}.
$$

Only $f$ needs a factor of $2\pi$. We use $M_z=68.4\,M_\odot$ and $\chi=0.68$ as fixed reference values. The trial below is an illustration of the units.
""", r"""
%matplotlib inline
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
from IPython.display import HTML, display
from scipy.stats import binomtest
import scipy, qnm, qiskit, qiskit_aer
from qiskit.quantum_info import Statevector, SparsePauliOp
from qiskit_aer import AerSimulator

# The extracted directory and an adjacent copy of the notebook both work.
for folder in (Path.cwd(), Path.cwd()/"2026/ringdown", Path.cwd()/"Kerr-Ringdown/2026/ringdown"):
    if (folder/"ringdown.py").is_file() and (folder/"experiments").is_dir():
        os.chdir(folder)
        sys.path.insert(0, str(folder))
        break
else:
    raise FileNotFoundError("Extract Kerr-Ringdown.zip and open the notebook in 2026/ringdown.")

import ringdown as rd
from readout import sqrt_psd
from verify import table, check

def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))

def show_table(headers, records, caption=""):
    def cell(value, tag):
        style = "padding:5px 10px;text-align:right;white-space:nowrap"
        return f'<{tag} style="{style}">{html.escape(str(value))}</{tag}>'
    def row(values, tag="td"):
        return "<tr>" + "".join(cell(x, tag) for x in values) + "</tr>"
    body = "".join(row(r) for r in records)
    display(HTML('<div style="overflow-x:auto;margin-bottom:12px"><strong>' +
                 html.escape(caption) + '</strong><table><thead>' + row(headers, "th") +
                 '</thead><tbody>' + body + '</tbody></table></div>'))

teal, rust, blue, ink = "#00796C", "#BC4D1F", "#345AA1", "#172E40"
plt.rcParams.update({"figure.dpi":108, "figure.figsize":(9.2, 3.3), "font.size":10,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "axes.titleweight":"bold", "axes.titlepad":10,
                     "axes.labelcolor":ink, "axes.edgecolor":"#9AABB7", "text.color":ink,
                     "axes.axisbelow":True, "legend.frameon":False, "legend.fontsize":9,
                     "grid.color":"#DAE3EA", "grid.linewidth":.7})
mass, chi = rd.MASS, rd.SPIN
tM = rd.T_SUN * mass
trial = .51 - .08j
f, gamma, tau_ms = rd.physical(trial)
assert np.isclose(tau_ms * gamma, 1000)
print("Python", sys.version.split()[0], "  qnm", qnm.__version__,
      "  Qiskit", qiskit.__version__, "  Aer", qiskit_aer.__version__, "  SciPy", scipy.__version__)
print(f"Detector clock {1e3*tM:.6f} ms  ·  spin {chi}")
print(f"Trial Ω = {trial}   →   {f:.3f} Hz,  {gamma:.3f} s⁻¹,  {tau_ms:.4f} ms")
""")

section("teukolsky", r"""
### 2 · The wave equation and the two open ends

Use $G=c=M=1$ in the field equations. Separating a perturbation as $e^{im\varphi-i\Omega t}S(\vartheta)R(r)$ gives the radial Teukolsky equation for spin weight $s=-2$,

$$
\Delta^{-s}\frac{d}{dr}\left(\Delta^{s+1}\frac{dR}{dr}\right)
+\left[\frac{K^2-2is(r-1)K}{\Delta}+4is\Omega r-\lambda\right]R=0,
$$

$$
\Delta=r^2-2r+\chi^2,\qquad K=(r^2+\chi^2)\Omega-\chi m,\qquad
\lambda=A+\chi^2\Omega^2-2\chi m\Omega.
$$

The angular eigenvalue $A$ depends on $\chi\Omega$. We use the angular spectral problem in [Cook & Zalutskiy](https://doi.org/10.1103/PhysRevD.90.124021) through [qnm](https://doi.org/10.21105/joss.01683). At each trial we choose the eigenvalue closest to $\ell(\ell+1)-s(s+1)=4$ in the spherical limit, with $\ell_{\max}=12$. The choice should be rechecked if the parameter range changes.

The horizons are $r_\pm=1\pm\sqrt{1-\chi^2}$. With $dr_*/dr=(r^2+\chi^2)/\Delta$ and $\Omega_H=\chi/(2r_+)$, the boundary conditions are

$$
R \sim \Delta^{-s} e^{-i(\Omega-m\Omega_H)r_*} \quad (r\to r_+),
\qquad
R \sim r^{-2s-1}e^{+i\Omega r_*} \quad (r\to\infty).
$$

A wave enters the future horizon and escapes to infinity. The time dependence fixes the signs. The earlier reflecting walls play no role here.
""", r"""
s, ell, m, L = -2, 2, 2, 12
bH = np.sqrt(1-chi**2)
rp, rm = 1+bH, 1-bH
omega_H = chi/(2*rp)
A0 = ell*(ell+1)-s*(s+1)
A = qnm.angular.sep_const_closest(complex(A0), s, chi*trial, m, L)
lam = A + (chi*trial)**2 - 2*chi*m*trial
np.testing.assert_allclose([rp+rm, rp*rm], [2, chi**2])
assert np.isclose(qnm.angular.sep_const_closest(complex(A0),s,0j,m,L),4)
print(f"r+ = {rp:.7f}   r− = {rm:.7f}   ΩH = {omega_H:.7f}")
print(f"A = {A:.7f}   λ = {lam:.7f}   Ω − mΩH = {trial - m*omega_H:.7f}")
""")

section("recurrence", r"""
### 3 · A Leaver series with the boundaries built in

The dimensionless coordinate $x=(r-r_+)/(r-r_-)$ runs from zero to one. In [Leaver's approach](https://doi.org/10.1098/rspa.1985.0119), the chosen asymptotic factors multiply a series $\sum_{k\geq 0} b_k x^k$. For the convention used by `qnm`, set $d=\sqrt{1-\chi^2}$ and

$$
\sigma_\pm=\frac{2\Omega r_\pm-m\chi}{2d},\quad
\zeta=i\Omega,\quad \xi=-s-i\sigma_+,\quad \eta=-i\sigma_-.
$$

The following intermediate quantities describe the radial recurrence. Subscript $c$ distinguishes them from the physical damping rate and the recurrence coefficients.

$$
\begin{aligned}
p_c &=d\zeta, & \alpha_c &=1+2s+\xi+\eta-2\zeta,\\
\gamma_c&=1+s+2\eta, &\delta_c&=1+s+2\xi,\\
\mu_c&=(\gamma_c+\delta_c)/2, \\
\sigma_c&= A+(\chi^2-8)\Omega^2+p_c(2\alpha_c+\gamma_c-\delta_c)
  +(1+s-\mu_c)(s+\mu_c).
\end{aligned}
$$

$$
\begin{aligned}
D_0&=\delta_c, &
D_1&=4p_c-2\alpha_c+\gamma_c-\delta_c-2,\\
D_2&=2\alpha_c-\gamma_c+2, &
D_3&=\alpha_c(4p_c-\delta_c)-\sigma_c,\\
D_4&=\alpha_c(\alpha_c-\gamma_c+1).
\end{aligned}
$$

With $b_{-1}=0$, the recurrence is

$$
\alpha_k b_{k+1}+\beta_k b_k+\eta_k b_{k-1}=0,\qquad
\begin{aligned}
\alpha_k&=(k+1)(k+D_0),\\
\beta_k&=k(-2k+D_1+2)+D_3,\\
\eta_k&=(k-1)(k+D_2-2)+D_4.
\end{aligned}
$$

We check the explicit expressions against the library implementation at the trial frequency.
""", r"""
zeta = 1j*trial
xi = -s - 1j*(2*trial*rp - m*chi)/(2*bH)
eta = -1j*(2*trial*rm - m*chi)/(2*bH)
pc = bH*zeta
ac, gc, dc = 1+2*s+xi+eta-2*zeta, 1+s+2*eta, 1+s+2*xi
mu = (gc+dc)/2
sig = A + (chi**2-8)*trial**2 + pc*(2*ac+gc-dc) + (1+s-mu)*(s+mu)
D = [dc, 4*pc-2*ac+gc-dc-2, 2*ac-gc+2, ac*(4*pc-dc)-sig, ac*(ac-gc+1)]
np.testing.assert_allclose(D, qnm.radial.D_coeffs(trial,chi,s,m,A), atol=1e-13, rtol=0)
N = 192
k = np.arange(N+1)
upper = (k+1)*(k+D[0])
diagonal = k*(-2*k+D[1]+2)+D[3]
lower = (k-1)*(k+D[2]-2)+D[4]
np.testing.assert_allclose([upper,diagonal,lower], rd.recurrence(trial,chi,N,L))
show_table(["k","αₖ","βₖ","ηₖ"], [[j, f"{upper[j]:.4f}", f"{diagonal[j]:.4f}",
                                    f"{lower[j]:.4f}" if j else "× b₋₁ = 0"] for j in range(4)],
           "First four recurrence rows")
""")

section("matrix", r"""
### 4 · Compress the radial tail

Closing the finite recurrence with $b_{N+1}=0$ gives $d_N=\beta_N$. The continued fraction is the result of eliminating one coefficient at a time,

$$
d_k=\beta_k-\frac{\alpha_k\eta_{k+1}}{d_{k+1}},\quad k=N-1,\ldots,3,\qquad
T_0=\begin{pmatrix}
\beta_0&\alpha_0&0&0\\
\eta_1&\beta_1&\alpha_1&0\\
0&\eta_2&\beta_2&\alpha_2\\
0&0&\eta_3&d_3
\end{pmatrix}.
$$

The first four complex amplitudes remain. We divide each row by its Euclidean norm, $T_{ij}=(T_0)_{ij}/\|(T_0)_{i,:}\|_2$. This preserves the null space while changing the relative weight of the residuals away from a zero. The cutoff $N$ controls a series approximation. The physical domain still extends to infinity.
""", r"""
tail = diagonal[N]
for j in range(N-1,2,-1):
    tail = diagonal[j] - upper[j]*lower[j+1]/tail
raw = np.diag([*diagonal[:3],tail]) + np.diag(upper[:3],1) + np.diag(lower[1:4],-1)
T = raw / np.linalg.norm(raw, axis=1, keepdims=True)
np.testing.assert_allclose(T, rd.block(trial,chi,N,L), atol=1e-13)
print("Row-normalized matrix T")
print(np.round(T,4))
print("Row norms", np.linalg.norm(T,axis=1))
""")

section("observable", r"""
### 5 · From the radial equations to 16 Pauli coefficients

A nonzero vector in the kernel of $T(\Omega)$ represents a candidate mode. We measure the squared residual with a Hermitian observable,

$$
H(\Omega)=T^\dagger T,\qquad
C(\Omega,\theta)=\langle\psi(\theta)|H(\Omega)|\psi(\theta)\rangle
=\|T(\Omega)\psi(\theta)\|_2^2.
$$

At fixed $\Omega$, minimization over all normalized states gives $\sigma_{\min}(T)^2$. Searching over $\Omega$ makes this a nonlinear spectral problem. The cost is dimensionless. The measured value of $C$ is neither a particle energy nor the quasinormal frequency.

For two qubits, $\operatorname{Tr}(P_iP_j)=4\delta_{ij}$, hence

$$
H=\sum_{P\in\{I,X,Y,Z\}^{\otimes 2}}c_P P,\quad
c_P=\frac{\operatorname{Tr}(P H)}{4},\qquad c_{II}=1.
$$

The identity coefficient follows from $\operatorname{Tr}H=\|T\|_F^2=4$.
""", r"""
H = T.conj().T @ T
coeff = rd.pauli(T)
op = SparsePauliOp(rd.LABELS, coeff)
np.testing.assert_allclose(op.to_matrix(), H, atol=1e-13)
assert np.isclose(coeff[0],1) and np.linalg.eigvalsh(H).min() >= -1e-13
show_table(["q₁ / q₀",*"IXYZ"], [[p,*[f"{x:+.7f}" for x in row]]
                                 for p,row in zip("IXYZ", coeff.reshape(4,4))],
           "Pauli coefficients at the illustrative trial")
""")

section("ansatz", r"""
### 6 · Encode a normalized complex vector

Use the computational order $|q_1 q_0\rangle$. Four complex amplitudes have six independent real parameters after removing normalization and global phase. With $c_a=\cos a$ and $s_a=\sin a$,

$$
|\psi(a,b,c,p,q,r)\rangle=
\begin{pmatrix}
c_a c_b\\
c_a s_b e^{ip}\\
s_a c_c e^{iq}\\
s_a s_c e^{ir}
\end{pmatrix}.
$$

Set $b_0=1$ and use the first three recurrence equations at the trial $\Omega$ to initialize the other amplitudes. The last row generally remains unsatisfied. The statevector below checks the circuit against the formula. Its exact cost is confined to this illustration and the noiseless baseline.
""", r"""
angles = rd.seed_angles(T)
a,b,c,p,q,r = angles
analytic = np.array([np.cos(a)*np.cos(b), np.cos(a)*np.sin(b)*np.exp(1j*p),
                     np.sin(a)*np.cos(c)*np.exp(1j*q), np.sin(a)*np.sin(c)*np.exp(1j*r)])
qc = rd.circuit(angles)
psi = Statevector.from_instruction(qc)
np.testing.assert_allclose(psi.data, analytic, atol=1e-13)
np.testing.assert_allclose((T@psi.data)[:3], 0, atol=1e-13)
trial_cost = np.linalg.norm(T@psi.data)**2
np.testing.assert_allclose(psi.expectation_value(op), trial_cost, atol=1e-13)
print("Angles (rad)", angles.round(5))
print("Amplitude magnitudes", np.abs(psi.data).round(5))
print(f"Trial squared residual {trial_cost:.8g}")
""")

section("dilation", r"""
### 7 · Encode the residual in one auxiliary qubit

Row normalization bounds $\|T\|_2\leq\|T\|_F=2$. The contraction $B=T/2$ admits the unitary dilation

$$
U=\begin{pmatrix}
 B & (I-BB^\dagger)^{1/2}\\
 (I-B^\dagger B)^{1/2} & -B^\dagger
\end{pmatrix}.
$$

Initialize $q_2$ in $|0\rangle$. The two output blocks are $B|\psi\rangle$ and $(I-B^\dagger B)^{1/2}|\psi\rangle$. The first block has probability

$$
p_0=\Pr(q_2=0)=\|B\psi\|_2^2=C/4 .
$$

Computing the square roots and assembling the dense $8\times8$ unitary are classical operations. The two-stage diagram shows the six-angle preparation and one residual measurement. The open control denotes a rotation conditional on zero.
""", r"""
B = T / 2
I = np.eye(4)
U = np.block([[B, sqrt_psd(I-B@B.conj().T)],
              [sqrt_psd(I-B.conj().T@B), -B.conj().T]])
np.testing.assert_allclose(U.conj().T @ U, np.eye(8), atol=1e-13)
np.testing.assert_allclose(U[:4,:4], B, atol=1e-13)
probe = qiskit.QuantumCircuit(3,1)
probe.compose(qc, [0,1], inplace=True)
probe.unitary(U, [0,1,2], label="U")
probe.measure(2,0)
print(f"Unitarity error in Frobenius norm {np.linalg.norm(U.conj().T@U-np.eye(8)):.3g}")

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
gate(4.8,1,r"$P(q)$")
gate(6.35,0,r"$P(r-p-q)$",1.58)
gate(7.98,1,r"$U(\Omega)$",1.12,2.5,blue)
gate(9.42,2,"Count 0",1.33,.60,rust)
ax.text(3.65,2.57,"Two system qubits · state preparation",ha="center",weight="bold",color=teal)
ax.text(8.65,2.57,"Ancilla readout",ha="center",weight="bold",color=blue)
plt.show()
""")


section("measurement", r"""
### 8 · Compare two estimators at equal cost in shots

For $S$ independent shots, $k\sim\mathrm{Binomial}(S,p_0)$ and

$$
\widehat C_{\rm aux}=\frac{4k}{S},\qquad
\operatorname{Var}(\widehat C_{\rm aux})=\frac{16p_0(1-p_0)}{S},\qquad
\Pr(k=0)=(1-p_0)^S .
$$

Even a nonzero residual can produce zero counts. The interval below is a two-sided 95% Clopper–Pearson interval for the probability of measuring zero, conditional on this circuit.

The Pauli estimator instead divides $S$ among the nine joint bases $j\in\{X,Y,Z\}^2$. A term such as $XI$ is assigned to $XZ$ and ignores the second bit. For outcome $b=b_1 b_0$, let $n_{jb}$ denote its count. The parity weight and combined estimate are

$$
w_{jb}=\sum_{\substack{P\ne II\\j(P)=j}}c_P(-1)^{\sum_{d:P_d\ne I}b_d},
\qquad
\widehat C_{\rm P}=c_{II}+\frac{9}{S}\sum_{j,b} n_{jb}w_{jb}.
$$

Combining all terms from one circuit before averaging retains their covariance. Cancellation of noisy terms can yield negative estimates. Both samples below use the same trial state. These illustrative shots are outside the search budgets.
""", r"""
S = 9*1024
backend = AerSimulator(method="statevector", max_parallel_threads=1)
aux = backend.run(probe, shots=S, seed_simulator=914).result().get_counts()
k0 = aux.get("0",0)
ci = binomtest(k0,S).proportion_ci(confidence_level=.95, method="exact")
meas = rd.measurement_circuits(angles)
hist = backend.run(meas, shots=S//9, seed_simulator=2718).result().get_counts()
array = np.array([[h.get(f"{bit:02b}",0) for bit in range(4)] for h in hist])
assert sum(aux.values()) == array.sum() == S
pauli_est = coeff[0] + np.sum(array*rd.outcome_weights(coeff))/(S//9)
print(f"Ancilla  ·  3 qubits  ·  k/S = {k0}/{S}  ·  95% interval for p₀ [{ci.low:.7f}, {ci.high:.7f}]")
print(f"C estimates   ancilla {4*k0/S:.6f}    Pauli {pauli_est:.6f}    exact trial check {trial_cost:.6f}")
show_table(["Basis", "00","01","10","11"], [[j,*h] for j,h in zip(rd.BASES,array)],
           "Aer · two system qubits · 1,024 shots in each basis")
""")

section("fixed-readout", r"""
### 9 · What did the earlier readout experiment establish?

At $\chi=0.68$, take a previously optimized state and a second state at $\Omega' = 1.05u-iv$. A classical singular-value decomposition supplies the minimum-residual vector at the detuned point. Each of 100 pairs compares their measured costs, with ties counted as failures,

$$
\widehat p_{\mathrm{order}}
=\frac{1}{100}\sum_{j=1}^{100}
\mathbf{1}\{\widehat C_j(\Omega')>\widehat C_j(\Omega)\}.
$$

Every sampled on-target ancilla cost happened to be zero. Thus in these records the order is correct whenever a zero bit occurs at least once for the detuned state. A budget of $S$ means $S$ shots **per state**, or $2S$ per pair. This ordering experiment makes no parameter updates. The audit reconstructs the earlier results from their stored counts and checks the physical conversions.
""", r"""
check()
order = table("ordering")
auxiliary = table("ancilla")
Awin = {(int(r["mode"]),int(r["budget"])):int(r["positive"])
        for r in auxiliary if float(r["detune"])==.05}
Pwin = {(int(r["mode"]),9*int(r["shots"])):int(r["ordered"]) for r in order}
budgets0 = sorted({budget for mode,budget in Awin})
prior_A = sum(int(r["reps"])*int(r["budget"]) for r in auxiliary)
prior_P = sum(int(r["reps"])*9*int(r["shots"]) for r in table("sampling"))
print(f"Earlier fixed-state shots   Pauli {prior_P:,}   ancilla {prior_A:,}   total {prior_P+prior_A:,}")
show_table(["Shots per state","220 · Pauli","220 · ancilla","221 · Pauli","221 · ancilla"],
           [[f"{b:,}",*[f"{d[m,b]}%" for m in (220,221) for d in (Pwin,Awin)]] for b in budgets0],
           "Ordering a 5% frequency offset · Qiskit Aer · 100 pairs per entry")
""")

section("baseline", r"""
### 10 · Matched local starts and a noiseless reference

For $x=(u,v,a,b,c,p,q,r)$ write $F(x)=T(\Omega)\psi(\theta)$. The original two-qubit statevector VQE minimizes the exact Pauli expectation using BFGS. It receives the classical gradient

$$
\partial_i C=2\operatorname{Re}\left[F^\dagger \partial_i F\right].
$$

The six angle derivatives are analytic. The two derivatives of $T$ use centered differences with step $2\times10^{-6}$. The finite-shot searches below do not call this gradient. They share the starting frequencies

$$
\Omega_{220}^{(0)}=0.50-0.08i,\qquad
\Omega_{221}^{(0)}=0.50-0.24i
$$

and initialize angles from the first three recurrence equations. These are local searches with prior knowledge of the approximate frequency region and relative damping. Neither is a blind discovery of an unknown spectrum.

This cell repeats the exact baseline from both starting points and then obtains the classical comparison with `qnm`. The classical root finder uses the same family of angular and radial kernels. Agreement checks the numerical search and embedding, with shared modeling assumptions.
""", r"""
import optimize as opt
start = dict(opt.START)
modes = tuple(start)
exact, exact_paths, checks = {}, {}, []
for mode,z0 in start.items():
    z,theta,loss,sol,path = rd.variational(chi, z0)
    np.testing.assert_allclose(path[0], opt.init(mode), atol=1e-14)
    exact[mode],exact_paths[mode] = z,path
    checks.append((mode,z,loss,sol))
ref = {m:rd.classical(chi,m-220) for m in (*modes,222)}
show_table(["Mode","Method","f (Hz)","γ (s⁻¹)","τ (ms)","|ΔΩ|","Iterations","Status"],
           [[m,method,*[f"{a:.7f}" for a in rd.physical(point)],
             f"{abs(point-ref[m]):.2e}" if code else "—",sol.nit if code else "—",sol.status if code else "—"]
            for m,z,loss,sol in checks
            for method,point,code in (("qnm",ref[m],False),("2q BFGS",z,True))],
           "Matched starts · Qiskit Statevector · no shots")
for m,z,loss,sol in checks:
    print(f"{m}   {sol.nfev} exact cost calls   C = {loss:.2e}   {sol.message}")
""")

section("tracking", r"""
### 11 · When a small residual finds the wrong overtone

The earlier two-qubit study used the previous frequency as the starting point at the next spin. At $\chi=0$ it began near $0.39-0.09i$ for 220 and $0.355-0.28i$ for 221. A correct root can have the wrong physical label. We inspect the extra direct jump from $0.85$ to $0.90$ separately from the retained scan,

$$
d_n=\left|\Omega_{\rm BFGS}(0.90)-\Omega_{22n}^{\rm ref}(0.90)\right|,\qquad n=1,2.
$$

At the coarser step BFGS reaches 222. Inserting $0.875$ keeps the continuation on 221. Both final costs are tiny. The marker on the right shows the extra run, excluded from the count of 46 retained roots. Status 2 in SciPy BFGS flags loss of precision. We keep those records and examine their actual errors.

We also check a separate classical numerical error by solving $\det T_{N,L}=0$ at different radial cutoffs $N$ and angular limits $L$. This probes discretization and solver accuracy separately from shot noise.
""", r"""
scan, branches, conv = table("modes"), table("branches"), table("convergence")
print(f"Retained {len(scan)} roots over {len(set(r['spin'] for r in scan))} spins."
      f"  Status counts {dict(Counter(int(r['status']) for r in scan))}."
      f"  Worst |ΔΩ| {max(float(r['abs_error']) for r in scan):.3g}.")
show_table(["Last step in χ","C","d₁ to 221","d₂ to 222","Nearest"],
           [[f"{r['start']} → {r['end']}",*[f"{float(r[key]):.3e}" for key in
            ("loss","distance_221","distance_222")],
            min((221,222),key=lambda j:float(r[f"distance_{j}"]))] for r in branches],
           "An intentional change of continuation step")
cuts = defaultdict(dict)
for r in conv:
    if float(r["spin"])==chi:
        cuts[int(r["N"]),int(r["L"])][int(r["mode"])] = float(r["error"])
show_table(["N","L","220 · |ΔΩ|","221 · |ΔΩ|"],
           [[*nl,*[f"{v[m]:.2e}" for m in modes]] for nl,v in cuts.items()],
           "Classical cutoff check at χ = 0.68")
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
    ax.scatter(.9,float(branches[0][key]),color=rust,marker="x",s=88,lw=2,label="Jump to 222",zorder=4)
axes[1].legend(loc="center left")
fig.suptitle("23 spins · two-qubit statevector BFGS · no shots · lines join qnm references",weight="bold")
plt.show()
""")


section("geometry", r"""
### 12 · What the classical code knows during a shot-based search

The state is small enough to describe classically. Let $w=\psi(\theta)$ and let $V$ be three orthonormal complex columns spanning $w^\perp$. With $Q=[V,iV]$, the six real tangent coordinates $d_\psi$ change the amplitudes without an infinitesimal change in norm or global phase. The update map is

$$
\mathcal R_x(d)=
\left(
\operatorname{clip}((u,v)+d_\Omega),
\operatorname{encode}\frac{w+Qd_\psi}{\|w+Qd_\psi\|}
\right),\quad d=(d_\psi,d_\Omega).
$$

The frequency box is $0.25\le u\le0.80$, $0.025\le v\le0.65$. In what follows $\mathcal L_{A,F}(d)$ divides the entire vector by $\max(1,\|d_\psi\|/A,\|d_\Omega\|/F)$.

**Paired finite differences.** Classical preprocessing builds a real Jacobian of the residual, with centered matrix differences of step $2\times10^{-6}$,

$$
J_c=[TQ,(\partial_uT)w,(\partial_vT)w],\qquad
\begin{pmatrix}\Re J_c\\ \Im J_c\end{pmatrix}=Q_RR,\qquad L=R^+.
$$

The pseudoinverse discards singular values below $10^{-8}$ of the largest. This is substantial classical information. It makes the local response to steps in different directions more nearly uniform. It supplies neither the exact objective nor its gradient. For step $i=0,\ldots,9$, column $\ell_j$ of $L$ sets a pair of trial points,

$$
h_j=\min\left(0.033(0.94)^i,\frac{0.08}{\|\ell_{j,\psi}\|},\frac{0.012}{\|\ell_{j,\Omega}\|}\right),
\quad
g_j=\frac{\widehat C(\mathcal R_x(h_j\ell_j))-\widehat C(\mathcal R_x(-h_j\ell_j))}{4h_j}.
$$

Zero denominators in the step selection use a $10^{-12}$ floor. The difference estimates the derivative of $C/2$ in that column direction. The update is

$$
x^+=\mathcal R_x\left(\mathcal L_{A_i,F_i}\left[-\frac{0.53}{1+0.38i}Lg\right]\right),
\quad A_i=\frac{0.095}{1+0.25i},\quad F_i=\frac{0.014}{1+0.29i}.
$$

**SPSA.** To remove the Jacobian, the simultaneous perturbation method uses two measured costs per update and a vector $\epsilon$ of independent random signs. In the same local coordinates use scales $D=\mathrm{diag}(0.055,\ldots,0.055,0.012,0.012)$ and iteration $j=0,\ldots,79$,

$$
\begin{aligned}
c_j &= \frac{0.45}{(j+1)^{0.101}},&
a_j &= \frac{0.12}{(1+j/5)^{0.70}},\\
g&=\frac{\widehat C(\mathcal R_x(c_jD\epsilon))-\widehat C(\mathcal R_x(-c_jD\epsilon))}{2c_j}\epsilon,\\
x^+&=\mathcal R_x\big(\mathcal L_{0.026,0.005}(-a_j Dg/0.055^2)\big).
\end{aligned}
$$

SPSA uses no derivatives of $T$. It still uses the common classical initialization, state parametrization and circuit construction. The comparison changes both optimizer and preconditioning. A performance difference cannot be attributed to the Jacobian alone.
""", r"""
def local_geometry(mode):
    x = opt.init(mode)
    w,Q = frame = opt.chart(x)
    np.testing.assert_allclose(w.conj()@Q, 0, atol=1e-14)
    np.testing.assert_allclose((Q.conj().T@Q).real, np.eye(6), atol=1e-14)
    Lpre = opt.metric(x, frame)
    points,_ = opt.paired(x,0)
    excursions = np.stack([y[:2]-x[:2] for y in points])
    assert len(points)==16 and np.max(np.linalg.norm(excursions,axis=1)) <= .012+1e-12
    return (mode,complex(x[0],-x[1]),f"{np.linalg.cond(Lpre):.2f}",
            f"{np.max(np.linalg.norm(excursions,axis=1)):.6f}")
show_table(["Mode","Starting Ω","Condition number of L","Largest |ΔΩ| probe"],
           [local_geometry(m) for m in modes], "Local geometry at the first paired update")
""")

section("replay", r"""
### 13 · Run two complete three-qubit searches

A checkpoint costs 16 probes plus a fresh monitor measurement. This gives one paired step or eight two-query SPSA steps per checkpoint. The final state is always the last iterate. The monitor never selects a winning point. In the adaptive arm it informs the next shot allocation.

$$
S_{\mathrm{tot}}=\sum_{i=0}^{9}17S_i,\qquad
S_{\rm uniform}=S_{\mathrm{tot}}/170\in\{576,\;9216\}.
$$

We execute the uniform ancilla algorithm at the smaller budget for seed 101. Qiskit Aer uses its statevector simulation engine to generate finite-shot counts. The optimizer receives only $4k/S_i$ from each circuit. It never requests a saved statevector or reference root. We independently reconstruct the first update from its 16 raw counts for each mode.
""", r"""
lo,hi = opt.BUDGETS
demo = {}
fields = ("u","v",*opt.ANGLES)
for m in modes:
    history0,raw0,_ = opt.run("ancilla",m,lo,101)
    demo[m] = history0,raw0
    assert len(history0)==11 and len(raw0)==170 and history0[-1]["shots"]==lo
    assert all(r["cost"]==4*r["k"]/r["eval_shots"] for r in raw0)
    assert sum(r["eval_shots"] for r in raw0)==lo
    points,apply_step = opt.paired(opt.init(m),0)
    np.testing.assert_allclose(points, [[r[q] for q in fields] for r in raw0[:16]])
    changed = apply_step([4*r["k"]/r["eval_shots"] for r in raw0[:16]])
    np.testing.assert_allclose(changed,[history0[1][q] for q in fields],rtol=0,atol=1e-14)
def display_step(m,i):
    r = demo[m][0][i]
    return (f"{r['u']:.6f} − {r['v']:.6f}i",
            f"{r['k']}/{r['eval_shots']}" if i else "—",
            f"{r['cost']:.5f}" if i else "—")
show_table(["Step","Total shots","220 · Ω","k/S","Ĉ","221 · Ω","k/S","Ĉ"],
           [[i,f"{r['shots']:,}",*display_step(220,i),*display_step(221,i)]
            for i,r in enumerate(demo[220][0])],
           "Uniform paired updates · seed 101 · Aer · 3 qubits · 97,920 shots per mode · monitor counts")
""")

section("budget", r"""
### 14 · The shot ledger and its adaptive alternative

Each seed label from 101 through 112 is used for every treatment. The random stream also depends on method, mode, budget and readout noise. Matching labels balances replication without forcing distinct circuits to share the same random draws. We use 12 realizations per condition.

For the adaptive ancilla run, $R_i$ is the remaining shot budget divided by 17 and $w_i=(i+1)^{0.65}$. Given the preceding monitor count $k_{i-1}$, the weighting and allocation are

$$
b_0=1,\quad b_i=\operatorname{clip}_{[0.85,1.35]}\sqrt{\frac{2}{k_{i-1}+0.5}},\qquad
S_i=\operatorname{round}\left(R_i
\frac{b_iw_i}{b_iw_i+\sum_{j>i}w_j}\right).
$$

The allocation leaves at least one shot per future query and uses the remainder at the last checkpoint. It responds to a count, which itself depends on the number of preceding shots. This is a heuristic.

Across this campaign, scheduled Aer jobs use disjoint blocks of 256 seed values. Seven duplicate job IDs were reassigned deterministically and the affected runs repeated before scoring. The following audit checks every stored histogram for normalization, recovers every ancilla cost from $k$, checks the schedule and confirms that the two fresh search trajectories reproduce the archived counts. Each Pauli query contains nine histograms. Each ancilla query contains one.
""", r"""
exp = Path("experiments")
runs = rows(exp/"runs.csv")
histories = rows(exp/"history.csv")
summaries = rows(exp/"summary.csv")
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
expected = set(opt.configurations())
assert len(runs)==len(expected) and {key(r) for r in runs}==expected
with gzip.open(exp/"counts.csv.gz","rt",newline="") as src:
    for row in csv.DictReader(src):
        config = key(row)
        method,m,budget,seed,noise = config
        if int(row["job_index"])==0:
            job = int(row["job_seed"])
            assert job%256==0 and job not in job_ids
            job_ids.add(job)
        shots,i = int(row["eval_shots"]),int(row["step"])-1
        query = int(row["query"])-1
        assert query==query_counts[config] and i==query//17
        if method=="adaptive":
            pre = ledger[config] - (query%17)*shots
            assert shots==opt.allocation(i,(budget-pre)//17,previous_k.get(config))
        else:
            assert shots==budget//170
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
""")


section("errors", r"""
### 15 · Score every final iterate after the search

We measure oscillation-frequency error in Hz, damping-time error in ms, and dimensionless complex error,

$$
E_f=\frac{|u-u_*|}{2\pi t_M},\qquad
E_\tau=10^3 t_M|v^{-1}-v_*^{-1}|,\qquad
E_\Omega=|\Omega-\Omega_*|,\qquad e=E_\Omega/|\Omega_*|.
$$

The starred values correspond to the appropriate `qnm` reference. A success requires $e\le0.01$ and the nearest reference among 220, 221 and 222 to be the requested target. A wrong nearest label is only a warning. A point far from all three roots need not have converged to any branch. We also show the effect of relaxing the threshold to 2%.

For $k$ successes in $n=12$ seeds, $\hat p=k/n$. The two-sided 95% Wilson score interval for a fixed condition is

$$
\frac{\hat p+z^2/(2n)\ \pm\ z\sqrt{\hat p(1-\hat p)/n+z^2/(4n^2)}}{1+z^2/n},
\quad z=\Phi^{-1}(0.975).
$$

The intervals capture finite replication under the chosen simulation settings. The error columns give medians across **all** runs, including failures.
""", r"""
from statistics import NormalDist
def score_check(r):
    m = int(r["mode"])
    z = complex(float(r["u"]),-float(r["v"]))
    f,g,t = rd.physical(z)
    f0,g0,t0 = rd.physical(ref[m])
    d = abs(z-ref[m])
    e = d/abs(ref[m])
    nearest = min(ref,key=lambda q: abs(z-ref[q]))
    observed = [float(r[q]) for q in ("f","gamma","tau","f_error","tau_error","abs_error","rel_error")]
    np.testing.assert_allclose(observed,[f,g,t,abs(f-f0),abs(t-t0),d,e],atol=2e-10,rtol=0)
    assert int(r["nearest"])==nearest and int(r["wrong"])==int(nearest!=m)
    assert int(r["success"])==int(nearest==m and e<=.01)
def bounds(k,n):
    z = NormalDist().inv_cdf(.975)
    p = k/n
    offset = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return (p+z*z/(2*n)+np.array([-offset,offset]))/(1+z*z/n)
def col(rows0,field):
    return np.array([float(r[field]) for r in rows0])
for row in histories+runs:
    score_check(row)
sets = defaultdict(list)
for r in runs:
    sets[group(r)].append(r)
def group_stats(config):
    records = sets[config]
    win,n = int(sum(col(records,"success"))),len(records)
    assert sorted(int(r["seed"]) for r in records)==list(opt.SEEDS)
    archived = next(r for r in summaries
                    if (r["method"],int(r["mode"]),int(r["budget"]),float(r["noise"]))==config)
    ends = bounds(win,n)
    np.testing.assert_allclose(ends,[float(archived[q]) for q in ("ci_low","ci_high")],atol=1e-14)
    assert int(archived["wins"])==win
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
""")

section("paths", r"""
### 16 · Convergence, spread and shot efficiency

A low measured cost can occur by chance. We therefore track the independently scored relative frequency error at each checkpoint. At checkpoint $i$ we plot

$$
X_i=\operatorname{median}_s\left[17\sum_{j=1}^{i}S_{s,j}\right],\qquad
Y_i=100\operatorname{median}_s[e_{s,i}].
$$

Here $s$ indexes seeds, and the checkpoint sum starts at one. Bands span the 25th to 75th percentiles. Adaptive paths need different cumulative shots at the same checkpoint, so horizontal positions use the median spend. Lines connect checkpoints for readability. They add no intermediate trials.

For shot accounting we report $\hat p_{\mathrm{success}}10^6/S_{\rm tot}$, the observed number of successful endpoints per million shots. This descriptive ratio can be quite unstable with 12 seeds.

A trajectory may enter the tolerance band and leave it. We count a lost success when $\max_i I_i=1$ but $I_{10}=0$, with $I_i$ the success indicator at checkpoint $i$. Because the test uses the reference, an earlier visit is a retrospective diagnostic. It cannot serve as a stopping rule.
""", r"""
colors = {"pauli":rust,"ancilla":teal,"adaptive":blue,"spsa":"#84528B"}
styles = {"pauli":"o","ancilla":"s","adaptive":"^","spsa":"D"}
segments = defaultdict(list)
for row in histories:
    segments[group(row),int(row["step"])].append(row)
def checkpoint(method,m,budget,i):
    block = segments[(method,m,budget,0),i]
    assert len(block)==len(opt.SEEDS)
    return (np.median(col(block,"shots"))/1000,*np.quantile(100*col(block,"rel_error"),[.25,.5,.75]))
fig,axes = plt.subplots(2,2,figsize=(10,6.6),sharey=True,layout="constrained")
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
plt.show()
def efficiency(m,b,method):
    group0 = sets[method,m,b,0]
    return np.mean(col(group0,"success"))*1e6/b
show_table(["Mode","Budget",*[names[m] for m in opt.METHODS]],
           [[m,f"{b:,}",*[f"{efficiency(m,b,method):.3f}" for method in opt.METHODS]]
            for m in modes for b in (lo,hi)],"Successful endpoints per million ideal shots")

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
""")

section("readout-stress", r"""
### 17 · Stress the readout

In the high-budget stress test each measured bit flips with probability $\epsilon=0.01$ in either direction. A noisy ancilla zero has probability $p'_0=\epsilon+(1-2\epsilon)p_0$, so

$$
\mathbb E[\widehat C_{\rm aux}^{\,\prime}]=4\epsilon+(1-2\epsilon)C,
\quad \operatorname{Var}(\widehat C_{\rm aux}^{\,\prime})=
16p'_0(1-p'_0)/S.
$$

Even where $C=0$, the expected estimate is 0.04. A common offset cancels in a paired difference, but the variance near a root increases. For a Pauli string of non-identity weight $w$, independent flips scale its mean by $(1-2\epsilon)^w$. This changes the relative weight of single-qubit and two-qubit terms.

We report both affected methods without error mitigation. There are no gate errors, coherence times, leakage or correlated effects in this model. It is a sensitivity test.
""", r"""
show_table(headers,[group_stats((method,m,hi,.01)) for m in modes for method in ("pauli","ancilla")],
           f"Aer · independent 1% readout errors · {hi:,} shots per search")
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
""")


section("resources", r"""
### 18 · Circuit depth and computational cost

We recompile the initial-point circuits with basis $\{R_z,\sqrt X,X,\mathrm{CX}\}$, optimization level 1, all-to-all connectivity and transpiler seed 19. Depth includes the final measurement. Each query uses either nine basis circuits or one dilation. With $G_j$ CNOT gates in a circuit, a rough execution cost is

$$
N_{\mathrm{CX}}\simeq \sum_j S_jG_j.
$$

This extrapolation assumes that the initial decomposition is representative. A dense dilation needs extra classical work at every trial. The actual Aer runs simulate a unitary instruction. They do not execute the hardware decomposition.

The archived wall times include simulation, classical preprocessing and optimizer updates for each search. Compilation diagnostics are separate. Cache state, concurrent processes, start-up and simulator implementation all affect timings. In particular, `qnm` can construct and cache a whole mode sequence on first use. These figures do not measure quantum speedup.
""", r"""
resources = rows(exp/"resources.csv")
def compile_start(m):
    x = opt.init(m)
    measurements = [("Z",opt.ancilla_circuit(opt.matrix(x),x[2:]))]
    measurements += list(zip(rd.BASES,rd.measurement_circuits(x[2:])))
    for basis,circuit in measurements:
        built = qiskit.transpile(circuit,basis_gates=["rz","sx","x","cx"],
                                 optimization_level=1,seed_transpiler=19)
        saved = next(r for r in resources if int(r["mode"])==m and r["basis"]==basis)
        assert [built.num_qubits,built.depth(),built.count_ops()["cx"]]==[
            int(saved[q]) for q in ("qubits","depth","cx")]
for m in modes:
    compile_start(m)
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
""")

section("observations", r"""
### 19 · Compare with published ringdown estimates

For GW250114, the [LVK ringdown analysis](https://doi.org/10.1103/kw5g-d732) reports one-mode 220 results at $10.5t_M$ after the reference peak and two-mode, shared-Kerr 221 results at $6t_M$. These estimates have different model assumptions and start times. The 220 damping rate is $221^{+39}_{-32}\,\mathrm{s}^{-1}$, or $[189,260]\,\mathrm{s}^{-1}$. This corrects the former transcription of the lower uncertainty as 38. The [full-signal analysis](https://doi.org/10.1103/6c61-fm1n) gives a separate pSEOBNR comparison for 220. We keep the original variables because $\tau=1/\gamma$ is nonlinear.

For GW150914 we use [Ghosh, Brito & Buonanno, Table II](https://doi.org/10.1103/PhysRevD.103.124041). The full-signal pSEOBNR intervals are compared to a classical Kerr prediction and a two-qubit BFGS solution evaluated at the SEOBNR remnant medians $M_z=67.3\,M_\odot$ and $\chi=0.67$. There are no shot-based searches for this second event.

For each reported parameter $x$ with observed median $m$ and 90% credible interval $[l,h]$ the figure shows

$$
D(x)=\frac{x-m}{h-l}.
$$

Zero is the published median. A unit on the horizontal axis is the full reported interval width. The vertical line marks the median even if the endpoints are asymmetric. The separate seed ranges show numerical scatter under ideal readout at fixed mass and spin. We do not fit strains, propagate the remnant posterior, combine correlated analyses or test general relativity independently.
""", r"""
observations = table("observations")
second = rows(exp/"second_event.csv")
assert {r["low"] for r in observations if r["mode"]=="220" and r["quantity"]=="gamma"}=={"189"}
other = second[0]
mass2,chi2 = float(other["mass"]),float(other["spin"])
z02 = complex(float(other["seed_u"]),-float(other["seed_v"]))
z2 = rd.variational(chi2,z02)[0]
ref2 = rd.classical(chi2,0)
factors = {"f":0,"gamma":1,"tau":2}
symbol = {"f":"f (Hz)","gamma":"γ (s⁻¹)","tau":"τ (ms)"}
comparison,labels,plot = [],[],[]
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
plt.show()
""")


section("discussion", r"""
### 20 · Discussion and conclusions

**An easier measurement problem can still leave a difficult search.** In the earlier experiment, 36,864 shots per fixed candidate gave the ancilla the correct ordering in 100/100 pairs for 220 and 98/100 for 221. In a search, each small cost difference must guide a move in eight variables. At 97,920 total shots, each uniform query gets only 576. Neither paired ancilla schedule produced a single 1% success for either mode at that budget. SPSA reached 3/12 on 221 there, but 0/12 at the larger budget. More shots cannot correct every limitation of the update rule.

**Uniform and adaptive allocation have different tradeoffs.** At 1,566,720 ideal shots, uniform paired ancilla updates reached 8/12 successes for 220 and 6/12 for 221. Their median relative errors were 0.762% and 1.016%. Adaptive allocation gave 6/12 for each mode and median errors of 0.969% and 0.924%. The adaptive schedule improved the median 221 error at the expense of the 220 median. Twelve seeds leave substantial uncertainty. With the same paired update, the two-qubit Pauli estimator reached 0/12 and 1/12. Each Pauli measurement circuit has fewer CNOT gates, while splitting a query among nine bases leaves the estimate sensitive to cancellation.

**A zero count needs context.** At the higher ideal budget, 10 of 12 uniform ancilla searches for 221 reached the target band at a checkpoint. Four of them had drifted out by the final step. Eleven searches recorded no zero bit in the last monitor batch, yet five of those eleven missed the target. For 220, three of eight such zero-count runs missed the target. With a 1% bit-flip probability, uniform ancilla successes fell to 1/12 and 0/12. A deep circuit with realistic gate errors could behave differently again.

**Branch tracking is a separate problem.** All final points in this local shot campaign were nearest to their intended reference among the three checked roots. No inference about global branch stability follows. The retained BFGS continuation experiment directly exhibits a jump to 222. A small residual alone does not determine the overtone.

**Physical interpretation.** The high-budget uniform ancilla medians lie inside the six marginal GW250114 intervals. Some are close to a boundary. For example, the median 220 frequency is about 246.72 Hz, compared with a pSEOBNR lower endpoint of 246.7 Hz. Individual runs can lie outside an interval. Model choice, start time and joint remnant uncertainty matter more to a physical interpretation than the precision with which a deterministic root is printed. The GW150914 comparison also uses published summaries from the same event as its remnant inputs.

The calculation demonstrates a simulated measurement-driven update with a small classically constructed operator. The angular eigensolve, radial elimination, state preparation parameters, dilation and optional preconditioner still involve classical work. Direct classical solution of this four-dimensional residual is straightforward. The experiment establishes no quantum advantage. A useful next test would vary the initial frequencies independently of the optimizer tuning, then repeat the comparison with gate noise and calibration uncertainty.

### Sources and data

- [Teukolsky (1973)](https://doi.org/10.1086/152444), [Leaver (1985)](https://doi.org/10.1098/rspa.1985.0119), [Cook & Zalutskiy (2014)](https://doi.org/10.1103/PhysRevD.90.124021) and [Stein (2019)](https://doi.org/10.21105/joss.01683) provide the perturbation theory, continued fraction and numerical conventions.
- [Spall (1992)](https://doi.org/10.1109/9.119632) describes simultaneous perturbation gradient estimation. The schedules and limits used here are study-specific.
- The GW250114 comparisons use [the ringdown results, p. 4](https://doi.org/10.1103/kw5g-d732) and [the full-signal test, p. 5](https://doi.org/10.1103/6c61-fm1n). The GW150914 comparison uses [Ghosh, Brito & Buonanno (2021), Table II](https://doi.org/10.1103/PhysRevD.103.124041).
- `data/` contains the earlier spin scan, cutoff tests and fixed-state records. `experiments/` separates the new full-search counts, histories, resources and scores. `optimize.py` generates measurements. `analyze.py` scores stored trajectories. See the accompanying README for the full rerun commands.
""")


def execute():
    from IPython.core.interactiveshell import InteractiveShell
    from IPython.utils.capture import capture_output
    kernel = InteractiveShell.instance()
    kernel.enable_gui = lambda *args, **kwargs: None
    document = new_notebook(cells=cells, metadata={
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": sys.version.split()[0]},
    })
    for i, cell in enumerate((c for c in document.cells if c.cell_type == "code"), 1):
        with capture_output() as cap:
            result = kernel.run_cell(cell.source, store_history=True)
        if not result.success:
            print(cap.stdout, cap.stderr)
            result.raise_error()
        cell.execution_count = result.execution_count
        assert cell.execution_count == i
        cell.outputs = []
        if cap.stdout:
            cell.outputs.append(new_output("stream", name="stdout", text=cap.stdout))
        if cap.stderr:
            print("stderr", cap.stderr)
            cell.outputs.append(new_output("stream", name="stderr", text=cap.stderr))
        for o in cap.outputs:
            cell.outputs.append(new_output("display_data", data=o.data, metadata=o.metadata))
        assert cell.outputs, cell.id
        print(i, cell.id, len(cap.outputs), cap.stdout[:200], flush=True)
    nb.validate(document)
    return document


if __name__ == "__main__":
    nb.write(execute(), HERE / "Ringdown.ipynb")

