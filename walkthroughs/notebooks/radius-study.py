# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](radius-study.ipynb) · [Python source](radius-study.py) · [Environment](../requirements.txt)
#
#
# ## What happened below $r=1$?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# [2022 poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [Slides 3, 9 and 14–15](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/radius-study.tr.ipynb)
#
# **What I measure here.** Blue follows Eq. 5. The first step of my 2022 loop follows Eq. 12. The red points are VQE estimates read from the saved plots. To judge the optimizer I compare red with the minimum of the actual loop operator. I test the six modern optimizers separately on $K$.
#
# $$
# E_i^{\rm blue}=s_i k_0,\quad E_i^{\rm loop}=2k_0\prod_{j=1}^i s_j,\quad k_0=\pi/16
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# **Why did the red points on slide 14 rise so far above the blue curve?** In 2022 I fixed the source mass $M$, stepped through values of $r$ and estimated the lowest kinetic energy of a test particle in a finite model inspired by the Schwarzschild metric. The radius was an input to each static matrix. To understand the plot, I first need to know whether the circuit and my classical calculation used the same matrix.
#
# Information loss was a question in my abstract. The 2022 experiment measured no Hawking flux. I return to those questions here with two separate examples, a test of reversibility and a calculation of a scalar field spectrum.
#
# > **Warning about the 2022 scan.** In [the original script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) my Pauli coefficients represented twice the reference kinetic matrix. Each step of the loop inherited the scale factors from all earlier radii. In [the corrected code](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) I start from the same matrix at every radius and multiply it once by that radius’s scale factor. [Compare both results](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb).
#
# Run from a checkout with the [notebook environment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md). I read the original PNGs, repeat a subset of the new experiments and use the [CSV files](https://github.com/Tihulu/400-Project-METU/tree/main/further) for the full sweeps. No account or network is needed after installation. [The companion notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/bases-to-device.ipynb) contains the circuit construction and IBM steps.

# %% [markdown]
# ## 1 · Which radius did I plot?
#
# The [Schwarzschild spatial slice](https://arxiv.org/pdf/gr-qc/9608050#page=4) has sphere area $4\pi R^2$. The isotropic coordinate $\rho$ gives two values for the same $R>2M$. Here I identify the external scan parameter $r$ with $\rho$ for a geometric check. The program uses $G=1,M=5$ with no conversion from solar masses. The label “five solar masses” on slide 15 does not set the length or energy scale of these arrays.
#
# $$
# R(\rho)=\rho\left(1+\frac{M}{2\rho}\right)^2,\quad
# \frac{dR}{d\rho}=1-\frac{M^2}{4\rho^2},\quad
# R(\rho)=R\left(\frac{M^2}{4\rho}\right).
# $$
#
# The two branches meet at $\rho=M/2$. For the plot I use logarithmic horizontal spacing to show both branches.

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

# Step 01. Map both isotropic branches onto areal radius. Verify the inversion symmetry before
# plotting on a logarithmic axis.
from pathlib import Path
import sys, csv
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
import matplotlib.pyplot as plt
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
from html import escape

root = next((p for p in (Path.cwd(), *Path.cwd().parents)
             if (p / 'further/radius_audit.py').is_file()), None)
if root is None:
    raise FileNotFoundError("Open the notebook from the full repository.")
sys.path.insert(0, str(root))
# Read the recorded trials separately from any computations below.
def saved(name):
    with (root / 'further' / name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def table(columns, rows):
    def row(tag, items):
        return '<tr>' + ''.join(f'<{tag}>{escape(str(s))}</{tag}>' for s in items) + '</tr>'
    display(HTML('<table><thead>' + row('th', columns) + '</thead><tbody>'
                 + ''.join(row('td', r) for r in rows) + '</tbody></table>'))

plt.rcParams.update({'figure.dpi': 110, 'axes.spines.top': False,
                      'axes.spines.right': False, 'font.size': 10})
navy, copper, green = '#235687', '#bd4c23', '#007a69'
M = 5.
# An isotropic coordinate and its inversion have the same areal radius.
def R(r):
    return r * (1 + M/(2*r))**2

r = np.array([.1, .2, 1., 2.5, 6.25])
assert_allclose(R(r), R(M*M/(4*r)))
table(['ρ', 'R', 'R/(2M)', 'M²/(4ρ)'], zip(r, R(r).round(4), (R(r)/(2*M)).round(5), (M*M/(4*r)).round(4)))
x = np.geomspace(.1, 62.5, 500)
fig, ax = plt.subplots(figsize=(8, 3.2))
ax.semilogx(x, R(x), color=navy)
ax.axhline(2*M, ls='--', color=green, label='R = 2M')
ax.scatter(r, R(r), color=copper, zorder=3)
for u in r: ax.annotate(f'ρ = {u:g}', (u,R(u)), xytext=(3,6), textcoords='offset points')
ax.set(xlabel='ρ', ylabel='R', ylim=(5,77))
ax.legend(loc='upper center')
plt.show()

# %% [markdown]
# Going from 1 down to 0.2 takes $R$ from 12.25 to 36.45. On that branch I am moving away from the throat. There is no crossing of the black-hole interior on this slice.
#
# ## 2 · The same momentum matrix in two registers
#
# Slide 9 quotes [Kohli, Eq. 10](https://arxiv.org/pdf/1110.6204#page=3). My [code](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L22-L89) squares the Hermitian momentum. With the usual convention, $p^2=-\hbar^2\nabla^2$. I use the positive kinetic operator on the poster and the fourth root from [Eq. 5 of the VQE preprint](https://arxiv.org/pdf/2112.15508#page=2). For $\Phi=1+M/(2\rho)$, the inverse of $\gamma_{ij}=\Phi^4\delta_{ij}$ is $\gamma^{ij}=\Phi^{-4}\delta^{ij}$. Eq. 5 uses $\Phi^{1/4}$, which does not follow from this inversion. I keep it to reproduce the poster. Deriving a particle Hamiltonian from the metric also requires specifying the dynamics and the time variable. I work through those choices in [the Hamiltonian check](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb).
#
# Writing the two choices side by side, I use $\rho=r$ to compare the prefactors. Here $\Phi=1+M/(2r)$ and $P_i^2$ denotes a positive squared momentum on the grid.
#
# $$
# \begin{aligned}
# \hat H_{\mathrm{Kohli},10}&=+\frac{\Phi^{1/4}}{2}\hbar^2\nabla^2,\\
# H_5&=\frac{\Phi^{1/4}}{2}\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right).
# \end{aligned}
# $$
#
# $$
# D_{jj}=\sqrt{\pi/8}(j-2),\quad F_{jk}=e^{2\pi i jk/4}/2,\quad B=(F^\dagger D F)^2.
# $$
#
# $$
# K^{(m)}=\tfrac12(B\otimes I_m\otimes I_m+I_m\otimes B\otimes I_m+I_m\otimes I_m\otimes B).
# $$
#
# With $m=2$, my adjacent pairs share qubits. With $m=4$, each axis has its own four states. This second calculation asks whether the energy floor survives the choice of encoding.
#
# $$
# K=K^{(2)},\qquad k_0=\lambda_{\min}(K)=\frac{\pi}{16},\qquad
# E_0(r)=\frac{k_0}{2}\left(1+\frac{M}{2r}\right)^{1/4}.
# $$

# %%
# Step 02. Construct the Fourier momentum block and check the effect of overlapping factors on
# the minimum eigenvalue.
j = np.arange(4)
F = np.exp(2j*np.pi*np.outer(j,j)/4) / 2
P = F.conj().T @ np.diag((j-2)*np.sqrt(np.pi/8)) @ F
B = P @ P
def matrix(m):
    I = np.eye(m)
    return sum(np.kron(np.kron(a,b),c) for a,b,c in [(B,I,I),(I,B,I),(I,I,B)]) / 2
K = matrix(2)
independent = matrix(4)
k0 = np.linalg.eigvalsh(K)[0]
assert_allclose([k0, np.linalg.eigvalsh(independent)[0]], [np.pi/16, 0], atol=1e-12)
def scale(r):
    return .5 * (1 + M/(2*r))**.25
table(['m', 'dim', 'Qubits', 'E₀'], [(m,len(H),int(np.log2(len(H))),f'{abs(np.linalg.eigvalsh(H)[0]):.9f}') for m,H in [(2,K),(4,independent)]])
print('R(1) = R(6.25) =',R(1.), '  E₀(1), E₀(6.25) =', k0*scale(np.array([1.,6.25])))

# %% [markdown]
# ### Whose energy did I calculate?
#
# The state of my four qubits has sixteen amplitudes. The $x,y,z$ labels in my code name three ways to apply a squared momentum to those amplitudes. The mass $M$ belongs to the source of the geometry. I never varied a quantum state of that source. I varied a trial state for a kinetic model inspired by a free test particle. There is no particle species, length calibration, field vacuum or detector in this matrix. The number I can assign precisely is the least possible expectation of this operator, in grid units.
#
# $$
# E_0=\min_{\langle\psi|\psi\rangle=1}\langle\psi|sK|\psi\rangle,\qquad
# \langle P_i^2\rangle_{\psi_0}=\langle\psi_0|B_i|\psi_0\rangle,\qquad
# \lvert\psi_0\rangle=\lvert{+}{-}{+}{-}\rangle.
# $$
#
# In this encoding a zero of $B$ requires adjacent signs $(+,-)$. Two consecutive pairs cannot both have that pattern. Where does the remaining energy sit? I check the three contributions and the first excitation gap separately. A gap is the energy difference between levels. Whether a transition emits anything requires a coupling to a field.

# %%
# Step 03. Rotate to the joint X eigenbasis and inspect the lowest levels. Distinguish the
# spectral gap from the absolute energy origin.
from functools import reduce
eye = np.eye(2)
plus, minus = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
psi0 = reduce(np.kron, [plus, minus, plus, minus])
assert_allclose(B @ np.kron(plus, minus), 0, atol=1e-14)
blocks = [reduce(np.kron, terms) for terms in
          [(B, eye, eye), (eye, B, eye), (eye, eye, B)]]
pieces = np.array([np.vdot(psi0, b @ psi0).real for b in blocks])
assert_allclose(pieces, [0, np.pi/8, 0], atol=1e-14)
assert_allclose(K @ psi0, k0 * psi0, atol=1e-14)
s = scale(1.)
table(['Term', '⟨P²⟩', 's ⟨P²⟩ / 2'],
      [(name, f'{abs(v):.7f}', f'{abs(v)*s/2:.7f}') for name,v in zip('xyz',pieces)])
levels = np.linalg.eigvalsh(s*K)
print('E₀, E₁, E₁ − E₀:', np.round([levels[0],levels[1],levels[1]-levels[0]], 8))

# %% [markdown]
# ### Reading the preprint against the code
#
# My reference follows [Dhaulakhandi and Behera, Eq. 5](https://arxiv.org/pdf/2112.15508#page=2). I used the same grid and Fourier convention. For the comparison I transcribe the twelve terms in [Eq. 12](https://arxiv.org/pdf/2112.15508#page=3), retaining repeated strings. In [Eq. 11](https://arxiv.org/pdf/2112.15508#page=3) the inner factors of one half from Eq. 5 have already disappeared. I call the discretized Eq. 5 on the same overlapping pairs $H_5$. I write the wires from left to right as $q_3,q_2,q_1,q_0$.
#
# Use $s=\tfrac12(1+M/(2r))^{1/4}$ and let $B_i=P_i^2$ act on the three pairs in order.
#
# $$
# \begin{aligned}
# H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
# H_{11}&=s(B_x+B_y+B_z)=2sK.
# \end{aligned}
# $$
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
#
# In the cell below, `eq12` and the initial `Hp` both omit the common factor $s$. Doubling a Hamiltonian preserves its eigenstates and doubles every energy and gap. A change of basis preserves the energies too. The factor of two is already present before my loop multiplies successive scale factors.
#
# The code builds the unscaled sum as `eq12` and checks $\|s\,\mathtt{eq12}-2sK\|=0$ up to rounding.

# %%
# Step 04. Compare the archived Pauli terms to the independently constructed matrix. The scalar
# factor changes the energy normalization.
from qiskit.quantum_info import SparsePauliOp
import re
terms12 = [('XXII',2), ('XIII',1), ('IXII',2), ('IIII',3),
           ('IXXI',2), ('IXII',1), ('IIXI',2), ('IIII',3),
           ('IIXX',2), ('IIXI',1), ('IIIX',2), ('IIII',3)]
pauli = SparsePauliOp.from_list(terms12).simplify()
eq12 = pauli.to_matrix() * (np.pi/16)
# Read only the eight coefficients. Do not execute legacy code.
source = (root/'hawkingrad.py').read_text(encoding='utf-8')
block = source.split('Hp = ',1)[1].split('result_aer',1)[0]
recorded = [(label.replace(' ^ ', ''),float(value)) for value,label in
            re.findall(r'\(([0-9.]+)\) *\* *([IX](?: \^ [IX]){3})',block)]
assert len(recorded)==8 and len(pauli)==8
assert_allclose(eq12,SparsePauliOp.from_list(recorded).to_matrix(), atol=1e-14)
assert_allclose(eq12,2*K,atol=1e-14)
print('‖H₁₂ − 2H₅‖ =', np.linalg.norm(s*eq12 - 2*s*K))
print('E₅, E₁₂ =', *(np.linalg.eigvalsh(s*op)[0] for op in [K,eq12]))

# %% [markdown]
# ### Can I use the four qubits as a thermometer?
#
# In [Section V](https://arxiv.org/pdf/2112.15508#page=4) the authors use SPSA with three circuits, vary mass and distance, then use a fit and known mass laws to plot temperature and power. I varied the optimizer in the poster scans and kept $M=5$. The paper labels distance in units of $GM$. My script passes a bare number. To compare shapes I use $x=r/M$ in units with $G=1$. The first two rows below give the same model energy. The temperature is an **independent** semiclassical input, in units with $G=c=\hbar=k_B=1$.
#
# $$
# E_5=\frac{\pi}{32}(1+1/(2x))^{1/4},\quad
# E_5(\lambda M,\lambda r)=E_5(M,r),\quad T_H=\frac{1}{8\pi M}.
# $$
#
# At a known fixed radius I can invert the energy formula to recover the mass parameter. That step uses the model and the radius. Without a length scale the energy alone cannot give a temperature at infinity.
#
# For a fit with constants $a,b,c$ and $ac\ne0$, keep the constant $b$ when inverting. The second line gives my fixed-grid result directly.
#
# $$
# \begin{aligned}
# E=a(b+cM)^{1/4}&\quad\Longrightarrow\quad M=\frac{(E/a)^4-b}{c},\\
# E_5=\frac{\pi}{32}(1+M/(2r))^{1/4}&\quad\Longrightarrow\quad M=2r[(32E_5/\pi)^4-1].
# \end{aligned}
# $$

# %%
# Step 05. Hold the mass-to-radius ratio fixed while varying mass. Compare the model energy to
# the distinct mass dependence of temperature.
def pair(mass, radius):
    e5 = np.pi/32 * (1+mass/(2*radius))**.25
    return (mass,radius,radius/mass,e5,2*e5,1/(8*np.pi*mass))
examples = [pair(5,5),pair(10,10),pair(10,5),pair(5,1)]
assert examples[0][3]==examples[1][3] and examples[0][5]==2*examples[1][5]
table(['M','r','r/M','E₅','E₁₂','T_H'],
      [[m,r,f'{x:.2f}',f'{e5:.7f}',f'{e12:.7f}',f'{temp:.7f}']
       for m,r,x,e5,e12,temp in examples])

# %% [markdown]
# The independent axes can occupy the zero-momentum bin simultaneously. My four-qubit encoding cannot. Moreover, equivalent areal radii give different model energies. The vertical scale alone has no invariant interpretation as a measured energy at a Schwarzschild sphere.
#
# ## 3 · Why the red curve rises
#
# For the blue curve I used one new matrix per point. For the red curve, the eight initial coefficients are twice the ones in $K$, as in Eqs. 11–12 of the preprint. The assignment `Hp = Hmtrxcm` carries the last operator into the next iteration. I can separate the two effects without running an optimizer.
#
# $$
# H_5(r_i)=s_i K,\qquad H_{11}(r_i)=H_{12}(r_i)=2s_iK,\qquad H_i^{\rm loop}=2K\prod_{j=1}^i s_j .
# $$
#
# $$
# s_i=\frac12(1+M/(2r_i))^{1/4},\quad E_i^{\rm blue}=s_i k_0,\quad
# L_i=2\prod_{j=1}^i s_j,\quad E_i^{\rm loop}=L_i k_0.
# $$
#
# I read each marker from the PNG using its own vertical calibration. The last column measures the distance from the loop minimum as a ratio. The images preserve neither the original counts nor the iteration history.

# %%
# Step 06. Read the archived plot audit and extract values by cell and radius. Keep digitized
# evidence distinct from a new fit.
from further.radius_audit import audit, seed_check
rows = audit()
# Address a digitized point by both cell number and radius.
def point(cell,r):
    return next(d for d in rows if d['cell']==cell and np.isclose(d['r'],r))

g = np.arange(1,40)/10
fresh = scale(g) * k0
loop = 2*np.cumprod(scale(g)) * k0
reverse = 2*np.cumprod(scale(g[::-1]))[::-1] * k0
assert_allclose([np.linalg.eigvalsh(scale(a)*K)[0] for a in g[::-1]], fresh[::-1], atol=1e-12)
assert not np.isclose(loop[9],reverse[9])
at_peak = [point(i,.2) for i in [4,3,10,9]]
table(['Method','r','Image ≈','Blue','Loop','Ratio'],
      [(d['method']+' · '+d['backend'],d['r'],f"{d['red']:.3f}",f"{d['reference']:.6f}",
        f"{d['loop_min']:.6f}",f"{d['ratio']:.2f}") for d in at_peak])
fig, axes = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
for ax, cell, name in zip(axes, [4,10], ['SLSQP','SPSA']):
    a = [point(cell,x) for x in g[:11]]
    ax.scatter(g[:11],[d['red'] for d in a],color=copper,label='Aer · PNG',zorder=4)
    ax.plot(g[:11],loop[:11],color=green,label='Loop minimum')
    ax.plot(g[:11],fresh[:11],color=navy,label='Fresh minimum')
    ax.set(title=name,xlabel='r',ylabel='E',ylim=(0,None))
    ax.legend(fontsize=8)
plt.show()

# %% [markdown]
# ## 4 · Can the optimizer see the slope?
#
# At $r=0.2$ the loop accounts for a factor of about 2.26 relative to blue. The SLSQP result on Aer is still about 4.33 times the loop minimum. To test a possible cause I used the 16-angle $R_y$–CZ circuit with seed 50, angles uniform in $[-2\pi,2\pi]$ and the same 1,024 random draws for each evaluation. The [sampler](https://github.com/Tihulu/400-Project-METU/blob/main/further/radius_audit.py) reproduces the two archived oscillator histograms at their recorded angles. The radial run does not preserve those settings in full.
#
# $$
# g_j^{\rm FD}=\frac{\widehat E(\theta+h e_j)-\widehat E(\theta)}{h},
# \quad h=\sqrt{\epsilon_{\rm machine}},\qquad
# g_j=\frac{E(\theta+\frac{\pi}{2}e_j)-E(\theta-\frac{\pi}{2}e_j)}2.
# $$
#
# If both estimates use identical counts, the finite difference is zero. For these once-used rotation angles the [parameter-shift rule](https://arxiv.org/abs/1811.11184) gives the derivative using two well-separated evaluations. I repeat both fits at the archived peak.

# %%
# Step 07. Reuse fixed uniform variates for the finite-difference control. A small angle change
# can leave every count unchanged.
from further.radius_audit import _uniforms, _sample
from further.optimizers import probabilities, SCORES, initial_angles
from scipy.optimize import minimize
# The archive stores the finite-difference step used to probe the sampled objective.
diag = seed_check()
u = np.fromiter(_uniforms(50,1024), dtype=float)
x0 = 2*initial_angles(50)
factor = point(4,.2)['loop_factor']
# Draw with fixed uniforms so a plateau from shot discretization is reproducible.
def synthetic(a):
    return factor * (_sample(probabilities(a),u) @ SCORES) / len(u)
# Remove the sampling step to isolate the same local optimizer on the smooth objective.
def ideal(a):
    return factor * (probabilities(a) @ SCORES)
settings = dict(method='SLSQP',options={'maxiter':1000, 'eps':diag['step']})
results = [minimize(f,x0,**settings) for f in (synthetic,ideal)]
print('‖∇⟨K⟩‖ =',round(diag['gradient_norm'],6))
print('Changed histograms',diag['changed_count_vectors'],'/ 16')
table(['Estimator','E','‖Δθ‖','Calls'],
      [(label,round(obj.fun,6),round(np.linalg.norm(obj.x-x0),5),obj.nfev)
       for label,obj in zip(['Fixed draws','Exact'],results)])
assert_allclose(results[0].fun, factor*diag['sampled_2pi'],atol=1e-10)
sampled = [point(4,r) for r in g[:9]]
print('Pixel residual, first point', round(abs(sampled[0]['seed_error_px']),2))
print('Max pixel residual, 0.2–0.9',
      round(max(abs(d['seed_error_px']) for d in sampled[1:]),2))

# %% [markdown]
# The first point misses by 29 pixels. Points 2–9 agree within one pixel. In the archived loop the reset of the optimizer seed comes after the first Aer fit. The match makes a stalled fit plausible. It does not recover the missing iteration log. Drawing independent samples would introduce a different problem, since dividing random fluctuations by $h$ can give enormous derivative estimates.
#
# ## 5 · A different way to choose the next angle
#
# The [Rotosolve](https://arxiv.org/abs/1905.09692) update uses the exact single-frequency dependence on any one of these angles. Three evaluations determine its sinusoid. I use $f_0=f(0)$ and $f_\pm=f(\pm\pi/2)$ for the energy as I vary the offset $d$ from the current angle.
#
# $$
# f(d)=C+A\cos d+B\sin d,\quad C=(f_++f_-)/2,\quad A=f_0-C,\quad B=(f_+-f_-)/2,
# \quad d_{\min}=\operatorname{atan2}(-B,-A).
# $$
#
# For the new experiment I cap training at 768 expectation calls, using ten common starts (50–59, uniform in $[-\pi,\pi]$). I run with exact means and with 1,024 independent X-basis shots per call. The score is the exact excess energy of the returned angles on the same $K$. I also check a fresh sample of 4,096 shots per fit. This experiment uses a local multinomial sampler. It is separate from the 2022 Aer plots.

# %%
# Step 08. Check the archived optimizers with the same score convention. Compare the product-
# state baseline to the trained circuits.
from further import optimizers as opt
all_fits = opt.read_csv()
opt.verify(all_fits)
# Repeat one fit with fresh training samples per call.
again = opt.run("Rotosolve", seed=50)
results = opt.summary(all_fits)
modes = ['ideal','sampled']
fig, axes = plt.subplots(1,2,figsize=(10,3.8),layout='constrained',sharey=True)
for ax, mode, color in zip(axes, modes, [navy,copper]):
    group = [d for d in results if d['mode']==mode]
    for i,d in enumerate(group):
        vals = [row['exact_gap'] for row in all_fits if row['method']==d['method'] and row['mode']==mode]
        ax.scatter(np.maximum(vals,1e-14), np.full(len(vals),i),alpha=.38,color=color)
        ax.plot(max(1e-14,d['median_gap']),i,'|',ms=19,mew=2.5,color='black')
    ax.axvline(.01*k0,color=green,ls='--',label='1%')
    ax.set(yticks=range(len(group)),yticklabels=[d['method'] for d in group],
           xscale='log',xlabel='⟨K⟩ − π/16',title=('Exact' if mode=='ideal' else '1,024 shots'))
    ax.legend(loc='lower left')
plt.show()
table(['Method','Median gap','Within 1%','Median calls'],
      [(d['method'],f"{d['median_gap']:.6g}", f"{d['hits_1pct']}/{d['n']}", d['median_calls']) for d in group])
rs = [d for d in all_fits if d['mode']=='sampled' and d['method']=='Rotosolve']
print('Held-out hits',sum(abs(d['heldout_energy']-k0) <= .01*k0 for d in rs),'/ 10')
print('Rerun, seed 50',again['exact_energy'])
print('Without optimization',opt.run('Product')['exact_energy'])

# %% [markdown]
# The table shows the 1,024-shot fits. The black ticks in both plots mark medians. Among the sampled fits Rotosolve has the smallest median gap. With exact expectations ordinary SLSQP wins. The extra acceptance check in Checked-Rotosolve leaves fewer updates under the same cap. For four qubits I can also enumerate the 16 X strings directly. It costs zero training steps to prepare $\lvert {+}{-}{+}{-}\rangle$.
#
# ## 6 · How far can I go without building the matrix?
#
# I keep the overlapping registers and vary the number of qubits $q$, with $K_4=K$. For $n=2^{q-2}$, a momentum block acts on the middle axis of arrays reshaped to $(1,n,4),(2,n,2),(4,n,1)$. The positive-exponent convention makes $F$ the orthonormal inverse FFT. [Lanczos](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html) only needs the action on a vector. I check the returned pair independently, using the circulant kernel of $B$.
#
# $$
# D_{jj}=\sqrt{\frac{\pi}{2n}}\left(j-\frac n2\right),\qquad F_{jk}=n^{-1/2}e^{2\pi i jk/n}.
# $$
#
# $$
# Bv=F^\dagger (D^2 Fv),\qquad
# \varepsilon=\|K_qv-\lambda v\|_2,\qquad \|v\|_2=1.
# $$

# %%
# Step 09. Use a matrix-free classical calculation at a larger width. Check the selected values
# against the tabulated scaling study.
from further.lanczos import solve
trial = solve(10)
reference = saved('lanczos.csv')
stored = next(d for d in reference if d['q']=='10')
assert_allclose(trial.energy,float(stored['energy']),rtol=1e-10)
print('q = 10', trial.energy, '  ε =',trial.residual)
table(['q','dim','E₀(K)','ε','Products'],
      [(d['q'],d['dimension'],f"{float(d['energy']):.9f}",f"{float(d['residual']):.2e}",d['matvecs'])
       for d in reference if int(d['q']) in (4,5,8,10,12,16)])

# %% [markdown]
# The last row represents 65,536 amplitudes on a CPU. The operator changes with $q$. I cannot read these rising energies as convergence towards a continuum value.
#
# ## 7 · What would reversing the evolution actually mean?
#
# Each VQE call prepares a new state. To test reversibility I need an evolution. I added a closed four-qubit experiment starting at $\lvert 0000\rangle$ and evolving for a dimensionless time $\tau=st$ with $\hbar=1$. I split the register in half and trace out the right half. The split is a choice of qubits. It has no geometric meaning here.
#
# $$
# U=e^{-i\tau K},\quad |\psi\rangle=U|0000\rangle,\qquad
# \rho_A=\operatorname{Tr}_B|\psi\rangle\langle\psi|,\quad
# \mathcal P_A=\operatorname{Tr}(\rho_A^2).
# $$
#
# Only one commuting $XX$ interaction crosses the cut. Its angle is $\alpha=\pi\tau/16$, so the Schmidt weights are $\cos^2\alpha$ and $\sin^2\alpha$. The full state has purity one. I check the reduced purity and the fidelity after reversing the evolution.
#
# $$
# \mathcal P_A=1-\tfrac12\sin^2(\pi\tau/8),\qquad
# F_{\rm return}=|\langle0000|U^\dagger U|0000\rangle|^2.
# $$

# %%
# Step 10. Reverse unitary evolution while tracking the purity of a subsystem. A mixed marginal
# can coexist with full recovery.
zero = np.eye(16)[:,0]
# Apply the inverse of the closed-system evolution before checking recovery.
def reverse_test(t):
    U = expm(-1j*t*K)
    state = U @ zero
    wave = state.reshape(4,4)
    left = wave @ wave.conj().T
    return np.trace(left @ left).real, abs(zero @ U.conj().T @ state)**2
time = np.linspace(0,8,81)
purity, fidelity = np.array([reverse_test(t) for t in time]).T
assert_allclose(purity, 1-.5*np.sin(np.pi*time/8)**2, atol=1e-12,rtol=0)
assert_allclose(fidelity, 1., atol=1e-12,rtol=0)
fig, ax = plt.subplots(figsize=(8,3.2))
ax.plot(time,fidelity,color=navy,ls='--',label='Return probability')
ax.plot(time,purity,color=copper,label='Two-qubit purity')
ax.set(xlabel='τ',ylim=(.42,1.08))
ax.legend(loc='lower left',fontsize=8)
plt.show()
print('τ = 4', '  P_A =',round(purity[40],8),'  F =',round(fidelity[40],8))

# %% [markdown]
# At $\tau=4$ the two-qubit purity falls to ½ while reversing all four brings me back with certainty. Information in correlations and fundamental nonunitarity are different questions. [Kohli’s note](https://arxiv.org/abs/1110.6204) discusses a conditional zero at $r=0$ and explicitly cautions about the geometry. A vanishing amplitude at one position would not make the entire state vanish. My poster went too far in applying that statement to the horizon.
#
# ## 8 · A wave that actually propagates
#
# I switched equations for this question. In a fixed Schwarzschild exterior, take a massless scalar mode $e^{-i\omega t}Y_{\ell m}u/R$, with **areal** radius $R>2M$. Write $y=R/M$, $w=M\omega$ and use a dimensionless tortoise coordinate $x$. This is a separate classical field calculation.
#
# $$
# x=y+2\ln(y/2-1),\quad u''(x)+[w^2-U_\ell(x)]u=0,\quad
# U_\ell=\left(1-\frac2y\right)\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right).
# $$
#
# At the horizon $x\to-\infty$ I fix a unit ingoing wave. Far away I match incoming and outgoing amplitudes $A,B$. The flux fractions are [defined by this scattering problem](https://arxiv.org/pdf/1308.0018#page=2) at zero spin. I compare with the [analytic lower bound](https://arxiv.org/pdf/0806.2209#page=2).
#
# $$
# \mathcal T=|A|^{-2},\qquad \mathcal R=|B/A|^2,\quad
# \mathcal T+\mathcal R=1,\quad
# \mathcal T\ge\operatorname{sech}^2\!\left(\frac{2\ell(\ell+1)+1}{8w}\right).
# $$

# %%
# Step 11. Integrate the radial scattering problem for each angular mode. Use flux conservation
# as an independent accuracy diagnostic.
from further.scattering import potential, scatter, lower_bound
data = saved('scattering.csv')
x = np.linspace(-15, 25, 400)
fig, (a,b) = plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
w = .30
check = []
for ell,color in enumerate([navy,copper,green]):
    subset = [d for d in data if int(d['ell'])==ell]
    a.plot(x,potential(x,ell),color=color,label=f'ℓ = {ell}')
    b.plot([float(d['w']) for d in subset],[float(d['T']) for d in subset],color=color)
    T, reflection = scatter(w,ell)
    assert_allclose(T+reflection,1,rtol=0,atol=2e-10)
    assert T >= lower_bound(w,ell)-1e-11
    stored_T = float(next(d['T'] for d in subset if np.isclose(float(d['w']),w)))
    assert_allclose(T,stored_T,rtol=1e-8)
    b.scatter(w,T,color=color,s=36,zorder=3)
    check.append((ell, f'{T:.8f}', f'{reflection:.8f}', f'{abs(T+reflection-1):.2e}'))
a.axhline(w*w, color='gray', ls='--', label='w²')
a.set(xlabel='x',ylabel='Uℓ')
a.legend(fontsize=8)
b.set(xlabel='Mω',ylabel='Transmission')
b.axvline(w,color='gray',ls='--')
plt.show()
table(['ℓ','T','R','|T+R−1|'], check)

# %% [markdown]
# ### From transmission to an outgoing spectrum
#
# At $M\omega=0.30$ about 99.36% of the incoming $\ell=0$ flux crosses the barrier, compared with about 0.15% for $\ell=2$. This gives the transmission probability $\Gamma_\ell$. Reciprocity lets me use it for the outward path too. I now add a second piece of physics.
#
# ## 9 · A Hawking spectrum for a scalar field
#
# I take [Hawking’s temperature](https://doi.org/10.1007/BF02345020) and the [bosonic occupation law](https://arxiv.org/pdf/hep-ph/0309054#page=6) as inputs. I assume a fixed Schwarzschild background with no incoming thermal bath, one real massless scalar and natural units. Each angular momentum has $2\ell+1$ magnetic modes. A particle at infinity carries energy $\omega$ in these units. The number spectrum and energy spectrum consequently peak at different frequencies.
#
# $$
# w=M\omega,\quad n_B(w)=\frac{1}{e^{8\pi w}-1},\qquad
# F_N(w)=\frac{d^2N}{dt\,d\omega}\simeq\frac{n_B(w)}{2\pi}\sum_{\ell=0}^{2}(2\ell+1)\Gamma_\ell(w).
# $$
#
# $$
# M\frac{d^2 E}{dt\,d\omega}=wF_N(w),\qquad
# P_{\rm band}=\frac{1}{M^2}\int_{0.02}^{0.60}wF_N(w)\,dw .
# $$
#
# I reuse the 90 transmissions and check the new spectrum independently against the Python module. I integrate only over the tabulated range. The limits refer to $w$, so the physical frequency range moves when I change mass.

# %%
# Step 12. Weight transmission by the thermal occupation, integrate over the sampled band and
# check the mass scaling of the power.
from further.hawking import spectrum, band_rates
w_grid = np.arange(1,31)/50
gamma = {(float(d['w']), int(d['ell'])): float(d['T']) for d in data}
weights = [sum((2*ell+1)*gamma[w,ell] for ell in range(3)) for w in w_grid]
flux = np.array(weights)/(2*np.pi*np.expm1(8*np.pi*w_grid))
scaled_power = w_grid * flux
rows = spectrum()
assert_allclose(flux, [r['number'] for r in rows], rtol=1e-13)
assert_allclose(scaled_power, [float(r['power']) for r in saved('hawking.csv')], rtol=1e-13)
fig, axes = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
for a,values,color,name in zip(axes, [flux,scaled_power], [navy,copper],
                               ['d²N / (dt dω)', 'M d²E / (dt dω)']):
    i = values.argmax()
    a.plot(w_grid,values,color=color,marker='.',lw=1.6)
    a.scatter(w_grid[i],values[i],color=green,zorder=3)
    a.axvline(w_grid[i],color=green,ls=':',label=f'Mω = {w_grid[i]:.2f}')
    a.set(xlabel='Mω',ylabel=name,ylim=(0,values[i]*1.12))
    a.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    a.legend()
plt.show()
for rule in ('trapezoid','simpson'):
    print(rule, '  M² P =', f'{band_rates(rows,1,rule)[1]:.9e}')
assert_allclose(np.trapezoid(scaled_power,x=w_grid),band_rates(rows)[1],rtol=1e-13)
assert_allclose(band_rates(rows,5)[1],4*band_rates(rows,10)[1],rtol=1e-13)

# %% [markdown]
# ## What I take from the comparison
#
# In the poster I minimized a kinetic operator. Its ground energy is set in part by the way I shared qubits. In the new calculation I count quanta reaching infinity. The number spectrum peaks at $M\omega=0.08$ on this grid, the energy spectrum at $0.12$. The two integration methods differ by about 0.16% for the band power. That comparison says nothing about the missing modes or frequencies. The Hawking occupation was supplied explicitly. I have not derived particle creation, simulated evaporation or tested the [information paradox](https://arxiv.org/abs/1703.02143).
#
# **A circuit for the spectrum.** In [the next notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I use VQE to prepare a finite thermal state at each frequency. The same temperature and transmission probabilities let me isolate the error from cutting off the occupation number.
#
# [Try the two masses](https://tihulu.github.io/400-Project-METU/#paper) · [Change frequency](https://tihulu.github.io/400-Project-METU/#hawking)
#
# [Methods and reproduction](https://github.com/Tihulu/400-Project-METU/blob/main/further/README.md) · [Notes on the 2022 references](https://github.com/Tihulu/400-Project-METU/blob/main/further/sources.md) · [Original radial notebook](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb) · [AGPL-3.0-only](https://github.com/Tihulu/400-Project-METU/blob/main/LICENSE)
