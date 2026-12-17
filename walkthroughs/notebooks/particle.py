# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](particle.ipynb) · [Python source](particle.py) · [Environment](../requirements.txt)
#
#
# ## Does an electron gain energy as it falls?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# I put a row of observers outside a Schwarzschild black hole. Each one hovers at a different radius. First I ask them to prepare identical electrons at rest in their own laboratories. Then I ask them to measure **one electron** as it falls past them. The energy curves tell two different stories.
#
# I start with the one-particle Hamiltonian in physical units. Then I use four qubits for a small patch of space, measure a wave packet in the momentum basis and use a relative phase as a clock. The [poster calculation](VQE.ipynb) used a different operator. My [Hawking experiment](horizon-qft.ipynb) concerns a field and its emitted quanta. Here I follow a particle that is already present.
#
# I treat the source as neutral, spherical and time independent. The probe is small enough to leave the geometry unchanged. I keep its rest mass and ignore spin, external electromagnetic fields, radiation reaction and backreaction. The electron enters through its mass. All the circuits below run locally in Qiskit.
#
# Keep the full checkout and install the [notebook requirements](../requirements.txt) with Python 3.12. Run the cells in order. Change `M_SOLAR` and `X` in the first cell, then try `KIND` and the momenta in the second. [Calculator](../../further/particle.py) · [Reference values](../../further/particle.csv)

# %% [markdown]
# ### 1 · How far is the horizon?
#
# I use the areal radius $R$, defined by a sphere of area $4\pi R^2$. The dimensionless coordinate $x$ is the radius in units of the Schwarzschild radius $R_s$. In the exterior, $x>1$. The lapse $\alpha$ compares the proper time of a static observer with Schwarzschild time $t$ at infinity.
#
# $$R_s=\frac{2GM}{c^2},\qquad x=\frac{R}{R_s},\qquad
#  f=1-\frac{1}{x},\qquad \alpha=\sqrt f,\qquad d\tau_{\rm stat}=\alpha\,dt.$$
#
# $$ds^2=-f c^2dt^2+\frac{dR^2}{f}+R^2(d\theta^2+\sin^2\theta\,d\phi^2).$$
#
# $$D(R)=\int_{R_s}^{R}\frac{dR'}{\sqrt{1-R_s/R'}}
# =R_s\!\left[\sqrt{x(x-1)}+\operatorname{arcosh}\sqrt x\right].$$
#
# I measure $D$ along a radial line at fixed $t$. This proper length differs from the coordinate gap $R-R_s$ and depends on the choice of spatial slice. The horizon is a limiting endpoint. A static observer cannot sit on it. If you have a distance in metres, either of the last two functions converts it back to $x$.
#
# I use the [IAU nominal solar mass parameter](https://arxiv.org/pdf/1605.09788#page=5) for $GM_\odot$ and [CODATA constants](https://physics.nist.gov/cuu/Constants/index.html).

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

# Step 01. Choose physical units and distinguish coordinate separation from proper distance near
# the horizon.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import h, elementary_charge
from qiskit import QuantumCircuit
from qiskit.circuit.library import QFTGate
from qiskit.quantum_info import Operator, Statevector, SparsePauliOp

ROOT = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/"further/particle.py").is_file())
sys.path.insert(0, str(ROOT))
from further import particle as bh

M_SOLAR, X = 10.0, 2.0  # Choose M > 0 and R/Rs > 1.
M = M_SOLAR * bh.SOLAR_KG
RS = 2*bh.G*M/bh.C**2
here = bh.at_radius(M, X, "electron")
alpha = here["lapse"]
print(f"Rs = {RS/1000:.5f} km     R = {here['radius_m']/1000:.5f} km     α = {alpha:.8f}")
print(f"R − Rs = {here['height_m']/1000:.5f} km     D = {here['proper_m']/1000:.5f} km")
by_gap = bh.x_from_height(M, here['height_m'])
by_ruler = bh.x_from_proper(M, here['proper_m'])
np.testing.assert_allclose([by_gap, by_ruler], X, rtol=2e-10)
print(f"x = {by_gap:g}     x = {by_ruler:g}")

# %% [markdown]
# ### 2 · Which Hamiltonian am I evaluating?
#
# I choose the equatorial plane. The canonical momenta are $p_t=-H_\infty$, $p_R$ and $p_\phi=L$. The mass shell $g^{\mu\nu}p_\mu p_\nu=-m^2 c^2$ fixes the Hamiltonian that generates evolution in $t$. I take the future-directed root. This is the zero-shift Schwarzschild case of [Bacchini et al., Eq. 12](https://arxiv.org/pdf/1801.02378#page=5), with momenta and factors of $c$ restored.
#
# $$-\frac{H_\infty^2}{f c^2}+f p_R^2+\frac{L^2}{R^2}=-m^2c^2,$$
#
# $$H_\infty(R,p_R,L)=\alpha\sqrt{m^2c^4+c^2 f p_R^2+c^2 L^2/R^2}.$$
#
# $$p_{\hat r}=\alpha p_R,\qquad p_{\hat\phi}=\frac{L}{R},\qquad
#  E_{\rm loc}=\sqrt{m^2c^4+(cp_{\hat r})^2+(cp_{\hat\phi})^2},\qquad H_\infty=\alpha E_{\rm loc}.$$
#
# $$K_{\rm loc}=E_{\rm loc}-mc^2.$$
#
# The hats label momenta measured in the static observer’s orthonormal frame. $H_\infty$ includes rest energy, with the time coordinate normalized at infinity. It is defined even for trajectories that never get there. I enter $m$ in $\mathrm{eV}/c^2$, momenta in $\mathrm{eV}/c$ and $L$ in $\mathrm{eV\,m}/c$. With those units, the numerical value of $cp$ is already in eV.
#
# Try `"electron"`, `"proton"`, `"neutron"`, `"muon"`, `"photon"`, or a numerical mass such as `2.0e6`. Give a photon nonzero momentum. A negative radial input points inwards.

# %%
# Step 02. Specify locally measured momentum components. Apply the lapse to convert local energy
# to energy seen at infinity.
KIND = "electron"
PR, PT = -100_000.0, 50_000.0  # Local radial and tangential momenta [eV/c]
probe = bh.at_radius(M, X, KIND, PR, PT)
canonical = bh.hamiltonian(M, X, KIND, probe["p_R"], probe["L"])
local = np.hypot(probe["rest_eV"], np.hypot(PR, PT))
np.testing.assert_allclose([canonical, probe["H_eV"]], alpha*local)
print(f"{KIND}    p_R = {probe['p_R']:.5g} eV/c    L = {probe['L']:.5g} eV m/c")
print(f"E_loc = {local:.8g} eV    K_loc = {probe['kinetic_eV']:.8g} eV    H∞ = {canonical:.8g} eV")

# Same local momentum, different rest masses.
for species in ("electron", "muon", "proton", "photon", 2.0e6):
    d = bh.at_radius(M, X, species, -100_000, 50_000)
    print(f"{str(species):>10}   E_loc = {d['local_eV']/1000:13.5f} keV    H∞ = {d['H_eV']/1000:13.5f} keV")

# %% [markdown]
# ### 3 · One electron or a fresh electron at each radius?
#
# I now fix the species to an electron. In the first experiment each observer prepares a particle instantaneously at rest. The value of $H_\infty$ is different for each preparation. In the second experiment a single electron falls radially from rest at infinity. For this geodesic $H_\infty$ and $L=0$ stay fixed. Inverting the same Hamiltonian gives the local momentum and speed. [Miller’s example of a radial drop](https://pages.astro.umd.edu/~mcmiller/teaching/astr680s17/lecture08.pdf#page=1) gives a useful independent check.
#
# $$\begin{aligned}
#  \text{A:}\quad p_{\hat r}=p_{\hat\phi}=0&\ \Rightarrow\
#  E_{\rm loc}=m_e c^2,\quad H_\infty=\alpha m_e c^2,\\
#  \text{B:}\quad H_\infty=m_e c^2,\quad L=0&\ \Rightarrow\
#  E_{\rm loc}=\frac{m_e c^2}{\alpha},\quad cp_{\hat r}=-\frac{m_e c^2}{\sqrt{x-1}} .
#  \end{aligned}$$
#
# $$\frac{v_{\hat r}}{c}=\frac{cp_{\hat r}}{E_{\rm loc}}=-\frac{1}{\sqrt{x}},
# \qquad \frac{1}{c}\frac{dR}{dt}=f\,\frac{v_{\hat r}}{c}.$$
#
# Each of the plotted local measurements uses a different hovering observer. The electron’s own rest energy is unchanged. The slowing of $dR/dt$ near the horizon is a property of Schwarzschild coordinates.

# %%
# Step 03. Track a freely falling particle at fixed conserved energy, then compare with separate
# static preparations at each radius.
me = bh.MASSES["electron"]  # m_e c² [eV]
def fall(x):
    return bh.free_at(M, x, "electron", me, L=0.0, inward=True)

for name, point in [("A", here), ("B", fall(X))]:
    print(f"{name}    x = {X:g}   E_loc = {point['local_eV']/1e3:.4f} keV    "
          f"H∞ = {point['H_eV']/1e3:.4f} keV    v/c = {point['v_radial_c']:.6f}")

x = 1 + np.geomspace(.01, 50, 260)
static = [bh.at_radius(M, u, "electron") for u in x]
# Compare each static observer with a single infalling trajectory at the same position.
dropped = [fall(u) for u in x]
# Make a numerical vector from one physical observable across the radius grid.
def series(data, key):
    return np.array([s[key] for s in data])

np.testing.assert_allclose(series(dropped, "H_eV"), me)
np.testing.assert_allclose(series(dropped, "v_radial_c"), -1/np.sqrt(x))
np.testing.assert_allclose(series(dropped, "dRdt_m_s")/bh.C, -(1-1/x)/np.sqrt(x))
saved = np.genfromtxt(ROOT/"further/particle.csv", delimiter=",", names=True)
np.testing.assert_allclose(saved["fall_H_eV"], me)
np.testing.assert_allclose(saved["static_H_eV"], me*np.sqrt(1-1/saved["x"]), rtol=1e-10)

blue, amber, ink, grape = "#126f76", "#bc5027", "#1a293c", "#7054a0"
plt.rcParams.update({"figure.dpi":115,"font.size":10, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.edgecolor":"#b9c5d0", "text.color":ink, "axes.labelcolor":ink, "legend.frameon":False})
fig,(a,b) = plt.subplots(1,2,figsize=(10.7,3.8),layout="constrained")
a.plot(x-1,series(static,"H_eV")/me,color=blue,lw=2.4,label="A · H∞")
a.plot(x-1,series(dropped,"H_eV")/me,color=ink,ls="--",label="B · H∞  =  A · E_loc")
a.plot(x-1,series(dropped,"local_eV")/me,color=amber,lw=2.4,label="B · E_loc")
a.set(yscale="log",ylabel="Energy / (mₑc²)",title="Which energy changes?")
b.plot(x-1,-series(dropped,"v_radial_c"),color=amber,lw=2.4,label="B · Local speed")
b.plot(x-1,-series(dropped,"dRdt_m_s")/bh.C,color=grape,lw=2.4,label="B · |dR/dt|")
b.set(ylabel="Speed / c",title="The two clocks",ylim=(0,1.15))
for axis in (a,b):
    if .01 <= X-1 <= 50:
        axis.axvline(X-1,color="#9babbc",ls=":",zorder=0)
    axis.set(xscale="log",xlabel="(R − Rₛ) / Rₛ")
    axis.grid(alpha=.18)
    axis.legend(loc="upper right",fontsize=9)
plt.show()

# %% [markdown]
# ### 4 · Can a particle with this angular momentum get there?
#
# Set $p_R=0$ at fixed angular momentum. The resulting **turning energy** $V_{\rm eff}$ is the minimum possible energy at that radius and that $L$. A trajectory of energy $E$ can only enter regions with $E\ge V_{\rm eff}$. Allowed regions can be disconnected, so that inequality alone does not guarantee arrival from infinity. I use the positive energy itself here. [Carroll’s derivation](https://arxiv.org/pdf/gr-qc/9712019#page=181) instead rearranges the radial equation into a Newtonian-looking potential.
#
# $$V_{\rm eff}(R;L)=\alpha\sqrt{m^2c^4+c^2L^2/R^2}.$$
#
# $$m>0,\quad\lambda=\frac{|L|}{mcR_s}:\qquad
# \frac{V_{\rm eff}^2}{m^2c^4}=\left(1-\frac1x\right)\left(1+\frac{\lambda^2}{x^2}\right).$$
#
# $$\frac{d V_{\rm eff}}{dx}=0\quad\Longrightarrow\quad
#  x^2-2\lambda^2 x+3\lambda^2=0.$$
#
# At $\lambda=2$ I find an unstable maximum and a stable minimum. Follow the dashed line at $E=0.98m_e c^2$. The electron can pass through $x=6$, but it cannot reach $x=2$ at that energy. At $\lambda=\sqrt 3$ they meet at $3R_s$, the innermost stable circular orbit. For a photon set $m=0$ in the first equation. Then $V_{\rm eff}\propto\sqrt f/x$ at fixed nonzero $L$, with a maximum at $1.5R_s$.

# %%
# Step 04. Use the effective potential to locate radial turning points for a fixed angular
# momentum. Check the accessible region.
momentum_unit = me * RS  # Angular momentum in eV m/c
x1, x2 = bh.circular_radii(M, "electron", 2*momentum_unit)
isco, = bh.circular_radii(M, "electron", np.sqrt(3)*momentum_unit)
ray, = bh.circular_radii(M, "photon", momentum_unit)
np.testing.assert_allclose([x1,x2,isco,ray], [2,6,3,1.5])

# At the turning point the radial kinetic term vanishes.
def turn(x, lam):
    return bh.effective(M, x, "electron", lam*momentum_unit)/me

assert turn(6,2) < .98 < turn(2,2)
print(f"λ = 2    x = {x1:.3f}, {x2:.3f}     ISCO = {isco:.3f} Rs     Photon sphere = {ray:.3f} Rs")
xx = np.linspace(1.05, 12, 550)
fig,(a,b) = plt.subplots(1,2,figsize=(10.7,3.8),layout="constrained")
a.axhline(.98, color=ink, ls="--", lw=1.2, label="E / (mₑc²) = 0.98")
for lam,col,name in [(2,blue,"λ = 2"), (np.sqrt(3),grape,"λ = √3")]:
    a.plot(xx,[turn(u,lam) for u in xx],lw=2.2,color=col,label=name)
for u,name,col in [(x1,"unstable",blue),(x2,"stable",blue),(isco,"ISCO",grape)]:
    a.scatter([u],[turn(u,2 if col==blue else np.sqrt(3))],c=col,zorder=3)
    a.annotate(name, (u,turn(u,2 if col==blue else np.sqrt(3))), xytext=(3,7), textcoords="offset points", color=col)
a.set(ylabel="V_eff / (mₑc²)",ylim=(.90,1.023),title="Electron · fixed L")
a.legend(loc="lower right", fontsize=9)
values = [bh.effective(M,u,"photon",momentum_unit)/me for u in xx]
b.plot(xx, values, color=amber,lw=2.2)
b.scatter(ray,bh.effective(M,ray,"photon",momentum_unit)/me,color=amber)
b.axvline(ray,ls=":",color=amber,alpha=.7)
b.text(2.4,.375,"R = 1.5 Rₛ",color=amber)
b.set(ylabel="V_eff Rₛ / (c |L|)",ylim=(0,.43),title="Photon · fixed L")
for axis in (a,b):
    axis.set(xlabel="R / Rₛ",xlim=(1,12))
    axis.grid(alpha=.18)
plt.show()

# %% [markdown]
# ### 5 · A four-qubit Hamiltonian with a physical length scale
#
# How much of that calculation belongs on a quantum circuit? The previous equations evaluate a classical function at one position and momentum. To build an operator I now choose **one specific local model**. A static laboratory holds a periodic one-dimensional interval along the radial direction. I freeze the geometry at its centre $R$. The box has proper length $B=50\ \mathrm{pm}$. Its periodicity is a mathematical boundary condition.
#
# I keep the positive-energy electron branch with zero transverse momentum. The variation of the clock rate across the interval must be small. The dimensionless number $\epsilon$ estimates that variation to first order in proper length.
#
# $$\epsilon=B\left|\frac{d\ln\alpha}{dD}\right|
# =\frac{B R_s}{2R^2\alpha}\ll1.$$
#
# $$N=2^b,\quad k=0,1,\ldots,N/2-1,-N/2,\ldots,-1,\quad cp_k=\frac{hc}{B}k.$$
#
# $$E_k^{\rm loc}=\sqrt{m_e^2c^4+(cp_k)^2},\qquad
#  H_\infty^{(p)}=\alpha\,\operatorname{diag}(E_k^{\rm loc}).$$
#
# Here $h=2\pi\hbar$. The code converts joules to eV. The zero mode must be present. Its kinetic energy is exactly zero and its total energy at infinity is $\alpha m_e c^2$. The positive kinetic minimum in my [2022 encoding](hamiltonian.ipynb) belongs to its own grid and overlapping registers. It cannot be used to set this electron energy scale.

# %%
# Step 05. Choose a physical box length before assigning momentum bins. This fixes the energy
# scale of the four-qubit calculation.
BITS, BOX_M = 4, 50e-12
N = 2**BITS
hc = h * bh.C / elementary_charge  # eV m
# Use the same physical box length when changing the redshift.
def check_box(u):
    lab = bh.geometry(M, u)
    epsilon = BOX_M*RS/(2*lab["radius_m"]**2 * lab["lapse"])
    if epsilon > 1e-4 or BOX_M >= lab["proper_m"]:
        raise ValueError("Choose a smaller patch or move further from the horizon.")
    return epsilon

fractional_change = check_box(X)
k = np.rint(np.fft.fftfreq(N)*N).astype(int)
pc = (hc/BOX_M)*k
E_local = np.hypot(me, pc)
E_inf = alpha*E_local
delta_inf = alpha*pc**2/(E_local+me)
np.testing.assert_allclose(E_inf,[bh.at_radius(M,X,"electron",p,0)["H_eV"] for p in pc])
assert delta_inf[0] == 0
print(f"N = {N}    ε = {fractional_change:.3e}    hc/B = {hc/BOX_M:.3f} eV")
print(f"E₀∞ = {E_inf[0]/1000:.5f} keV    K₀∞ = {delta_inf[0]:.1f} eV    ΔE₁∞ = {delta_inf[1]:.5f} eV")

# %% [markdown]
# ### 6 · Position basis and Pauli basis
#
# I choose the sign of the [Qiskit Fourier transform](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.QFTGate) so that column $k$ is the position wavefunction of momentum mode $k$. The matrix $F$ maps momentum amplitudes to position amplitudes. Taking the trace against each Pauli string gives its coefficient.
#
# $$F_{jk}=\frac{e^{2\pi i jk/N}}{\sqrt N},\qquad
#  H_\infty^{(x)}=F H_\infty^{(p)}F^\dagger.$$
#
# $$H_\infty^{(x)}=\sum_{P\in\{I,X,Y,Z\}^{\otimes b}}c_P P,\qquad
#  c_P=\frac{\operatorname{Tr}(P H_\infty^{(x)})}{N}.$$
#
# The minimum has a simple circuit. Put each qubit in $|+\rangle$. In position space this is the uniform wave, or $k=0$. I check the eigenvalue, its eigenvector and the matrix reconstructed from the Paulis. A variational search would only relearn that known state here.

# %%
# Step 06. Transform the momentum-diagonal Hamiltonian to position space and check the Pauli
# reconstruction against that matrix.
j = np.arange(N)
F = np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
np.testing.assert_allclose(Operator(QFTGate(BITS)).data,F,atol=1e-13)
H = (F*E_inf) @ F.conj().T
H = (H + H.conj().T)/2
P = SparsePauliOp.from_operator(Operator(H),atol=1e-8,rtol=0)
np.testing.assert_allclose(P.to_matrix(),H,rtol=1e-12,atol=1e-7)

zero = QuantumCircuit(BITS)
zero.h(range(BITS))
u0 = Statevector.from_instruction(zero)
np.testing.assert_allclose(H @ u0.data, E_inf[0]*u0.data, atol=1e-8)
np.testing.assert_allclose(np.linalg.eigvalsh(H), np.sort(E_inf), atol=1e-8)
np.testing.assert_allclose(u0.expectation_value(P),alpha*me,atol=1e-8)
print("Pauli strings:",len(P))
print("Largest coefficients [eV]")
for word,coefficient in sorted(P.to_list(),key=lambda z:-abs(z[1]))[:7]:
    by_trace = np.trace(SparsePauliOp(word).to_matrix() @ H)/N
    np.testing.assert_allclose(coefficient,by_trace,atol=1e-8)
    print(f"{word}    {coefficient.real:15.6f}")

# %% [markdown]
# ### 7 · What do I actually measure?
#
# I prepare an inward-moving electron packet at the centre of the local box. Its central mode is $k_0=-2$ and its position width is two sites for $N=16$. The amplitudes are computed classically and loaded into the simulated position register. I apply the inverse QFT and sample all four bits together. Each result indexes a momentum, so one setting suffices to estimate the full energy.
#
# $$\psi_j\propto\exp\!\left[-\frac{(j-(N-1)/2)^2}{4\sigma^2}\right]e^{2\pi i k_0 j/N},\qquad
#  p(k)=\left|(F^\dagger\psi)_k\right|^2.$$
#
# $$\widehat E_\infty=\frac1S\sum_k C_k E_k^\infty,\qquad
#  {\rm SE}^2=\frac{\sum_k C_k(E_k^\infty-\widehat E_\infty)^2}{S(S-1)}.$$
#
# $C_k$ counts outcomes among $S$ shots. Negative modes wrap to the high binary labels. For instance, $1110_2=14$ is $k=-2$ on sixteen sites. I compare the estimate with the Pauli expectation in position space. The reported standard error covers sampling only.

# %%
# Step 07. Prepare a localized packet and sample its momentum. Estimate the energy from the
# measured populations of the momentum bins.
SHOTS = 8192
sigma, k0 = N/8, -2
psi = np.exp(-(j-(N-1)/2)**2/(4*sigma**2) + 2j*np.pi*k0*j/N)
psi /= np.linalg.norm(psi)
packet = Statevector(psi)
exact = float(packet.expectation_value(P).real)
# The Fourier readout converts momentum populations to directly sampled bit strings.
readout = QuantumCircuit(BITS)
readout.append(QFTGate(BITS).inverse(),range(BITS))
out = packet.evolve(readout)
prob = out.probabilities()
np.testing.assert_allclose(prob,abs(F.conj().T@psi)**2,atol=1e-14)
np.testing.assert_allclose(prob @ E_inf,exact,rtol=1e-13)
out.seed(400)
counts = out.sample_counts(SHOTS).int_outcomes()
Ck = np.array([counts.get(i,0) for i in j])
assert Ck.sum()==SHOTS
estimate = Ck @ E_inf / SHOTS
se = np.sqrt(Ck @ (E_inf-estimate)**2 / (SHOTS*(SHOTS-1)))
print(f"⟨H∞⟩ = {exact:.4f} eV    QFT = {estimate:.4f} ± {se:.4f} eV (1 SE)")
print({int(m):int(c) for m,c in zip(k,Ck) if c})

fig,(a,b) = plt.subplots(1,2,figsize=(10.7,3.8),layout="constrained")
a.plot(j*BOX_M*1e12/N,abs(psi)**2,"o-",color=blue,ms=5)
a.set(xlabel="Local position [pm]",ylabel="P(j)",title="Position register")
b.bar(k,Ck/SHOTS,color=blue,alpha=.76,width=.78,label="Sampled")
b.scatter(k,prob,color=amber,s=36,zorder=3,label="Born probabilities")
b.set(xlabel="k",ylabel="P(k)",title="Momentum after inverse QFT")
b.legend()
for ax in (a,b):
    ax.grid(axis="y",alpha=.20)
    ax.set_ylim(bottom=0)
plt.show()

# %% [markdown]
# ### 8 · Can a phase difference reveal the redshift?
#
# Adding a constant rest energy to every level changes only a global phase. I need **two** levels to make a clock. I superpose $k=0$ and $k=1$ in the momentum register, evolve for Schwarzschild time $t$ and recombine. The frequency is determined by their energy gap. The other three bits stay at zero, so a single active qubit suffices.
#
# Here the local gap is the same at all radii. I compare the clocks at a common $t$, assigning each its proper interval $\Delta\tau=\alpha t$. A local observer using their own proper time would see the same period in every laboratory.
#
# $$\Delta E_{\rm loc}=E_1^{\rm loc}-E_0^{\rm loc},\qquad
#  T_{\rm loc}=\frac{h}{\Delta E_{\rm loc}},\qquad
#  T_\infty=\frac{T_{\rm loc}}{\alpha}.$$
#
# $$\varphi(t)=-\frac{\alpha\Delta E_{\rm loc}t}{\hbar},\qquad
#  P(0\mid t)=\left|\frac{1+e^{i\varphi(t)}}{2}\right|^2
#  =\cos^2\!\left(\pi\alpha\frac{t}{T_{\rm loc}}\right).$$
#
# This is a Ramsey-style simulation. I supply the gravitational clock rate to the phase gate. The experiment checks the consequences of that input. It cannot independently establish the spacetime geometry.

# %%
# Step 08. Convert an energy gap into a phase difference. Compare simulated return counts at
# different lapse factors and fixed shot budget.
gap = pc[1]**2/(E_local[1]+me)
period = (h/elementary_charge)/gap
print(f"ΔE_loc = {gap:.6f} eV    T_loc = {period*1e18:.5f} as")
print(f"x = {X:g}   T∞ = {period/alpha*1e18:.5f} as")

# Use the lapse in the accumulated phase and draw a fresh binomial readout at each time.
def return_count(lapse, ticks, seed, shots=512):
    qc = QuantumCircuit(1)
    qc.h(0)
    qc.p(-2*np.pi*lapse*ticks, 0)
    qc.h(0)
    state = Statevector.from_instruction(qc)
    np.testing.assert_allclose(state.probabilities()[0],np.cos(np.pi*lapse*ticks)**2,atol=1e-14)
    state.seed(seed)
    return state.sample_counts(shots).get("0",0)/shots

fig,ax=plt.subplots(figsize=(9.7,3.9),layout="constrained")
times = np.linspace(0,3.5,440)
samples = np.linspace(0,3.5,23)
for i,(u,col) in enumerate([(1.1,blue),(2.0,amber),(10.0,grape)]):
    check_box(u)
    clock = bh.geometry(M,u)["lapse"]
    # Compare a noiseless prediction with sampled Born outcomes.
    values=[return_count(clock,z,400+100*i+b) for b,z in enumerate(samples)]
    ax.plot(times,np.cos(np.pi*clock*times)**2,color=col,lw=2,label=f"x = {u:g}")
    ax.scatter(samples,values,facecolors="white",edgecolors=col,lw=1.5,zorder=3)
ax.set(xlabel="t / T_loc",ylabel="P(0)",ylim=(-.06,1.08),xlim=(-.05,3.55),
       title="One local energy gap, three clock rates · 512 shots per point")
ax.legend(loc="upper center", bbox_to_anchor=(.5,-.19),ncol=3)
ax.grid(alpha=.18)
plt.show()

# %% [markdown]
# ### What I would change next
#
# - **Move the laboratory.** Try $x=1.1$ and $x=10$. The rest preparation loses energy as seen from infinity when the lab moves closer. Along the radial geodesic $H_\infty$ stays fixed while successive local observers measure more energy.
# - **Change the mass of the source.** Keep $x$ fixed and double $M$. The distances double. The lapse and the two energy ratios stay the same.
# - **Change the box.** Keep $B$ fixed and increase `BITS` to 5. The momentum spacing $hc/B$ stays fixed and the momentum cutoff grows. Doubling $B$ instead halves the spacing. The minimum stays at the redshifted rest energy because the periodic box includes zero momentum.
#
# The radius in this quantum calculation is a parameter. A packet extending over a significant fraction of the gravity scale would need a wave equation, a chosen inner product and boundary conditions. My [shell calculation](hamiltonian.ipynb) illustrates one such choice for a different kinetic operator. The [measurement notebook](measurements.ipynb) shows how the four-qubit poster observable behaves at finite shot counts.

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# For a particle held at a fixed areal radius, $E_\infty=mc^2\sqrt{1-R_s/R}$. Holding $R/R_s$ fixed keeps this ratio to the rest energy unchanged. The Hawking temperature $T_H=\hbar c^3/(8\pi G M k_B)$ scales as $1/M$ instead. Changing the black hole mass from 10 to 100 solar masses takes the photon number peak from 736.7 to 73.7 Hz.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](../lab/modes.ipynb)
