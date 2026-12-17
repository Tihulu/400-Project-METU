# %% [markdown]
# # Can I recover the thermal ratio before running VQE?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](horizon-qft.ipynb) · [Python source](horizon-qft.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](horizon-qft.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# **What I measure here.** The inverse quantum Fourier transform resolves two signs of frequency in the near-horizon phase. I extrapolate the ratio classically and use it to prepare a mode. In Eqs. 6–10 the Fourier transform instead constructs the momentum operator on a position grid.
#
# $$
# c_0=\lim_{\nu\to\infty}\ln\frac{P(-\nu)}{P(+\nu)},\qquad M\widehat T=-\frac{M\omega}{c_0}
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# In my [first radiation notebook](hawking-vqe.ipynb) I gave the circuit the Hawking temperature. In this experiment I start one step earlier. How does an outgoing wave change when I follow the light ray backwards? I will use a quantum Fourier transform to separate the two frequency signs. Only their ratio enters a second circuit, which prepares an eight-level state by VQE.
#
# I assume a classical Schwarzschild exterior, late rays after collapse, a real massless scalar and the incoming vacuum. The geometry supplies the redshift. I simulate two separate circuits on a CPU, passing a number between them. The 2022 kinetic energy does not enter either one.
#
# **Run locally.** Keep the repository together and install [these packages](../requirements.txt) with Python 3.12. All plots and numbers below are saved. [Code](../../further/horizon_qft.py) · [Tests](../../further/test_horizon_qft.py)

# %% [markdown]
# ### 1 · Trace a ray back
#
# Use $G=c=\hbar=k_B=1$. An outgoing ray reaches infinity at retarded time $u$. Its incoming label $v$ approaches $v_H$ for rays that just escape. In the late-time geometric-optics limit, with a constant $C>0$ and surface gravity $\kappa$,
#
# $$v_H-v\simeq C e^{-\kappa u},\qquad \kappa M=\frac14,\quad
#  x=\kappa(v_H-v),\quad w=M\omega,\quad a=\frac{\omega}{\kappa}=4w.$$
#
# $$e^{-i\omega u}\ \longrightarrow\ \Theta(x)x^{ia}\times \mathrm{const.}$$
#
# The logarithm in $u$ gives this phase. The constant phase drops out. I keep only the singular part of the ray map. See [Traschen, Eqs. 5.57–5.59](https://arxiv.org/pdf/gr-qc/0010055#page=21).
#
# For a numerical window I multiply by $e^{-x}$ and keep $0<x<L=20$. The discarded integral has absolute magnitude at most $e^{-20}$ before normalization. At the singular endpoint I integrate $x^{ia}$ exactly over each cell, approximating only the smooth envelope at the midpoint. With $h=L/2^m$ the amplitudes are
#
# $$d_j\propto e^{-(j+1/2)h}
# \frac{[(j+1)h]^{1+ia}-(jh)^{1+ia}}{1+ia},\qquad \sum_j |d_j|^2=1.$$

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

# Computation 01 · Discretize the regulated ray by integrating the singular phase over each cell.
# Run from the notebook directory or repository root.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from qiskit.quantum_info import Statevector

ROOT = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/'further/horizon_qft.py').is_file())
sys.path.insert(0, str(ROOT / 'further'))
import horizon_qft as ray

w, bits, L = .12, 14, 20.
# With κM = 1/4 the exponent of the backtracked ray is 4iw.
a, h = 4*w, L/2**bits
edges = np.arange(2**bits + 1)*h
z = 1 + 1j*a
# Integrate x^(ia) exactly within each interval and sample only the envelope at midpoints.
d = np.exp(-(edges[:-1]+h/2)) * np.diff(edges**z)/z
# Normalize the amplitudes so that the inverse QFT conserves total probability.
d /= np.linalg.norm(d)
np.testing.assert_allclose(d, ray.ray_mode(w, bits), atol=1e-14)
print(f"N = {len(d):,}    a = {a}    ||d|| = {np.linalg.norm(d):.8f}")

# %% [markdown]
# ### 2 · Keep track of the sign
#
# Since $v=v_H-x/\kappa$, positive incoming frequency $e^{-i\Omega v}$ has the sign $e^{+i\nu x}$, where $\nu=\Omega/\kappa$. I need the **negative** exponent in the projection. Qiskit calls that the inverse QFT. I include the swaps to recover ordinary frequency order.
#
# $$A_k=\frac{1}{\sqrt N}\sum_{j=0}^{N-1}d_j e^{-2\pi i jk/N},\quad
#  \nu_k=\frac{2\pi k}{L},\quad R_k=\frac{|A_{N-k}|^2}{|A_k|^2}.$$
#
# Matching equal absolute frequencies cancels common mode normalization factors. The grid-center phase also cancels. I load the input amplitudes classically and compare every complex output to an FFT. The gate count excludes state preparation.

# %%
# Computation 02 · Track the Fourier sign and compare amplitudes against an orthonormal FFT.
# Construct the forward transform. A phase gate at separation j−k
# supplies the corresponding binary fraction of the Fourier phase.
from qiskit import QuantumCircuit
forward = QuantumCircuit(bits)
for j in reversed(range(bits)):
    forward.h(j)
    for k in reversed(range(j)):
        forward.cp(np.pi / 2**(j-k), j, k)
# Undo the bit reversal, then invert the complete circuit.
for j in range(bits // 2):
    forward.swap(j, bits-1-j)
iqft = forward.inverse()
# Supply the amplitudes classically and evolve only the Fourier circuit.
A = Statevector(d).evolve(iqft).data
# Compare complex amplitudes to detect both a sign error and a reversed output order.
err = np.max(abs(A - np.fft.fft(d, norm="ortho")))
assert err < 1e-12
print(dict(iqft.count_ops()), f"max |QFT − FFT| = {err:.2e}")
print(ray.analysis_circuit(3).draw(output="text", fold=-1))

# %% [markdown]
# ### 3 · Fit the asymptote
#
# For the **infinite** interval with my exponential window, the Gamma integral gives
#
# $$F_\pm(\nu)=\int_0^\infty e^{-x}x^{ia}e^{\mp i\nu x}\,dx
# =\frac{\Gamma(1+ia)}{(1\pm i\nu)^{1+ia}}.$$
#
# $$\log R(\nu)=\log|F_-/F_+|^2=-4a\arctan\nu
# \xrightarrow{\nu\to\infty}-2\pi a.$$
#
# The Gamma function here is unrelated to the transmission $\Gamma_\ell$. I use the continuum formula for validation and to choose the odd powers in a fit. The intercept and both slopes are free. I avoid low frequencies dominated by the window and high bins near the grid limit. The powers follow from the series for $\arctan\nu$.
#
# $$\log R_k\approx c_0+c_1/\nu_k+c_3/\nu_k^3,\quad 12\le k\le64.$$
#
# $$\hat q=e^{c_0},\quad \hat q=e^{-\omega/T}\ \Rightarrow\ M\hat T=-w/c_0,
# \qquad MT_{\rm ref}=\frac{M\kappa}{2\pi}=\frac{1}{8\pi}.$$
#
# The last equality is the reference in [Traschen 5.63–5.66](https://arxiv.org/pdf/gr-qc/0010055#page=22). Inferring a temperature assumes detailed balance. The geometry and the choice of modes already carry the physical input.

# %%
# Computation 03 · Recover the high-frequency intercept and check its dependence on the fitted bins.
# Pair opposite nonzero frequencies without including the Nyquist mode.
bins = np.arange(12,65)
nu = 2*np.pi*bins/L
positive, negative = abs(A[bins])**2, abs(A[-bins])**2
assert np.all(np.minimum(positive, negative)>0)
y = np.log(negative/positive)
# Extrapolate in reciprocal frequency with a free intercept. The regulated
# ray supplies odd corrections. No temperature is passed to the regression.
design = np.column_stack((np.ones_like(nu), 1/nu, 1/nu**3))
c0, c1, c3 = np.linalg.lstsq(design,y,rcond=None)[0]
np.testing.assert_allclose([c0,c1,c3], ray.extrapolate(nu,y), atol=1e-12)
# Exponentiate the fitted intercept and solve the detailed-balance relation for MT.
q, MT = np.exp(c0), -w/c0
ref = 1/(8*np.pi)
print(f"log q = {c0:.8f}    q = {q:.8f}    MT = {MT:.8f}    ref = {ref:.8f}")
# Change the spatial resolution first. Then change only the range of paired Fourier bins.
for m in (10,12,14):
    fit = ray.estimate(w, m)
    print(f"{m:2d} qubits    MT = {fit['MT']:.8f}    Δ = {fit['MT']/ref-1:+.5%}")
alt = ray.estimate(w, bits, lo=8, hi=48)
print(f"k = 8…48    MT = {alt['MT']:.8f}")

# %% [markdown]
# ### 4 · Two checks on the interpretation
#
# A real envelope without a chirp has $A_{-k}=A_k^*$, hence $R_k=1$. It contains no preferred sign. I also vary $M\kappa$ as a mathematical control. Only $M\kappa=1/4$ describes Schwarzschild in these units. The expected scaling is $M T\propto M\kappa$.

# %%
# Computation 04 · Use a real envelope as a null test, then change the assumed surface gravity.
envelope = np.exp(-edges[:-1])
# Hermitian Fourier symmetry of a real vector predicts equal probabilities at ±k.
symmetric = ray.transform(envelope/np.linalg.norm(envelope))
assert np.max(abs(ray.ratios(symmetric)[1])) < 1e-11
# A thermal fit should scale with κ at fixed w when the ray map changes.
for gravity in (.125, .25, .50):
    value = ray.estimate(w, bits, surface_gravity=gravity)["MT"]
    print(f"Mκ = {gravity:.3f}   MT = {value:.7f}   MT/(Mκ) = {value/gravity:.6f}")

fig, axes = plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
ax, bx = axes
ax.semilogy(nu, positive, color="#285d86", label="+")
ax.semilogy(nu, negative, color="#b95226", label="−")
ax.set(xlabel="ν", ylabel="p(±k)", title="The two frequency signs")
ax.legend()
x = np.linspace(0, 1/nu.min(), 200)
bx.plot(x, c0+c1*x+c3*x**3, color="#285d86")
bx.scatter(1/nu, y, s=12, color="#b95226")
# The starred intercept lies outside the sampled bins. It is an extrapolation.
bx.scatter([0],[c0],marker="*",s=105,color="#19634b",label="c₀", zorder=3)
bx.set(xlabel="1/ν", ylabel="log R", title="Fitting the intercept")
bx.legend()
for ax in axes: ax.grid(alpha=.22)
plt.show()

# %% [markdown]
# ### 5 · What if I have only 8,192 measurements?
#
# At high frequencies the negative side is rare. Taking the logarithm of zero fails. I retain every shot, combine unselected bins into one outcome and condition on the number falling in each selected pair. For this window I know the functional form. I fit a single coefficient $b$ by the conditional binomial likelihood.
#
# $$p_{-,k\mid\pm k}=\frac{1}{1+\exp(b\arctan\nu_k)},\qquad
# \sum_k t_k[(n_{+,k}+n_{-,k})p_{-,k\mid\pm k}-n_{-,k}]=0,\quad t_k=\arctan\nu_k.$$
#
# $$c_0=-\pi b/2,\qquad M\hat T=\frac{2w}{\pi b}.$$
#
# This second estimator assumes more about the envelope than the free intercept fit. Each row uses 64 seeded, ideal multinomial trials. Percentiles use only finite positive fits. A missing fit stays missing.

# %%
# Computation 05 · Track uninformative samples separately from finite temperature estimates.
print("  w      shots     MT (10%, 50%, 90%)                  missing")
for test_w in (.12,.30,.60):
    for shots in (8192, 131072):
        # Each multinomial draw includes unused bins. The likelihood fit conditions on the
        # paired counts.
        row = ray.shot_study(test_w, shots=shots)
        # Quantiles describe successful fits only. Preserve the missing count for every
        # setting.
        summary = "—" if row["median"] is None else "  ".join(
            f"{row[key]:.6f}" for key in ("p10","median","p90"))
        print(f"{test_w:.2f}  {shots:7d}     {summary:<36} {row['missing']}/64")

# %% [markdown]
# ### 6 · Pass one number from the Fourier circuit to VQE
#
# I use the ideal fitted ratio at $w=0.12$. For each of the three binary places $j$ I pair one occupation qubit with an auxiliary qubit. Their product state in the **pair basis** has weights proportional to $\hat q^n$.
#
# $$|\phi_j\rangle=\frac{|00\rangle+\hat q^{2^j/2}|11\rangle}{\sqrt{1+\hat q^{2^j}}},
# \qquad H_{\rm prep}=\sum_{j=0}^2\left(I-|\phi_j\rangle\langle\phi_j|\right).$$
#
# $$N_A=\sum_{j=0}^2 2^j\frac{I-Z_j}{2},\qquad
# \langle N_A\rangle_8=\frac{\sum_{n=0}^7 n\hat q^n}{\sum_{n=0}^7 \hat q^n}.$$
#
# The preparation cost should be zero. The measured occupation is a different quantity. The [optimizer notebook](thermal-optimizers.ipynb) compares the ideal solution with finite budgets. For these independent pairs I could also set the rotation angles directly.

# %%
# Computation 06 · Use the fitted ratio as input to a separate three-pair preparation problem.
fit = ray.prepare_from_ratio(q)
n = np.arange(8)
# Compute the truncated geometric mean directly as an independent test of the fit.
check = (n @ (q**n)) / (q**n).sum()
print(f"q = {q:.9f}    <H_prep> = {fit['cost']:.2e}    <N_A> = {fit['occupation']:.9f}")
np.testing.assert_allclose(fit["occupation"], check, atol=1e-13)
print("θ =", np.round(fit["theta"], 6))

# %% [markdown]
# ### 7 · What reaches a distant observer?
#
# I repeat the two circuits separately at all 30 frequencies. The stationary transmissions $\Gamma_\ell$ come from [an independent classical calculation](../../further/scattering.py). For a real massless scalar and $\ell=0,1,2$ I compare three estimates on the same grid.
#
# $$M\frac{d^2E}{dt\,d\omega}=\frac{w}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w)\,\bar n(w),\qquad
# M^2P_{\rm band}=\int_{0.02}^{0.60} M\frac{d^2E}{dt\,d\omega}\,dw.$$
#
# The first curve uses the VQE value $\bar n_8$, the second uses $\hat q/(1-\hat q)$, and the reference uses $1/(\exp(8\pi w)-1)$. Their small differences are easier to see on the second axis. The points are ideal statevector estimates. A single shot budget would struggle in the tail.

# %%
# Computation 07 · Separate finite-register loss from the error in the inverse-QFT estimate.
data = list(ray.flux_scan())
grid = np.array([r["w"] for r in data])
# The second curve keeps the fitted ratio but removes the level cutoff.
names = ["power", "power_unbounded", "power_reference"]
power = np.array([[r[key] for r in data] for key in names])
labels = ["QFT + VQE", "QFT, all levels", "Bose reference"]
# Integrate each power spectrum along its frequency axis, using identical limits.
area = np.trapezoid(power, x=grid, axis=1)
for label, value in zip(labels, area):
    print(f"{label:20s} M²P = {value:.9e}   Δ = {value/area[-1]-1:+.5%}")
# Check the recomputed finite-register power against the committed table.
saved = np.genfromtxt(ROOT/"further/horizon_flux.csv", names=True, delimiter=",")
np.testing.assert_allclose(saved["power"], power[0], atol=2e-13)

fig, (ax, bx) = plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
ax.plot(grid, power[2]*1e4, color="#285d86", label=labels[2])
ax.scatter(grid, power[0]*1e4, facecolors="none", edgecolors="#b95226",label=labels[0])
ax.set(xlabel="Mω", ylabel="10⁴ M d²E / (dt dω)", title="Energy at infinity")
# Divide both estimates by the same Bose reference at every frequency.
for p, color, label in zip(power[:2], ["#b95226","#285d86"], labels[:2]):
    bx.plot(grid, np.abs(p/power[2]-1)*100, "o-", color=color, markersize=3, label=label)
bx.set(xlabel="Mω",ylabel="%",yscale="log",title="Absolute relative error")
for ax in (ax,bx):
    ax.grid(alpha=.22)
    ax.legend(fontsize=9)
plt.show()

# %% [markdown]
# ### What this checks
#
# I can reproduce the thermal ratio of the assumed ray map without giving the first circuit a temperature. The result depends on the classical geometry, frequency convention, regulator and extrapolation. This is a semiclassical consistency check. It cannot establish a quantum speedup, evaporation dynamics or a resolution of the information paradox.
#
# The [squeezing experiment](squeezing.ipynb) evolves a pair instead of projecting onto a known distribution. The [wave-packet experiment](wave-packet.ipynb) estimates transmission from propagation instead of reading a monochromatic table. [Shot data](../../further/horizon_counts.csv) · [Grid checks](../../further/horizon_qft.csv) · [Flux](../../further/horizon_flux.csv)
