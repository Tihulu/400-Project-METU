# %% [markdown]
# # Could EGRET have seen Hawking photons?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](sky.ipynb) · [Python source](sky.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](sky.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# Suppose a tiny fraction of the dark matter consists of primordial black holes. How many photons would reach us in the **30–50 MeV** band? If I adjust that fraction to fill the first energy bin, can I also explain the next one?
#
# My [test particle](particle.ipynb) has a Hamiltonian and an energy measured by a specified observer. To predict a photon intensity I need a different observable, the number of quanta emitted by a field per unit time and energy. I start with one black hole, add up a population and compare it with a published estimate of the extragalactic gamma-ray background. I then check what happens when I use the occupations from my [quantum circuits](horizon-qft.ipynb).
#
# Keep the repository together. Install the [notebook requirements](../requirements.txt) with Python 3.12 and run the cells in order. The calculations use local tables. Section 7 reuses simulated measurements. No network connection or quantum account is needed to run it.
#
# [Population code](../../further/sky.py) · [EGRET bins](../../further/egret.csv) · [Reference output](../../further/sky.csv) · [Türkçe](../../notebooks/sky.tr.ipynb)
#
# For black holes of 10 solar masses and above, see section 9 below. [Stellar masses and the two VQE calculations](stellar.ipynb) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/lab/#observations)

# %% [markdown]
# ### 1 · What mass would put the photons in this band?
#
# I assume a neutral, nonrotating black hole. Its temperature $T_H$ and the emitted energy $E'$ refer to a distant observer in the rest frame of the source. Cosmological redshift comes later. I use $w=GM\omega/c^3$ to keep the scattering problem independent of mass.
#
# $$k_B T_H=\frac{\hbar c^3}{8\pi GM},\qquad
#  w=\frac{GM E'}{\hbar c^3},\qquad
#  \frac{E'}{k_B T_H}=8\pi w.$$
#
# I compare a stellar mass with $2\times10^{12}$ kg. At 30 MeV the thermal occupation of a single mode is already small for the lighter example. Yet the total photon spectrum peaks close to that energy. The escape probability explains why. For a stellar black hole the exponential suppression is enormous.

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

# Computation 01 · Compare the dimensionless Boltzmann exponent of two very different source masses.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt

root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/"further/sky.py").is_file())
data = root/"further"
sys.path.insert(0, str(data))
import sky
import photon_barrier as barrier

# The small mass defines a trial primordial population for the gamma-ray calculation.
M = 2e12   # kg
F = 1e-7   # fraction of dark matter in black holes of this mass
ZMAX = 5.0
G, c, hbar = sky.G, sky.C, sky.HBAR_MEV_S  # SI, SI, MeV s

print("    M [kg]        T [K]    kT [MeV]   30 MeV / kT")
for mass in (10*sky.SOLAR_KG, M):
    T = sky.temperature(mass)
    # Use MeV throughout the exponent so that the 30 MeV lower bin edge has the same units.
    kT = sky.K_MEV_K*T
    # Cross-check the conversion through the dimensionless frequency w = GMω/c³.
    np.testing.assert_allclose(8*np.pi*sky.w(mass, 30), 30/kT)
    print(f"{mass:10.3e}   {T:10.3e}  {kT:10.3e}   {30/kT:11.3e}")

# %% [markdown]
# ### 2 · Which modes escape?
#
# The [earlier spectrum](modes.ipynb) was for a scalar field. A photon has two physical polarizations and its first radiative multipole is the dipole, $\ell=1$. Outside the horizon set $y=c^2R/(GM)>2$, with $R$ the areal radius. In the coordinate $x$ the Maxwell equation for each polarization becomes
#
# $$x=y+2\ln(y/2-1),\qquad
#  \frac{d^2u_\ell}{dx^2}+
#  \left[w^2-\left(1-\frac{2}{y}\right)\frac{\ell(\ell+1)}{y^2}\right]u_\ell=0.$$
#
# $$u_\ell\sim\begin{cases}
#  e^{-iwx} & x\to-\infty,\\
#  A_{\rm in}e^{-iwx}+A_{\rm out}e^{iwx} & x\to+\infty .
#  \end{cases}
#  \quad \Gamma_\ell=\frac{1}{|A_{\rm in}|^2},\qquad
#  W(w)\simeq\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w).$$
#
# I normalize the ingoing wave at the horizon to unit amplitude. The real potential has the same transmission probability in both directions. Flux conservation gives $|A_{\rm in}|^2=1+|A_{\rm out}|^2$. The [solver](../../further/photon_barrier.py) checks that identity. Each $\Gamma_\ell$ is a probability. The angular sum $W$ can exceed one. I solve all 15 modes at one frequency and check against the [saved grid](../../further/photon_barrier.csv).
#
# [Maxwell modes and absorption cross section, Crispino et al.](https://doi.org/10.1103/PhysRevD.75.104012) · [Schwarzschild scattering potential, Boonserm & Visser](https://arxiv.org/pdf/0806.2209#page=1)

# %%
# Computation 02 · Recompute the photon transmission sum at a selected dimensionless frequency.
w0 = 0.30
T_ell, residual = barrier.modes(w0)
# Electromagnetic modes start at ℓ = 1. Include all 2ℓ+1 magnetic substates.
ell = np.arange(1, len(T_ell)+1)
W0 = (2*ell+1) @ T_ell
# Check probability bounds before comparing the direct solver to the stored interpolation.
assert np.all((0 <= T_ell) & (T_ell <= 1))
np.testing.assert_allclose(W0, barrier.weight(w0), rtol=1e-7)
print(f"Γ₁ = {T_ell[0]:.7f}   Γ₂ = {T_ell[1]:.7f}   W = {W0:.7f}")
print(f"Maximum flux residual = {residual.max():.2e}")

# %% [markdown]
# ### 3 · One source, both polarizations
#
# I multiply the Bose occupation $\bar n$ by the transmission sum and count each polarization once. $Q_\gamma$ is the primary photon **number** spectrum. Weighting it by energy and integrating gives the photon power $P_\gamma$. The second line is in natural units, $G=c=\hbar=1$.
#
# $$\bar n(w)=\frac{1}{e^{8\pi w}-1},\qquad
#  Q_\gamma(E')=\frac{d^2N_\gamma}{dt'\,dE'}=
#  \frac{2W(w)}{2\pi\hbar}\,\bar n(w).$$
#
# $$M^2 P_\gamma=\int_0^\infty \frac{w\,W(w)}{\pi(e^{8\pi w}-1)}\,dw
#  \simeq 3.3638\times10^{-5}.$$
#
# The last number is an independent normalization check from [Page, p. 5](https://arxiv.org/pdf/1301.4995#page=5). For this check I integrate only to $w=2$, where $8\pi w\simeq50$. The population code extends the grid with the geometric optics approximation $W\simeq27w^2$ above 2 and drops the numerical tail at $E'/k_BT_H\ge100$. Below $w=10^{-4}$ it uses $W\propto w^4$.

# %%
# Computation 03 · Integrate the primary photon power and verify its conversion to a differential number rate.
u = np.geomspace(1e-5, 2, 50_000)
# Include both photon polarizations. The extra factor u converts number to energy.
P = np.trapezoid(u*barrier.weight(u)/(np.pi*np.expm1(8*np.pi*u)), u)
page = 3.3638e-5
print(f"M²Pγ = {P:.7e}    Δ/Page = {P/page-1:+.3%}")
np.testing.assert_allclose(P, page, rtol=5e-4)
# Invert the dimensionless frequency to recover the emitted energy in MeV.
E0 = w0*hbar*c**3/(G*M)
np.testing.assert_allclose(sky.photon_rate(M, E0), W0/(np.pi*hbar*np.expm1(8*np.pi*w0)))

ink, teal, amber, plum = "#173753", "#00776D", "#B44913", "#69479B"
plt.rcParams.update({"figure.facecolor":"white", "axes.facecolor":"white",
                     "axes.spines.top":False, "axes.spines.right":False,
                     "text.color":ink, "axes.labelcolor":ink, "font.size":10,
                     "axes.titleweight":"bold", "legend.frameon":False, "figure.dpi":108})

grid = np.genfromtxt(data/"photon_barrier.csv", names=True, delimiter=",")
fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 3.7), layout="constrained")
# Display the low angular modes separately so the source of the summed weight is visible.
for j, color in zip([1, 2, 3], (teal, amber, plum)):
    a.plot(grid["w"], grid[f"T{j}"], label=f"ℓ = {j}", lw=2.2, color=color)
a.set(xlim=(0, 1), xlabel="w", ylabel="Γℓ", title="Photon transmission")
a.legend(loc="lower right")

E = np.linspace(.05, 105, 800)
# The vertical strip gives the first EGRET interval before performing the cosmological
# integral.
b.axvspan(30, 50, color=ink, alpha=.09, label="30–50 MeV")
for mass, color in ((M, teal), (M/2, amber)):
    b.plot(E, sky.photon_rate(mass, E)/1e18, color=color, lw=2.2, label=f"{mass:.1e} kg")
b.set(xlabel="E′ [MeV]", ylabel="Qγ  [10¹⁸ s⁻¹ MeV⁻¹]", title="At the source, before redshift")
b.legend(loc="upper right")
for ax in (a, b):
    ax.grid(axis="y", alpha=.20)
plt.show()

# %% [markdown]
# ### 4 · From one black hole to the sky
#
# Suppose every primordial black hole has mass $M$, constant over the time interval considered. Let $f$ be their share of today's dark matter density. Their comoving number density $n_0$ is constant. I use a flat matter–$\Lambda$ cosmology with rounded [Planck 2018 parameters](https://arxiv.org/abs/1807.06209).
#
# $$H_0=67.4\,{\rm km\,s^{-1}\,Mpc^{-1}},\quad
#  \Omega_m=0.315,\quad \Omega_{\rm dm}=0.265,$$
# $$n_0=\frac{f}{M}\frac{3H_0^2\Omega_{\rm dm}}{8\pi G},\qquad
#  H(z)=H_0\sqrt{\Omega_m(1+z)^3+1-\Omega_m}.$$
#
# $$E'=(1+z)E,\quad \frac{dt'}{dt}=\frac{1}{1+z},\quad
#  \frac{dE'}{dE}=1+z,\qquad
#  I(E)=\frac{10^{-4}c\,n_0}{4\pi}
#  \int_0^{z_{\max}}\frac{Q_\gamma((1+z)E)}{H(z)}\,dz.$$
#
# The energy interval at emission is wider by the same factor that slows the arrival rate. Those factors cancel for a differential **number** intensity. The area of a spherical shell cancels the inverse-square dilution. Dividing by $4\pi$ gives the intensity per steradian. The factor $10^{-4}$ converts per m² to per cm².
#
# This is the transparent, low-redshift part of [Ballesteros et al., Eqs. 1–2](https://arxiv.org/pdf/1906.10113#page=2) with $z_{\max}=5$. I check one energy with a uniform grid in redshift, independently of the Gauss quadrature in `sky.intensity`.

# %%
# Computation 04 · Compute the redshift integral on a dense grid and independently with Gaussian quadrature.
H0, Om, Odm = sky.H0, sky.OMEGA_M, sky.OMEGA_DM
# Divide the assumed dark-matter mass density in this population by one object mass.
n0 = F*3*H0**2*Odm/(8*np.pi*G*M)
z = np.linspace(0, ZMAX, 8193)
# Use a flat matter plus cosmological constant expansion history over the selected redshift
# window.
H = H0*np.sqrt(Om*(1+z)**3 + 1-Om)
E_obs = 40.0  # MeV
# Redshift the photon energy back to emission. The prefactor includes the m⁻² to cm⁻²
# conversion.
dI_dz = 1e-4*c*n0/(4*np.pi)*sky.photon_rate(M, E_obs*(1+z))/H
direct = np.trapezoid(dI_dz, z)
# A second quadrature checks the discretization of the redshift integral at one observed
# energy.
gauss = sky.intensity(M, E_obs, F, ZMAX, order=192)
print(f"n₀ = {n0:.4e} m⁻³")
print(f"I(40 MeV) = {direct:.6e} cm⁻² s⁻¹ sr⁻¹ MeV⁻¹    Δ/Gauss = {direct/gauss-1:+.2e}")
np.testing.assert_allclose(direct, gauss, rtol=2e-4)

# %% [markdown]
# ### 5 · Compare the same energy intervals
#
# [Strong, Moskalenko & Reimer (2004), Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) reports the extragalactic residual after fitting Galactic emission to EGRET data. I use the **total** fit for Galactic latitudes $10^\circ<|b|<80^\circ$, first ten energy intervals. These are estimated intensities integrated over each interval. The table gives no individual photon events.
#
# I call the tabulated central value $D_i$ and the primary contribution $B_i$. The error bars combine the statistical uncertainty and the adopted fractional instrument systematic $s_i$. Galactic foreground modeling introduces additional uncertainty. The all-sky fit reuses the data.
#
# $$B_i(M,f)=\int_{E_{i,\min}}^{E_{i,\max}} I(E)\,dE,\qquad
#  \sigma_i=\sqrt{\sigma_{{\rm stat},i}^2+(s_iD_i)^2},\qquad
#  R_i=\frac{B_i(M,f)}{D_i}.$$
#
# $$D_1=16.8\times10^{-6}\ {\rm cm^{-2}\,s^{-1}\,sr^{-1}},\qquad
#  \sigma_1=10^{-6}\sqrt{0.66^2+(0.30\times16.8)^2}\ {\rm cm^{-2}\,s^{-1}\,sr^{-1}}.$$
#
# The [CSV](../../further/egret.csv) already includes the factor $10^{-6}$. I integrate $I(E)$ directly from 30 to 50 MeV as a second check. For speed, `sky.compare` reverses the order of the two integrals. A dash means the numerical cutoff has removed the whole bin.

# %%
# Computation 05 · Match predicted and observed quantities by integrating over the same EGRET bins.
rows = sky.compare(M, F, ZMAX)
def column(name):
    return np.array([r[name] for r in rows])

# Collect the observed intensities, model contributions and tabulated error scales.
D, B, sigma = map(column, ("observed", "model", "sigma"))
lo, hi = column("lo"), column("hi")
np.testing.assert_allclose([D[0], sigma[0], D[3:].sum()],
                           1e-6*np.array([16.8, np.hypot(.66, .30*16.8), 11.037]))
# Check the first bin by explicit integration of the differential intensity.
grid_E = np.linspace(lo[0], hi[0], 1025)
by_energy = np.trapezoid(sky.intensity(M, grid_E, F, ZMAX, order=192), grid_E)
np.testing.assert_allclose(by_energy, B[0], rtol=2e-4)
print(f"∫ I(E) dE = {by_energy:.6e}    B₁ = {B[0]:.6e}    [cm⁻² s⁻¹ sr⁻¹]")
print("      MeV           EGRET ± σ              Primaries        Bᵢ/Dᵢ")
for r in rows:
    # Leave a gap for energies outside numerical support instead of claiming a measured zero.
    model = f"{r['model']:11.4e}   {r['ratio']:10.3e}" if r["support"] else "          —            —"
    print(f"{r['lo']:4.0f}–{r['hi']:<5.0f}   {r['observed']:.3e} ± {r['sigma']:.2e}    {model}")

# %% [markdown]
# ### 6 · If I match the first bin, what happens to the second?
#
# Changing $f$ multiplies every bin by the same number. Changing $M$ shifts the spectrum as well. A particularly simple way to separate these effects is the hardness ratio of two adjacent bands. Here both are 20 MeV wide. I also compute the normalization $f_1$ required to fill the first bin with this component alone.
#
# $$B_i(M,f)=f\,B_i(M,1),\qquad
#  f_1=\frac{D_1}{B_1(M,1)},\qquad
#  \mathcal H(M)=\frac{B_2(M,f)}{B_1(M,f)},\qquad
#  B_2(M,f_1)=D_1\,\mathcal H(M).$$
#
# This is a numerical rescaling. $f_1$ can exceed unity for a cold population, so it need not represent a physical fraction. It has no confidence level. On the left I plot integrated intensities, one horizontal segment per energy band. On the right I keep the same redshift range and change only the mass.

# %%
# Computation 06 · Separate the normalization of the hypothetical population from its spectral shape.
f1 = rows[0]["match"]
# The common population fraction cancels from this ratio of adjacent bands.
hard = B[1]/B[0]
print(f"f₁ = {f1:.5g}    H(M) = {hard:.5f}    H(EGRET) = {D[1]/D[0]:.5f}")
print(f"B₁/D₁ = {B[0]/D[0]:.3%}    B₂(f₁)/D₂ = {D[0]*hard/D[1]:.3%}")
# Only use physically allowed fractions for the illustrative rescaling.
if 0 < f1 <= 1:
    scaled = sky.compare(M, f1, ZMAX)
    np.testing.assert_allclose([r["model"] for r in scaled[:2]], [D[0], D[0]*hard])

def hardness(mass):
    bands = [sky.band(mass, a, b, F, ZMAX)[0] for a, b in zip(lo[:2], hi[:2])]
    return bands[1]/bands[0]

# Reintegrate the two bands as the source mass changes while holding the population fraction
# fixed.
masses = np.geomspace(1e12, 4e12, 41)
curve = [hardness(m) for m in masses]
fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 3.9), layout="constrained")
k = slice(0, 4)
a.errorbar((lo[k]+hi[k])/2, D[k], yerr=sigma[k], xerr=(hi[k]-lo[k])/2,
           fmt="o", color=ink, capsize=3, label="EGRET")
for ys, color, label in [(B, teal, f"f = {F:g}"), (B*D[0]/B[0], amber, f"f₁ = {f1:.2g}")]:
    # Plot band integrals over their full energy intervals. These values are not per-MeV
    # intensities.
    a.hlines(ys[k], lo[k], hi[k], lw=2.8, color=color, label=label)
a.set(yscale="log", xlabel="Observed energy [MeV]",
      ylabel="Per bin  [cm⁻² s⁻¹ sr⁻¹]", title="Same source mass, two fractions")
a.set_xticks(np.r_[lo[k], hi[k][-1]])
a.legend(loc="lower left", fontsize=9)
b.plot(masses/1e12, curve, color=teal, lw=2.5, label="Primary photons")
b.scatter(M/1e12, hard, color=amber, zorder=3)
b.axhline(D[1]/D[0], color=ink, ls="--", label="EGRET")
b.set(yscale="log", xlabel="M [10¹² kg]", ylabel="50–70 MeV / 30–50 MeV",
      title="A ratio independent of f")
b.legend(loc="lower left", fontsize=9)
for ax in (a, b):
    ax.grid(axis="y", alpha=.2)
plt.show()

# %% [markdown]
# At $M=2\times10^{12}$ kg and $f=10^{-7}$ the model supplies **2.02%** of the first band. Even if I force it to account for the entire first band, it supplies only **5.24%** of the second. The spectrum falls much more steeply than the EGRET residual. This particular population alone cannot reproduce both central values. Other sources can still contribute in either band.
#
# ### 7 · What can I take from my circuits?
#
# The Bose occupation before scattering is common to the scalar and photon examples at equal $w$. Their barriers differ. I keep $W$ from the Maxwell calculation throughout. I take only the occupation from [the inverse Fourier transform and VQE](horizon-qft.ipynb) and [the finite-shot experiment](measurements.ipynb). The simulation uses a 14-qubit inverse Fourier transform to infer a mode ratio $q$. A separate six-qubit state encodes two copies of the levels $0,\ldots,7$. Reading one copy gives
#
# $$q\simeq e^{-8\pi w},\qquad
#  \bar n_8(q)=\frac{\sum_{n=0}^{7}nq^n}{\sum_{n=0}^{7}q^n},\qquad
#  \hat n=\frac{1}{S}\sum_{n=0}^{7}n\,c_n,\quad S=\sum_{n=0}^{7} c_n.$$
#
# $$B_i^{\rm win}[\nu]=
#  \frac{10^{-4}c\,n_0}{4\pi}
#  \int_{E_{i,\min}}^{E_{i,\max}}\!\!dE\int_0^{z_{\max}}\!\!\frac{dz}{H(z)}
#  \frac{W(w)\nu(w)}{\pi\hbar}\,
#  \mathbf{1}_{[0.02,\,0.60]}(w),
#  \qquad w=\frac{GM(1+z)E}{\hbar c^3}.$$
#
# The window applies at **emission**, so a single observed bin can be partly covered. I compare three choices of $\nu$ within exactly the same window. `shared` uses the Bose function. `vqe` uses linear interpolation of $\log\bar n_{\rm VQE}$ in $w$ from the [ideal simulation](../../further/horizon_flux.csv). `sampled` linearly interpolates the mean of [24 Aer runs](../../further/field_shots.csv) with 4,096 shots per circuit and zero imposed readout error. I skip bins with no overlap and never extrapolate a circuit value.

# %%
# Computation 07 · Propagate the ideal and finite-sample mode occupations over their shared energy support.
ideal = np.genfromtxt(data/"horizon_flux.csv", names=True, delimiter=",")
runs = np.genfromtxt(data/"field_shots.csv", names=True, delimiter=",")
# Select the same shot budget and zero readout error before comparing the records.
runs = runs[(runs["shots"] == 4096) & (runs["error"] == 0)]
w = runs["w"]
np.testing.assert_allclose(w, ideal["w"])
assert np.all(runs["repeats"] == 24)
# The geometric weights become probabilities only after normalizing each frequency row.
p = ideal["ratio"][:, None] ** np.arange(8)
np.testing.assert_allclose(p @ np.arange(8)/p.sum(axis=1), ideal["n_vqe"], atol=1e-10)
print(f"E′ ∈ [{w[0]*hbar*c**3/(G*M):.2f}, {w[-1]*hbar*c**3/(G*M):.2f}] MeV")
print("  MeV       shared/B    VQE/shared    Aer/shared")
for r in rows:
    a = r["shared"]
    # Avoid dividing by zero for bands with no supported occupation data.
    if a > 0:
        print(f"{r['lo']:3.0f}–{r['hi']:<3.0f}     {a/r['model']:7.2%}    {r['vqe']/a:10.4f}    {r['sampled']/a:10.2f}")

# Examine the high-frequency tail where a sample can contain only the vacuum.
j = np.flatnonzero(np.isclose(w, .50))[0]
print(f"w = {w[j]:.2f}    n₈ = {runs['target'][j]:.3e}    "
      f"4096 n₈ = {4096*runs['target'][j]:.3f}    "
      f"zero readings = {int(runs['zeros'][j])}/24")

fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 3.65), layout="constrained")
bose = 1/np.expm1(8*np.pi*w)
a.semilogy(w, bose, color=ink, lw=2, label="Bose")
a.semilogy(w, ideal["n_vqe"], "o", ms=5, mfc="white", mec=teal, label="VQE")
a.semilogy(w, runs["mean"], "^", ms=4, color=amber, label="Aer")
a.set(xlabel="w", ylabel="⟨n⟩", title="Before scattering")
a.legend()
b.axhline(1, color=ink, ls="--", lw=1.2)
# Inspect relative changes even when the absolute occupation is tiny.
b.semilogy(w, ideal["n_vqe"]/bose, "o-", color=teal, ms=3, label="VQE / Bose")
b.semilogy(w, runs["mean"]/bose, "^-", color=amber, ms=4, label="Aer / Bose")
b.set(xlabel="w", ylabel="Ratio", title="Occupation ratios in the tail")
b.legend()
for ax in (a, b):
    ax.grid(axis="y", alpha=.2)
plt.show()

# %% [markdown]
# At $w=0.50$ even 4,096 measurements of the target state give only **0.014 expected quanta in total**. Estimating the angles from noisy counts and then reading a positive observable can leave a spurious tail. Zero imposed readout error still allows shot noise. At the example mass the sampled estimate in the first shared interval is about **4.73 times** the Bose value. This excess is a property of the simulation and its estimator. I use the Bose spectrum for the sky comparison.
#
# ### 8 · What would it take to claim an observation?
#
# EGRET provides a useful check of scale and spectral shape. Its residual includes unresolved astrophysical sources. Our example mass is $2\times10^{15}$ g, below the $10^{16}$ g scale where [Ballesteros et al.](https://arxiv.org/pdf/1906.10113#page=2) describe direct photons as a good approximation. I have calculated only that one component. Photons from other emitted particles, including radiation from charged particles, can matter. A prediction for the whole sky would also require the Galactic halo, a mass distribution and its evolution, higher redshifts and attenuation.
#
# To analyze events I would predict counts $\mu_i$ in a reconstructed energy bin using exposure $\mathcal E$, response probability $P_i$, sky direction $\hat\Omega$ and instrumental background $b_i$.
#
# $$\mu_i=b_i+\int d\Omega\int dE\,
#  \mathcal E(E,\hat\Omega)\,P_i(E,\hat\Omega)
#  \left[I_{\rm PBH}(E,\hat\Omega)+I_{\rm astro}(E,\hat\Omega)\right].$$
#
# I would fit the foregrounds and the other source populations jointly, propagate correlated errors and compare the fit with and without a black-hole component. The ten published numbers alone cannot establish a Hawking detection or a confidence limit. They also cannot test the original test-particle VQE.
#
# [Try other masses and fractions](https://tihulu.github.io/400-Project-METU/#sky-lab) · [Particle energy](particle.ipynb) · [Simulated counts](measurements.ipynb) · [Notebook index](../../notebooks/README.md)

# %% [markdown]
# ### 9 · What would EGRET see at ten solar masses?
#
# The population integral in section 4 covers $10^{12}$–$10^{14}$ kg. For a stellar black hole I return to the **single-source** spectrum in section 3. I compare a reference mass of $10\,M_\odot$ with the $32.70\pm0.82\,M_\odot$ inferred from [Gaia BH3’s orbit, Eq. 5](https://arxiv.org/abs/2404.10486). I adopt the same Schwarzschild approximation for both.
#
# I locate the maximum of the number spectrum per unit frequency on the transmission grid. Its position in $w$ is independent of mass. Both $T_H$ and $\nu_{\rm pk}$ then scale as $1/M$.
#
# $$
# w_{\rm pk}=\underset{w}{\arg\max}\,\frac{W(w)}{\exp(8\pi w)-1},\qquad
# \nu_{\rm pk}=\frac{w_{\rm pk}c^3}{2\pi GM},\qquad
# x(E)=\frac{E}{k_B T_H}=8\pi w(E).
# $$
#
# I compare the temperature with the [microwave background](https://arxiv.org/abs/0911.1955), $T_{\rm CMB}=2.72548$ K. I also look up the [strict OGLE upper limit](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) on the fraction of dark matter in compact objects **all of that mass**, interpolating linearly in $\log M$ and $\log f_{95}$.

# %%
# Computation 08 · Compare vacuum photon peaks and survey windows for stellar masses.
import observatory as obs

u = grid["w"]
peak = u[np.argmax(grid["weight"] / np.expm1(8*np.pi*u))]
# Use the same frequency grid as the photon calculation above.
T_cmb = 2.72548
# A fixed dimensionless maximum corresponds to a frequency inversely proportional to mass.
def peak_hz(m_solar):
    return peak*sky.C**3/(2*np.pi*sky.G*sky.SOLAR_KG*m_solar)

print(f"w = {peak:.3f}")
print(" M/M☉    T_H [nK]    T_H/T_CMB    ν [Hz]    x(250 kHz)   x(30 MeV)    OGLE f₉₅")
for m in (10., 32.70):
    kg = m * sky.SOLAR_KG
    temp = sky.temperature(kg)
    hz = peak_hz(m)
    # Divide the photon energy at the low radio edge by the thermal energy in the same units.
    x_radio = obs.H_MEV_S*250e3/(sky.K_MEV_K*temp)
    x30 = 30/(sky.K_MEV_K*temp)
    f95 = obs.ogle(kg)["strict"]
    # Check where these bands lie relative to the model cutoff before interpreting a vanishing
    # tail.
    assert hz < 250e3 and x30 > x_radio > sky.WIEN
    np.testing.assert_allclose(sky.w(kg, obs.H_MEV_S*hz), peak)
    print(f"{m:5.2f}    {temp*1e9:7.3f}    {temp/T_cmb:9.3e}   {hz:7.1f}    {x_radio:9.1f}    {x30:10.3e}    {f95:8.3%}")

# %% [markdown]
# At $10\,M_\odot$ the peak is already below the lowest [RAE-2 channel](https://ntrs.nasa.gov/citations/19770024123), 250 kHz. Increasing the mass moves it farther away. Already at 250 kHz, $x>1900$. The bottom of the EGRET band has $x>10^{19}$. The code stops at $x=100$, so I leave both signal-to-background ratios blank. In an isotropic thermal bath at the CMB temperature, absorption would exceed the outgoing Hawking photon power. The temperature ratio alone gives no radio flux measurement.
#
# **Where is the observational information?** [OGLE’s microlensing analysis](https://arxiv.org/abs/2403.02386) bounds the halo population. Under the strict assumptions, 1.17% at ten solar masses and 1.85% at Gaia BH3’s mass are upper limits at 95% confidence. Neither one measures the individual source. The [observatory notebook](observatory.ipynb) propagates the orbital mass uncertainty and checks a near-infrared observation of Gaia BH3.
#
# [Stellar masses and the two VQE calculations](stellar.ipynb) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/lab/#observations)

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# The diffuse intensity integrates a population over redshift. For a single nearby source the vacuum flux density is $F_\nu=L_\nu/(4\pi d^2)$. At 10 solar masses the photon peak is about 737 Hz, far below even the lowest radio point used here. I cannot infer a sky ratio at the peak from the gamma-ray bins. For a population of this mass the strict [OGLE microlensing limit](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) gives $f_{95}=0.011723$.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](../lab/modes.ipynb)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# An EGRET bin contains diffuse photons per area, time and solid angle. The next three measurements are flux densities of individual sources in Jy. To compare locations on the spectrum I divide each observing frequency by its own model peak.
#
# The $10\,M_\odot$ example is a reference mass. For a nearby mass scale I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at $9\,M_\odot$. The last column is a **frequency ratio** $\nu_{\rm obs}/\nu_*$.

# %%
# Computation 09 · Check the observed frequencies against model peaks for three real systems.
from pathlib import Path
import sys
band_root = next(p for p in (Path.cwd(), *Path.cwd().parents)
                 if (p / "further/source_bands.py").is_file())
if str(band_root) not in sys.path:
    sys.path.insert(0, str(band_root))
from further.source_bands import records, peak_hz as photon_peak_hz
band_rows = records()
# Keep source identifiers attached to the original measurement and uncertainty.
by_id = {r["id"]: r for r in band_rows}
print(f"10 solar masses   {photon_peak_hz(10):.3f} Hz   reference only")
print("System        Peak (Hz)   Band (GHz)       Fν (mJy)      νobs / ν*")
for band_id, name in [("v404_486", "V404 Cyg"), ("cyg_221", "Cygnus X-1"), ("sgr_220", "Sgr A*")]:
    row = by_id[band_id]
    # These three examples are flux densities with symmetric errors. Scale both from Jy to mJy.
    assert row["kind"] == "density" and row["minus"] == row["plus"]
    flux = f"{1000 * row['value']:.4g} ± {1000 * row['plus']:.3g}"
    # The final ratio compares frequencies, independently of the measured source brightness.
    print(f"{name:12} {row['peak_hz']:10.5g} {row['nu_hz']/1e9:11.4g} {flux:>17} {row['ratio']:13.3g}")

# %% [markdown]
# At 221 GHz [Cygnus X-1](https://arxiv.org/pdf/astro-ph/9910184#page=2) was measured in 1998. For [Sgr A*](https://doi.org/10.3847/2041-8213/ac6675) I represent the April 2017 average over 213–229 GHz by 220 GHz. Its flux density was about **180 times** the Cygnus X-1 value. The frequencies and epochs differ. The measurements sample the source environments, far above the predicted peaks. None provides a Hawking flux measurement at the peak.
#
# **[All bands, plots and units](source-bands.ipynb)** · [Observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) · [V404 Cyg measurements](https://doi.org/10.1111/j.1365-2966.2009.15419.x)
