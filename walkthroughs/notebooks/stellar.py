# %% [markdown]
# # What could I measure around a ten-solar-mass black hole?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](stellar.ipynb) · [Python source](stellar.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](stellar.py) · Run the cells in order. The numbered comments match the Python file.
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# I can measure an energy in a quantum circuit. Can I point a telescope at the same system and measure it again? I start with a particle between two walls, remove the walls when I turn to Hawking photons, then ask what the orbit of a star or the image of a shadow can tell me.
#
# [Change the mass in the lab](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Explore the sky data](https://tihulu.github.io/400-Project-METU/observatory/?mass=1.98840987069805e31) · [Türkçe](../../notebooks/stellar.tr.ipynb)
#
# **Run from the top.** Install [these requirements](../requirements.txt) in a Python 3.12 environment. The two measurements below run locally in Qiskit Aer with ideal gates and finite shots. I also load saved runs to compare shot budgets. No IBM account or network access is needed for the calculations.

# %% [markdown]
# ## 1. Which number comes from a telescope?
#
# For a black hole of mass $M$ I use $r_g=GM/c^2$. The horizon in Schwarzschild coordinates has areal radius $2r_g$. I take $10\,M_\odot$ as a round example. For the other rows I use masses inferred from observations.
#
# | System | $M/M_\odot$ | Evidence |
# | --- | ---: | --- |
# | Cygnus X-1 | $21.2\pm2.2$ | [Radio astrometry and optical data](https://arxiv.org/abs/2102.09091) |
# | Gaia BH3 | $32.70\pm0.82$ | [Orbit of the visible companion, Eq. 5](https://arxiv.org/abs/2404.10486) |
# | Sgr A* | $(4.297\pm0.013)\times10^6$ | [VLTI stellar orbits, EHT Table 1](https://doi.org/10.3847/2041-8213/ac6674) |
#
# I carry the central mass of each object into the same ideal, uncharged, nonrotating model. This leaves out the actual spin, surrounding matter and magnetic fields. In particular, the X-rays from the binary never enter the quantum fit.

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

# Computation 01 · Convert stellar and Galactic-centre masses to gravitational radii.
from pathlib import Path
import sys

import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import c, electron_volt, hbar, m_e, Boltzmann as k_B
import qiskit, qiskit_aer

root = next(p for p in (Path.cwd(), *Path.cwd().parents)
            if (p / 'further' / 'stellar.py').is_file())
sys.path.insert(0, str(root))
from lab import experiment as ex, measured
from lab.scale import shell, GM_SUN
from further import peak_vqe, photon_barrier, stellar

# Keep the ten-solar-mass illustration distinct from the three named systems.
masses = {'10 M☉': 10., 'Cygnus X-1': 21.2, 'Gaia BH3': 32.7, 'Sgr A*': 4.297e6}
print('Qiskit', qiskit.__version__, '· Aer', qiskit_aer.__version__)
# GM_sun already contains G. Convert the resulting length from metres to kilometres.
for name, mass in masses.items():
    print(f'{name:12}  r_g = {GM_SUN*mass/c**2/1000:13.6g} km')

blue, gold, ink = '#006678', '#BE5917', '#24374B'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.labelcolor': ink,
                     'text.color': ink, 'figure.dpi': 110})

# %% [markdown]
# ## 2. A particle confined to a spherical shell
#
# I use a spinless neutral particle with the mass of an electron. On a static spatial slice let $s$ be proper distance from the inner wall and $R$ the areal radius. For zero angular momentum the radial wave function $u=R\psi$ obeys
#
# $$
# H_\Sigma u=\frac{\hbar^2}{2m}\left(-\frac{d^2}{ds^2}+\frac{r_g}{R(s)^3}\right)u,\qquad
# \frac{dR}{ds}=\sqrt{1-\frac{2r_g}{R}},\qquad u(0)=u(L)=0 .
# $$
#
# The term $r_g/R^3$ comes from $R''/R$ in the spatial Laplacian. I set $R_{\rm in}=2.2r_g$ and $L=4r_g$. This gives the kinetic energy of a confined particle on that slice. The walls are a mathematical boundary condition.
#
# ### Build the four-qubit operator
#
# In the [shell code](../../lab/experiment.py) $M=5$, $m=1$ and $L=20$ in natural units. With 16 interior sites, $a=20/17$ and $V_j=5/(2 R_j^3)$, the diagonal is $a^{-2}+V_j$ and the nearest-neighbour term is $-1/(2a^2)$. For a Pauli string $P$, $c_P={\rm Tr}(PH)/16$ gives the expansion $H=\sum_P c_P P$. I use it as a cross-check and diagonalize the matrix to check the circuit later.

# %%
# Computation 02 · Discretize the fixed-width shell and independently reconstruct its Pauli expansion.
from qiskit.quantum_info import Operator, SparsePauliOp

x, shots = 2.2, 4096
s, R, R_outer = ex.geometry(x)
# The two Dirichlet walls bound 16 interior samples, which divide the width into 17 intervals.
a = 20 / 17
V = 5 / (2 * R**3)
H = np.diag(1/a**2 + V)
# The off-diagonal kinetic terms connect adjacent interior samples. The walls have zero
# amplitude.
H += -0.5/a**2 * (np.eye(16, k=1) + np.eye(16, k=-1))
np.testing.assert_allclose(H, ex.matrix(x))
# Reconstruct the matrix before using its smallest eigenvalue as the variational reference.
pauli = SparsePauliOp.from_operator(Operator(H), atol=1e-14, rtol=0)
np.testing.assert_allclose(pauli.to_matrix(), H, atol=1e-13)
E0 = np.linalg.eigvalsh(H)[0]
print(f'{H.shape}, {pauli.num_qubits} qubits, {len(pauli)} Pauli')
print(f'E₀ = {E0:.10f}')
print(pauli.to_list()[:4])

# %% [markdown]
# ### Optimize and measure again
#
# The discrete sine modes $v_k(j)=\sqrt{2/17}\sin(k\pi j/17)$ diagonalize the flat kinetic part. My trial state is $v_1\cos(\theta/2)+v_2\sin(\theta/2)$. I evaluate its flat energy analytically and use the measured position counts $c_j$ for the remaining term.
#
# $$
# \widehat E(\theta)=T(\theta)+\frac{1}{S}\sum_j c_jV_j,\qquad
# E(\theta)=C+A\cos\theta+B\sin\theta .
# $$
#
# Three circuit settings $0,\pi/2,-\pi/2$ fix the coefficients. I measure the fitted state in a fourth independent batch. The [Aer sampler](../../lab/measured.py) repeats this 32 times with $S=4096$ per setting. It never uses the reference eigenvalue. I reconstruct the first readout from its counts.

# %%
# Computation 03 · Repeat the fit with Aer and decode a measured energy from the original histogram.
runs = measured.batch(x, shots)
trial = runs[0]
# Order the 16 position outcomes by their integer labels before taking the dot product.
counts = np.array([trial[f'c{i}'] for i in range(16)])
# Combine the analytic kinetic expectation and the measured potential expectation.
energy = ex.kinetic(trial['theta']) + counts @ V / shots
assert counts.sum() == shots and abs(energy - trial['energy']) < 1e-13
# Summarize the spread across runs independently of the ideal-state fit.
energies = np.array([r['energy'] for r in runs])
ideal = ex.ideal_fit(x)[1]
print('θ =', round(trial['theta'], 7), 'rad')
print(counts)
print(f'E = {energy:.10f},  Ideal VQE = {ideal:.10f}')
print('Aer · P10 / P50 / P90', np.percentile(energies, [10, 50, 90]))

# %% [markdown]
# ### Give the walls a physical size
#
# I keep the ratios of the radii and width to $r_g$ fixed as I vary $M$. The code's dimensionless eigenvalue in units of $\hbar^2/(m r_g^2)$ is $5^2 E_{\rm code}$. With SI values on the right, the energy in joules is
#
# $$
# E_\Sigma=25E_{\rm code}\frac{\hbar^2}{m_e r_g^2}\ \propto M^{-2}.
# $$
#
# One set of counts therefore describes all four rows. The [conversion](../../lab/scale.py) changes the length and energy units. It does not create four independent experiments.

# %%
# Computation 04 · Rescale a single set of dimensionless shell fits to different physical masses.
cavity = {name: shell(mass, x=x, shots=shots) for name, mass in masses.items()}
print('System           L (km)      Grid (eV)     Ideal VQE       Aer P50')
for name, row in cavity.items():
    rg = GM_SUN * row.mass_solar / c**2
    # With width proportional to gravitational radius, energies scale as 1/M² for this
    # particle.
    unit = 25 * hbar**2 / (m_e * rg**2 * electron_volt)
    np.testing.assert_allclose(unit * E0, row.exact, rtol=1e-10, atol=0)
    print(f'{name:12} {row.width_km:10.4g} {row.exact:14.7e} {row.ideal:14.7e} {row.median:14.7e}')
print('Gaia BH3 · M ± 0.82 M☉')
# Re-evaluate both ends of the quoted mass interval without another quantum fit.
for mass in [32.7 - .82, 32.7, 32.7 + .82]:
    print(f'{mass:5.2f} M☉  →  {shell(mass).exact:.6e} eV')

# %% [markdown]
# ### Does a better circuit solve the mass uncertainty?
#
# For Gaia BH3 I compare two effects on the same grid. On the left I vary the mass between the published endpoints with the grid eigenvalue fixed. On the right I hold the input mass fixed and vary the measured occupation of the 16 positions. Both panels show $100(E/E_{0,\rm grid}-1)$, with the grid reference at $32.70\,M_\odot$. **The vertical scales differ.** The individual trials estimate the circuit spread, while the mass interval is an observational input.

# %%
# Computation 05 · Compare uncertainty in the source mass to shot scatter at fixed mass.
trial_masses = np.linspace(32.7-.82, 32.7+.82, 51)
# Use the same central mass for the reference energy throughout the mass sweep.
ref = cavity['Gaia BH3'].exact
fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.4), layout='constrained')
for ax in (a, b):
    ax.axhline(0, color=ink, lw=1, ls='--')
    ax.set_ylabel('ΔE / E₀ (%)')
a.plot(trial_masses, [100*(shell(m).exact/ref-1) for m in trial_masses], color=blue)
a.scatter(32.7, 0, color=ink)
a.set(xlabel='M / M☉', title='Gaia BH3 · vary the mass')
# The second panel isolates repeated simulations of a single dimensionless system.
b.scatter(np.arange(1,33), 100*(energies/E0-1), color=gold, s=22)
b.set(xlabel='Aer trial', title='Gaia BH3 · fixed mass')
plt.show()

# %% [markdown]
# For Gaia BH3, changing the input mass by its quoted uncertainty moves the energy by about 5%. The scatter from the circuit is much smaller. Neither tells me that a real cavity exists. The first test I can make with a telescope concerns **the orbit I used to set the scale**.
#
# ## 3. Does the Gaia orbit predict the ground-based velocities?
#
# I start with the published combined orbit in [Table 2 of the discovery paper](https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=5). For period $P=4253.1$ days, eccentricity $e=0.7291$, $a_1=16.17$ au and $i=110.580^\circ$, the luminous star has radial velocity
#
# $$
# K_1=\frac{2\pi a_1\sin i}{P\sqrt{1-e^2}},\qquad
# v_r(t)=\gamma+K_1[\cos(\nu(t)+\omega)+e\cos\omega] .
# $$
#
# Here $\gamma=-357.31$ km/s and $\omega=77.34^\circ$. The [solver](../../further/stellar.py) finds the true anomaly $\nu$ from $E-e\sin E=2\pi(t-T_0)/P$ with $T_0=2458177.39$ in Julian days. The [four ground-based spectra in Table C.1](../../further/observatory/gaia.csv) were left out of the Gaia fit. I compare them with the published orbit without refitting. I neglect the small UTC–TCB time difference at these epochs.

# %%
# Computation 06 · Predict the stellar radial velocity from the published orbital elements.
from scipy.constants import astronomical_unit

# Project the semimajor axis along the line of sight. Convert days to seconds and metres to km.
K1 = (2*np.pi * 16.17*astronomical_unit * np.sin(np.deg2rad(110.580))
      / (4253.1*86400 * np.sqrt(1 - .7291**2)) / 1000)
# Retain the four observing epochs and their original measurement uncertainties.
rv = list(stellar.gaia())
bjd, obs, err, pred, diff = (np.array([r[k] for r in rv])
                             for k in ('bjd_utc', 'observed', 'error', 'prediction', 'residual'))
np.testing.assert_allclose(diff, obs-pred)
# Solve Kepler's equation at the four published epochs. The orbital elements
# stay fixed throughout this calculation, so these points do not tune the fit.
ecc = .7291
omega = np.deg2rad(77.34)
mean_anomaly = 2*np.pi*(((bjd-2458177.39)/4253.1) % 1)
eccentric = mean_anomaly.copy()
for _ in range(12):
    residual = eccentric-ecc*np.sin(eccentric)-mean_anomaly
    eccentric -= residual/(1-ecc*np.cos(eccentric))
# Use atan2 to preserve the quadrant of the true anomaly. Add the velocity
# zero point in the same units as K1 before comparing against the source code.
anomaly = np.arctan2(np.sqrt(1-ecc**2)*np.sin(eccentric), np.cos(eccentric)-ecc)
orbit = -357.31+K1*(np.cos(anomaly+omega)+ecc*np.cos(omega))
np.testing.assert_allclose(orbit, pred, atol=1e-10, rtol=0.)
print(f'K₁ = {K1:.3f} km/s')
print('Instrument   BJD UTC       RV ± error      Orbit      Δv  [km/s]')
for j, r in enumerate(rv):
    print(f"{r['instrument']:9} {bjd[j]:12.4f}  {obs[j]:7.2f} ± {err[j]:.2f}   {pred[j]:8.3f}  {diff[j]:+.3f}")
print(f'RMS = {np.sqrt(np.mean(diff**2)):.4f} km/s')

fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.4), layout='constrained')
t = np.linspace(bjd.min()-80, bjd.max()+80, 320)
a.plot(t-2459000, [stellar.gaia_velocity(u) for u in t], color=blue, label='Gaia')
a.errorbar(bjd-2459000, obs, yerr=err, fmt='o', color=gold, capsize=3, label='Spectra')
a.set(xlabel='BJD − 2459000', ylabel='Radial velocity (km/s)', title='Gaia BH3')
a.legend(frameon=False)
b.axhline(0, color=ink, lw=1)
# Compare observed minus predicted velocity. Error bars here cover the spectra alone.
b.errorbar(range(4), diff, yerr=err, color=gold, fmt='o', capsize=4)
b.set_xticks(range(4), [r['instrument']+'\n'+str(int(t-2459000)) for r,t in zip(rv,bjd)])
b.set(ylabel='Δv (km/s)', title='Data − orbit', xlim=(-.5, 3.5))
plt.show()

# %% [markdown]
# The velocity rises by about 20 km/s across these observations. The residuals reach 0.52 km/s. The error bars here describe the spectra alone. The systemic velocity already has a quoted uncertainty of 0.44 km/s, and a common shift affects all four points. I would need the orbital covariance and instrument offsets for a goodness-of-fit test. In particular, a small SOPHIE error bar does not make the orbit equally precise.
#
# ## 4. Remove the walls and count photons
#
# Now I use a different physical system. For spontaneous **primary photons** in vacuum I take the [Hawking temperature](https://doi.org/10.1007/BF02345020) and compute the number spectrum including the [spin-one barrier](../../further/photon_barrier.py).
#
# $$
# T_H=\frac{\hbar c^3}{8\pi G M k_B},\qquad
# w=\frac{2\pi GM\nu}{c^3},\qquad
# \frac{d^2N}{dt\,d\nu}=2W(w)\,\bar n_B(w),\qquad
# \bar n_B=\frac1{\exp(8\pi w)-1}.
# $$
#
# $W=\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell$ is a classical sum over transmission probabilities for one polarization. The factor 2 counts both. I maximize the spectrum per unit **linear frequency** on the saved grid, then convert $w_*$ to $\nu_*=w_*c^3/(2\pi GM)$. The peak frequency falls as $M^{-1}$ while the shell energy fell as $M^{-2}$.

# %%
# Computation 07 · Switch to free photons and locate the maximum of the number spectrum.
w = photon_barrier.grid()
W = photon_barrier.weight(w)
# Include both polarizations and the angular transmission sum before locating the peak.
spectrum = 2*W/np.expm1(8*np.pi*w)
peak_index = np.argmax(spectrum)
wp = w[peak_index]
print(f'w* = {wp:.3f}, W* = {W[peak_index]:.6f}')
cases = {name: stellar.case(mass) for name, mass in masses.items()}
print('              T_H (K)         ν* (Hz)       λ* (km)')
for name, row in cases.items():
    # The maximum in dimensionless units is common to all masses. Convert it back to Hz.
    expected = wp*c**3/(2*np.pi*GM_SUN*row['mass_solar'])
    np.testing.assert_allclose(row['peak_Hz'], expected)
    print(f"{name:12}  {row['temperature_K']:11.5g} {row['peak_Hz']:13.6g} {row['wavelength_km']:12.6g}")

# %% [markdown]
# ## 5. What can six qubits estimate here?
#
# I supply the ratio $q=\exp(-8\pi w_*)$ to isolate the preparation error at the peak. The [earlier frequency scan](observatory.ipynb) used a fitted thermal ratio and interpolation. Here I use one frequency directly. I represent $n=0,\ldots,7$ by three binary digits, each entangled with a partner.
#
# $$
# |\Psi\rangle=\sum_{n=0}^{7}\sqrt{\frac{q^n}{\sum_{k=0}^7 q^k}}\,|n\rangle_A|n\rangle_B,\qquad
# |\phi_j\rangle=\frac{|00\rangle+q^{2^j/2}|11\rangle}{\sqrt{1+q^{2^j}}}.
# $$
#
# For each pair the preparation Hamiltonian is $I-|\phi_j\rangle\langle\phi_j|$. A rotation $R_y(\theta_j)$ followed by a CX produces a trial pair. I train all three angles with three shifts in three bases ($X,Y,Z$), then use a fresh $Z$ readout. As a control I prepare the known angles $\theta_j=2\arctan(q^{2^j/2})$ directly.
#
# For each method I compute $\hat n=\sum_{n=0}^7 n c_n/S$. The final measurements have equal size. The variational route uses another $9S$ shots for training. At fixed $w_*$ every source shares the same occupation. The black hole mass enters when I assign the physical frequency.

# %%
# Computation 08 · Compare six-qubit preparation with a direct circuit at the same frequency.
q = np.exp(-8*np.pi*wp)
levels = np.arange(8)
n_bose = 1/np.expm1(8*np.pi*wp)
# Truncate the occupations at 7 and renormalize them to define the finite control.
n_ideal = levels @ (q**levels) / np.sum(q**levels)
# Run the shifted-pair fits with fresh Aer samples and an independent final readout.
batch = peak_vqe.run_batch(shots)
assert len(batch) == 24 and batch[0]['w'] == wp
for prefix, method in [('c', 'vqe'), ('d', 'direct')]:
    # Read each eight-outcome histogram, checking its total before estimating its mean.
    raw = np.array([[r[f'{prefix}{j}'] for j in levels] for r in batch])
    assert np.all(raw.sum(axis=1) == shots)
    np.testing.assert_allclose(raw @ levels / shots, [r[method] for r in batch])
    print(method, '· n = 0 … 7', raw[0])
print(f'Bose = {n_bose:.9f},  VQE (S → ∞) = {n_ideal:.9f}')
for key in ('vqe', 'direct'):
    # Multiply the sample mean by the common photon transmission and polarization factors.
    value = np.mean([r[key] for r in batch])
    print(f"{key:7}  ⟨n⟩ = {value:.7f}   d²N/(dt dν) = {2*W[peak_index]*value:.7f} s⁻¹ Hz⁻¹")

# %% [markdown]
# ### Why do the points spread out so much?
#
# In the direct preparation $p_0=(1-q)/(1-q^8)$. Even an ideal readout has probability $p_0^S$ of missing all the excited levels. I use [24 repeats at each shot count](../../further/peak_vqe.csv) to see how much the result changes. The dots show individual final measurements. The diamonds show their mean. The crosses give the mean exact occupation at the fitted angles before the final sampling step.

# %%
# Computation 09 · Compare measured scatter across shot settings using the archived 24-trial batches.
saved = np.genfromtxt(root/'further/peak_vqe.csv', names=True, delimiter=',')
budgets = np.unique(saved['shots']).astype(int)
# Compute the single-shot vacuum probability for direct preparation.
p0 = (1-q)/(1-q**8)
fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.7), layout='constrained', sharey=True)
for ax, (method, title, colour) in zip(axes, [
        ('vqe', 'VQE', blue), ('direct', 'Direct preparation', gold)]):
    ax.axhline(n_bose, color=ink, ls='--', lw=1.2, label='Bose')
    for i, S in enumerate(budgets):
        sub = saved[saved['shots'] == S]
        assert len(sub) == 24
        # Plot each trial, its batch mean, and the fitted expectation before readout for VQE.
        vals = sub[method]
        ax.scatter(i+np.linspace(-.19,.19,len(vals)), vals, color=colour, s=12, alpha=.5)
        ax.scatter(i, vals.mean(), marker='D', s=32, color=colour, edgecolor='white', linewidth=.6)
        if method == 'vqe':
            ax.scatter(i+.23, sub['fitted'].mean(), marker='x', color=ink, s=27)
    ax.set_xticks(range(len(budgets)), budgets)
    ax.set(title=title, xlabel='Shots per setting')
    ax.legend(frameon=False)
axes[0].set_ylabel('Occupation ⟨n⟩')
plt.show()
print('   S       VQE       Direct   P(0, …, 0)    Direct zeros')
# Compare the predicted all-vacuum probability p₀^S with the observed count of empty batches.
for S in budgets:
    sub = saved[saved['shots'] == S]
    print(f"{S:5}   {sub['vqe'].mean():.7f}   {sub['direct'].mean():.7f}    {p0**S:.3g}        {sum(sub['direct']==0)}/24")

# %% [markdown]
# At 256 shots direct preparation gave zero in 10 of 24 trials. The VQE mean was high even **before** its final readout. The extra spread in the fitted angles matters when the true occupation is small. A low preparation cost alone cannot guarantee an accurate very small occupation. At 4,096 shots both methods are closer to the Bose value, and the additional training has no demonstrated advantage here.
#
# ## 6. Could those photons reach a receiver?
#
# The [measured microwave background](https://arxiv.org/abs/0911.1955) has $T_{\rm CMB}=2.72548\pm0.00057$ K. In an ideal isotropic blackbody bath, a colder hole absorbs more photon energy than it emits. The vacuum spectrum counts the outgoing spontaneous component alone.
#
# The path also matters. In a cold unmagnetized plasma a transverse wave obeys
#
# $$
# (2\pi\nu)^2=c^2 k^2 + (2\pi\nu_p)^2,\qquad
# \nu_p=\frac{1}{2\pi}\sqrt{\frac{n_e e^2}{m_e\epsilon_0}}
# \simeq 8980\,{\rm Hz}\sqrt{n_e/({\rm cm}^{-3})}.
# $$
#
# Below $\nu_p$, $k$ becomes imaginary. [Voyager 1](https://doi.org/10.1126/science.1241681) found local plasma oscillations near 2.6 kHz in 2013, corresponding to roughly $0.08\,{\rm cm}^{-3}$. I use this density to illustrate the [propagation condition](https://www.cv.nrao.edu/~sransom/web/A4.html). The actual density varies along each line of sight. I also compute the threshold $n_{\rm crit}$ at which $\nu_p=\nu_*$.

# %%
# Computation 10 · Check whether a vacuum peak would propagate in an illustrative cold plasma.
example = cases['10 M☉']
print('ν_p =', round(example['plasma_Hz'], 1), 'Hz')
print('                 T_CMB/T_H     n_crit (cm⁻³)')
for name, row in cases.items():
    print(f"{name:12}  {row['cmb_ratio']:12.4g}   {row['critical_cm3']:13.4g}")
# Compare the reference peak with the plasma frequency at the assumed density.
assert example['peak_Hz'] < example['plasma_Hz']

fig, ax = plt.subplots(figsize=(8.5, 3.6), layout='constrained')
m = np.geomspace(10, 1e7, 300)
# Scale the reference frequency by 10/M to draw the continuous vacuum curve.
ax.loglog(m, example['peak_Hz']*10/m, color=blue)
ax.axhline(example['plasma_Hz'], color=gold, ls='--')
ax.text(130, example['plasma_Hz']*1.35, 'Local plasma example · 0.08 cm⁻³', color=gold)
for (name, row), shift in zip(cases.items(), [(3,6), (9,3), (0,-29), (6,6)]):
    v = row['mass_solar'], row['peak_Hz']
    ax.scatter(*v, color=blue)
    ax.annotate(name, xy=v, xytext=shift, textcoords='offset points', fontsize=9)
ax.set(xlabel='M / M☉', ylabel='Frequency (Hz)', ylim=(4e-4,1.3e4))
ax.grid(alpha=.15)
plt.show()

# %% [markdown]
# At $10\,M_\odot$ I get 737 Hz and a wavelength near 407 km. At higher masses the peak is lower still. All these cases are below the 250 kHz starting frequency of [RAE-2](https://ntrs.nasa.gov/citations/19770024123). The radio fit has no data at these frequencies, so I leave the photon contrast undefined.
#
# ## 7. Two gravitational tests
#
# ### How much dark matter could have this mass?
#
# For compact objects of one mass, $f=\rho_{\rm compact}/\rho_{\rm DM}$. I read the [OGLE 95% upper limits](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) and interpolate $\log f$ against $\log M$ inside the table. The [strict interpretation](https://arxiv.org/abs/2403.02386) attributes the microlensing events to stars. The other two cases allow halo lenses with different Galactic disk models. These are three assumptions about a population. None gives a probability that an individual object is primordial.

# %%
# Computation 11 · Read the three microlensing limits for a monochromatic lens population.
print('f₉₅ (%)       Strict    Cautun    Han & Gould')
for name, row in cases.items():
    limits = row['ogle']
    # Report unsupported masses explicitly and leave the tabulated range unchanged.
    values = '   '.join(f'{100*f:8.4f}' for f in limits) if limits is not None else 'outside table'
    print(f'{name:12} {values}')
# Sgr A* exceeds the upper mass in this tabulation, so no limit is inferred.
assert cases['Sgr A*']['ogle'] is None

# %% [markdown]
# ### Can I check the geometry independently?
#
# For Sgr A* I can use a separate observable. A null ray in Schwarzschild spacetime has a critical impact parameter $b_{\rm crit}=3\sqrt3\,r_g$ at the unstable photon orbit $R=3r_g$. For a distant observer at $D$ the expected angular shadow diameter is
#
# $$
# d_{\rm Sch}=2b_{\rm crit}/D=6\sqrt3\,\theta_g,\qquad \theta_g=GM/(Dc^2).
# $$
#
# [Table 1 of the first Sgr A* EHT paper](https://doi.org/10.3847/2041-8213/ac6674) gives $\theta_g=5.125\pm0.009\pm0.020$ microarcseconds from stellar orbits. Using this ratio preserves the information about the correlated mass and distance. I compare with the **calibrated shadow** diameter $48.7\pm7.0$ microarcseconds. The measured bright emission ring has a different diameter, $51.8\pm2.3$ microarcseconds.

# %%
# Computation 12 · Compare the predicted angular shadow diameter with the calibrated EHT shadow estimate.
sh = stellar.shadow()
model, data, error = (sh[k] for k in ('predicted_uas', 'observed_uas', 'error_uas'))
# Use the orbital angular scale directly to retain covariance between distance and mass.
np.testing.assert_allclose(model, 6*np.sqrt(3)*5.125)
print(f"Schwarzschild = {model:.3f} ± {sh['orbit_stat_uas']:.3f} (stat) ± {sh['orbit_sys_uas']:.3f} (sys) μas")
print(f"EHT = {data:.1f} ± {error:.1f} μas")
print(f"Δ = {data-model:+.2f} μas")

fig, ax = plt.subplots(figsize=(8, 2.2), layout='constrained')
# The horizontal uncertainty belongs to the shadow estimate. The curve shows the central
# prediction.
ax.errorbar(data, 0, xerr=error, color=gold, fmt='o', capsize=6, lw=2)
ax.axvline(model, color=blue, lw=2)
ax.text(model-.3, .45, f'Schwarzschild  {model:.2f}', ha='right', color=blue)
ax.text(data, -.38, f'EHT  {data:.1f} ± {error:.1f}', ha='center', color=gold)
ax.set(yticks=[], ylim=(-.55,.9), xlim=(38,59), xlabel='Angular shadow diameter (μas)')
ax.spines['left'].set_visible(False)
plt.show()

# %% [markdown]
# ## What did I learn?
#
# The orbit-based Schwarzschild prediction lies within the quoted shadow interval. That comparison tests a feature of the space-time geometry. The EHT cannot measure the energy of a particle in my hypothetical cavity.
#
# At ten solar masses the two quantum calculations answer different questions. Four qubits resolve a change in the energy of a confined particle. Six qubits estimate a small occupation given a thermal ratio. The Hawking temperature and the photon transmission probabilities enter from outside the circuit. Even perfect occupation measurements would leave the foreground, propagation and detector questions open.
#
# [Shell derivation and raw counts](../lab/walkthrough.ipynb) · [Thermal circuit code](../further/peak_vqe.py) · [Measurements and sources](../../further/stellar.md) · [Radio and gamma-ray cases](observatory.ipynb)
#
# Original code and text are available under [AGPL-3.0-only](../../LICENSE). The measurement data retain their source attribution.

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# The 24-trial comparison samples both training and readout. To isolate the last step I froze the fitted angles at $w=0.12,0.228,0.60$. For $q=e^{-8\pi w}$ and eight occupations, the probability of measuring only vacuum in $S$ shots is $[(1-q)/(1-q^8)]^S$. At the peak I observed 19 vacuum-only batches out of 32 with 256 shots. Follow the same state to different distances and compare the angular scales of Gaia BH3 and M87*.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](../lab/modes.ipynb)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# The shadow checks a length scale. The following comparison asks how far the measured radio and millimetre frequencies lie from the photon number peak at the same mass.
#
# The $10\,M_\odot$ example is a reference mass. For a nearby mass scale I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at $9\,M_\odot$. The last column is a **frequency ratio** $\nu_{\rm obs}/\nu_*$.

# %%
# Computation 13 · Check the observed frequencies against model peaks for three real systems.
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

# %% [markdown]
# ## 16b · How would I budget the next run?
#
# For the [thermal circuit](https://tihulu.github.io/400-Project-METU/lab/#thermal-fit) I can update three independent pairs in parallel. At the [photon peak](https://tihulu.github.io/400-Project-METU/lab/#readout-cost), using $S=4096$ per setting gives $9S+S=40960$ total VQE shots. With the distribution known I can prepare the control directly and spend just $S$. The [planner](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) holds the angles fixed. Its predictions concern occupation measurements. For the source flux I still need $F_\nu=L_\nu/(4\pi d^2)$ and an instrument response to predict counts.
#
# [Run the five comparisons and export a plan](../lab/budget.ipynb)
