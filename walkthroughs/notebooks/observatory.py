# %% [markdown]
# # Where would a Hawking photon land?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](observatory.ipynb) · [Python source](observatory.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](observatory.py) · Run the cells in order. The numbered comments match the Python file.
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# A black hole of $3.73\times10^{28}$ kg has a photon number spectrum that peaks between two channels of a real radio survey. Does that put it within reach? I start with a single source, then change the question for gamma rays. How much light would a whole population contribute to the sky?
#
# The test particle in my [original calculation](hamiltonian.ipynb) and the emitted photons here are separate systems. The input to this notebook is a semiclassical emission law. The VQE estimates one factor in it.
#
# Run the cells in order from a checkout with the [Python 3.12 environment](../requirements.txt). The observations, photon transmission table and simulated counts are in the repository. No online account is required.
#
# [Interactive observatory](https://tihulu.github.io/400-Project-METU/observatory/) · [Python reference](../../further/observatory.py) · [Data](../../further/observatory) · [AGPL-3.0-only](../../LICENSE) for original code and text. Observational data retain their source attribution.
#
# For black holes of 10 solar masses and above, see section 7 below. [Stellar masses and the two VQE calculations](stellar.ipynb) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/lab/#observations)

# %% [markdown]
# ## 1. Start with one black hole
#
# For an isolated, uncharged, nonrotating black hole of mass $M$, I measure emitted energy $E$ at infinity in the source frame. The dimensionless variable $w$ sets the bosonic occupation $n_B$.
#
# $$
#  k_B T_H=\frac{\hbar c^3}{8\pi GM},\qquad
#  w=\frac{GME}{\hbar c^3},\qquad n_B(w)=\frac{1}{\exp(8\pi w)-1}.
# $$
#
# Only some photons escape the curvature barrier. I sum the spin-one transmission probabilities $\Gamma_\ell$ from the [scattering calculation](../../further/photon_barrier.py), counting two polarizations.
#
# $$
#  W(w)=\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w),\qquad
#  Q(E)=\frac{d^2N}{dt\,dE}=\frac{W(w)}{\pi\hbar} n_B(w).
# $$
#
# I find the maximum of $Q$ per **linear** energy interval. A power spectrum or a histogram per logarithmic interval would peak elsewhere. For each tabulated $w$, $\nu=wc^3/(2\pi GM)$.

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

# Computation 01 · Locate the maximum of the transmitted photon number spectrum.
from pathlib import Path
import sys
import numpy as np
from scipy.constants import h, c, G, parsec
import matplotlib.pyplot as plt

root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p / 'further' / 'observatory.py').is_file())
sys.path.insert(0, str(root))
from further import observatory as obs, sky

mass = obs.RADIO_MASS
# Read the precomputed sum over photon partial waves on the dimensionless frequency grid.
table = np.genfromtxt(root/'further/photon_barrier.csv', names=True, delimiter=',')
w = table['w']
# Combine transmission and occupation before taking the maximum. The energy spectrum peaks
# elsewhere.
peak = w[np.argmax(table['weight'] / np.expm1(8*np.pi*w))]
# Convert angular frequency to cycles per second using the mass in kilograms.
nu = peak*c**3/(2*np.pi*G*mass)
print(f'M = {mass/sky.SOLAR_KG:.6f} solar masses, T = {sky.temperature(mass):.4g} K')
print(f'w = {peak:.3f}, frequency = {nu/1e3:.3f} kHz, wavelength = {c/nu:.1f} m')

# %% [markdown]
# ## 2. Compare equal units at the receiver
#
# The [RAE-2 survey](https://ntrs.nasa.gov/api/citations/19770024123/downloads/19770024123.pdf#page=27) sampled 360 and 425 kHz. At the peak, between channels, I use the [Novaco–Brown sky fit in the Wind/WAVES calibration, Eq. 4.1](https://maser.obspm.fr/doi/10.25935/4ztj-0s14/content/WAVES_RAD1_L3_DF_DATA_PRODUCTION.pdf#page=17). With $x=\nu/(1\,\mathrm{MHz})$,
#
# $$
#  I_\nu=1.38\times10^{-19}x^{-0.76}\exp(-3.28x^{-0.64})
#  \quad\mathrm{W\,m^{-2}\,Hz^{-1}\,sr^{-1}} .
# $$
#
# Suppose the source lies at the centre of a uniform beam with solid angle $\Omega$. I neglect propagation losses. To convert $Q$ to a spectral flux density I multiply by $dE/d\nu=h$ in MeV s, then by the photon energy $h\nu$ in joules. This leaves both terms in $\mathrm{W\,m^{-2}\,Hz^{-1}}$.
#
# $$
#  F_\nu=\frac{(h\nu)_{\rm J}\,h_{\rm MeV\,s}\,Q(h\nu)}{4\pi D^2},
#  \qquad F_{\nu,\mathrm{sky}}=\Omega I_\nu,\qquad
#  \mathcal{R}=\frac{F_\nu}{\Omega I_\nu}.
# $$
#
# The 1 pc distance and 1 sr beam are illustrative. I double the distance to check the inverse square law.

# %%
# Computation 02 · Convert the single-source prediction to flux density at the receiver.
distance_pc, beam_sr = 1., 1.
point, background = obs.radio(mass, nu, distance_pc, beam_sr)
# The emission table is per MeV. Multiply by dE/dν in MeV s, then by
# one photon energy in joules and divide by the receiving sphere area.
source_rate = sky.photon_rate(mass, obs.H_MEV_S * nu)
receiver = source_rate * obs.H_MEV_S * (h*nu) / (4*np.pi*(distance_pc*parsec)**2)
np.testing.assert_allclose(receiver, point.full, rtol=1e-12, atol=0.)
# Repeat at twice the distance. Only the point-source contribution follows an inverse-square
# law.
doubled, _ = obs.radio(mass, nu, 2*distance_pc, beam_sr)
np.testing.assert_allclose(doubled.full/point.full, .25, rtol=1e-12)
print(f'Source   {point.full:.4e} W m⁻² Hz⁻¹')
print(f'Sky fit  {background:.4e} W m⁻² Hz⁻¹ in the assumed beam')
print(f'Ratio    {point.full/background:.4e}')

# %% [markdown]
# The fluxes differ by about 43 orders of magnitude. I plot them on separate vertical scales so both shapes are visible. The eight filled markers are approximate readings from Figure 1 of the RAE-2 paper toward the Galactic centre. The bars use the authors’ Table 1 total fractional errors, $\sigma_i=I_i\epsilon_i$. They omit digitisation uncertainty and share a calibration. The empirical sky fit is a general reference and need not follow this particular direction exactly.

# %%
# Computation 03 · Plot measured sky brightness and the hypothetical source on separate flux axes.
radio = np.genfromtxt(obs.DATA/'radio.csv', names=True, delimiter=',')
khz = np.linspace(250, 1030, 180)
# Tabulate the theoretical curves on a smooth grid independent of the survey frequencies.
scan = [obs.radio(mass, v*1e3, distance_pc, beam_sr) for v in khz]
signal = np.array([r.full for r, _ in scan])
sky_fit = np.array([bg for _, bg in scan])
# Multiply by beam solid angle to convert brightness per steradian to a beam flux density.
sky_points = radio['brightness_W_m2_Hz_sr']*beam_sr
teal, amber, plum = '#12646a', '#b84914', '#67589e'
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.35), layout='constrained')
# Carry the tabulated relative uncertainty through the same unit conversion.
a.errorbar(radio['frequency_khz'], sky_points, sky_points*radio['relative_error'],
           fmt='o', color=teal, ms=4, capsize=3, label='RAE-2 · Galactic centre')
a.plot(khz, sky_fit, color='#354555', label='Empirical sky fit')
a.set(title='Sky in the assumed beam', yscale='log')
a.legend(frameon=False, fontsize=9)
b.plot(khz, signal, color=amber, lw=2)
# Mark the photon-number maximum so it can be distinguished from the flux-density maximum.
b.axvline(nu/1e3, color=amber, lw=1, ls='--')
b.set(title='Single black hole at 1 pc', ylim=(0, 1.15*signal.max()))
for ax in (a, b):
    ax.set(xlabel='Frequency (kHz)', ylabel='Flux density (W m⁻² Hz⁻¹)')
    ax.grid(alpha=.22)
    ax.spines[['top', 'right']].set_visible(False)
plt.show()

# %% [markdown]
# The peak on the right is slightly displaced from the dashed line. The line marks the maximum in **photon number**, while flux density weights each photon by its energy. Frequency overlap alone says little about detectability. A real search would also need the antenna pattern, plasma absorption, calibration and noise.
#
# ## 3. Ask a different question in the MeV sky
#
# I put a fraction $f=10^{-7}$ of the dark matter in black holes with $M=2\times10^{12}$ kg. For the transparent extragalactic contribution I use [the population integral](https://arxiv.org/pdf/1906.10113#page=2) with constant masses and $z_{\max}=5$. The factors of $1+z$ in the arrival time and energy interval cancel for photon counts.
#
# $$
#  I(E)=\frac{10^{-4}c f \rho_{\rm DM}}{4\pi M}
#  \int_0^{z_{\max}}\frac{Q((1+z)E)}{H(z)}\,dz,\qquad
#  H(z)=H_0\sqrt{0.315(1+z)^3+0.685}.
# $$
#
# The $10^{-4}$ converts square metres to square centimetres. I take $H_0=67.4$ km s$^{-1}$ Mpc$^{-1}$ and $\rho_{\rm DM}=0.265\,(3H_0^2/8\pi G)$. [Kappadath’s COMPTEL fit](https://scholars.unh.edu/dissertation/2045/) has normalization $(1.05\pm0.20)\times10^{-4}$ photons cm$^{-2}$ s$^{-1}$ sr$^{-1}$ MeV$^{-1}$ at 5 MeV. The comparison below checks the integral using two different integration coordinates.

# %%
# Computation 04 · Integrate a cosmological population over the emitted energy range.
pbh, f, zmax = 2e12, 1e-7, 5.
# The trial population has fixed mass, a fixed dark matter fraction and a redshift cutoff.
five = obs.cosmic(pbh, 5., f, zmax)              # integrate over emitted w
check = sky.intensity(pbh, 5., f, zmax, 256)    # integrate directly over z
# Agreement of two quadrature variables is a numerical consistency check on this population
# model.
np.testing.assert_allclose(five.full, check, rtol=1e-5, atol=0)
print(f'I(5 MeV) = {five.full:.5g} photons cm⁻² s⁻¹ sr⁻¹ MeV⁻¹')
print(f'Model / COMPTEL fit = {five.full/1.05e-4:.4%}')

# %% [markdown]
# For the actual [COMPTEL points](../../further/observatory/comptel.csv) from the [Isatis compilation](https://doi.org/10.1140/epjc/s10052-022-10199-y), I evaluate $I(E_i)$ at each central energy. The horizontal bars indicate the published energy offsets. Overlapping ranges preclude simply summing these points. The separate 5 MeV normalization comes from a fit and adds no independent measurement.
#
# [EGRET Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) reports an integral. In its lowest band I need $B=\int_{30\,\rm MeV}^{50\,\rm MeV} I(E)\,dE$. I combine the stated statistical and systematic errors as $\sqrt{\sigma_{\rm stat}^2+(B_{\rm obs}\epsilon_{\rm sys})^2}$ for display.

# %%
# Computation 05 · Compare a differential intensity at COMPTEL energies with a separate EGRET band integral.
cmp = np.genfromtxt(obs.DATA/'comptel.csv', names=True, delimiter=',')
energy = cmp['E_MeV']
# Evaluate the model at each supplied point, using no fitted correction to the observations.
theory = np.array([obs.cosmic(pbh, x, f, zmax).full for x in energy])
fig, a = plt.subplots(figsize=(7.1, 3.6), layout='constrained')
# Preserve lower and upper error sizes and the horizontal extent of each energy interval.
a.errorbar(energy, cmp['intensity'], xerr=[cmp['E_minus_MeV'], cmp['E_plus_MeV']],
           yerr=[cmp['err_minus'], cmp['err_plus']], fmt='o', color=teal, capsize=3,
           label='COMPTEL · diffuse sky')
a.plot(energy, theory, 'D-', color=amber, ms=4, label='Primary photons · extragalactic')
a.set(xscale='log', yscale='log', xlabel='Observed energy (MeV)',
      ylabel='Photons cm⁻² s⁻¹ sr⁻¹ MeV⁻¹')
a.set_xticks([1, 2, 5, 10, 20, 30], labels=['1', '2', '5', '10', '20', '30'])
a.legend(frameon=False, fontsize=9)
a.grid(alpha=.22)
a.spines[['top', 'right']].set_visible(False)
plt.show()

# Select the nearest tabulated point to distinguish it from the empirical fit at 5 MeV.
i = np.argmin(abs(energy-5))
print(f'COMPTEL {energy[i]:.5g} MeV · model / point = {theory[i]/cmp["intensity"][i]:.4%}')
e = sky.observations()[0]
# Combine statistical and fractional systematic uncertainties in quadrature for this
# comparison.
sigma = np.hypot(e['stat'], e['sys_frac']*e['observed'])
egret = obs.Prediction(*sky.band(pbh, e['lo'], e['hi'], f, zmax))
print(f'EGRET 30–50 MeV · {e["observed"]:.3g} ± {sigma:.2g} photons cm⁻² s⁻¹ sr⁻¹')
print(f'Model {egret.full:.5g} · model / band = {egret.full/e["observed"]:.3%}')

# %% [markdown]
# The 5.067 MeV point and the fitted value at 5 MeV give different ratios. Both are useful provided the denominator is clear. The slope of my extragalactic contribution also differs from that of the diffuse sky. Increasing $f$ rescales the curve without changing its shape.
#
# ## 4. Look toward the Galactic centre with INTEGRAL/SPI
#
# The [SPI continuum extraction](https://arxiv.org/pdf/2202.04574#page=9) covers 2.43 sr around the Galactic centre. Here I use a hypothetical population at $10^{14}$ kg and an illustrative mean dark matter column $\Sigma=0.3$ kg m$^{-2}$. The usual inverse square dilution cancels against the increasing volume per unit solid angle. The resulting average differential intensity in the first SPI interval is
#
# $$
#  \overline I_{\rm Gal}=
#  \frac{10^{-4} f\Sigma}{4\pi M(E_2-E_1)}
#  \int_{E_1}^{E_2} Q(E)\,dE .
# $$
#
# I use the extracted photon intensities in the lower part of Table 2. The table in the repository already converts keV$^{-1}$ to MeV$^{-1}$. These intensities depend on a fitted inverse Compton template. A halo signal would have a different morphology. This comparison checks the scale without fitting an instrument response.

# %%
# Computation 06 · Compute an SPI bin average through an illustrative Galactic mass column.
spi = np.genfromtxt(obs.DATA/'spi.csv', names=True, delimiter=',')
field = spi[0]
# Use the SPI energy edges and the assumed surface density in kg m⁻².
gal = obs.galactic(1e14, field['lo_MeV'], field['hi_MeV'], f, column_kg_m2=.3)
reference = field['extracted_ph_cm2_s_sr_MeV']
# Keep the quoted measurement and background uncertainties separate.
stat, sys_bg = field['stat_ph_cm2_s_sr_MeV'], field['background_sys_ph_cm2_s_sr_MeV']
print(f'SPI 0.514–0.850 MeV   {reference:.3g} ± {stat:.2g} (stat) ± {sys_bg:.2g} (background)')
print(f'Model {gal.full:.4g} photons cm⁻² s⁻¹ sr⁻¹ MeV⁻¹ · model / reference = {gal.full/reference:.3g}')

# %% [markdown]
# ## 5. What did the quantum circuit estimate?
#
# The [six-qubit calculation](measurements.ipynb) uses three pairs of qubits. VQE prepares a trial state with eight possible occupation numbers. In each of 24 Aer runs, I use the held-out counts $C_{jn}$ from 4,096 shots to estimate the mean occupation.
#
# $$
#  \widehat n_j=\frac{1}{4096}\sum_{n=0}^7 n\,C_{jn},\qquad
#  \overline n_{\rm Aer}=\frac{1}{24}\sum_{j=1}^{24}\widehat n_j .
# $$
#
# I reuse the saved simulator counts. The trial state targets a thermal ratio obtained from the [field calculation](horizon-qft.ipynb). The photon barrier and the propagation to Earth are classical. I replace only the occupation factor in $Q$.
#
# The tabulated modes cover $0.02\leq w\leq0.60$. I restrict all three integrals to those emitted modes for the circuit comparison. For the sky ratios above I used the full analytic range up to $E/(k_BT_H)=100$. An empty overlap gives no circuit result. Between grid points I interpolate the ideal VQE occupation logarithmically and the Aer mean linearly, retaining zeros.

# %%
# Computation 07 · Reconstruct occupations from the saved Aer histograms before propagating them to a flux.
counts = np.genfromtxt(root/'further/field_counts.csv', names=True, delimiter=',')
# Restrict the sample to the intended shot budget and ideal readout.
counts = counts[(counts['shots'] == 4096) & (counts['error'] == 0)]
n = np.arange(8)
grid, log_vqe, saved_means = sky._occupations()
for mode, saved in zip(grid, saved_means):
    trials = counts[counts['w'] == mode]
    # Each row contains one run and each column counts an exterior occupation from 0 to 7.
    C = np.column_stack([trials[f'c{i}'] for i in n])
    assert C.shape == (24, 8) and np.all(C.sum(axis=1) == 4096)
    # Compute the arithmetic mean across runs only after checking every shot total.
    np.testing.assert_allclose((C @ n / 4096).mean(), saved, atol=1e-14)
print(f'Validated {len(counts)} simulated readouts across {len(grid)} modes.')
print(f'{"Case":13} {"Coverage":>10} {"Shared Bose":>14} {"Ideal VQE":>14} {"Aer mean":>14} {"Aer/Bose":>11}')
# Compare simulated predictions on the same supported modes as the restricted Bose value.
for name, r in [('Radio', point), ('COMPTEL fit', five), ('SPI', gal), ('EGRET', egret)]:
    print(f'{name:13} {r.shared/r.full:10.4%} {r.shared:14.5g} {r.vqe:14.5g} {r.aer:14.5g} {r.aer/r.shared:11.4f}')

# %% [markdown]
# Each row keeps the units of its own experiment. Read across a row. Coverage is the share of the analytic signal coming from the simulated window. For EGRET, coverage is close to one, yet the sampled result is about **4.73 times** the restricted analytic prediction. Rare photons make the high-frequency tail sensitive to both state preparation errors and finite counting statistics. The sampled excess belongs to the simulation.
#
# ## 6. What can we learn without counting photons?
#
# I return to the mass from the radio example. OGLE monitors how compact objects magnify background stars. [Mróz et al. (2024), Figure 1](https://arxiv.org/pdf/2403.02386#page=3) give 95% upper limits on the fraction of dark matter in compact objects of a single mass. The strict curve attributes the observed events to stellar populations. The other curves allow compact dark lenses under two Galactic models.
#
# For $x=\log_{10}(M/M_\odot)$, between adjacent [tabulated values](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt),
#
# $$
#  t=\frac{x-x_i}{x_{i+1}-x_i},\qquad
#  f_{95}(M)=f_{95,i}^{1-t}f_{95,i+1}^{t}.
# $$
#
# I do not extrapolate to the much smaller masses used for the gamma rays. An upper limit above 100% places no additional physical restriction.

# %%
# Computation 08 · Use microlensing as an independent population constraint at the chosen mass.
limits = obs.ogle(mass)
data = np.genfromtxt(obs.DATA/'ogle.csv', names=True, delimiter=',')
# Recover solar masses from the base-ten logarithms in the input table.
x = 10.**data['log10_mass_solar']
fig, a = plt.subplots(figsize=(7.1, 3.6), layout='constrained')
a.axvline(mass/sky.SOLAR_KG, color='#8793a1', lw=1.2, ls='--')
# Each curve corresponds to a separate choice of Galactic model or event selection.
for key, label, colour in zip(limits, ['Strict', 'Cautun · relaxed', 'Han & Gould · relaxed'], [teal, amber, plum]):
    # Interpolate both mass and fraction in log space within the table.
    at_mass = 10**np.interp(np.log10(mass/sky.SOLAR_KG), data["log10_mass_solar"],
                           np.log10(data[key]))
    np.testing.assert_allclose(at_mass, limits[key], rtol=1e-12, atol=0)
    a.plot(x, 100*data[key], color=colour, label=label, lw=1.7)
    a.scatter(mass/sky.SOLAR_KG, 100*limits[key], color=colour, zorder=3, s=22)
    print(f'{label:23} {limits[key]:.4%}')
a.set(xscale='log', yscale='log', xlim=(x[0],x[-1]), ylim=(.2,100),
      xlabel='Compact object mass (solar masses)', ylabel='95% upper limit on f (%)')
a.legend(frameon=False, loc='upper center', fontsize=9)
a.grid(alpha=.22)
a.spines[['top', 'right']].set_visible(False)
plt.show()

# %% [markdown]
# **What survived the comparison?** At the radio mass, the Hawking peak falls between two measured channels, yet a source at 1 pc contributes a negligible fraction of even the illustrative beam background. Lensing independently limits the abundance of compact objects at that mass. It says nothing about whether they emit Hawking photons.
#
# For the lighter populations, the calculated primary gamma rays account for different fractions of the observed sky at different energies. Drawing an abundance limit from those fractions would require mass evolution, secondary emission, foregrounds, selection effects, the instrument response and a likelihood. I have compared predictions with published spectra. None of these comparisons identifies a Hawking photon.

# %% [markdown]
# ## 7. A measured orbit and a predicted spectrum
#
# Does a heavier black hole help? I start at $10\,M_\odot$ and then use the mass inferred from the orbit of the visible star in [Gaia BH3, Eq. 5](https://arxiv.org/abs/2404.10486), $32.70\pm0.82\,M_\odot$. I keep the Schwarzschild approximation. Gaia measured the motion of the star. The temperature and the photon peak below are predictions.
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
# Computation 09 · Compare vacuum photon peaks and survey windows for stellar masses.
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
# **How far could the peak move?** I map the endpoints of the reported mass uncertainty into frequency. For comparison, [VLTI/GRAVITY](https://www.aanda.org/articles/aa/pdf/2025/03/aa53535-24.pdf) placed a K-band continuum upper limit of $1.9\times10^{-16}\ \mathrm{W\,m^{-2}\,\mu m^{-1}}$ at the position of Gaia BH3’s dark component. I take $2.2\,\mu\mathrm m$ as a representative wavelength to see where this lies on the thermal spectrum.
#
# $$
# \nu_{\rm min}=\nu_{\rm pk}(M+\sigma_M),\qquad
# \nu_{\rm max}=\nu_{\rm pk}(M-\sigma_M),\qquad
# x_K=\frac{hc}{\lambda_K k_BT_H}.
# $$

# %%
# Computation 10 · Propagate the Gaia BH3 mass interval through the inverse-mass peak relation.
m_bh, dm = 32.70, .82
# The largest allowed mass gives the lowest characteristic frequency.
nu_lo, nu_hi = peak_hz(m_bh+dm), peak_hz(m_bh-dm)
# Convert the 2.2 μm K-band photon to MeV for comparison with the thermal energy.
e_k = obs.H_MEV_S*sky.C/2.2e-6
x_k = e_k/(sky.K_MEV_K*sky.temperature(m_bh*sky.SOLAR_KG))
print(f"Gaia BH3    {nu_lo:.1f} – {nu_hi:.1f} Hz    x_K = {x_k:.3e}")
assert nu_lo < peak_hz(m_bh) < nu_hi and x_k > sky.WIEN

fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.4), layout="constrained")
# Maintain positive sample masses over several decades for the logarithmic axes.
ms = np.geomspace(10, 1e4, 150)
a.plot(ms, peak_hz(ms), color=teal, lw=2)
a.axhline(250e3, color=plum, ls="--", label="RAE-2 · 250 kHz")
a.set(yscale="log", ylabel="Photon number peak (Hz)", ylim=(.5, 6e5))
a.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, .88))
b.plot(ms, [100*obs.ogle(m*sky.SOLAR_KG)["strict"] for m in ms], color=teal, lw=2)
b.set(yscale="log", ylabel="OGLE · strict upper limit (%)", ylim=(.8,100))
# Place the same mass on two different diagnostics with separate vertical units.
for ax, y in ((a, peak_hz(m_bh)), (b, 100*obs.ogle(m_bh*sky.SOLAR_KG)["strict"])):
    ax.set(xscale="log", xlim=(10,1e4), xlabel=r"$M/M_\odot$")
    ax.scatter(m_bh, y, color=amber, zorder=3)
    ax.annotate("Gaia BH3 mass", (m_bh, y), xytext=(7,12 if ax is a else -18), textcoords="offset points", color=amber)
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(alpha=.2)
plt.show()

# %% [markdown]
# **What changes with mass?** At Gaia BH3 the predicted peak stays between 220 and 231 Hz when I vary only the orbital mass. The K-band observation probes possible accretion light far into the exponentially suppressed tail of the Hawking spectrum. I would need a flux density at that wavelength to form a ratio. The code has no support there.
#
# The OGLE curve answers a separate population question at the same mass. Its strict 95% upper limit rises from 1.17% at ten solar masses to 1.85% at $32.7\,M_\odot$. Using that mass as a reference makes no assumption that Gaia BH3 is primordial. I stop at $10^4\,M_\odot$, the final tabulated mass.
#
# [Stellar masses and the two VQE calculations](stellar.ipynb) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/lab/#observations)

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# For $M\ge10M_\odot$ the number peak $\nu_*=0.228c^3/(2\pi GM)$ is at or below 737 Hz, well below 250 kHz. At $n_e=0.08$ cm⁻³ the local plasma cutoff is about 2.54 kHz. Without extrapolating the radio data I can still check [Gaia BH3’s orbit](https://arxiv.org/html/2404.10486v1#S2.T2) and the [EHT gravitational radius](https://arxiv.org/abs/1906.11243). The same fits supplied the masses, so I treat both comparisons as checks of scale.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](../lab/modes.ipynb)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# The RAE-2 points sample the sky. The next rows come from observations of individual sources. Their flux densities in Jy cannot replace the background brightness in the radio beam calculation.
#
# The $10\,M_\odot$ example is a reference mass. For a nearby mass scale I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at $9\,M_\odot$. The last column is a **frequency ratio** $\nu_{\rm obs}/\nu_*$.

# %%
# Computation 11 · Check the observed frequencies against model peaks for three real systems.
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
