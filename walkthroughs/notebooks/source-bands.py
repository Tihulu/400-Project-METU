# %% [markdown]
# # Can a millimetre telescope see the Hawking peak?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](source-bands.ipynb) · [Python source](source-bands.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](source-bands.py) · Run the cells in order. The numbered comments match the Python file.
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# [Türkçe](../../notebooks/source-bands.tr.ipynb) · [Interactive observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) · [Observations](../../further/observatory/sources.csv) · [Python](../../further/source_bands.py)
#
# At nearly the same observing frequency around 220 GHz, how do Cygnus X-1 and Sgr A* compare? I first calculate the frequency at which each black hole would emit the most Hawking photons per unit frequency in vacuum. I then ask what the telescopes measured. Throughout, $10\,M_\odot$ is a **model reference**. For observations close to that mass I use V404 Cyg at $9\,M_\odot$.
#
# Run from the repository root or the `notebooks` directory. The numerical work uses local files, Python, Matplotlib and the Jupyter display system. No new circuit fits or online requests are needed.

# %% [markdown]
# ## 1 · What goes down as the mass goes up?
#
# The rest energy $Mc^2$ increases with mass. For a neutral, nonrotating black hole the Hawking temperature $T_H=\hbar c^3/(8\pi G M k_B)$ falls. The [spin-one transmission sum](../../further/photon_barrier.csv) $W(w)$ gives the escaping photon number spectrum, including both polarizations, following [Page (1976)](https://doi.org/10.1103/PhysRevD.13.198).
#
# $$
# w=\frac{2\pi GM\nu}{c^3},\qquad \frac{d^2N}{dt\,d\nu}=\frac{2W(w)}{\exp(8\pi w)-1},\qquad
# \nu_*=\frac{w_*c^3}{2\pi GM}.
# $$
#
# I recover the grid maximum $w_*=0.228$ from the tabulated transmission coefficients. It fixes a peak in **counts per linear frequency interval**. A maximum in $\nu F_\nu$ would answer a different question. The model omits spin, accretion and propagation. For the nearby systems in this comparison I neglect cosmological redshift.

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

# Computation 01 · Establish the model frequency scale and check that all recorded bands use the same units.
from pathlib import Path
import sys
band_root = next(p for p in (Path.cwd(), *Path.cwd().parents)
                 if (p / "further/source_bands.py").is_file())
if str(band_root) not in sys.path:
    sys.path.insert(0, str(band_root))
from further.source_bands import records, peak_hz as photon_peak_hz
band_rows = records()
by_id = {r["id"]: r for r in band_rows}
from math import expm1, pi, isclose, log, sqrt
from further.source_bands import peak_w, SYSTEMS
from IPython.display import display, Markdown
import matplotlib.pyplot as plt

# Unique row identifiers keep repeated observations of a source distinguishable.
assert len(by_id) == len(band_rows)
assert isclose(peak_w(), 0.228)
# At fixed dimensionless peak, doubling the mass should halve the frequency.
assert isclose(photon_peak_hz(20), photon_peak_hz(10) / 2)
assert all(isclose(r["ratio"], r["nu_hz"] / r["peak_hz"]) for r in band_rows)
# Use eV for the photon energy and eV/K for Boltzmann’s constant.
h_eVs = 6.62607015e-34 / 1.602176634e-19
k_eVK = 1.380649e-23 / 1.602176634e-19
# The dimensionless exponent hν*/kT is independent of mass in this model.
x_star = 8*pi*peak_w()
systems = {"demo": ("Reference", 10., None), **SYSTEMS}
print("                    M/M☉        T (K)         ν* (Hz)       hν* (eV)")
for name, mass, _ in systems.values():
    hz = photon_peak_hz(mass)
    e_peak = h_eVs * hz
    print(f"{name:13} {mass:11g}   {e_peak/(x_star*k_eVK):11.4g}   {hz:13.6g}   {e_peak:12.4g}")

# %% [markdown]
# ## 2 · Where are the observations on the same axis?
#
# I compare **frequencies** before considering the flux units. A dot marks the tabulated frequency, a horizontal segment shows a published interval, and an open triangle denotes an upper limit. For integrated X-ray fluxes the geometric centre locates the interval. I assign no width to points without reported band edges. Closely spaced points can overlap.
#
# The model reference is labelled $10M_\odot$. I mark the local cold, unmagnetized plasma cutoff $\nu_p\simeq8\,979\sqrt{n_e/\mathrm{cm}^{-3}}$ Hz for an illustrative $n_e=0.08$ cm⁻³ from [Voyager 1](https://doi.org/10.1126/science.1241681). Each sightline needs its own density and magnetic field model.

# %%
# Computation 02 · Put vacuum peaks, sampled bands and an illustrative plasma cutoff on a common axis.
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
warm, cool, violet, ink = "#b44c1f", "#006e75", "#67449c", "#172e41"
# For this cold unmagnetized plasma example, the input density is 0.08 electrons per cm³.
plasma = 8_979 * sqrt(0.08)
fig, ax = plt.subplots(figsize=(11.2, 4.3), layout="constrained")
ax.set_xscale("log")
ax.set_xlim(1e-7, 1e21)
ax.xaxis.set_major_locator(FixedLocator([10.**p for p in range(-6, 21, 3)]))
ax.set_ylim(len(systems)-.45, -.75)
ax.set_yticks(range(len(systems)), labels=[v[0] if v[2] else "10 M☉" for v in systems.values()])
ax.tick_params(length=0, pad=8, colors=ink)
ax.grid(axis="x", color="#dde6ec")
ax.spines[:].set_visible(False)
ax.axvline(plasma, color=violet, lw=1.2, ls="--")
# Separate the systems by row, retaining their individual mass-dependent peak frequencies.
for i, (src, (name, mass, _)) in enumerate(systems.items()):
    ax.axhline(i, color="#e7edf1", zorder=0)
    ax.plot(photon_peak_hz(mass), i, "D", color=warm, ms=7)
    for r in (r for r in band_rows if r["source"] == src):
        # Draw an interval only for records with actual band edges. The markers give reported
        # frequencies.
        if r["low_hz"]:
            ax.plot([r["low_hz"], r["high_hz"]], [i,i], color=cool, lw=3)
        ax.plot(r["nu_hz"], i, "v" if r["limit"] else "o", ms=7 if r["limit"] else 5,
                mec=cool, mfc="white" if r["limit"] else cool)
handles = [Line2D([],[],marker="D",ls="",color=warm),
           Line2D([],[],marker="o",ls="",color=cool),
           Line2D([],[],marker="v",ls="",color=cool,mfc="white"),
           Line2D([],[],ls="--",color=violet)]
ax.legend(handles, ["Vacuum peak", "Observation", "Upper limit", "Plasma example · 2.54 kHz"],
          ncol=4, loc="lower left", bbox_to_anchor=(0, 1), frameon=False, labelcolor=ink)
ax.set_xlabel("Frequency (Hz)", color=ink, labelpad=8)
plt.show()

# %% [markdown]
# At $10\,M_\odot$ the peak is 737 Hz. At the mass of Sgr A* it falls to 1.715 mHz. Both are below the illustrative cutoff of 2.54 kHz. In the [cold-plasma approximation](../../further/stellar.md), a transverse wave below this cutoff is evanescent.
#
# ### How large is the frequency gap?
#
# I take the lowest reported frequency or lower band edge for each source. The Bose occupation $\bar n$ at this frequency is tiny. I keep its logarithm to avoid turning underflow into a spurious physical zero.
#
# $$
# x=\frac{h\nu}{k_BT_H}=8\pi w_*\,\frac{\nu}{\nu_*},\qquad
# \log_{10}\bar n = \frac{-x-\ln(1-e^{-x})}{\ln 10}.
# $$
#
# This is a mode occupation, before applying transmission or a collecting area. It is dimensionless.

# %%
# Computation 03 · Evaluate the strongest possible occupation in the lowest available frequency band.
def edge(row):
    # Take the lower edge when available. A monochromatic record has only its central
    # frequency.
    return row["low_hz"] or row["nu_hz"]

print("               ν (Hz)       ν / ν*      hν / kT    log₁₀ ⟨n⟩")
for src in SYSTEMS:
    r = min((r for r in band_rows if r["source"] == src), key=edge)
    gap = edge(r) / r["peak_hz"]
    # The frequency ratio rescales the exponent from the peak to the sampled band.
    x = x_star * gap
    # Work with log occupation to avoid overflow in exp(x) for extremely cold sources.
    log_n = (-x - log(-expm1(-x))) / log(10)
    assert isclose(log_n, r["log10_occupation_low"])
    print(f"{r['name']:12} {edge(r):10.4g} {gap:12.4g} {x:12.4g} {log_n:12.4g}")

# %% [markdown]
# ## 3 · What did the two millimetre measurements find?
#
# [JCMT/SCUBA](https://arxiv.org/pdf/astro-ph/9910184#page=2) measured Cygnus X-1 at 221 GHz in the 1998 campaign. For Sgr A* the [EHT collaboration, Table 2](https://doi.org/10.3847/2041-8213/ac6675) gives a mean ALMA/SMA flux density over 213–229 GHz in April 2017. I use 220 GHz to reproduce the tabulated $\nu F_\nu$ with the rounded $F_\nu$. This is a representative frequency for that mean.
#
# I use the original flux densities to compare apparent brightness, with $1\,\mathrm{Jy}=10^{-26}\,\mathrm{W\,m^{-2}\,Hz^{-1}}$. My stellar-mass example [V404 Cyg](https://doi.org/10.1111/j.1365-2966.2009.15419.x) has a 4.86 GHz measurement, which I keep separate from the millimetre ratio.

# %%
# Computation 04 · Compare three measured flux densities and distinguish them from energy per log frequency.
v404, cyg, sgr = [by_id[k] for k in ("v404_486", "cyg_221", "sgr_220")]
for r in (v404, cyg, sgr):
    # Exclude upper limits and integrated fluxes from the density ratio.
    assert r["kind"] == "density" and not r["limit"] and r["value_unit"] == "Jy"
    assert r["minus"] == r["plus"]
    print(f"{r['name']:11}  {r['band']:12}  {r['value']*1000:g} ± {r['plus']*1000:g} mJy")
# The ratio concerns the observed millimetre fluxes. Mass and distance do not cancel as model
# inputs.
ratio = sgr["value"] / cyg["value"]
print(f"Fν(Sgr A*) / Fν(Cygnus X-1) ≈ {ratio:.3g}")
print(f"νFν(Sgr A*) = {sgr['nu_hz'] * sgr['value'] * 1e-26:.3g} W m⁻²")
print(f"ν / ν*   Cygnus X-1 = {cyg['ratio']:.3g}    Sgr A* = {sgr['ratio']:.3g}")

# %% [markdown]
# The Sgr A* mean is about **180 times** the Cygnus X-1 flux density. These observations differ in epoch, distance, angular resolution and bandpass. I keep the quoted uncertainties and use the nominal ratio for context. It gives no direct scaling of luminosity with black hole mass. At Sgr A* even 220 GHz is about $1.28\times10^{14}$ times the model peak frequency.
#
# ## 4 · Sgr A* across the spectrum
#
# I put the Sgr A* campaign on a common $\nu F_\nu$ scale. The down arrow shows a near-infrared upper limit. X-ray points separate quiescence from the 11 April flare. The campaign spanned multiple nights, so I leave the points unconnected. Integrating a band gives $\int F_\nu\,d\nu$ in W m⁻², whereas $\nu F_\nu$ gives energy flux per unit $\ln\nu$. The table below preserves that distinction.

# %%
# Computation 05 · Build a multi-band spectral energy distribution for Sgr A*.
fig, ax = plt.subplots(figsize=(10.5, 4.2), layout="constrained")
ax.set(xscale="log", yscale="log", xlim=(1e10, 2.5e19), ylim=(2e-17, 2e-14))
ax.spines[["top", "right"]].set_visible(False)
ax.grid(which="major", color="#e5edf1")
ax.set_axisbelow(True)
series = {"E2": (cool, "o", "Radio and mm"),
          "EQ": (ink, "s", "Quiescent X-rays"),
          "EF": (warm, "D", "X-ray flare")}
seen = set()
for r in band_rows:
    # A band-integrated flux is insufficient to reconstruct a monochromatic spectral density.
    if r["source"] != "sgr" or r["kind"] == "band":
        continue
    nu = r["nu_hz"]
    # For densities convert Jy to SI and multiply by ν. Other retained records already give
    # νFν.
    scale = nu*1e-26 if r["value_unit"] == "Jy" else 1.
    y = scale*r["value"]
    # The downward arrow encodes a bound. Its drawn length is only a plotting convention.
    if r["limit"]:
        ax.errorbar(nu, y, yerr=.45*y, uplims=True, capsize=4, color=violet)
        ax.text(nu, 1.3*y, "K band · upper limit", ha="center", color=violet)
        continue
    color, marker, label = series[r["ref"]]
    # Preserve asymmetric errors and keep quiet observations separate from flare data.
    ax.errorbar(nu, y, yerr=[[scale*r["minus"]], [scale*r["plus"]]],
                color=color, fmt=marker, capsize=3, ms=5, label=label if label not in seen else None)
    seen.add(label)
ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5,1.0))
ax.set_xlabel("Observed frequency (Hz)")
ax.set_ylabel("νFν  (W m⁻²)")
plt.show()

# %% [markdown]
# ## 5 · Trace the measurements to their sources
#
# The **source name** links to the mass determination. The **instrument** links to the observing paper or notice. Each row keeps the reported band, epoch and units. I show upper limits with $<$. For Gaia BH3 the radio limit is per synthesized beam. The M87* value refers to compact emission. The Cygnus X-1 X-ray values use the unabsorbed continuum model with the Fe line excluded. Blank uncertainties mean that no error is included in this extract. The confidence levels and treatments of absorption can differ between rows.

# %%
# Computation 06 · Link every displayed value to its source, epoch and reporting convention.
def result(r):
    number = f"{r['value']:.4g}"
    # Format bounds, symmetric errors and asymmetric errors differently so their meanings stay
    # visible.
    if r["limit"]:
        number = "&lt; " + number + (f" ({r['limit']})" if r["limit"] != "UL" else "")
    elif r["minus"] is not None:
        if r["minus"] == r["plus"]:
            number += f" ± {r['minus']:.3g}"
        else:
            number += f" −{r['minus']:.3g} / +{r['plus']:.3g}"
    return number + " " + r["value_unit"]

series_name = {"EQ": "quiet", "EF": "flare"}
band_label = "Band integral"
header = "Source | Instrument | Epoch | Band | Quantity | Measurement"
table = [header, "---|---|---|---|---|---"]
for r in band_rows:
    # Include the reported units together with the observable in each table row.
    quantity = {"density":"Fν", "upper":"Fν", "sed":"νFν", "band":band_label}[r["kind"]]
    if r["ref"] in series_name:
        quantity += " · " + series_name[r["ref"]]
    # Escape the star in Sgr A* before embedding the name in a Markdown link.
    name = r["name"].replace("*", "&#42;")
    table.append(f"[{name}]({r['mass_url']}) | [{r['instrument']}]({r['url']}) | "
                 f"{r['epoch']} | {r['band']} | {quantity} | {result(r)}")
# Print the table as plain Markdown when the script runs outside Jupyter.
from IPython import get_ipython
if get_ipython() is None:
    print("\n".join(table))
else:
    display(Markdown("\n".join(table)))

# %% [markdown]
# ## What can I conclude?
#
# The lowest frequency in the V404 Cyg data is already more than a million times its model peak. Increasing the mass moves the Hawking peak still lower. The measured radio, millimetre, infrared, optical, ultraviolet and X-ray values constrain the emitting systems and their environments. These data do not establish a detection or a measured background at the Hawking peak. I would need signal and background measurements in a shared band, together with the propagation path and instrument response, to attempt that comparison.
#
# [Photon spectrum and sky backgrounds](observatory.ipynb) · [Shell and photon circuits](stellar.ipynb) · [Distance and plasma](../lab/modes.ipynb)
