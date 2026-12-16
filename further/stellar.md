# What can we observe at ten solar masses and above?

[Interactive lab](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Executed notebook](../notebooks/stellar.ipynb) · [Türkçe defter](../notebooks/stellar.tr.ipynb) · [Python](stellar.py) · [Observatory](https://tihulu.github.io/400-Project-METU/observatory/)

At ten solar masses I get a peak near **737 Hz**. The first question is whether a photon at that frequency could reach the receiver. I then use stellar velocities and a black hole shadow to check what the same mass scale tells us through gravity. The four-qubit experiment concerns a particle confined between hypothetical walls. The six-qubit experiment concerns the occupation of a photon mode. Neither telescope measures a particle energy level in that box.

## 1. Follow the number peak

For a nonrotating, uncharged hole I use both photon polarizations and the [spin-one transmission sum](photon_barrier.py) $W$ following the emission formalism of [Page (1976)](https://doi.org/10.1103/PhysRevD.13.198). With $w=2\pi GM\nu/c^3$,

$$
T_H=\frac{\hbar c^3}{8\pi GM k_B},\qquad
\frac{d^2N}{dt\,d\nu}=\frac{2W(w)}{\exp(8\pi w)-1},\qquad
\nu_{\rm peak}=\frac{0.228\,c^3}{2\pi GM}.
$$

The value 0.228 maximizes **photon number per linear frequency interval** on [this grid](photon_barrier.csv). Weighting by energy or using logarithmic bins moves the maximum. The examples below use the central mass of each source as input to the same Schwarzschild calculation. Spin, accretion and the surrounding plasma would matter for real sources.

| Mass input | Temperature | Vacuum peak | Strict OGLE limit |
| --- | ---: | ---: | ---: |
| 10 solar masses | 6.170 nK | 736.7 Hz | 1.172% |
| [Cygnus X-1](https://arxiv.org/abs/2102.09091), 21.2 ± 2.2 | 2.911 nK | 347.5 Hz | 1.550% |
| [Gaia BH3](https://arxiv.org/abs/2404.10486), 32.70 ± 0.82 | 1.887 nK | 225.3 Hz | 1.848% |
| [Sgr A*, VLTI](https://doi.org/10.3847/2041-8213/ac6674), (4.297 ± 0.013) million | 14.36 fK | 1.715 mHz | Outside table |

[OGLE](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) constrains the fraction of dark matter in compact lenses of a single mass. The strict 95% upper limit assumes stellar origins for all events. The [other two interpretations](observatory/README.md#ogle-microlensing) give 1.631% and 1.442% at ten solar masses. I interpolate in log mass and log fraction only over the published range. These population limits say nothing about the origin of any particular black hole.

**Propagation.** [Voyager 1](https://doi.org/10.1126/science.1241681) measured local electron plasma oscillations near 2.6 kHz, corresponding to roughly 0.08 electrons per cm³. In a [cold unmagnetized plasma](https://www.cv.nrao.edu/~sransom/web/A4.html) the transverse wave obeys

$$
\nu_p=\frac{1}{2\pi}\sqrt{\frac{n_e e^2}{m_e\epsilon_0}},\qquad
c^2k^2=(2\pi)^2(\nu^2-\nu_p^2).
$$

The formula uses SI density. The calculator converts cm⁻³ to m⁻³. At the example density $\nu_p=2.54$ kHz. A 737 Hz wave is evanescent there. Lower the density below **0.00673 cm⁻³** to allow that mode to propagate locally in this approximation. An entire sightline needs its own density and magnetic field model. The [microwave background](https://arxiv.org/abs/0911.1955) at 2.72548 K is also much hotter than the hole. In such a photon bath absorption outweighs emission. The vacuum spectrum counts the outgoing component alone.

### Where do the measured radio and X-ray bands fall?

[Compare Sgr A*](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands) · [Türkçe](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands) · [Notebook](../notebooks/source-bands.ipynb) · [Türkçe defter](../notebooks/source-bands.tr.ipynb) · [All 29 rows](observatory/sources.csv) · [References and units](observatory/README.md#source-bands)

The 10 M☉ calculation sets a reference. I chose [V404 Cyg](https://arxiv.org/abs/1004.5358), with a measured mass of $9.0^{+0.2}_{-0.6}$ M☉, to see where radio observations of a real binary fall near that mass. For each of the five systems I keep the measured frequencies fixed and calculate the peak at its own central mass.

| System | Vacuum number peak | Selected observation | Frequency / peak |
|---|---:|---|---:|
| V404 Cyg | 818.6 Hz | WSRT, 1.40 GHz, 0.18 ± 0.08 mJy | $1.71\times10^6$ |
| Cygnus X-1 | 347.5 Hz | JCMT, 146 GHz, 8.9 ± 2.1 mJy | $4.20\times10^8$ |
| Gaia BH3 | 225.3 Hz | VLA, 12–18 GHz, <2.3 µJy/beam at 3.5σ | $6.66\times10^7$ at 15 GHz |
| Sgr A* | 1.715 mHz | ALMA/SMA, 213–229 GHz, 2.4 ± 0.2 Jy | $1.28\times10^{14}$ at 220 GHz |
| [M87*](https://arxiv.org/abs/1906.11243) | 1.133 µHz | EHT and VLBI, compact emission at 230 GHz, $0.66^{+0.16}_{-0.10}$ Jy | $2.03\times10^{17}$ |

At 1.40 GHz in V404 Cyg the dimensionless energy $h\nu/(k_BT_H)$ already reaches $9.80\times10^6$. The thermal occupation is exponentially suppressed there. The lowest energy in its 0.3–7 keV Chandra band raises that value to $5.08\times10^{14}$. Neither measurement can test the peak directly. The observed radio, optical and X-ray signals can include jets, accretion flows and companion stars. I keep X-ray band fluxes separate from spectral points and distinguish quiescent Sgr A* from its 11 April 2017 flare.

## 2. Compare with measurements of gravity

**Gaia BH3.** I used the combined orbit in [Table 2](https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=5) to predict the luminous star's radial velocity. The four [ground spectra](observatory/gaia.csv) from [Table C.1](https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=14) were excluded from that fit. With $P=4253.1$ days, $e=0.7291$, $a_1=16.17$ AU, $i=110.580^\circ$ and $\omega=77.34^\circ$, the semi-amplitude is 56.58 km/s.

$$
K=\frac{2\pi a_1\sin i}{P\sqrt{1-e^2}},\quad
E-e\sin E=\frac{2\pi(t-T_p)}{P},\quad
v_r=\gamma+K[\cos(\nu_{\rm true}+\omega)+e\cos\omega].
$$

Here $E$ is eccentric anomaly, $T_p=2458177.39$ JD TCB and $\gamma=-357.31$ km/s. The four epochs are already barycentric. Using BJD UTC directly changes the predictions by less than 0.00003 km/s at these dates compared with [converting the timescale](https://www.iau.org/static/resolutions/IAU2006_Resol3.pdf#page=2).

| BJD UTC | Instrument | Observed km/s | Predicted km/s | Observed − predicted |
| ---: | --- | ---: | ---: | ---: |
| 2459158.5333 | UVES | −383.20 ± 0.30 | −383.64 | +0.44 |
| 2460143.4948 | HERMES | −364.05 ± 0.20 | −363.65 | −0.40 |
| 2460192.4359 | SOPHIE | −363.15 ± 0.02 | −362.74 | −0.41 |
| 2460193.4833 | HERMES | −363.24 ± 0.20 | −362.72 | −0.52 |

The RMS residual is **0.44 km/s** using rounded orbital elements. The bars cover only the spectral measurements. All predictions share orbital uncertainty, including ±0.44 km/s on $\gamma$. The published deprojected mass function $M^3/(M+M_\star)^2=31.23\pm0.81$ solar masses and $M_\star=0.76\pm0.05$ solar masses give the mass used above.

**Sgr A*.** [EHT 2022, Paper I, Table 1](https://iopscience.iop.org/article/10.3847/2041-8213/ac6674/meta) gives the stellar-orbit angular scale $GM/(Dc^2)=5.125\pm0.009\pm0.020$ microarcseconds. Using it directly respects the correlation between mass and distance. Multiplying by $6\sqrt{3}$ gives a Schwarzschild shadow diameter of **53.26 ± 0.09 statistical ± 0.21 systematic** microarcseconds. EHT inferred **48.7 ± 7.0** after calibrating the observed bright ring (51.8 ± 2.3). The predicted diameter falls within the quoted shadow interval. The image traces emission from hot plasma.

## 3. Separate the two quantum experiments

**Four qubits.** [Scale the shell](../lab/scale.py) at fixed inner radius $2.2r_g$ and proper width $4r_g$, with $r_g=GM/c^2$. The [original run](../lab/README.md) used $M=5$, $m=1$. Its dimensionless coefficient is $25E_{\rm run}$, so the physical kinetic energy is $25E_{\rm run}\hbar^2/(m r_g^2)$. With an electron-mass spinless particle at ten solar masses, the grid minimum is $1.136055\times10^{-28}$ eV and the median of 32 Aer fits at 4,096 shots per setting is $1.136015\times10^{-28}$ eV. Changing the source mass rescales these energies as $M^{-2}$ without changing the state probabilities. The stellar mass sets the length scale. The walls are a model assumption.

**Six qubits.** [The peak run](peak_vqe.py) supplies $q=\exp(-8\pi\times0.228)$ directly. This separates preparation error from interpolation and from the [earlier fitted thermal ratio](field_shots.py). Three entangled pairs encode levels 0 through 7 with target probabilities proportional to $q^n$. The ideal mean agrees with the untruncated Bose value **0.00325679** to the digits shown. Each mass moves this same mode to a different frequency. I ran 24 independent trials per budget with ideal gates in Qiskit Aer.

| Shots per circuit | Mean at fitted angles | Mean VQE readout | Mean direct readout |
| ---: | ---: | ---: | ---: |
| 256 | 0.008884 | 0.008464 | 0.003743 |
| 1,024 | 0.004010 | 0.003581 | 0.002604 |
| 4,096 | 0.003547 | 0.003520 | 0.003672 |
| 16,384 | 0.003394 | 0.003446 | 0.003194 |

At 256 shots the fitted states already overpopulate the mode before readout. The direct control uses the analytic angles and skips training. Each VQE trial spends nine circuits on training and one on independent readout. The control spends one. These data compare equal readout budgets, with different total costs. In [the 96 saved trials](peak_vqe.csv), columns c0–c7 and d0–d7 give the VQE and direct histograms. The sample mean is the count-weighted sum of level indices divided by shots.

## Reproduce

From the repository root with Python 3.12 and the [notebook requirements](../notebooks/requirements.txt) installed, run

```bash
python further/stellar.py
python further/source_bands.py --csv results/source-bands.csv
python further/test_stellar.py
python lab/scale.py 10 --x 2.2 --shots 4096
python further/peak_vqe.py --out results/peak_vqe.csv
python further/test_peak_vqe.py
python -m jupyterlab notebooks/stellar.ipynb
```

The peak run uses seed 400. The tests audit the committed counts and replay the 256-shot batch. The shell conversion reads the [saved summary](../lab/measured-summary.csv). For the original four-qubit simulation use the [separate lab environment](../lab/requirements.txt). Neither calculation submits a hardware job.
