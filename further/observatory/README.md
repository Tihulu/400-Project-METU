# Can we see a Hawking photon against the sky?

[Interactive observatory](https://tihulu.github.io/400-Project-METU/observatory/) · [Türkçe](https://tihulu.github.io/400-Project-METU/observatory/tr.html) · [Executed notebook](../../notebooks/observatory.ipynb) · [Çalıştırılmış defter](../../notebooks/observatory.tr.ipynb)

**[What changes at 10 solar masses?](../stellar.md)** · [Run both experiments](../../notebooks/stellar.ipynb) · [Türkçe defter](../../notebooks/stellar.tr.ipynb). The four [Gaia BH3 observations](gaia.csv) are velocities of the luminous companion in km/s, with BJD UTC epochs and quoted errors from [Table C.1](https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=14). I use them to test the orbit independently of the photon spectrum.

At $3.733835021\times10^{28}$ kg the photon **number** spectrum peaks near 392.3 kHz. A radio receiver covers that frequency. Could it pick out one black hole? At a distance of 1 pc in a uniform beam of 1 sr I get a flux density of $1.24\times10^{-64}$ W m⁻² Hz⁻¹ against an estimated $7.18\times10^{-22}$ W m⁻² Hz⁻¹ from the sky. Double the distance and the first number falls by a factor of four. Narrow the beam and only the second number changes, as long as the point source stays inside it.

## Reproduce the numbers

From the repository root, use the [notebook environment](../../notebooks/README.md) and run

```bash
python further/observatory.py
python -m jupyterlab notebooks/observatory.ipynb
```

The [Python calculation](../observatory.py) and [browser implementation](../../web/observatory/physics.js) use the same [photon transmission weights](../photon_barrier.csv) and [saved Aer counts](../field_counts.csv). The following reference cases use 4,096 shots per setting. The gamma-ray examples take a single-mass population with dark matter fraction $10^{-7}$. I integrate out to $z=5$ for extragalactic photons and assume a mean dark matter column of 0.30 kg m⁻² for the Galactic example. The example links pin these masses and reference points.

| Reference | Mass (kg) | Calculated | Sky | Calculated / sky |
| --- | ---: | ---: | ---: | ---: |
| [Radio sky fit at the peak](https://tihulu.github.io/400-Project-METU/observatory/?mass=3.733835021e28&point=fit) | 3.734e28 | 1.242e-64 | 7.181e-22 | 1.730e-43 |
| [SPI, 0.514–0.850 MeV](https://tihulu.github.io/400-Project-METU/observatory/?mass=1e14&point=0) | 1e14 | 2.534e-9 | 6.430e-3 | 3.941e-7 |
| [COMPTEL fit at 5 MeV](https://tihulu.github.io/400-Project-METU/observatory/?mass=2e12&instrument=comptel&point=fit) | 2e12 | 7.555e-8 | 1.050e-4 | 7.196e-4 |
| [EGRET, 30–50 MeV](https://tihulu.github.io/400-Project-METU/observatory/?mass=2e12&point=0) | 2e12 | 3.393e-7 | 1.680e-5 | 2.019e-2 |

Read across each row. Radio uses W m⁻² Hz⁻¹. SPI and COMPTEL use photons cm⁻² s⁻¹ sr⁻¹ MeV⁻¹. EGRET integrates over energy and uses photons cm⁻² s⁻¹ sr⁻¹. Only the ratio is dimensionless. It measures contrast. A detection significance would require a detector response and a likelihood for the signal, foregrounds, other sources and noise.

## Which part comes from the qubits?

For a Schwarzschild black hole define $w=GME/(\hbar c^3)$ at emission. The sum $W$ includes the angular degeneracies of the photon transmission probabilities. With two photon polarizations the emission rate is

$$
Q(E)=\frac{d^2N}{dt\,dE}=\frac{W(w)}{\pi\hbar}\,n(w),\qquad n_{\rm Bose}(w)=\frac{1}{e^{8\pi w}-1}.
$$

I replace only $n(w)$ with the occupation of a truncated thermal state. The [six-qubit VQE](../../notebooks/hawking-vqe.ipynb) uses the known thermal ratio in the preparation cost. It does not derive the Hawking temperature or solve the photon scattering problem. The [sampling experiment](../field_shots.py) reads out the prepared states in Qiskit Aer. The telescope data play no part in the optimization.

- **Full** uses the analytic Bose factor up to $E/kT=100$. The browser restricts gamma-ray populations to $10^{12}$–$10^{14}$ kg. A blank entry marks missing numerical support.
- **Shared, ideal VQE and Aer** all use $0.02\le w\le0.60$. I interpolate log occupation for the ideal states and occupation itself for the measured results so that zero counts survive. For each of 24 repeats I keep the same repeat index across all 30 frequencies. The plots show the mean, the individual results and their 10th–90th percentile interval. This spread describes simulator sampling only.
- **Check the tail.** For the first EGRET band above, the common-window Bose, ideal VQE and mean Aer values are 3.390e-7, 3.392e-7 and 1.605e-6. A factor of 4.73 between Aer and Bose is large even though the ideal result is close. Inspect the distribution at all three shot budgets before using a sampled prediction.

The automatic selector uses the emitted number peak before redshift. It reports overlaps and gaps. In a gap it opens the closest frequency interval on a logarithmic scale. A peak in a window says nothing by itself about sensitivity. Each population model assumes a fixed mass, primary photons and free propagation. The site does not fit a joint background or include mass evolution or secondary photons.

## Where the measurements come from

### RAE-2 and the radio sky

[radio.csv](radio.csv) contains eight approximate Galactic-centre brightnesses in W m⁻² Hz⁻¹ sr⁻¹ from the filled circles of [Novaco & Brown, NASA TM X-71363, Fig. 1](https://ntrs.nasa.gov/api/citations/19770024123/downloads/19770024123.pdf#page=27). I used the burst receiver frequencies and total fractional errors in [Table 1](https://ntrs.nasa.gov/api/citations/19770024123/downloads/19770024123.pdf#page=25). The displayed bars include the shared calibration error. They omit the extra uncertainty from reading the graph.

To check the digitisation, interpolate the logarithm of the brightness between adjacent decade ticks. In the 225% rendering, the ticks at $10^{-22},10^{-21},10^{-20}$ lay at vertical pixel coordinates 896, 487.6 and 80.6. I used centres 876, 688, 546, 462, 441, 314, 251 and 145 in CSV order. A four-pixel change shifts the brightness by about 2.3%. The 425 and 475 kHz symbols partly overlap.

The 392.3 kHz example falls between the 360 and 425 kHz channels. I evaluate the empirical sky fit given in [Wind/WAVES, Eq. 4.1](https://maser.obspm.fr/doi/10.25935/4ztj-0s14/content/WAVES_RAD1_L3_DF_DATA_PRODUCTION.pdf#page=17) separately, with $x=\nu/(1\,{\rm MHz})$.

$$
I_\nu=1.38\times10^{-19}x^{-0.76}\exp(-3.28x^{-0.64}),\quad
F_{\nu,\rm sky}=I_\nu\Omega,\quad
F_{\nu,\rm BH}=\frac{2h\nu W(w)n(w)}{4\pi D^2}.
$$

I restrict the fit to 250 kHz–9.18 MHz. The eight plotted points cover the lower part up to 1.03 MHz. The diffuse sky fit and directional data sample different regions. The point-source estimate neglects absorption, which can be important at these frequencies.

### INTEGRAL/SPI

[spi.csv](spi.csv) contains the four extracted intensity bins in the lower part of [Siegert et al. (2022), Table 2](https://arxiv.org/pdf/2202.04574#page=9) for a 2.43 sr region about the Galactic centre. I multiplied the printed values by $10^{-3}$ to convert from units of $10^{-6}$ per keV to per MeV. Vertical bars show statistical error. The background systematic has its own column. The choice of sky morphology introduces an additional uncertainty. I compare with $f\Sigma/(4\pi M)$ times the bin mean of $Q$, converting m⁻² to cm⁻². The column $\Sigma$ is an input. A quantitative fit would have to use the [instrument response and spectra](https://zenodo.org/records/7984451).

### COMPTEL

[comptel.csv](comptel.csv) holds eight high-latitude points from the [Isatis tabulation](https://github.com/cewasiuk/Spin-and-Charge-BH-Evolution/blob/0bd531eb948bd11549535a563b55f0d23671589b/scripts/Isatis/constraints/photons/flux_COMPTEL_1502.06116.txt), described in [Auffinger (2022)](https://doi.org/10.1140/epjc/s10052-022-10199-y) and traced to [Ruiz-Lapuente et al., Fig. 6](https://arxiv.org/pdf/1502.06116#page=22). I multiplied energies and their offsets by 1,000 and divided differential intensities and their errors by 1,000 to convert GeV to MeV. All error columns are positive offsets from the centre. The overlapping intervals cannot be added as independent bins.

The dashed [Kappadath fit](https://scholars.unh.edu/dissertation/2045/) is $1.05\times10^{-4}(E/5\,{\rm MeV})^{-2.4}$. Its normalization uncertainty at 5 MeV is $2\times10^{-5}$. The neighbouring tabulated point at 5.06707 MeV has intensity $7.04945\times10^{-5}$. Switching between them changes the denominator as well as the energy at which I evaluate the model.

### EGRET

[egret.csv](../egret.csv) gives ten integrated bands from [Strong, Moskalenko & Reimer (2004), Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4). I use the residual from fitting the Galactic foreground at $10^\circ<|b|<80^\circ$ and combine the reported statistical and instrumental terms in quadrature. I integrate the [cosmological intensity](../sky.py) used for COMPTEL over each observed band. Neither background isolates a black hole population.

### OGLE microlensing

[ogle.csv](ogle.csv) contains all 101 rows of the [OGLE limits table](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) associated with [Mróz et al. (2024), Fig. 1](https://arxiv.org/pdf/2403.02386#page=3). These 20 years of Large Magellanic Cloud observations constrain the fraction of dark matter in compact objects of one mass via gravitational lensing. The strict interpretation assigns all 13 events to ordinary stars. The two relaxed models allow halo lenses and use alternative disk models. The curves are alternative 95% upper limits.

I interpolate $\log_{10}f_{95}$ against $\log_{10}(M/M_\odot)$ only inside the table. At the radio mass the strict, Cautun and Han–Gould cases give **0.27768%, 0.72570% and 0.62302%**. A value at or above 100% leaves the physical fraction unconstrained. This test is independent of the photon model. It neither measures the mass of one source nor assumes a Hawking detection.

The original code and text follow the repository [license](../../LICENSE). Published measurements and third-party material remain attributed to their sources. No new license is asserted over them.
