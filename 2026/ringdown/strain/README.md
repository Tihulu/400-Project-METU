# Calibrated strain around two catalog times

A simple check asks how the mean square of the filtered strain around each catalog time compares with nearby control windows in the same detector. The inputs are short excerpts of the calibrated data released by the Gravitational Wave Open Science Center (GWOSC). The frequency search, the comparison with published parameter estimates and this broadband check answer different questions. The separate [GW250114 single-mode fit](../PROFILE.md) uses [fit_strain.py](../fit_strain.py) on the unfiltered samples and does not use this diagnostic’s display traces.

## Reproduce the strain check

From this directory, with NumPy and SciPy installed as specified in the parent directory, run the following command offline.

```bash
python check_strain.py
```

It verifies four sample hashes, recomputes the three CSV files in memory, compares them with the saved data, and checks the ratios independently by direct convolution. Add `--write` to replace the CSVs. The function `analyze()` returns the summary, controls and traces in that order. The function `load("GW250114", "H1")` returns the 65,536 unfiltered strain samples.

To reconstruct the NPZ files from the original HDF5 downloads, install the optional reader and run the retrieval script. This step transfers about 84 MB. Use `--source DIRECTORY` to read an existing local copy of the four HDF5 files instead.

```bash
python -m pip install h5py==3.16.0
python fetch_strain.py
python check_strain.py
```

The retrieval script contains the exact URLs and SHA-256 digests of the full products. It checks the detector, start time, cadence and data-quality flags before extracting a segment. The offline checksums cover the little-endian float64 bytes of the samples, independent of compression and metadata.

## Inputs and times

Both detectors use the same GPS grid for each event. H1 denotes LIGO Hanford and L1 denotes LIGO Livingston. Each NPZ contains the unmodified values of `strain/Strain` in the slice below, saved under the key `strain` at 4096 samples per second. Index ranges are zero-based and exclude the upper bound. No redshift correction, arrival-time alignment, sign inversion or resampling has been applied.

| Event | GWOSC HDF5 start (GPS s) | Catalog time (GPS s) | HDF5 sample slice | Duration of original |
|---|---:|---:|---|---:|
| [GW250114_082203 v1](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/) | 1420877824 | 1420878141.2 | `1266483:1332019` | 4096 s |
| [GW150914 v3](https://gwosc.org/eventapi/html/GWTC-1-confident/GW150914/v3/) | 1126259447 | 1126259462.4 | `30310:95846` | 32 s |

The time of local sample $j$ is $t_{\rm start}+(i_{\rm first}+j)/4096$. Sample 32768 is nearest the rounded catalog time and defines zero in `trace.csv`. Its offset from the displayed catalog time is −48.83 µs for GW250114 and −97.66 µs for GW150914. These catalog times have only one decimal place and do not locate the individual detector peaks precisely.

Every one-second interval intersecting these slices passed the DATA and CBC category 1–3 checks and carried the NO_CBC_HW_INJ and NO_BURST_HW_INJ flags. These tests make no claim about continuous-wave injections, spectral lines or instrumental transients. The [O4 release notes](https://gwosc.org/o4_eventdata_docs/) describe the analysis-ready GW250114 product.

## Statistic and results

1. Estimate each detector's one-sided noise power spectral density $P(f)$ from the first and last 4 s of the 16 s excerpt. Average the two Welch estimates. Each uses seven constant-detrended Hann windows of length 1 s with 50% overlap.
2. Form the frequency response $W(f)/\sqrt{P(f)}$. The piecewise-linear taper $W$ rises from zero at 35 Hz to one at 50 Hz, stays level to 335 Hz and falls to zero at 350 Hz. Inverse-transform it, center the kernel and restrict its support to ±250 ms. Subtract the Tukey-weighted mean and multiply by the Tukey window with shape parameter 0.25. The finite kernel is symmetric and approximately whitens the band. Its frequency response has no sharp cutoff.
3. Convolve with the strain to obtain $y$. Take a 0.25 s window centered on the sample nearest the catalog time. Compare it with 22 windows centered at offsets $\pm(1+0.25j)$ s for $j=0,\ldots,10$. Filter support keeps all scored samples clear of the training data.

For offset $a$, define $E(a)=\sum_{k=-512}^{511} y^2(t_0+a+k/4096)/1024$. Let $B$ be the median control energy. The exported trace is $y/\sqrt{B}$ and the on-source ratio is $E(0)/B$.

| Event | H1 ratio | L1 ratio | Controls at least as large in each detector |
|---|---:|---:|---:|
| GW250114 | 3.6781 | 4.7318 | 0 of 22 |
| GW150914 | 3.3267 | 2.1929 | 0 of 22 |

[summary.csv](summary.csv) reports these per-detector values. [controls.csv](controls.csv) lists every control ratio. [trace.csv](trace.csv) holds the two normalized time series for each event in the central quarter second.

The central windows include the merger. The symmetric filter also mixes times on either side of each sample. Adjacent controls share filtered data and all use the same estimated spectrum. The events and windows were chosen with knowledge of the catalog. Zero exceedances in this small sample cannot establish a false-alarm probability. The ratios describe local excess power, with no phase coherence, modal fit, quantum simulation or gravitational test involved in this statistic.

## Data attribution and reuse

We used GWOSC, a service provided by the LIGO Scientific Collaboration, Virgo Collaboration and KAGRA. We acknowledge the observatory teams and the funding bodies listed in the [full GWOSC acknowledgement](https://gwosc.org/acknowledgement/). The original releases and the excerpts here are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The NPZ files crop and losslessly repackage those releases. The CSVs are derived products of the processing described above. Retain the source credits, license and description of changes when reusing these data.

* GWOSC, [GW250114_082203, O4 Discovery Papers](https://doi.org/10.7935/1g4j-2028), Hanford and Livingston, O4b 4 kHz R1.
* GWOSC, [GW150914, GWTC-1 Confident](https://doi.org/10.7935/82H3-HH23), Hanford and Livingston, 4 kHz R1.
* R. Abbott et al., [“Open data from the first and second observing runs of Advanced LIGO and Advanced Virgo,” *SoftwareX* **13**, 100658 (2021)](https://doi.org/10.1016/j.softx.2021.100658).
