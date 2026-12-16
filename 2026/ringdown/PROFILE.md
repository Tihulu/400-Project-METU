# A direct single-tone fit to GW250114

[Explore the windows](https://tihulu.github.io/400-Project-METU/2026/ringdown/#profile-view) · [Code](fit_strain.py) · [Profiles](strain/profile.csv) · [Controls](strain/profile_controls.csv) · [Conditional recovery](strain/injection.csv)

How much does the best-fitting oscillation move when we change the start or duration of the fit? The data are the calibrated, publicly released strains from Hanford (H1) and Livingston (L1) for GW250114. The [four GWOSC excerpts](strain/README.md) include source checksums, attribution and reproduction instructions. The separate calculations of Kerr frequencies use fixed mass and spin. The frequency and damping grid used here has no input from a Kerr solver or a quantum simulation.

## Which samples enter?

We use the peak times 1420878141.2190118 s at H1 and 1420878141.2165165 s at L1. The reference clock is $t_M=0.337$ ms. These are published inputs from [LVK, extended manuscript, Table II](https://pure.mpg.de/pubman/item/item_3669008_2/component/file_3669009/2509.08054v1.pdf#page=29), [journal article](https://doi.org/10.1103/kw5g-d732). At each detector the first retained sample is at or after the requested delay from that detector's peak. We use 4,096 Hz data. Our nominal $10.5t_M$ start therefore falls at GPS 1420878141.22265625 and 1420878141.22021484375 s respectively. The main published pipeline selected the start on a finer grid before downsampling, at approximately .222534 and .220032 seconds past GPS 1420878141. The onset difference is relevant on millisecond timescales.

The windows have 64, 128 and 256 samples. No data preceding their first sample enter the fit residual. The band-limited display traces in the [broadband check](strain/README.md) are never fitted.

## Profiled least squares

For detector $d$, the two columns of $X$ are damped cosine and sine waveforms, with $t=0$ at the first included sample. We give each detector independent amplitudes and phases while sharing $f$ and $\gamma$.

$$
h_d(t)=e^{-\gamma t}[a_d\cos(2\pi f t)+b_d\sin(2\pi f t)].
$$

We apply the same second difference $D x_j=x_{j+2}-2x_{j+1}+x_j$ within every window, removing the constant and linear trends. For numerical scaling we first multiply the strain by $10^{21}$. In the outer four seconds on each side of the 16 s excerpt, we form all overlapping windows with the chosen length, take their second differences and average the outer products. The resulting empirical noise matrix $C_d$ is regularized by adding $10^{-8}\,\mathrm{tr}(C_d)I/(N-2)$. With Cholesky factor $L_d$ of the regularized matrix we use

$$
y_d=L_d^{-1}D x_d,\quad A_d=L_d^{-1}D X,\qquad
G(f,\gamma)=\sum_d \|Q_d^\mathsf{T} y_d\|^2,
$$

where $Q_d$ has orthonormal columns spanning $A_d$. Maximizing $G$ is equivalent to minimizing the total whitened residual over the four linear amplitude coefficients at every grid point. Frequencies span 120–400 Hz in 2 Hz steps. Damping rates span 50–800 inverse seconds in steps of 10. Detector-specific maxima and joint maxima are saved separately. The grid resolution limits all quoted digits.

## What moved?

For the 128-sample window (31.25 ms), four overlapping fits to the same event gave the following joint optima.

| Nominal delay in mass times | Delay in ms | Frequency in Hz | Damping rate in inverse seconds | Decay time in ms |
|---:|---:|---:|---:|---:|
| 6 | 2.022 | 236 | 200 | 5.00 |
| 10.5 | 3.5385 | 248 | 210 | 4.76 |
| 15 | 5.055 | 250 | 230 | 4.35 |
| 20 | 6.740 | 252 | 240 | 4.17 |

At the nominal 10.5 onset H1 alone gave 246 Hz and 210 per second. L1 alone gave 248 Hz and 200 per second. At that same onset, the 64- and 256-sample joint results were 246 and 248 Hz with damping rates of 220 per second in both cases. The earlier 236 Hz value illustrates how an early window can absorb merger structure into a one-tone model. There is no independent estimate of the first overtone here.

For each window we repeated the grid search at 22 nearby time shifts ($\pm1$ to $\pm3.5$ seconds, in quarter-second steps). We also took the fitted two detector signals at 128 samples and the nominal 10.5 onset and added them to those same 22 control windows. [The injection script](recovery.py) uses a second implementation of the projection via two-column normal equations. The recovery range was 242–256 Hz and 170–250 inverse seconds. It describes these particular injections at fixed fitted amplitudes. It is neither a credible interval nor a frequentist confidence interval. There is no false-alarm probability inferred from the 22 controls.

Timing, noise estimation, the assumption of a single tone and the independent detector amplitudes all affect this exercise. We neither fit a coherent sky model nor marginalize over calibration, start time, the remnant posterior or additional modes. The fits are correlated. The calculation does not establish an independent test of general relativity. GW150914 enters only the broadband check and the original parameter comparison.

## Reproduce offline

Run from the study directory with the packaged environment.

```bash
python strain/check_strain.py
python fit_strain.py
python recovery.py
python -m unittest discover -s tests -p test_profile.py -v
```

The two fit scripts regenerate derived tables. The tests also check known synthetic inputs and direct least-squares residuals. The recordings are credited to GWOSC, LIGO, Virgo and KAGRA, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [full data attribution](strain/README.md).
