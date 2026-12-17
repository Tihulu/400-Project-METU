# Related work and independent numerical comparisons

*Spectral Resolution and State Overlap as Barriers to Quantum Advantage in Black Hole Quasinormal Mode Computations*  
Çağıl Benibol · Department of Physics, University of Cologne, Germany · 17 December 2026

This supplement identifies precedents for the physical equations, spectral discretizations and quantum algorithms. It also checks the classical solver against published numerical values and tests the boundary prescription at every recorded radial probe. The literature search covered research articles, preprints and public software available by 17 December 2026. It was targeted and cannot establish priority.

## What this study contributes

The central comparison holds the Kerr–Newman parameters fixed while changing how the radial function and residual are represented. The calculation tracks three quantities separately.

1. How many calls must a specified quantum filter use to resolve a small encoded singular value?
2. How much of the prepared state actually samples the corresponding singular direction?
3. At a fixed sampling budget, how often does the complete local search recover the intended frequency **and** separation constant?

The [mathematical supplement](PROOFS.md) distinguishes two levels of analysis. Section 5 establishes that a fixed probability contrast between two fixed operators requires $\Omega(n^{5/2})$ calls even for the full weighted observable, under first-kind row-normalized nodal collocation, a constant input, unit acceptance at zero and the specified signal model. The explicit dense encoder then costs $\Omega(n^{9/2})$ logical CNOTs for this task. Section 7 instead gives a finite-size test based on both weighted spectra for a common response. Neither result assigns a minimum contrast to a successful root search.

The [statistical audit](VALIDATION.md) tests the archived trajectories and reports uncertainty on a fixed grid. The contribution lies in tying those bounds to the measured trade-off between representation, overlap and search success. The individual ingredients have substantial precedents.

## The physical problem and the meaning of the two branches

[Dias, Godazgar and Santos (2015)](https://doi.org/10.1103/PhysRevLett.114.151101) computed Kerr–Newman modes using two coupled partial differential equations for gauge-invariant fields. [Hintz (2026, preprint)](https://arxiv.org/abs/2609.33661) introduced a matrix integrating factor for the first-order system that allows separation. [Destounis, Cardoso and Hintz (2026, preprint)](https://arxiv.org/abs/2610.07142), hereafter DCH, used this construction to compute quasinormal modes. Their Eqs. (5)–(8) and (9)–(17) specify the angular and radial problems implemented here.

The physical coupling survives in the joint complex pair $(z,\lambda)$, with $z=M\omega$. In the separated representation a two-component angular problem and a scalar radial problem must both admit nontrivial solutions. The current quantum simulations encode these two residuals separately. Direct discretization of the original coupled two-dimensional field equations would be a different benchmark.

The spin description is $\varsigma=-1$ throughout the search. At $a=0$, the spherical angular branches satisfy

$$
\lambda_{\ell,b}^{(0)}=b\sqrt{(\ell-1)(\ell+2)+9M^2/(4Q^2)}.
$$

For $Q/M=0.4$ and $\ell=m=2$, this gives $+4.25$ for the gravitational-led branch and $-4.25$ for the electromagnetic-led branch. The label $b$ follows the branch from this limit. It need not equal the sign of the real part of $\lambda$ at arbitrary parameters. The numerical references use the angular eigenvalue nearest the spherical value and continue the complex frequency from one spin to the next. DCH also describe tracking angular eigenvectors by overlap. The simpler rule used in this archive needs new checks before extension to closely spaced modes.

### External check of the classical reference solver

Cases 1 and 2 of DCH [Table 5, p. 11](https://arxiv.org/pdf/2610.07142#page=11) tabulate both quantities for the same two branches, charge, angular labels and negative spin description. We recomputed the roots using 64 radial nodes, 13 angular nodes per component and contour tilt 0.85. The initial frequencies at zero spin were $0.38-0.09i$ and $0.48-0.095i$. The solver followed the spin sequence $0,0.10,0.20,0.30,0.40,0.50,0.55,0.60$. All 16 solves converged. The comparison uses the tabulated numbers only after completing the solves.

| $a/M$ | Branch | Computed $M\omega$ | Absolute difference in $M\omega$ | Absolute difference in $\lambda$ |
|---:|:---|:---|---:|---:|
| 0.20 | Gravity | 0.409918267813 − 0.088613263244i | 3.08 × 10⁻¹⁰ | 4.00 × 10⁻¹⁰ |
| 0.20 | Electromagnetic | 0.515048591384 − 0.095571406997i | 3.84 × 10⁻¹⁰ | 4.80 × 10⁻¹⁰ |
| 0.60 | Gravity | 0.518279123340 − 0.082542760856i | 1.56 × 10⁻¹⁰ | 4.30 × 10⁻¹¹ |
| 0.60 | Electromagnetic | 0.626759837238 − 0.087885771374i | 4.58 × 10⁻¹¹ | 4.22 × 10⁻¹¹ |

Differences use unrounded solver outputs and the printed table values. Both calculations use the same separated differential equations. The printed precision limits the comparison. This agreement checks the implementation at two backgrounds and provides no bound on systematic physical error. The spin 0.60 check lies outside both sampled search grids. It contributes no extra quantum success or failure. The [full table](literature_check.csv) includes intermediate points, residuals and the four comparison entries.

### Boundary conditions along the complex radial ray

DCH Eqs. (21)–(24) explain why boundedness on the real axis alone can admit an unwanted solution. Write $M=1$, $r=r_++cv$ with $c=r_+(1+i\eta)$, $v\ge0$ and $\eta=0.85$. After the outgoing factor is removed, the unwanted exponential is $e^{-2izr}$ up to algebraic factors. Its modulus grows toward infinity on this contour when

$$
\operatorname{Im}(zc)/r_+=\operatorname{Im}z+\eta\operatorname{Re}z>0.
$$

Two other possible problems are a zero of the multiplier $h$ in DCH Eq. (10) and an integer difference of the Frobenius exponents at the horizon. Since $h=h_0+h_1v$ with $h_0=h(r_+)$ and $h_1=c h'$, its minimum modulus on the entire ray occurs at $v_*=\max(0,-\operatorname{Re}(h_0/h_1))$ when $h_1\ne0$. For $m=2$, $\varsigma=-1$, the second exponent in DCH Eq. (23) is

$$
\rho_H=-1-i\frac{2a-(r_+^2+a^2)z}{r_+-1}.
$$

The [boundary check](boundary_check.py) evaluates these margins for every radial probe, counting repeated probes separately. All three are strictly positive in the numerical data.

| Sample | Radial probes | Minimum growth margin | Minimum modulus of $h$ | Minimum absolute imaginary part of $\rho_H$ |
|---|---:|---:|---:|---:|
| Exploratory | 86,400 | 0.169962 | 0.690301 | 0.262998 |
| Transfer | 57,600 | 0.191469 | 0.781405 | 0.513103 |

These checks exclude those particular degeneracies at the recorded trial pairs. They leave open completeness, other analytic continuation issues and spurious roots at finite resolution.

### Reproduce both checks

Run from the extracted release containing the original `crosscheck/` directory, with its Python dependencies installed. The first command writes a separate table so the archived CSV stays unchanged.

```sh
python -m pip install -r crosscheck/requirements.txt
python literature_check.py --out comparison-rerun.csv
python boundary_check.py
```

## Prior work on numerical representation

- [Olver and Townsend (2013)](https://doi.org/10.1137/120865458) develop the ultraspherical spectral method using sparse differentiation, conversion and multiplication operators. The bandwidth in this study follows from the polynomial coefficients of the compactified radial equation. At fixed precision the resulting band solve costs linear work in radial dimension. Angular solves, root iterations and accuracy requirements remain separate.
- [Wang, Samson and Zhao (2014)](https://doi.org/10.1137/130922409) use Birkhoff interpolation to construct a pseudospectral integration matrix. Our twice-integrated Chebyshev trial basis is a simpler coordinate change. Its conditioning at the singular endpoints needs its own analysis.
- [Childs and Liu (2020)](https://doi.org/10.1007/s00220-020-03699-z) give quantum spectral algorithms for linear ordinary differential equations. [Duong and Hosters (2026, preprint), Section V.1](https://arxiv.org/abs/2611.06651) develop a quantum ultraspherical method for regular linear problems and explicitly exclude a leading coefficient that vanishes on the closed interval. Our compactified leading coefficient vanishes at both ends. At a mode, the homogeneous problem must admit a nonzero solution. A uniform condition-number guarantee for a uniquely solvable regular boundary problem cannot be imported here.
- [Jaramillo, Macedo and Al Sheikh (2021)](https://doi.org/10.1103/PhysRevX.11.031003) study black-hole spectral sensitivity. [Gasperín and Jaramillo (2022)](https://doi.org/10.1088/1361-6382/ac5054) examine its dependence on the scalar product. [Destounis (2026, preprint)](https://arxiv.org/abs/2610.40323) investigates Kerr–Newman exceptional points using specified energy norms. In this experiment Euclidean row normalization and basis scaling describe a numerical encoding. A decrease in its smallest singular value alone cannot diagnose physical instability. The input weights are algorithmic projections, with no interpretation as gravitational-wave excitation factors.

## Quantum filtering and competing approaches

- [Yoder, Low and Chuang (2014)](https://doi.org/10.1103/PhysRevLett.113.210501) provide the fixed-point Chebyshev response underlying the probability model. [Gilyén, Su, Low and Wiebe (2019)](https://doi.org/10.1145/3313276.3316366) establish singular value transformation and lower bounds on spectral transformations. [Lin and Tong (2020)](https://doi.org/10.22331/q-2020-12-14-372) explicitly track spectral gap and initial overlap in ground-state preparation. Here those quantities must be recomputed for the chosen radial coordinates and trial frequency.
- [Sünderhauf, Campbell and Camps (2024)](https://doi.org/10.22331/q-2024-01-11-1226) present circuits exploiting matrix structure. The stated dense implementation counts each query separately. A sparse normalization estimate for the modal matrix still requires circuits to generate its entries, control phases and deal with finite precision.
- [Zhang et al. (2025)](https://doi.org/10.1103/3n8f-k8pl) give a quantum algorithm targeting eigenvalues of a non-Hermitian matrix near a line in the complex plane. [Yang et al. (2026)](https://doi.org/10.1103/k7m2-vyqq) combine singular-value detection and state preparation for pseudospectrum membership. In our problem the two matrices depend on both unknown complex parameters. Applying either algorithm would require a reduction with explicit costs for access, resolution, preparation and recovery of the desired branch.
- The weighted bound in [PROOFS.md](PROOFS.md) uses a coupling of two ordinary discrete distributions of signal angles. [Peyré and Cuturi (2019)](https://doi.org/10.1561/2200000073) give background on transport couplings. Matching quantiles supplies a feasible coupling. The nonlinear cap used here does not require that pairing to minimize its cost.

## Other quantum work on black holes

[Altomonte and Fairbairn (2026, preprint)](https://arxiv.org/abs/2606.20975) discuss quantum circuit components for evolving perturbed Schwarzschild spacetime. [Chekroun et al., qnmlab 0.1.0 (2026, software)](https://pypi.org/project/qnmlab/0.1.0/) document a variational search, hyperboloidal phase readout and a banded ultraspherical option for Schwarzschild. Their documentation distinguishes simulated search from hardware readout of a prepared state. These approaches motivate different observables and access models. The present work simulated a local search for two coupled spectral parameters in the separated Kerr–Newman system. It ran no quantum processor and used no detector strain.

## What the evidence supports

For the specified dense encoder, fixed-contrast resolution is expensive, and changing the radial basis can move much of the prepared state away from the least singular direction. The finite-shot study gives a branch-dependent trade-off. Neither the per-filter bound nor the finite-grid comparison establishes a universal obstruction to quantum advantage. A future claim would need to count preparation, numerical precision, all search probes, failures and readout against a structured classical solver at matched physical accuracy.
