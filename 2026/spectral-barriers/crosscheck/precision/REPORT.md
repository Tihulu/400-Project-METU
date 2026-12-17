# Independent precision check of the spectral probes

The archived scaling test uses two different singular values. At the reference frequency it uses the **second-smallest** value. At a 1% complex frequency offset it uses the **smallest**. The distinction matters because the smallest value at the reference can approach the numerical noise floor.

## Results

We fixed a/M = Q/M = 0.4, ℓ = m = 2, negative spin description, contour tilt 0.85 and 13 angular nodes per component. Both branches were checked at 8, 16, 32 and 64 radial nodes for each frequency choice. At 55 decimal digits the largest relative change of the active probe across these 16 checks, compared with the earlier binary64 results, was 1.97 × 10⁻¹¹. The four 64-node probes changed by less than 7.77 × 10⁻¹³.

| Branch | 64-node reference σ₂ | 64-node offset σ₁ | Unshifted σ₁, archived | Unshifted σ₁, 55 digits |
|---|---:|---:|---:|---:|
| Gravity-led | 0.002451652 | 3.081919 × 10⁻⁵ | 3.61 × 10⁻¹⁶ | 6.16 × 10⁻¹⁶ |
| Electromagnetic-led | 0.003302881 | 7.495459 × 10⁻⁵ | 1.04 × 10⁻¹⁶ | 6.19 × 10⁻¹⁸ |

Values are ordered from smallest to largest and refer to the unit-row matrix before division by √n. The two rightmost columns show the sensitivity of the near-null residual. Those entries did not enter the reported filter probes. A second 35-digit run at 64 nodes reproduced all four active values within 10⁻²² relative on the saved precision. Zeros in precision_check.csv denote identical rounded decimal strings.

## Independent calculation

We kept the same separated differential equations, physical parameters, collocation points and branch selector. The implementation uses only mpmath and the Python standard library. The angular calculation analytically cancels the regular pole factors and forms the regularized operator in Chebyshev coefficients modulo T₁₃. Writing F = a z (1 + Q²)/(1 − Q²), the two off-diagonal terms are i[(1+x)(F−∂ₓ)−4] and i[(x−1)(∂ₓ+F)+1]. We diagonalize this coefficient matrix at each trial z and choose λ nearest the signed spherical limit.

The radial calculation evaluates the unmultiplied differential equation on orthonormal discrete cosine modes. It obtains derivatives of the complex contour map and asymptotic phase with arbitrary-precision differentiation, then applies the Chebyshev differential equation for each trial polynomial. It never forms the earlier nodal derivative matrices. Passing from sampled values to orthonormal cosine coefficients is a unitary change of input basis. Multiplying each equation by a nonzero scalar affects only the row phase after normalization. Both transformations preserve the singular values. We use direct complex SVD to avoid squaring the condition number.

## Limits and reproduction

The archived frequency inputs are decimal strings from a double-precision calculation. At this spin the previous merged dictionary used the later extra_kn.csv values. Both original rows are preserved in frequencies.csv for traceability. The 1% shift multiplies both real and imaginary parts by 1.01. The old diagnostic rows are copied in baseline.csv. Raising the arithmetic precision cannot restore missing digits of the input frequencies. This calculation checks numerical implementation at one spin. It gives no independent physical validation of the separated equations and cannot establish a universal asymptotic exponent.

Run from this directory. The scripts use four processes and include numerical assertions.

```sh
python -m pip install -r requirements.txt
python highprecision.py
python check.py
```
