# SPDX-License-Identifier: AGPL-3.0-only
"""Recover the mode-mixing ratio from the logarithmic ray map.

    python further/horizon_qft.py --out results/horizon_qft.csv

G = c = hbar = k_B = 1.  With kappa M = 1/4, set x = kappa (v_H-v).
Backtracking a late outgoing mode exp(-i omega u) along a ray gives x**(i a)
for x>0, a=omega/kappa. Keep only the near-horizon logarithm, neglect
backreaction and filter the input with exp(-x). See J. Traschen, gr-qc/0010055,
Eqs. (5.57)-(5.59), (5.63) and (5.65)-(5.66). Phases constant in x drop out.
The analytic thermal law enters the *check* after the numerical fit.

Classical construction of the amplitudes, Qiskit inverse-QFT gates on a
statevector, classical extrapolation of the log ratios. Generic amplitude
loading and reading a whole statevector are expensive. This is a numerical
check on a semiclassical approximation, not an efficient quantum thermometer.
"""
import argparse
import csv
from math import exp, expm1, log1p, pi
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

FREQUENCIES = (.02, .08, .12, .30, .60)
WIDTHS = (10, 12, 14)
READS = 8192
LENGTH = 20.


def ray_mode(w, bits=12, length=LENGTH, surface_gravity=.25):
    """Cell integrals of x**(i a), with the smooth envelope at midpoints.

    w = M omega and surface_gravity = M kappa. The arbitrary common
    phase drops out. The first interval includes the branch point at 0.
    """
    if not isinstance(bits, int) or not 1 <= bits <= 20:
        raise ValueError("Use 1 to 20 qubits for this statevector example")
    if not all(np.isfinite(v) and v > 0 for v in (w, length, surface_gravity)):
        raise ValueError("Frequency, window and surface gravity must be positive")
    x = np.linspace(0, length, 2**bits + 1)
    z = 1 + 1j*w/surface_gravity
    vector = np.diff(x**z)/z * np.exp(-(x[1:]+x[:-1])/2)
    return vector/np.linalg.norm(vector)


def analysis_circuit(bits):
    """Inverse QFT in ordinary frequency order, including bit reversal."""
    forward = QuantumCircuit(bits, name="QFT")
    for j in reversed(range(bits)):
        forward.h(j)
        for k in reversed(range(j)):
            forward.cp(pi/2**(j-k), j, k)
    for j in range(bits//2):
        forward.swap(j, bits-1-j)
    return forward.inverse()


def transform(vector):
    """Return all ideal amplitudes. State preparation is supplied classically."""
    state = Statevector(vector)
    if state.num_qubits is None or not state.is_valid():
        raise ValueError("Provide a normalized vector on a binary grid")
    return state.evolve(analysis_circuit(state.num_qubits)).data


def ratios(amplitudes, length=LENGTH, lo=12, hi=64):
    """Positive incoming frequency has exp(+i nu x), since x decreases with v.

    Pair k with -k. Cancel common Klein-Gordon factors at equal |nu|.
    The cell-center phase is also irrelevant to the squared ratio.
    """
    if not (1 <= lo and lo+2 < hi < len(amplitudes)//2):
        raise ValueError("Use at least four distinct pairs strictly below Nyquist")
    bins = np.arange(lo, hi+1)
    plus = np.abs(amplitudes[bins])**2
    minus = np.abs(amplitudes[-bins])**2
    if np.any(np.minimum(plus, minus) <= 0):
        raise ValueError("The ideal log fit requires nonzero bin probabilities")
    return 2*pi*bins/length, np.log(minus/plus), plus, minus


def extrapolate(nu, y):
    """Extrapolate to inverse frequency zero, with a free intercept.

    For the chosen envelope the continuum log ratio is proportional
    to arctan(nu). Its expansion contains odd powers of 1/nu.
    """
    design = np.column_stack((np.ones_like(nu), 1/nu, 1/nu**3))
    return np.linalg.lstsq(design, y, rcond=None)[0]


def estimate(w, bits=12, surface_gravity=.25, length=LENGTH, lo=12, hi=64):
    """Estimate a detailed-balance ratio, temperature scale and mean number."""
    initial = ray_mode(w, bits, length, surface_gravity)
    amplitudes = transform(initial)
    nu, y, positive, negative = ratios(amplitudes, length, lo, hi)
    intercept = float(extrapolate(nu, y)[0])
    if intercept >= 0:
        raise ArithmeticError("No positive temperature at this resolution")
    p = float(negative.sum())
    # No thermal occupation formula is used to prepare the input or fit the intercept.
    return dict(w=w, bits=bits, lo=lo, hi=hi, log_ratio=intercept,
                ratio=exp(intercept), MT=-w/intercept, mean=1/expm1(-intercept),
                band_plus=float(positive.sum()), band_minus=p,
                expected_minus=READS*p, zero_probability=exp(READS*log1p(-p)),
                fft_error=float(np.max(abs(amplitudes-np.fft.fft(initial,norm="ortho")))))


def prepare_from_ratio(ratio, bits=3):
    """Use only the fitted ratio as input to a second, variational circuit.

    Build I-|phi><phi| on each pair directly from its amplitudes. Reuse
    the earlier ideal Rotosolve, but do not pass it a mass or temperature.
    Qubits j and bits+j represent the same bit on opposite registers.
    """
    from qiskit.quantum_info import Operator, SparsePauliOp
    if __package__:
        from . import pair_vqe
    else:
        import pair_vqe
    if not 0 < ratio < 1 or not isinstance(bits, int) or not 1 <= bits <= 8:
        raise ValueError("Choose 0 < ratio < 1 and 1 to 8 bits per partner")
    terms = []
    for j in range(bits):
        t = ratio**(2**j/2)
        phi = np.array([1., 0., 0., t])/np.hypot(1., t)
        matrix = np.eye(4) - np.outer(phi, phi)
        pair = SparsePauliOp.from_operator(Operator(matrix), atol=1e-14, rtol=0)
        terms.extend((label, [j+bits, j], coeff) for label, coeff in pair.to_list())
    parent = SparsePauliOp.from_sparse_list(terms, num_qubits=2*bits).simplify(atol=1e-14)
    theta, history = pair_vqe.optimize(parent)
    fitted = Statevector.from_instruction(pair_vqe.circuit(theta))
    mean = float(fitted.expectation_value(pair_vqe.number_op(bits)).real)
    return dict(theta=theta, cost=history[-1], occupation=mean)

def scan():
    """Only now compare against the stationary Schwarzschild result."""
    for bits in WIDTHS:
        for w in FREQUENCIES:
            row = estimate(w, bits)
            result = prepare_from_ratio(row["ratio"])
            row["n_vqe"] = result["occupation"]
            row["cost"] = result["cost"]
            row["MT_reference"] = 1/(8*pi)
            row["relative_error"] = row["MT"]/row["MT_reference"]-1
            yield row


def fit_counts(nu, plus, minus):
    """Conditional binomial MLE for the regulated shape log R = -b atan(nu).

    Conditioning on the number in each ±k pair eliminates its unknown
    scale. Skip pairs of empty bins. A boundary optimum is uninformative
    for a finite positive temperature, so return None, never a pseudocount.
    """
    from scipy.optimize import brentq
    from scipy.special import expit
    nu, plus, minus = [np.asarray(v, dtype=float) for v in (nu, plus, minus)]
    if not (nu.ndim == 1 and nu.shape == plus.shape == minus.shape and
            np.isfinite([nu, plus, minus]).all() and (nu > 0).all() and
            (plus >= 0).all() and (minus >= 0).all()):
        raise ValueError("Provide positive frequencies and paired nonnegative counts")
    t = np.arctan(nu)
    def score(b):
        return float(t @ ((plus+minus)*expit(-b*t)-minus))
    if minus.sum() == 0 or score(0.) <= 0:
        return None
    bound = 1.
    while score(bound) > 0:
        bound *= 2.
    return brentq(score, 0., bound)


def shot_study(w, bits=14, shots=8192, repeats=64, seed=400):
    """Draw the full multinomial including unselected bins, then fit signs."""
    amplitudes = transform(ray_mode(w, bits))
    nu, _, plus, minus = ratios(amplitudes)
    # Pool discarded bins into one outcome so the shot budget is unconditional.
    p = np.r_[plus, minus, 1-plus.sum()-minus.sum()]
    values = []
    for trial in range(repeats):
        rng = np.random.default_rng(seed+trial)
        a, b = np.split(rng.multinomial(shots, p)[:-1], 2)
        slope = fit_counts(nu, a, b)
        if slope is not None:
            values.append(2*w/(pi*slope))
    quantiles = np.quantile(values, [.1, .5, .9]) if values else [None]*3
    return dict(w=w, bits=bits, shots=shots, repeats=repeats, seed=seed,
                missing=repeats-len(values), empty_bins=float(((1-minus)**shots).sum()),
                p10=quantiles[0], median=quantiles[1], p90=quantiles[2])

def flux_scan(bits=14):
    """Fit q independently at each frequency. Reuse the classical barrier table.

    The first quantum circuit is a mode analysis. Pass its ratio through a
    classical fit to the second circuit, a six-qubit occupation VQE. Fold
    the resulting occupation with the tabulated stationary transmissions.
    The reference Bose occupation enters only in the comparison columns.
    """
    if __package__:
        from . import hawking
    else:
        import hawking
    table = hawking.read_transmissions(hawking.INPUT)
    for w in hawking.FREQUENCIES:
        fit = estimate(w, bits)
        state = prepare_from_ratio(fit["ratio"])
        weight = sum((2*l+1)*table[w, l] for l in hawking.MODES)/(2*pi)
        yield dict(w=w, bits=bits, ratio=fit["ratio"], MT=fit["MT"],
                   n_vqe=state["occupation"], n_unbounded=fit["mean"],
                   transmission_weight=weight,
                   number=weight*state["occupation"],
                   power=w*weight*state["occupation"],
                   power_unbounded=w*weight*fit["mean"],
                   power_reference=w*weight/expm1(8*pi*w))


def save(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/horizon_qft.csv"))
    parser.add_argument("--flux", type=Path, help="also save the full 30-frequency flux check")
    parser.add_argument("--readout", type=Path, help="also save the likelihood fits to finite counts")
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.out, args.flux, args.readout) if p]
    if len(set(paths)) != len(paths):
        parser.error("Choose different output paths")
    rows = list(scan())
    save(args.out, rows)
    if args.readout:
        save(args.readout, [shot_study(w, shots=n)
                            for w in FREQUENCIES for n in (8192, 131072)])
    if args.flux:
        flux = list(flux_scan())
        save(args.flux, flux)
        for key in ("power", "power_unbounded", "power_reference"):
            print(key, np.trapezoid([r[key] for r in flux], x=[r["w"] for r in flux]))
    print("M omega  qubits  M T (fit)   relative error      E[# minus] in 8192")
    for r in rows:
        print(f"{r['w']:7.2f} {r['bits']:6d}   {r['MT']:.8f}   {r['relative_error']:12.3%}     {r['expected_minus']:.4g}")
    print("Maximum amplitude difference vs FFT:", max(r["fft_error"] for r in rows))
