# SPDX-License-Identifier: AGPL-3.0-only
"""Estimate the outgoing Hawking spectrum of one real massless scalar.

Run "python further/hawking.py" from the repository root. This reads the
90 classical transmissions in scattering.csv and writes 30 frequencies in
hawking.csv. Both paths default to the directory containing this script.

Assume a fixed, asymptotically flat Schwarzschild exterior, no incoming
bath and G = c = hbar = k_B = 1. We supply the semiclassical Hawking
occupation as physics input. Neither the classical scattering solver nor
the finite VQE Hamiltonian derives the quantum production of particles.

Sources:
    S. W. Hawking, https://doi.org/10.1007/BF02345020 (1975).
    C. M. Harris and P. Kanti, https://arxiv.org/abs/hep-ph/0309054,
    Eqs. (2.5)-(2.8), (5.11) for n = 0 extra dimensions and r_H = 2M.
"""

import argparse
import csv
from math import expm1, isfinite, pi
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

INPUT = Path(__file__).with_name("scattering.csv")
OUTPUT = Path(__file__).with_suffix(".csv")
FREQUENCIES = tuple(i / 50 for i in range(1, 31))
MODES = (0, 1, 2)


def occupation(w):
    """Mean Bose occupation before scattering, w = M omega > 0.

    T_H = 1/(8 pi M), so omega/T_H = 8 pi w. expm1(x) evaluates
    exp(x) - 1 accurately even for small positive arguments.
    """
    if not isfinite(w) or w <= 0:
        raise ValueError("w must be positive and finite")
    return 1 / expm1(8 * pi * w)


def read_transmissions(path):
    """Require one checked transmission per frequency and angular mode."""
    data = {}
    with Path(path).open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            key = float(row["w"]), int(row["ell"])
            if key in data:
                raise ValueError(f"Duplicate transmission at {key}")
            T, R = float(row["T"]), float(row["R"])
            bound = float(row["bound"])
            if not (0 <= bound <= T <= 1 and 0 <= R <= 1 and abs(T + R - 1) < 1e-8):
                raise ValueError(f"Invalid scattering probabilities at {key}")
            data[key] = T
    expected = {(w, ell) for w in FREQUENCIES for ell in MODES}
    if data.keys() != expected:
        raise ValueError("Expected ell = 0,1,2 at w = 0.02, 0.04, ..., 0.60")
    return data


def spectrum(path=INPUT):
    """Return one row per w. All fluxes are evaluated at infinity.

    number_l = d^2 N_l / (dt d omega)
    power_l  = M d^2 E_l / (dt d omega) = w number_l

    Each ell has 2 ell + 1 values of m with equal transmission. The T
    column already holds a flux probability, so it enters only once.
    The number and power columns sum the three available partial waves.
    """
    transmission = read_transmissions(path)
    rows = []
    for w in FREQUENCIES:
        n = occupation(w)
        number = [(2 * ell + 1) * transmission[w, ell] * n / (2 * pi)
                  for ell in MODES]
        power = [w * value for value in number]
        row = dict(w=w, occupation=n)
        for label, values in (("number", number), ("power", power)):
            for ell, value in zip(MODES, values):
                row[f"{label}_{ell}"] = value
            row[label] = sum(values)
        rows.append(row)
    return rows


def band_rates(rows, mass=1.0, method="trapezoid"):
    """Return (number per time, power) on the sampled band only.

    At fixed w limits, d omega = dw / M. The extra energy per quantum
    omega = w/M supplies the second inverse mass in the power. Doubling M
    halves both physical frequency endpoints. No extrapolation is made
    outside this band or to ell >= 3.
    """
    if not isfinite(mass) or mass <= 0:
        raise ValueError("Mass must be positive and finite")
    if method not in ("trapezoid", "simpson"):
        raise ValueError("method must be 'trapezoid' or 'simpson'")
    integrate = np.trapezoid if method == "trapezoid" else simpson
    w = [row["w"] for row in rows]
    if tuple(w) != FREQUENCIES:
        raise ValueError("Expected all 30 frequencies in increasing order")
    count = integrate([row["number"] for row in rows], x=w)
    power = integrate([row["power"] for row in rows], x=w)
    return float(count / mass), float(power / mass**2)


def check_spectrum(rows, path=INPUT):
    """Cross-check normalization via absorption cross sections and k space."""
    transmission = read_transmissions(path)
    for row in rows:
        w = row["w"]
        # For M = 1, omega = w. Sum over m explicitly. The angular integral
        # of d^3 k/(2 pi)^3 gives omega^2 d omega/(2 pi^2).
        total = 0.0
        for ell in MODES:
            sigma = sum(pi * transmission[w, ell] / w**2
                        for _ in range(-ell, ell + 1))
            number = sigma * w**2 / (2 * pi**2) / (np.exp(8 * pi * w) - 1)
            np.testing.assert_allclose(
                [row[f"number_{ell}"], row[f"power_{ell}"]],
                [number, w * number], rtol=1e-13, atol=0,
            )
            total += number
        np.testing.assert_allclose(
            [row["number"], row["power"]], [total, w * total],
            rtol=1e-13, atol=0,
        )
    for method in ("trapezoid", "simpson"):
        rates = band_rates(rows, method=method)
        doubled = band_rates(rows, mass=2, method=method)
        np.testing.assert_allclose(doubled, [rates[0] / 2, rates[1] / 4],
                                   rtol=1e-13, atol=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.input.resolve() == args.out.resolve():
        parser.error("Choose an output path distinct from the scattering input")
    results = spectrum(args.input)
    check_spectrum(results, args.input)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print("One real scalar, ell = 0,1,2 only, 0.02 <= M omega <= 0.60")
    for label in ("number", "power"):
        peak = max(results, key=lambda row: row[label])
        print(f"Sampled {label} maximum = {peak[label]:.8g} at w = {peak['w']:.2f}")
    for rule in ("trapezoid", "simpson"):
        count, power = band_rates(results, method=rule)
        print(f"{rule:10} M Ndot = {count:.8g}   M^2 P = {power:.8g}")
