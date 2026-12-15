# SPDX-License-Identifier: AGPL-3.0-only
"""Classical massless scalar scattering outside a Schwarzschild black hole.

Run "python further/scattering.py" to regenerate scattering.csv beside this
file. Only NumPy and SciPy are needed. This is a separate calculation from
the finite VQE Hamiltonian. Flux balance tests the classical wave equation.
It neither simulates Hawking radiation nor tests quantum unitarity.

Use G = c = 1, rho = r/M (areal radius), x = r_*/M = rho + 2 log(rho/2 - 1),
w = M omega > 0. For Phi = exp(-i omega t) Y_lm u(x)/r, solve

    u''(x) + [w**2 - U(x)] u(x) = 0

with unit ingoing amplitude at the horizon and incoming/outgoing amplitudes
A and B at infinity. See Macedo et al., https://arxiv.org/abs/1308.0018,
Eqs. (5)-(11) with spin parameter a = 0. For the potential and rigorous
bound see Boonserm & Visser, https://arxiv.org/abs/0806.2209, Eqs. (3)-(5)
and (10) with field spin s = 0.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import wrightomega


def potential(x, ell):
    """Dimensionless U = M**2 V at tortoise coordinate x (scalar or array)."""
    # z = rho/2 - 1 solves z + log(z) = x/2 - 1. This inverse avoids
    # overflow at large x and cancellation in 1 - 2/rho near the horizon.
    z = wrightomega(np.asarray(x) / 2 - 1)
    rho = 2 * (1 + z)
    return z / (1 + z) * (ell * (ell + 1) / rho**2 + 2 / rho**3)


def lower_bound(w, ell):
    """Analytic lower bound for transmission, valid for positive w."""
    # Integral of U dx from -infinity to infinity = ell(ell+1)/2 + 1/4.
    # sech(a)**2 = 4 exp(-2a) / (1 + exp(-2a))**2 avoids cosh overflow.
    w = np.asarray(w)
    if np.any(~np.isfinite(w)) or np.any(w <= 0):
        raise ValueError("w must be positive and finite")
    q = np.exp(-(2 * ell * (ell + 1) + 1) / (4 * w))
    return 4 * q / (1 + q)**2


def _outgoing(w, ell, rho, x, order=12):
    """Return the outgoing asymptotic mode and its x derivative.

    A bare plane wave at a finite radius neglects the centrifugal tail.
    Put u_out = exp(i w x) S(rho), f = 1 - 2/rho and L = ell(ell+1).
    Substituting S = sum a_n rho**(-n) into the radial equation gives

        f S'' + (df/drho + 2 i w) S' - (L/rho**2 + 2/rho**3) S = 0,

    with derivatives here in rho. Equating powers gives the recurrence
    below, starting from a_{-1} = 0 and a_0 = 1.
    """
    angular = ell * (ell + 1)
    previous, current = 0j, 1 + 0j
    series, derivative = current, 0j
    for n in range(order):
        nxt = ((n * (n + 1) - angular) * current - 2 * n**2 * previous)
        previous, current = current, nxt / (2j * w * (n + 1))
        term = current / rho**(n + 1)
        series += term
        derivative -= (n + 1) * term / rho
    phase = np.exp(1j * w * x)
    return phase * series, phase * (1j * w * series + (1 - 2/rho) * derivative)


def scatter(w, ell, *, x_left=-64.0, outer_phase=48.0, rtol=2e-12):
    """Return transmitted and reflected flux fractions (T, R).

    The main grid uses w = 0.02, 0.04, ..., 0.60 and ell = 0, 1, 2. At the left
    endpoint impose u = exp(-i w x). At rho_right = outer_phase / w,
    match u and du/dx to the two asymptotic solutions. No flux normalization
    or clipping is applied to the numerical results.
    """
    if not np.isfinite(w) or w <= 0:
        raise ValueError("w must be positive and finite")
    if not isinstance(ell, (int, np.integer)) or ell < 0:
        raise ValueError("ell must be a nonnegative integer")
    rho_right = outer_phase / w
    if rho_right <= 2 or x_left >= 0:
        raise ValueError("Need rho_right > 2 and a negative x_left")
    x_right = rho_right + 2 * np.log(rho_right / 2 - 1)

    def rhs(x, state):
        u, du = state
        return du, (potential(x, ell) - w**2) * u

    u_left = np.exp(-1j * w * x_left)
    solution = solve_ivp(
        rhs, (x_left, x_right), [u_left, -1j * w * u_left],
        method="DOP853", rtol=rtol, atol=rtol * 0.01,
        t_eval=[x_right],
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    # Real potential: the incoming solution is the complex conjugate
    # of the outgoing one. A and B follow from a 2 by 2 linear system.
    out = np.asarray(_outgoing(w, ell, rho_right, x_right))
    modes = np.column_stack((out.conj(), out))
    incoming, reflected = np.linalg.solve(modes, solution.y[:, -1])
    return float(1 / abs(incoming)**2), float(abs(reflected / incoming)**2)


def sweep():
    """Compare two domains and check the analytic bound and the current.

    The conserved current Im(conj(u) u') is -w at the horizon and
    w (|B|**2 - |A|**2) at infinity. Compute both T and R directly.
    domain_delta is the absolute change in T when moving both endpoints.
    It is a sensitivity diagnostic, not a rigorous bound on numerical error.
    """
    rows = []
    for ell in range(3):
        for index in range(1, 31):
            w = index / 50
            T, R = scatter(w, ell)
            shorter_T, shorter_R = scatter(w, ell, x_left=-52, outer_phase=32)
            bound = float(lower_bound(w, ell))
            flux_error = abs(T + R - 1)
            domain_delta = abs(T - shorter_T)
            if not (bound <= T <= 1 and 0 <= R <= 1 and flux_error < 1e-8
                    and abs(shorter_T + shorter_R - 1) < 1e-8
                    and domain_delta < 1e-8 * T):
                raise ArithmeticError(f"Check failed for w={w}, ell={ell}: "
                                      f"{T=}, {R=}, {bound=}, {domain_delta=}")
            rows.append(dict(w=w, ell=ell, T=T, R=R, bound=bound,
                             flux_error=flux_error, domain_delta=domain_delta))
    return rows


def check_limits():
    """Test the scalar peak and the independent low-frequency s-wave limit.

    The ell=0 peak is at rho=8/3, U=27/1024 (Boonserm & Visser, Eq. 18).
    For p=2 and horizon radius 2M, Eq. (13) of Das, Gibbons & Mathur,
    https://arxiv.org/abs/hep-th/9609052, gives T_0 ~ 16 w**2 as w -> 0.
    The three extra frequencies below are outside the CSV grid.
    """
    peak_x = 8/3 + 2 * np.log(1/3)
    if not np.isclose(potential(peak_x, 0), 27/1024, rtol=1e-13, atol=0):
        raise ArithmeticError("Incorrect s-wave barrier height")
    ratios = {w: scatter(w, 0)[0] / (16 * w**2) for w in (1e-3, 1e-4, 1e-5)}
    a, b, c = (abs(ratio - 1) for ratio in ratios.values())
    if not (a > b > c and c < 1e-4):
        raise ArithmeticError(f"Incorrect low-frequency limit: {ratios}")
    return ratios


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_suffix(".csv"))
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    print("Low-frequency T_0 / (16 w**2):", check_limits())
    results = sweep()
    with args.out.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"{len(results)} modes passed all checks")
    for key in ["flux_error", "domain_delta"]:
        print(f"max {key} = {max(row[key] for row in results):.3e}")
