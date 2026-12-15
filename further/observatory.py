# SPDX-License-Identifier: AGPL-3.0-only
"""Reference calculations for the Multi-Wavelength Hawking Observatory.

Run from the repository root with the notebook requirements installed:
    python further/observatory.py

The notebook notebooks/observatory.ipynb derives the factors of energy,
distance, solid angle and redshift. Saved Qiskit Aer measurements come
from field_shots.py, with 4,096 shots per setting and 24 independent fits.
The three restricted columns refer to the SAME emitted frequency window.
"""
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.constants import h, parsec

if __package__:
    from . import sky
else:
    import sky

DATA = Path(__file__).with_name("observatory")
H_MEV_S = 2*np.pi*sky.HBAR_MEV_S
RADIO_MASS = 3.733835021e28


class Prediction(NamedTuple):
    """Use full for the sky ratio. Use shared to judge the two simulations."""
    full: float
    shared: float
    vqe: float
    aer: float


def _positive(*values):
    if any(not np.isfinite(x) or x <= 0 for x in values):
        raise ValueError("Expected finite, positive physical inputs")


def _samples(w, weights):
    """Sum Q per MeV times quadrature weights, without extending circuit data."""
    grid, log_vqe, aer = sky._occupations()
    factor = weights*sky.transmission(w)/(np.pi*sky.HBAR_MEV_S)
    exact = factor/np.expm1(8*np.pi*w)
    full = exact.sum()
    keep = (w >= grid[0]) & (w <= grid[-1])
    if not keep.any():
        return Prediction(full, np.nan, np.nan, np.nan)
    u, a = w[keep], factor[keep]
    return Prediction(full, exact[keep].sum(),
                      a @ np.exp(np.interp(u, grid, log_vqe)),
                      a @ np.interp(u, grid, aer))


def _quadrature(lo, hi):
    """Split the integral at every transmission and occupation knot."""
    knots = np.r_[sky.photon_barrier.grid(), sky._occupations()[0]]
    hi = min(hi, sky.LIMIT)
    if lo >= hi:
        raise ValueError("Outside the 100 kT integration window")
    edges = np.unique(np.r_[lo, knots[(lo < knots) & (knots < hi)], hi])
    x, g = sky._gauss(8)
    half = np.diff(edges)[:, None]/2
    return (edges[:-1, None]+half*(1+x)).ravel(), (half*g).ravel()


def radio(mass_kg, hz, distance_pc=1., beam_sr=1.):
    """One isotropic source and the sky in a uniform beam, both W m^-2 Hz^-1.

    Novaco–Brown fit as used in the Wind/WAVES calibration, Eq. 4.1.
    https://maser.obspm.fr/doi/10.25935/4ztj-0s14/content/WAVES_RAD1_L3_DF_DATA_PRODUCTION.pdf#page=17
    Restrict use to 250 kHz–9.18 MHz, the range of RAE-2 Table 1.
    """
    _positive(distance_pc, beam_sr, hz)
    if not 250e3 <= hz <= 9.18e6 or beam_sr > 4*np.pi:
        raise ValueError("Check the RAE-2 frequency range and beam solid angle")
    u = sky.w(mass_kg, H_MEV_S*hz)
    if u >= sky.LIMIT:
        raise ValueError("Outside the 100 kT integration window")
    # Convert dN/dE to dN/dν using h in MeV s, then to power using hν in J.
    weight = H_MEV_S*(h*hz)/(4*np.pi*(distance_pc*parsec)**2)
    mhz = hz*1e-6
    brightness = 1.38e-19*mhz**(-.76)*np.exp(-3.28*mhz**(-.64))
    return _samples(np.array([u]), weight), brightness*beam_sr


def cosmic(mass_kg, energy_mev, fraction=1e-7, zmax=5.):
    """Cosmological primary photons per cm² s sr MeV at one observed energy."""
    _positive(energy_mev)
    norm = sky._normalization(mass_kg, fraction, zmax)
    w0 = sky.w(mass_kg, energy_mev)
    u, dw = _quadrature(w0, w0*(1+zmax))
    # w = w0(1+z), so dz = dw/w0.
    hubble = sky.H0*np.sqrt(sky.OMEGA_M*(u/w0)**3 + sky.LAMBDA)
    return _samples(u, norm*dw/(w0*hubble))


def galactic(mass_kg, lo, hi, fraction=1e-7, column_kg_m2=.3):
    """Photon intensity averaged over an SPI energy bin, per cm² s sr MeV.

    The mean dark matter column is an illustrative input for the region.
    No halo profile or detector response has been fitted to SPI.
    """
    _positive(lo, hi, column_kg_m2)
    if hi <= lo or not 0 <= fraction <= 1:
        raise ValueError("Expected increasing edges and a fraction in [0, 1]")
    b = sky.w(mass_kg, 1.)
    u, dw = _quadrature(b*lo, b*hi)
    norm = 1e-4*fraction*column_kg_m2/(4*np.pi*mass_kg)
    return _samples(u, norm*dw/(b*(hi-lo)))


def ogle(mass_kg):
    """Log-interpolate three 95% limits on the fraction of dark matter.

    Mróz et al. (2024), Fig. 1. Values >= 1 give no physical restriction.
    https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt
    """
    _positive(mass_kg)
    table = np.genfromtxt(DATA/"ogle.csv", delimiter=",", names=True)
    x, grid = np.log10(mass_kg/sky.SOLAR_KG), table["log10_mass_solar"]
    if not grid[0] <= x <= grid[-1]:
        raise ValueError("Mass outside OGLE's tabulated range")
    return {name: 10**np.interp(x, grid, np.log10(table[name]))
            for name in table.dtype.names[1:]}


def anchors():
    """Reference comparisons, each in its own units. See accompanying notebook."""
    yield "Radio 392.334 kHz", *radio(RADIO_MASS, 392334.)
    # COMPTEL fitted amplitude at 5 MeV, https://scholars.unh.edu/dissertation/2045/
    yield "COMPTEL 5 MeV", cosmic(2e12, 5.), 1.05e-4
    # INTEGRAL/SPI, Siegert et al. Table 2, https://arxiv.org/pdf/2202.04574#page=9
    spi = np.genfromtxt(DATA/"spi.csv", names=True, delimiter=",")[0]
    yield "SPI 0.514–0.850", galactic(1e14, spi["lo_MeV"], spi["hi_MeV"]), spi["extracted_ph_cm2_s_sr_MeV"]
    # EGRET band integral, Strong et al. Table 2, https://arxiv.org/pdf/astro-ph/0405441#page=4
    yield "EGRET 30–50 MeV", Prediction(*sky.band(2e12, 30, 50, 1e-7, 5.)), sky.observations()[0]["observed"]


if __name__ == "__main__":
    print(f"{'Comparison':19} {'Full':>12} {'Shared':>12} {'Ideal VQE':>12} {'Aer':>12} {'Reference':>12} {'Full/ref':>12}")
    for name, result, ref in anchors():
        print(f"{name:19}", " ".join(f"{x:12.5g}" for x in (*result, ref, result.full/ref)))
    print("OGLE 95% at the radio example's mass")
    for model, limit in ogle(RADIO_MASS).items():
        print(f"{model:20} {limit:.5%}")
