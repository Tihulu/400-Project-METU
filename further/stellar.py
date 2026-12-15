# SPDX-License-Identifier: AGPL-3.0-only
"""Observational checks at stellar and larger masses. No network or QPU.

Run python further/stellar.py from the project root. References, measured
quantities and the two separate quantum systems are in stellar.md.
"""
from functools import lru_cache
from math import cos, sin, sqrt, pi, atan2, radians, isfinite
import csv
from pathlib import Path
import numpy as np
from scipy.constants import c, G, epsilon_0, e, m_e, astronomical_unit

if __package__:
    from . import sky, observatory
else:
    import sky, observatory

ROOT = Path(__file__).parent
CMB = 2.72548
SOLAR = sky.SOLAR_KG


@lru_cache(maxsize=1)
def number_peak():
    """Maximum of dN/dE, per linear energy, including the photon barrier."""
    w = sky.photon_barrier.grid()
    W = sky.photon_barrier.weight(w)
    j = np.argmax(W / np.expm1(8*pi*w))
    return float(w[j]), float(W[j])


def case(mass_solar, ne=0.08):
    """Vacuum photon spectrum plus a local cold, unmagnetized plasma test.

    ne is in cm^-3. OGLE fractions apply to a monochromatic lens population.
    None means the mass is outside the published range.
    """
    if not isfinite(mass_solar) or mass_solar <= 0 or not isfinite(ne) or ne < 0:
        raise ValueError("Use a positive mass and a nonnegative electron density")
    m = mass_solar * SOLAR
    w, weight = number_peak()
    peak = w*c**3/(2*pi*G*m)
    hz_per_sqrt_density = sqrt(1e6*e**2/(m_e*epsilon_0))/(2*pi)
    temp = sky.temperature(m)
    bounds = tuple(float(v) for v in observatory.ogle(m).values()) if 1e-6 <= mass_solar <= 1e4 else None
    return dict(mass_solar=mass_solar, temperature_K=float(temp), peak_Hz=peak,
                wavelength_km=c/peak/1000, plasma_Hz=hz_per_sqrt_density*sqrt(ne),
                critical_cm3=(peak/hz_per_sqrt_density)**2, ogle=bounds,
                cmb_ratio=float(CMB/temp), peak_rate_per_Hz=2*weight/np.expm1(8*pi*w))


def shadow():
    """EHT 2022 Sgr A* I Table 1. Use the orbital angular scale directly.

    The quoted stellar mass and distance are correlated. The calibrated
    shadow and the bright emission ring refer to different diameters.
    """
    scale = 6*sqrt(3)
    return dict(predicted_uas=scale*5.125, observed_uas=48.7, error_uas=7.0,
                orbit_stat_uas=scale*.009, orbit_sys_uas=scale*.020, ring_uas=51.8)


def gaia_velocity(bjd):
    """Line-of-sight speed of the luminous star in km/s, Gaia BH3 Table 2.

    Use the rounded combined orbit, never refit to the four ground spectra.
    Neglect the UTC/TCB offset (under two minutes at the tabulated epochs).
    """
    period, ecc, t0 = 4253.1, .7291, 2458177.39
    omega, inc = radians(77.34), radians(110.580)
    K = 2*pi*16.17*astronomical_unit*sin(inc)/(period*86400*sqrt(1-ecc**2)*1000)
    mean = 2*pi*((bjd-t0)/period % 1)
    E = mean
    for _ in range(12):
        E -= (E-ecc*sin(E)-mean)/(1-ecc*cos(E))
    nu = atan2(sqrt(1-ecc*ecc)*sin(E), cos(E)-ecc)
    return -357.31+K*(cos(nu+omega)+ecc*cos(omega))


def gaia():
    """Table C.1, errors on measured RV only. Residual = data minus model."""
    with (ROOT/'observatory'/'gaia.csv').open(encoding='utf-8') as f:
        for record in csv.DictReader(f):
            observed = float(record["rv_kms"])
            prediction = gaia_velocity(float(record["bjd_utc"]))
            yield dict(instrument=record['instrument'], bjd_utc=float(record['bjd_utc']),
                       observed=observed, error=float(record["error_kms"]),
                       prediction=prediction, residual=observed-prediction)


if __name__ == '__main__':
    for mass in (10, 21.2, 32.7, 4297000):
        print(case(mass))
    for entry in gaia():
        print(entry)
    print(shadow())
