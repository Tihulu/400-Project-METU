# SPDX-License-Identifier: AGPL-3.0-only
"""Express the finite shell's kinetic eigenvalues in eV at fixed geometry.

Run python lab/scale.py 32.7 --x 2.2 --shots 4096 from the repository root.
The source mass sets a length scale. The walls are hypothetical. Keep
kinetic energy small compared with the particle rest energy when applying
this nonrelativistic model. No radiation spectrum enters this calculation.
"""
from argparse import ArgumentParser
import csv
from functools import lru_cache
from math import isfinite
from pathlib import Path
from typing import NamedTuple

from scipy.constants import c, electron_volt, hbar, m_e

# IAU 2015 Resolution B3, nominal solar mass parameter in m^3 s^-2.
# https://arxiv.org/abs/1510.07674
GM_SUN = 1.3271244e20
# Source mass, particle mass and proper width in experiment.py's original units.
SOURCE, PARTICLE, WIDTH = 5., 1., 20.


class Shell(NamedTuple):
    """Width is in km. All six energies are in eV on the 16-site grid."""
    mass_solar: float
    x: float
    shots: int
    width_km: float
    flat: float
    exact: float
    ideal: float
    median: float
    p10: float
    p90: float


@lru_cache(maxsize=1)
def _archive():
    with Path(__file__).with_name("measured-summary.csv").open(encoding="utf-8") as f:
        return {(float(row["x"]), int(row["shots"])): row for row in csv.DictReader(f)}


def shell(mass_solar, x=2.2, shots=4096, particle_kg=m_e):
    """Rescale a single set of 32 Aer fits. x = R_in / r_g, r_g = GM/c².

    The proper width stays at 4 r_g as the source mass changes. This makes
    the matrix shape and shot probabilities invariant at fixed x. The default
    test particle has electron mass, with charge and spin omitted.
    """
    if not all(isfinite(v) and v > 0 for v in (mass_solar, particle_kg)):
        raise ValueError("Both masses must be finite and positive.")
    if (x, shots) not in _archive():
        raise ValueError("Choose x from 2.2 to 10 in steps of 0.2 and shots 256, 1024 or 4096.")
    row = _archive()[x, shots]
    rg = GM_SUN * mass_solar / c**2
    # In the archived run, m M² E = 25 E. It is the eigenvalue of
    # (-d²/d(s/r_g)² + (r_g/R)³)/2 and carries no units.
    factor = PARTICLE * SOURCE**2 * hbar**2 / (particle_kg * rg**2 * electron_volt)
    energies = (factor * float(row[key]) for key in ("flat", "exact", "ideal", "median", "p10", "p90"))
    return Shell(mass_solar, x, shots, (WIDTH/SOURCE) * rg / 1000, *energies)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mass_solar", type=float, nargs="?", default=10.)
    parser.add_argument("--x", type=float, default=2.2)
    parser.add_argument("--shots", type=int, default=4096)
    parser.add_argument("--particle-kg", type=float, default=m_e)
    result = shell(**vars(parser.parse_args()))
    print(f"R_in/r_g = {result.x:g}, width = {result.width_km:.9g} km, {result.shots} shots per setting")
    print(f"Grid {result.exact:.9e} eV, ideal VQE {result.ideal:.9e} eV")
    print(f"Aer median {result.median:.9e} eV, P10–P90 [{result.p10:.9e}, {result.p90:.9e}] eV")
