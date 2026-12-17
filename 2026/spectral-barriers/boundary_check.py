"""Numerical checks of the separated boundary prescription at archived radial probes.

See Destounis, Cardoso & Hintz, preprint 2610.07142, Eqs. (9)–(10), (23)–(24).
M=1, Q=0.4, m=2, spin description -1, contour tilt 0.85 throughout.
Read-only. Repeated query points count once per probe, independent of shot count.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def check(root, batch):
    data = root / "data"
    probes = pd.read_csv(data / f"{batch}_counts.csv.gz", float_precision="round_trip")
    runs = pd.read_csv(data / f"{batch}_runs.csv", float_precision="round_trip")
    radial = probes.loc[probes.op == "R"].merge(runs[["id", "spin"]], how="left",
                                                on="id", validate="many_to_one")
    a = radial.spin.to_numpy()
    z = (radial.re + 1j * radial.im).to_numpy()
    lam = (radial.lr + 1j * radial.li).to_numpy()
    q, eta = .4, .85
    rp = 1 + np.sqrt(1 - a*a - q*q)
    c = rp * (1 + 1j * eta)

    # After removing the outgoing term the competing exponential on r=rp+c*v
    # has modulus exp(2 Im(z*r)), so Im(z*c)/rp should be positive.
    growth = z.imag + eta * z.real

    # h is affine in v. Project its complex zero onto v >= 0.
    dh = 2 * z * q / (1 - q*q)
    h0 = dh * (rp - q*q) + 1.5j/q - 1j * lam
    h1 = c * dh
    if np.any(np.abs(h1) == 0):
        raise ValueError("Check assumes a nonzero frequency and charge")
    v = np.maximum(0, -(h0 / h1).real)
    hmin = np.abs(h0 + v * h1)

    # The other Frobenius exponent, with Delta'(rp)=2*(rp-1).
    rho = -1 - 1j * (2*a - (rp**2 + a*a) * z) / (rp - 1)
    margins = np.array([growth.min(), hmin.min(), np.abs(rho.imag).min()])
    if not (np.all(np.isfinite(margins)) and np.all(margins > 0)):
        raise ValueError(f"{batch} has a nonpositive or nonfinite margin")
    if len(radial) != 50 * len(runs):
        raise ValueError("Unexpected radial probe count")
    return len(radial), margins


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=HERE / "crosscheck")
    args = parser.parse_args()
    print("batch    probes   min(Im z + eta Re z)      min |h|   min |Im rho|")
    for batch in ("main", "transfer"):
        count, margins = check(args.root, batch)
        print(f"{batch:8s} {count:6d}  {margins[0]:21.9f} {margins[1]:12.9f} {margins[2]:14.9f}")
