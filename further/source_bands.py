# SPDX-License-Identifier: AGPL-3.0-only
"""Compare published electromagnetic data to Schwarzschild frequency scales.

From the project root run python further/source_bands.py [--json | --csv PATH].
The input rows and the photon transmission grid are local. Only stdlib is needed.
"""
import argparse
import csv
from functools import lru_cache
import json
from math import expm1, isfinite, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
C, H, GM_SUN = 299792458., 6.62607015e-34, 1.3271244e20
UNIT_HZ = {"GHz": 1e9, "Hz": 1., "keV": 1.602176634e-16 / H}
SYSTEMS = {
    "v404": ("V404 Cyg", 9., "https://arxiv.org/abs/1004.5358"),
    "cygnus": ("Cygnus X-1", 21.2, "https://arxiv.org/abs/2102.09091"),
    "gaia": ("Gaia BH3", 32.7, "https://arxiv.org/abs/2404.10486"),
    "sgr": ("Sgr A*", 4.297e6, "https://arxiv.org/abs/2112.07478"),
    "m87": ("M87*", 6.5e9, "https://arxiv.org/abs/1906.11243"),
}
HYNES = "https://doi.org/10.1111/j.1365-2966.2009.15419.x"
EHT = "https://doi.org/10.3847/2041-8213/ac6675"
REFERENCES = {
    "H3": HYNES, "H4": HYNES, "E2": EHT, "EQ": EHT, "EF": EHT,
    "F2": "https://arxiv.org/pdf/astro-ph/9910184#page=2",
    "R2": "https://doi.org/10.1088/0004-637X/736/1/63",
    "A": "https://www.astronomerstelegram.org/?read=16832",
    "C1": "https://arxiv.org/abs/2406.07602",
    "M": "https://doi.org/10.3847/2041-8213/ab0e85",
}


@lru_cache(maxsize=1)
def peak_w():
    """Photon number per linear frequency, including the spin-1 barrier."""
    with (HERE / "photon_barrier.csv").open(encoding="utf-8") as f:
        grid = ((float(r["w"]), float(r["weight"])) for r in csv.DictReader(f))
        return max(grid, key=lambda a: a[1] / expm1(8*pi*a[0]))[0]


def peak_hz(mass_solar):
    if not isfinite(mass_solar) or mass_solar <= 0:
        raise ValueError("Mass must be finite and positive")
    return peak_w() * C**3 / (2*pi*GM_SUN*mass_solar)


def records():
    """Observed rows. Point frequencies carry no assumed passband width.

    For integrated fluxes use the geometric midpoint for plotting only.
    Use the low edge to check thermal suppression across the entire band.
    """
    rows, seen = [], set()
    with (HERE / "observatory/sources.csv").open(encoding="utf-8", newline="") as f:
        for raw in csv.DictReader(f):
            r = dict(raw)
            name, mass, mass_url = SYSTEMS[r["source"]]
            peak = peak_hz(mass)
            scale = UNIT_HZ[r.pop("unit")]
            lo, nu, hi = (float(v)*scale if (v := r.pop(k)) else None
                          for k in ("low", "at", "high"))
            if (lo is None) != (hi is None) or (lo is not None and not 0 < lo < hi):
                raise ValueError("Invalid passband " + r["id"])
            if nu is None:
                nu = sqrt(lo*hi)
            for k in ("value", "minus", "plus"):
                r[k] = float(r[k]) if r[k] else None
            if (r["id"] in seen or not isfinite(nu) or nu <= 0
                    or (lo is not None and not lo <= nu <= hi)
                    or not isfinite(r["value"]) or r["value"] <= 0
                    or r["kind"] not in ("density", "upper", "sed", "band")
                    or bool(r["limit"]) != (r["kind"] == "upper" or r["ref"] == "C1")):
                raise ValueError("Invalid source row " + r["id"])
            seen.add(r["id"])
            # x=hν/kT. At x >> 1 use logs and never turn numerical underflow
            # into a physical zero or an observational upper limit.
            x = 8*pi*peak_w()*(lo or nu)/peak
            unit = "Jy/beam" if r["ref"] == "A" else (
                "Jy" if r["kind"] in ("density", "upper") else "W m⁻²")
            r.update(name=name, mass_solar=mass, mass_url=mass_url,
                     url=REFERENCES[r["ref"]], value_unit=unit, peak_hz=peak,
                     low_hz=lo, nu_hz=nu, high_hz=hi, ratio=nu/peak,
                     x_low=x, log10_occupation_low=(-x-log(-expm1(-x)))/log(10))
            rows.append(r)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--json", action="store_true")
    mode.add_argument("--csv", type=Path)
    args = parser.parse_args()
    data = records()
    if args.json:
        print(json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":")))
    elif args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    else:
        print(f"10 solar masses (model only)   {peak_hz(10):.4f} Hz")
        for r in data:
            print(f"{r['name']:12} {r['band']:18} {r['peak_hz']:10.5g} Hz  "
                  f"ν/ν*={r['ratio']:.4g}   {'<' if r['limit'] else ''}"
                  f"{r['value']:.5g} {r['value_unit']}")
