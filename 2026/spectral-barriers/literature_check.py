"""Recompute classical Kerr–Newman roots and compare against a printed table.

Run python literature_check.py [path/to/crosscheck] [--out FILE].
Source for comparison only: Destounis, Cardoso & Hintz, preprint 2610.07142,
Table 5, p. 11, cases 1 and 2, negative spin description, l=m=2.
"""
import argparse
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def run_grid(root):
    if not (root / "operators.py").is_file():
        raise FileNotFoundError("Pass the directory containing the archived operators.py")
    sys.path.insert(0, str(root.resolve()))
    from operators import angular, knroot

    # Each branch starts from one approximate RN frequency at zero spin.
    # No published target enters the root solver or its continuation path.
    for branch, freq in [(1, .38-.09j), (-1, .48-.095j)]:
        for spin in (0., .1, .2, .3, .4, .5, .55, .6):
            freq, calls, ok, residual = knroot(spin, .4, -1, branch, 64, 13, .85, freq)
            lam = angular(freq, spin, .4, -1, branch, 13)
            yield dict(spin=spin, branch=branch, z_re=freq.real, z_im=freq.imag,
                       lambda_re=lam.real, lambda_im=lam.imag,
                       calls=calls, converged=bool(ok), residual=residual)


def compare(rows):
    # Table 5, entries transcribed to their indicated precision.
    tabulated = {
        (.2, 1): (.409918268-.088613263j, 4.167148221+.017880575j),
        (.2, -1): (.515048591-.095571407j, -4.179676202-.012800451j),
        (.6, 1): (.5182791234-.0825427610j, 3.9370634668+.049552657j),
        (.6, -1): (.6267598372-.0878857714j, -4.0059969837-.0315888614j),
    }
    for row in rows:
        key = row["spin"], row["branch"]
        if key in tabulated:
            z, lam = tabulated[key]
            dz = abs(complex(row["z_re"], row["z_im"]) - z)
            dl = abs(complex(row["lambda_re"], row["lambda_im"]) - lam)
            row.update(table_z_re=z.real, table_z_im=z.imag,
                       table_lambda_re=lam.real, table_lambda_im=lam.imag,
                       abs_z_diff=dz, abs_lambda_diff=dl,
                       rel_z_diff=dz / abs(z), rel_lambda_diff=dl / abs(lam))
    return [r for r in rows if "abs_z_diff" in r]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=HERE / "crosscheck")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    rows = list(run_grid(args.root))
    checks = compare(rows)
    if args.out:
        with args.out.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=checks[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(f"{len(checks)} Table 5 comparisons over {len(rows)} continuation solves")
    for field in ("abs_z_diff", "abs_lambda_diff", "rel_z_diff", "rel_lambda_diff"):
        print(f"max {field} = {max(r[field] for r in checks):.6g}")
    # Reproduction threshold allows for rounding of all printed entries.
    if len(checks) != 4 or len(rows) != 16 or not all(r["converged"] for r in rows):
        raise RuntimeError("Unexpected continuation result")
    if not all(max(r["abs_z_diff"], r["abs_lambda_diff"]) < 1e-9 for r in checks):
        raise RuntimeError("Check differences against the printed reference values")


if __name__ == "__main__":
    main()
