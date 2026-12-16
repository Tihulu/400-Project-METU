"""GW150914 220 cross-check. See SECOND_EVENT.md for conventions and the source."""
import argparse
import csv
from pathlib import Path
import sys

from ringdown import check_depth, classical, energy, physical, variational

# Table II, last two columns, on the GW150914 row. Redshift is already included.
MASS_DET, SPIN = 67.3, 0.67
SEED = 0.5 - 0.085j
OUTPUT = Path(__file__).resolve().parent / "experiments" / "second_event.csv"
DOI = "10.1103/PhysRevD.103.124041"
PARAMETERS = ("u", "v", "w", "p", "q", "r")


def compute():
    """Run one deterministic eight-parameter fit, then evaluate the comparators."""
    z, angles, residual, result, path = variational(SPIN, SEED)
    f, _, tau = physical(z, MASS_DET)
    ref = classical(SPIN, 0)
    f_ref, _, tau_ref = physical(ref, MASS_DET)
    deep = check_depth(SPIN, SEED, N=256, L=16)
    if abs(ref - deep) > 1e-8 or abs(z - ref) > 1e-7 or not result.success:
        raise ArithmeticError((ref, deep, z, result.message))
    if len(path) != result.nit + 1 or tuple(path[-1]) != tuple(result.x):
        raise ArithmeticError("Unexpected BFGS iteration history")
    # First two columns after the event name. Equal-tail intervals are marginal.
    observations = [
        ("f", "Hz", 244.8, 257.6, 274.6, f_ref, f),
        ("tau", "ms", 3.54, 4.49, 5.58, tau_ref, tau),
    ]
    rows = []
    for key, unit, low, median, high, ref_value, fit_value in observations:
        rows.append(dict(
            event="GW150914", mode=220, mass=MASS_DET, spin=SPIN, model="pSEOBNR",
            quantity=key, unit=unit, low=low, median=median, high=high,
            ref=ref_value, vqe=fit_value, doi=DOI, table="II",
            credible_level=0.90, simulator="Qiskit Statevector", qubits=2,
            optimizer="BFGS", shots=0, seed_u=SEED.real, seed_v=-SEED.imag,
            u_ref=ref.real, v_ref=-ref.imag, u_vqe=z.real, v_vqe=-z.imag,
            abs_error=abs(z - ref), deep_error=abs(deep - ref), loss=residual,
            nit=result.nit, nfev=result.nfev, status=result.status,
            **dict(zip(PARAMETERS, angles, strict=True))
        ))
    return rows, path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", action="store_true",
                        help="Print all BFGS iterates as CSV instead of saving the summary.")
    args = parser.parse_args()
    rows, path = compute()
    if args.history:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(["iteration", "Re_z", "minus_Im_z", *PARAMETERS, "energy"])
        for i, x in enumerate(path):
            writer.writerow([i, *x, energy(x, SPIN)])
        return
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row["event"], row["quantity"], row["unit"],
              "qnm", row["ref"], "VQE", row["vqe"])


if __name__ == "__main__":
    main()
