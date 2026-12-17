"""Recompute the reported counts, errors, gate totals and uncertainty from the archive."""
import argparse
from hashlib import sha256
from math import sqrt, log
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

BASE = Path(__file__).resolve().parent / "crosscheck"
DATA = BASE / "data"
equal = np.testing.assert_array_equal
close = np.testing.assert_allclose


def read(name):
    return pd.read_csv(DATA / name, float_precision="round_trip")


def references(batch):
    if batch == "main":
        d = pd.concat([read("kn.csv"), read("extra_kn.csv")])
        return {(r.a, r.b): (complex(r.re, r.im), complex(r.lam_re, r.lam_im))
                for r in d.itertuples() if r.n == 64 and r.s == -1}
    return {(r.spin, r.sign): (complex(r.re, r.im), complex(r.lr, r.li))
            for r in read("transfer_ref.csv").itertuples() if r.n == 64}


def check_batch(batch, total, repeats, first, tag, resample):
    runs = read(batch + "_runs.csv")
    probes = read(batch + "_counts.csv.gz")
    group = "arm" if batch == "main" else "policy"
    strata = [group, "spin", "sign"]
    equal(runs.id, np.arange(total))
    equal(runs.groupby(strata).size(), repeats)
    equal(np.sort(runs.seed), np.repeat(np.arange(first, first + repeats), total // repeats))
    equal(runs.duplicated(["arm", "spin", "sign", "seed"]).sum(), 0)
    equal(probes.id, np.repeat(np.arange(total), 100))
    equal(probes.step, np.tile(np.repeat(np.arange(10), 10), total))
    equal(probes.op, np.tile(np.repeat(["A", "R"], 5), total * 10))
    equal(probes["index"], np.tile(np.arange(5), 20 * total))
    equal(probes.clicks.between(0, 64), True)
    equal(probes.clicks, probes.clicks.astype(int))
    equal(probes.shots, 64)
    equal(runs.shots, 64)
    equal(probes.cx, (118 * probes.degree - 6) * probes.shots)
    equal(probes.groupby("id").cx.sum(), runs.cx)
    for op, col in [("A", "angular_cx"), ("R", "radial_cx")]:
        equal(probes[probes.op == op].groupby("id").cx.sum(), runs[col])
    print(f"{batch}: {total:,} searches, {probes.shots.sum():,} shots, "
          f"{probes.clicks.sum():,} clicks, {probes.cx.sum():,} logical CNOTs")
    refs = references(batch)
    z = runs.re.to_numpy() + 1j * runs.im.to_numpy()
    u = runs.lr.to_numpy() + 1j * runs.li.to_numpy()
    keys = list(zip(runs.spin, runs.sign))
    Z, U = np.array([refs[k] for k in keys]).T
    opposite = np.array([refs[a, -s][0] for a, s in keys])
    ez, eu = abs(z - Z) / abs(Z), abs(u - U) / abs(U)
    close(ez, runs.freq_err, atol=1e-14)
    close(eu, runs.lambda_err, atol=1e-14)
    bad = abs(z - opposite) < abs(z - Z)
    equal(bad, runs.opposite)
    for name, tol in [("hit", 0.01), ("strict", 0.001)]:
        equal((np.maximum(ez, eu) <= tol) & ~bad, runs[name])
    cells = read(batch + "_cells.csv").set_index(strata).sort_index()
    sums = runs.groupby(strata)[["hit", "strict", "opposite"]].sum()
    equal(sums.index.to_list(), cells.index.to_list())
    equal(sums.to_numpy(), cells[["hit", "strict", "bad"]].to_numpy())
    close([binomtest(int(k), repeats).proportion_ci(method="wilson") for k in sums.hit],
          cells[["lo", "hi"]].to_numpy(), atol=1e-14)
    if resample:
        sys.path.insert(0, str(BASE))
        from trial import trajectory
        counts = probes.clicks.to_numpy().reshape(total, 100)
        for r in runs.itertuples(index=False):
            zz, uu, ca, cr, history = trajectory(r.arm, r.spin, r.sign, r.seed, 64, tag)
            equal([h[-3] for h in history], counts[r.id])
            close([zz, uu], [z[r.id], u[r.id]], rtol=0, atol=1e-14)
            equal([ca, cr], [r.angular_cx, r.radial_cx])
        print(f"{batch}: all {100 * total:,} probe counts regenerated")
    return runs


def intervals(t):
    print("Change in percentage points, normal interval, simultaneous Hoeffding interval")
    for label, sample in [("Pooled", t), ("Gravity", t[t.sign == 1]), ("EM", t[t.sign == -1])]:
        for name in ["hit", "strict"]:
            g = sample.groupby(["policy", "spin", "sign"])[name]
            means = g.mean().unstack("policy")
            totals = sample.groupby("policy")[name].sum()
            diff = (totals.hybrid - totals.baseline) * 100 / (len(sample) // 2)
            h = 196 * sqrt((g.var(ddof=1) / g.size()).sum()) / len(means)
            m = 100 * sqrt(log(240) / (len(sample) // 2))
            print(f"{label:8s} {name:6s} {diff:+6.2f}  [{diff-h:+6.2f}, {diff+h:+6.2f}]"
                  f"  [{diff-m:+6.2f}, {diff+m:+6.2f}]")


def diagnostics():
    # Compute each per-case floor before taking its median.
    b = read("basis_scan.csv").query("n == 256 and shift == 0.01").copy()
    close(b.x, b.smallest / 16)
    close(b.cx_floor, (2 * 256 * 255) * np.pi / (4 * np.arcsin(b.x)))
    print(b.groupby("method")[["x", "overlap", "cx_floor"]].median().to_string())
    d = read("contrast.csv.gz")
    close(d.contrast, d.ref_p - d.offset_p, atol=1e-14)
    first = d[(d.n == 256) & (d.contrast >= 0.10)].groupby(["method", "sign", "spin"]).degree.min()
    print("First sampled degrees reaching signed contrast 0.10 at n=256")
    print(first.groupby(["method", "sign"]).agg(["size", "min", "max"]).to_string())
    c = read("classical.csv").query("n == 8 and l == 4")
    equal(len(c), 60)
    equal(c.groupby(["spin", "sign"]).size(), 5)
    equal(c.success, True)
    equal(c.hit, 1)
    print(f"Classical median {c.ms.median():.6f} ms, worst relative error in z {c.freq_err.max():.6g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resample", action="store_true", help="regenerate every count from its seed")
    args = parser.parse_args()
    records = (BASE / "SHA256SUMS").read_text().splitlines()
    for line in records:
        digest, name = line.split(maxsplit=1)
        if sha256((BASE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {name}")
    print(f"Verified {len(records)} archived files")
    s = check_batch("main", 1728, 24, 12001, 7320, args.resample)
    print(s.groupby("arm")[["hit", "strict", "opposite"]].sum().to_string())
    t = check_batch("transfer", 1152, 48, 13001, 7321, args.resample)
    print(t.groupby(["policy", "sign"]).agg({"hit":"sum", "strict":"sum", "opposite":"sum", "cx":"mean"}))
    costs = t.groupby("policy").cx.mean()
    print(f"Relative change in modelled CNOTs: {costs.hybrid/costs.baseline - 1:+.4%}")
    intervals(t)
    diagnostics()


if __name__ == "__main__":
    main()
