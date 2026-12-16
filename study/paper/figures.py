"""Rebuild both paper figures with NumPy and Matplotlib.

From study/paper, run python figures.py. An optional CSV argument overrides
the default dataset path. All figures are written beside this script.
"""
from pathlib import Path
import argparse
from itertools import product
from functools import reduce

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "further" / "PHYS400-39-radius.csv"
INK, BLUE, RUST, GRID = "#162e44", "#006e77", "#b5471d", "#dce3e6"
plt.rcParams.update({
    "font.size": 8, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.linewidth": .65,
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.titleweight": "bold", "axes.titlesize": 8.7,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.titlepad": 8, "legend.frameon": False,
})


def kinetic(n, pairs):
    """Build the Fourier and Pauli operators independently."""
    j = np.arange(4)
    d = (j - 2) * np.sqrt(np.pi / 8)
    f = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    b = f.conj().T @ np.diag(d**2) @ f
    eye, x = np.eye(2), np.array([[0, 1], [1, 0]])
    bp = np.pi/16 * (3*np.eye(4) + np.kron(x, eye) + 2*np.kron(eye, x)
                     + 2*np.kron(x, x))
    np.testing.assert_allclose(b, bp, atol=1e-15, rtol=0)
    k = sum(reduce(np.kron, [eye]*i + [b] + [eye]*(n-i-2))
            for i in pairs) / 2
    signs = np.array(list(product([1, -1], repeat=n)))
    costs = sum((3 + signs[:, i] + 2*signs[:, i+1]
                 + 2*signs[:, i]*signs[:, i+1])//2 for i in pairs)
    np.testing.assert_allclose(np.linalg.eigvalsh(k), np.sort(costs)*np.pi/16,
                               atol=4e-15, rtol=0)
    assert costs.min() == (1 if n == 4 else 0)
    assert np.count_nonzero(costs == costs.min()) == 1
    assert np.array_equal(signs[costs.argmin()], [1, -1]*(n//2))
    return k, np.bincount(costs, minlength=13)


def panel(ax, title):
    ax.set_title(title, loc="left")
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def registers(ax, n, pairs, height, color):
    places = np.linspace(.65, 5.85, n) if n == 4 else np.array(
        [.25, 1.33, 2.71, 3.79, 5.17, 6.25])
    ax.text(3.25, height+.71, "Shared pairs" if n == 4 else "Independent pairs",
            color=color, ha="center", weight="bold")
    for j, i in enumerate(pairs):
        a, b = places[i], places[i+1]
        ax.plot([a, b], [height, height], color=color, lw=1.5)
        penalty = 1 if n == 4 and j == 1 else 0
        ax.text((a+b)/2, height-.53, rf"$B_{{{'xyz'[j]}}}$" + f" = {penalty}",
                ha="center", va="center", fontsize=7.6, color=INK)
    for i, x in enumerate(places):
        ax.add_patch(Circle((x, height), .265, fc="white", ec=color, lw=1.3, zorder=3))
        ax.text(x, height, "−" if i % 2 else "+", color=color, ha="center",
                va="center", fontsize=10, weight="bold", zorder=4)


def spectra(c4, c6):
    fig = plt.figure(figsize=(6.55, 1.94))
    a = fig.add_axes([.01, .07, .38, .77])
    a.set_title("(a)  Ground-state signs", loc="left")
    a.set(xlim=(-.25, 6.75), ylim=(-.67, 3.16), aspect="equal")
    a.set_axis_off()
    registers(a, 4, [0,1,2], 2.13, BLUE)
    registers(a, 6, [0,2,4], .12, RUST)
    b = fig.add_axes([.49, .212, .494, .63])
    panel(b, "(b)  Full spectrum of the kinetic operator")
    for h, dx, col, label in [(c4, -.19, BLUE, "4 qubits"), (c6, .19, RUST, "6 qubits")]:
        b.bar(np.arange(13)+dx, h, width=.36, color=col, label=label)
    b.set(xlim=(-.62, 12.62), xticks=np.arange(13), ylim=(0, 13),
          yticks=np.arange(0, 13, 3), xlabel=r"Eigenvalue of $K$ in units of $\pi/16$",
          ylabel="Number of states")
    b.legend(loc="upper right", borderpad=.15, handlelength=1.2)
    fig.savefig(HERE / "registers.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def scan(k, data):
    d = np.genfromtxt(data, names=True, delimiter=",")
    r, v, err = d["r"], d["vqe"], d["abs_error"]
    np.testing.assert_allclose(r, np.arange(1, 40)/10, rtol=0, atol=1e-15)
    scale = lambda r, m: .5 * (1 + m/(2*r))**.25
    np.testing.assert_allclose(scale(r, 5), d["s"], rtol=0, atol=1e-15)
    dense = np.array([np.linalg.eigvalsh(k * s)[0] for s in d["s"]])
    np.testing.assert_allclose(dense, d["dense"], rtol=0, atol=3e-15)
    np.testing.assert_allclose(dense, scale(r, 5)*np.pi/16, rtol=0, atol=3e-15)
    # The CSV stores the residual before decimal rounding of each energy.
    np.testing.assert_allclose(abs(v - d["dense"]), err, rtol=0, atol=2e-16)
    assert err.min() > 0 and err.max() < 4.59e-13
    print(f"{len(r)} fits, {int(sum(d['evaluations']))} energy evaluations")
    print(f"Median residual {np.median(err):.6g}, max {err.max():.6g} at r={r[err.argmax()]}")
    fig = plt.figure(figsize=(6.55, 2.15))
    a = fig.add_axes([.082, .2, .382, .651])
    b = fig.add_axes([.605, .2, .379, .651])
    panel(a, "(a)  Ground energy")
    panel(b, "(b)  Absolute VQE residual")
    grid = np.linspace(.1, 3.9, 500)
    a.plot(grid, scale(grid, 5)*np.pi/16, color=BLUE, lw=1.6, label=r"Exact, $M=5$")
    a.scatter(r, v, s=12, edgecolors=RUST, facecolors="white", linewidths=.9,
              label="VQE", zorder=3)
    a.axhline(np.pi/32, color=INK, ls="--", lw=.9, label=r"Exact, $M=0$")
    a.set(ylim=(.09, .232), yticks=[.10, .13, .16, .19, .22],
          ylabel="Energy (model units)")
    a.legend(loc="upper right", handlelength=2.1, borderpad=.1, fontsize=7.5)
    b.set(yscale="log", ylim=(1e-15, 1e-12), ylabel=r"$|E_{\rm VQE}-E_{\rm dense}|$")
    b.vlines(r, 1e-15, err, color="#a6c2c6", lw=.78)
    b.scatter(r, err, s=10, color=BLUE, linewidths=0, zorder=3)
    q = np.argmax(err)
    b.scatter(r[q], err[q], s=17, color=RUST, linewidths=0, zorder=4)
    b.text(r[q]+.15, err[q], r"$4.59\times 10^{-13}$", color=RUST, va="center")
    for ax in [a, b]:
        ax.set(xlim=(0, 4), xticks=[0, 1, 2, 3, 4], xlabel=r"Radius parameter $r$")
    fig.savefig(HERE / "scan.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, default=DATA, nargs="?")
    args = parser.parse_args()
    k4, hist4 = kinetic(4, [0,1,2])
    _, hist6 = kinetic(6, [0,2,4])
    spectra(hist4, hist6)
    scan(k4, args.csv)

