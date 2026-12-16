"""Check the model and make the two figures for Corrected-Radius-Scan.tex.

Run python 2022/paper/figures.py from the repository root with NumPy and
Matplotlib installed. Optionally pass the path to PHYS400-39-radius.csv.
To regenerate the statevector data use further/hawkingrad_fixed.py.
"""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator

ROOT = Path(__file__).resolve().parent
TEAL = "#006c72"
BLUE = "#375185"
RED = "#b34520"
GOLD = "#96631a"
INK = "#162c40"
GRAY = "#566777"
mpl.rcParams.update({
    "font.size": 8, "font.family": "DejaVu Sans", "axes.labelsize": 8,
    "mathtext.fontset": "dejavusans", "pdf.fonttype": 42, "axes.linewidth": .65,
    "axes.spines.right": False, "axes.spines.top": False, "axes.edgecolor": GRAY,
    "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK,
    "ytick.color": INK, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
})


def check(data):
    j = np.arange(4)
    F = np.exp(2j*np.pi*np.outer(j, j)/4) / 2
    P = F.conj().T @ np.diag((j-2)*np.sqrt(np.pi/8)) @ F
    I = np.eye(2)
    B = P @ P
    K = (np.kron(B, np.eye(4)) + np.kron(I, np.kron(B, I))
         + np.kron(np.eye(4), B)) / 2
    X = np.array([[0, 1], [1, 0]])
    np.testing.assert_allclose(B, np.pi/16*(3*np.eye(4) + np.kron(X, I)
                               + 2*np.kron(I, X) + 2*np.kron(X, X)), atol=1e-14)
    def score(a, b):
        return (3+a+2*b+2*a*b) / 2

    levels = sorted((sum(score(a, b) for a, b in zip(signs, signs[1:])), signs)
                    for signs in product([-1, 1], repeat=4))
    assert levels[0] == (1, (1, -1, 1, -1)) and levels[1][0] == 2
    np.testing.assert_allclose(np.linalg.eigvalsh(K),
                               np.array([v[0] for v in levels])*np.pi/16)
    r = np.arange(1, 40)/10
    s = .5*(1+5/(2*r))**.25
    A = s.cumprod()
    np.testing.assert_allclose(data["r"], r)
    for name, scale in (("fixed", s), ("dense", s), ("reset_only", 2*s),
                        ("half_only", A), ("old_loop", 2*A)):
        np.testing.assert_allclose(data[name], scale*np.pi/16, rtol=2e-12, atol=0)
    # The CSV rounds the three columns individually before writing.
    e = data["abs_error"]
    np.testing.assert_allclose(np.abs(data["vqe"] - data["dense"]), e,
                               atol=2e-16, rtol=0)
    print(f'{len(r)} fits, {int(data["evaluations"].sum())} evaluations.')
    print(f"Maximum absolute residual {e.max():.6g} at r = {r[e.argmax()]}")


def scan(data):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.30),
                               gridspec_kw={"width_ratios": [1.32, 1]})
    fig.subplots_adjust(left=.085, right=.985, bottom=.207, top=.855, wspace=.34)
    for ax, title in [(a, "(a)  Four operators"), (b, "(b)  Corrected VQE fits")]:
        ax.set_title(title, fontsize=8.5, loc="left", weight="bold", pad=6)
        ax.set(xlim=(0, 4), xticks=[0, 1, 2, 3, 4], xlabel="Input radius $r$")
        ax.grid(axis="y", color="#dce4e6", linewidth=.5)
        ax.set_axisbelow(True)
    r = data["r"]
    for name, label, c, ls in [
        ("old_loop", "Original loop", RED, "--"),
        ("half_only", "Halve only", GOLD, ":"),
        ("reset_only", "Reset only", BLUE, "-."),
        ("fixed", "Both corrections", TEAL, "-"),
    ]:
        a.plot(r, data[name], color=c, lw=1.6 if name == "fixed" else 1.25,
               ls=ls, label=label)
    a.set(ylabel="Exact minimum", ylim=(-.015, .475), yticks=np.arange(0, .5, .1))
    a.legend(frameon=False, loc="upper right", fontsize=7.1, handlelength=2.9,
             borderpad=.1, labelspacing=.24)
    b.scatter(r, data["abs_error"], s=10, color=TEAL, lw=0)
    b.set(yscale="log", ylim=(1e-15, 1e-12), ylabel=r"$|E_{\rm VQE}-E_{\rm dense}|$")
    b.yaxis.set_major_locator(FixedLocator([1e-15, 1e-14, 1e-13, 1e-12]))
    b.annotate("maximum", xy=(.8, data["abs_error"].max()), xytext=(1.68, 6.15e-13),
               va="center", color=INK, fontsize=7.3,
               arrowprops=dict(arrowstyle="->", color=GRAY, lw=.6))
    fig.savefig(ROOT/"radius.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def geometry():
    fig, a = plt.subplots(figsize=(3.28, 1.73))
    fig.subplots_adjust(left=.155, right=.96, bottom=.258, top=.95)
    def R(x):
        return x*(1+2.5/x)**2
    rho = np.geomspace(.15, 5, 400)
    a.axvline(2.5, color=GRAY, lw=.8, dashes=(3, 2))
    a.plot(rho, R(rho), color=BLUE, lw=1.4)
    for x, label, loc in [(.2, "0.2  →  36.45", (.46, 36.45)),
                          (1, "1  →  12.25", (1.22, 18.5)),
                          (2.5, "2.5  →  10", (2.95, 14.6))]:
        a.plot([x], [R(x)], "o", ms=3.8, color=RED if x!=2.5 else TEAL)
        a.text(*loc, label, fontsize=7.3, va="center",
               color=RED if x!=2.5 else TEAL, bbox=dict(fc="white", ec="none", pad=.6))
    a.set(xlim=(0, 5), ylim=(7, 42), yticks=[10, 20, 30, 40],
          xlabel=r"Isotropic radius $\rho$", ylabel="Areal radius $R$")
    a.set_axisbelow(True)
    a.grid(axis="y", lw=.5, color="#dce4e6")
    fig.savefig(ROOT/"geometry.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path,
                        default=ROOT.parents[1]/"further"/"PHYS400-39-radius.csv")
    args = parser.parse_args()
    table = np.genfromtxt(args.table, names=True, delimiter=",")
    check(table)
    scan(table)
    geometry()
