# SPDX-License-Identifier: AGPL-3.0-only
"""Measure a greybody factor by propagating a packet through a radial barrier.

    python further/wave_packet.py --out results/wave_packet.csv

Use the real scalar potential U from scattering.py. With x = r_*/M and
w = M omega, the stationary waves satisfy (-d_x^2 + U) u = w^2 u. This
suggests a scattering experiment on a position register. Give H = -d_x^2 + U
an auxiliary evolution parameter tau. A free packet travels at 2w in tau.
This does not describe the physical time evolution of a relativistic field.

Launch from negative x, where U falls exponentially. For a real potential
and equal asymptotic wave numbers, conservation of the Wronskian of left-
and right-incident solutions gives equal transmissions. This lets us compare
with scattering.scatter, which sends the wave in from positive x.

One step is a Qiskit circuit. The long evolution uses the identical diagonal
phases and FFTs on a classical statevector. We supply the incident packet
and the potential, with no Hawking temperature or transmission as input.
The outgoing weight measures a transmission averaged over the packet's
finite bandwidth. The reference column independently integrates the ODE.

For the narrow packets, all six absolute differences from the ODE averages
are below 1.13e-5. A small absolute error can still matter. At w=.12 and
ell=2, x0=-480 gives 3.47503e-7 versus the ODE average 3.46745e-7. Moving
the initial packet from six to eight widths away gives 3.46675e-7. Try

    run(.12, 2, qubits=12, length=4096., sigma=80., x0=-640.,
        dt=.25, tau=5500., case="tail-check")

This sensitivity to the initial Gaussian tail limits the useful precision
of that channel. The initial state extends a little way through the barrier.

On the 11-qubit w=.12, ell=0 grid with dt=.25, one step compiled using
Qiskit 2.2.3 transpile(..., basis_gates=["cx", "u"], optimization_level=0)
uses 6,388 CX gates. Literal repetition for 11,000 steps would require
70,268,000 CX gates before preparation, routing or gate cancellation.
This illustrates why the long runs use FFTs.

References
    Boonserm & Visser, https://arxiv.org/abs/0806.2209, Eqs. (3)-(5).
    Kassal et al., https://arxiv.org/abs/0801.2986, split-operator method.
"""

import argparse
import csv
from functools import lru_cache
from numbers import Integral
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import DiagonalGate, QFTGate
from scipy.special import roots_hermitenorm

if __package__:
    from . import scattering
else:
    import scattering


def _positive(**values):
    for name, value in values.items():
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")


def _integer(name, value, minimum):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


def packet(w=.12, qubits=11, length=2048., sigma=40., x0=-240.):
    """Return x, signed wave numbers k and a normalized statevector.

    Position label i stores x_i = (i - N/2) dx, N=2^qubits. Keep the
    periodic endpoint just once. The Gaussian probability density has
    standard deviations sigma in x and 1/(2 sigma) in k on the full line.
    """
    _integer("qubits", qubits, 1)
    _positive(w=w, length=length, sigma=sigma)
    n = 1 << int(qubits)
    dx = length / n
    if not -length/2 < x0 < length/2:
        raise ValueError("the packet center must lie in the box")
    if w >= np.pi / dx:
        raise ValueError("carrier exceeds the grid's Nyquist frequency")
    x = dx * (np.arange(n) - n//2)
    k = 2*np.pi*np.fft.fftfreq(n, d=dx)
    psi = np.exp(-((x - x0) / (2*sigma))**2 + 1j*w*x)
    norm = np.linalg.norm(psi)
    if norm == 0:
        raise ValueError("packet is too narrow for this grid")
    return x, k, psi / norm


def phases(x, k, ell, dt):
    """Potential half-step and kinetic full-step, in register order."""
    _integer("ell", ell, 0)
    _positive(dt=dt)
    if np.ndim(x) != 1 or np.shape(x) != np.shape(k):
        raise ValueError("position and frequency arrays must have matching shapes")
    h = np.exp(-.5j * dt * scattering.potential(x, ell))
    f = np.exp(-1j * dt * np.square(k))
    return h, f


def step(psi, h, f):
    """Second-order symmetric splitting with local error O(dt^3).

    NumPy's forward and inverse FFT normalization factors cancel. The
    choice of origin in x also cancels around the diagonal kinetic phase.
    """
    return h * np.fft.ifft(f * np.fft.fft(h * psi))


def step_circuit(h, f):
    """Return one step as Qiskit gates, for an already prepared register.

    Qiskit's QFT has the positive exponent, so the first transform is its
    inverse. Generic diagonal synthesis and state preparation can be costly.
    The circuit spells out a simulation algorithm, with no speedup claimed.
    Compare states up to global phase using Statevector.equiv. For a small
    test register, Operator(qc).data @ psi also checks the overall phase.
    """
    if np.ndim(h) != 1 or np.shape(h) != np.shape(f) or len(h) < 2:
        raise ValueError("expected two vectors of equal length")
    bits = len(h).bit_length() - 1
    if 2**bits != len(h):
        raise ValueError("phase vector length must be a power of two")
    qc = QuantumCircuit(bits)
    half = DiagonalGate(h)
    kinetic = DiagonalGate(f)
    qft = QFTGate(bits)
    qc.append(half, range(bits))
    qc.append(qft.inverse(), range(bits))
    qc.append(kinetic, range(bits))
    qc.append(qft, range(bits))
    qc.append(half, range(bits))
    return qc


def evolve(psi, h, f, steps):
    """Repeat the split step with FFTs, returning the final amplitudes."""
    _integer("steps", steps, 0)
    for _ in range(steps):
        psi = step(psi, h, f)
    return psi


def quadrature(w, ell, sigma=40., nodes=16):
    """Return k, normal weights and independent ODE transmission values.

    A unit normal variable y gives k=w+y/(2 sigma). Integrate its Gaussian
    weight with Gauss-Hermite quadrature. This check is intended for narrow
    incident packets. A substantial negative-k tail needs a different setup.
    """
    _positive(w=w, sigma=sigma)
    _integer("nodes", nodes, 2)
    _integer("ell", ell, 0)
    y, weights = roots_hermitenorm(nodes)
    k = w + y / (2*sigma)
    if 2*sigma*w < 8 or k[0] <= 0:
        raise ValueError("use a narrower frequency window to isolate positive k")
    values = np.array([scattering.scatter(q, ell, rtol=1e-10)[0] for q in k])
    return k, weights / weights.sum(), values


@lru_cache(maxsize=128)
def packet_reference(w, ell, sigma=40., nodes=16):
    """Mean of the stationary transmission over the incoming spectrum."""
    _, weights, values = quadrature(w, ell, sigma, nodes)
    return float(weights @ values)


def run(w, ell, *, qubits=11, dt=.5, length=2048., sigma=40., x0=-240.,
        tau=None, case="base"):
    """Evolve one packet and diagnose boundary and separation errors.

    The default stopping time moves an unimpeded packet through 660 units.
    For other boxes or spreads, verify the outgoing packets have ample room.
    The central and edge populations are diagnostics, not error bounds.
    """
    _positive(w=w, dt=dt)
    _integer("ell", ell, 0)
    tau = 330/w if tau is None else tau
    _positive(tau=tau)
    x, k, psi = packet(w, qubits, length, sigma, x0)
    if 2*sigma*w < 8:
        raise ValueError("use a narrower frequency window to isolate positive k")
    if length <= 192 or not -length/2+6*sigma <= x0 <= -6*sigma:
        raise ValueError("allow at least six initial widths on either side of x0")
    if w + 8/(2*sigma) >= np.pi * len(x) / length:
        raise ValueError("use a finer grid to resolve the incident spectrum")
    # Keep total propagation time fixed under dt refinement.
    steps = max(1, round(tau / dt))
    dt = tau / steps
    h, f = phases(x, k, ell, dt)
    edge_indices = np.flatnonzero(abs(x) >= length/2 - 64)

    def edge_mass(state):
        y = state[edge_indices]
        return float(np.vdot(y, y).real)

    edge = edge_mass(psi)
    for _ in range(steps):
        psi = step(psi, h, f)
        edge = max(edge, edge_mass(psi))

    # Measuring the most significant bit selects a half of this centered
    # position grid. Count both sides to check unitarity without rescaling.
    p = abs(psi)**2
    transmitted = float(p[x >= 0].sum())
    reflected = float(p[x < 0].sum())
    center = float(p[abs(x) < 32].sum())
    plane = scattering.scatter(w, ell)[0]
    weighted = packet_reference(w, ell, sigma)
    return dict(case=case, w=w, ell=ell, qubits=qubits, length=length, sigma=sigma,
                x0=x0, tau=tau, dt=dt, steps=steps, transmitted=transmitted,
                reflected=reflected, plane=plane, weighted=weighted, edge=edge,
                center=center, norm_error=abs(transmitted + reflected - 1))


def sweep():
    """Compare step, grid and box changes one at a time, then halve bandwidth."""
    for w in (.12, .30):
        for ell in (0, 1, 2):
            yield run(w, ell)
            yield run(w, ell, dt=.25, case="fine")
            yield run(w, ell, qubits=12, case="grid")
            yield run(w, ell, qubits=12, length=4096., case="wide")
            # Double the distances and travel time to fit the longer packet.
            yield run(w, ell, qubits=12, length=4096., dt=.25, sigma=80.,
                      x0=-480., tau=660/w, case="narrow")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/wave_packet.csv"))
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    records = list(sweep())
    with args.out.open("w", newline="", encoding="ascii") as output:
        writer = csv.DictWriter(output, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(f"{len(records)} runs saved to {args.out}")
    print("Maximum norm drift", max(row["norm_error"] for row in records))
    print("Maximum edge population", max(row["edge"] for row in records))
