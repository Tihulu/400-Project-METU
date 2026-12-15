# SPDX-License-Identifier: AGPL-3.0-only
"""Digitize the six archived scans and test a conditional initial-point model.

Run with Python 3.12 and ../reproduction/requirements.txt. No archived cells
are executed. The PNGs are the only source of radial VQE readings. Cell
numbers are zero-based positions in the current notebook including its
license cell. The two shorter scans begin at r=1, so only four scans have
points below 1. Each scan is reconstructed from a fresh copy of the input.

CSV conventions
---------------
reference, reference_max     spectral endpoints of s_i K (blue operator)
loop_factor                   2 times the product of s_j up to step i
loop_min, loop_excited, loop_max   levels of loop_factor K
pixel_unit                    energy per pixel, not a statistical error bar
red                           estimated marker height in model energy units
latent_K, ratio               red / loop_factor, red / loop_min
*_2px                         size of a two-pixel change in the named units
fit, fit_residual             printed fit and red minus fit for full SLSQP Aer
seed_*                        predictions for a hypothetical fixed start only

Missing measurements stay blank. Do not interpret exported precision as
measurement precision. The fit, digitization, and synthetic sampler are
separate calculations. No historical radial shot count, angle set, optimizer
trace, or statevector is inferred directly from an image.
"""

from __future__ import annotations

import argparse
import ast
import base64
import csv
from hashlib import sha256
from io import BytesIO
import json
from math import pi, sqrt
from pathlib import Path
import re

import numpy as np
from PIL import Image
from scipy.ndimage import correlate

ROOT = Path(__file__).resolve().parents[1]
# Zero-based cell, optimizer, final evaluation stage, y-axis x pixel, left
# and right marker x pixels, tick spacing (energy), SHA256 prefix of PNG.
SCANS = (
    (3, "SLSQP", "statevector", 44, 59, 364, 0.10, "a18d8551f6b2c8fa"),
    (4, "SLSQP", "Aer",         51, 66, 370, 0.25, "cfa4da428a53d469"),
    (6, "SLSQP", "statevector", 50, 66, 370, 0.05, "ad79a07aed79a631"),
    (7, "SLSQP", "Aer",         44, 59, 364, 0.20, "5ee5869f73ce3c15"),
    (9, "SPSA",  "statevector", 44, 59, 364, 0.10, "ba9c9837ecd7bf56"),
    (10, "SPSA", "Aer",         44, 59, 364, 0.10, "9c5c80896375bb9f"),
)
# Transcribed from the legend of the archived fit (cell 5).
FIT_A, FIT_B, FIT_C = 0.8084019009231255, -0.06532242932811083, 0.25475747448117625
FIT_LIMIT = -FIT_C / FIT_B


def _cells(root, filename):
    return json.loads((Path(root) / filename).read_text(encoding="utf-8"))["cells"]


def _levels(cells):
    """Check all sixteen eigenvalues using the archived X-string literals."""
    src = next("".join(c["source"]) for c in cells if "Hp = ((" in "".join(c["source"]))
    block = src.split("Hp = ", 1)[1].split("\n\n", 1)[0]
    terms = re.findall(r"\(([0-9.]+)\)\s*\*\s*([IX](?:\s*\^\s*[IX]){3})", block)
    if len(terms) != 8:
        raise ValueError("Expected eight archived Pauli terms.")
    # All strings have a common X basis. Mask bits are ordered q3 ... q0.
    masks = [(float(c), int(re.sub("[^IX]", "", word).replace("I", "0").replace("X", "1"), 2))
             for c, word in terms]
    hp = [sum(c * (-1)**((i & mask).bit_count()) for c, mask in masks) for i in range(16)]

    j = np.arange(4)
    F = np.exp(2j * pi * np.outer(j, j) / 4) / 2
    P = F.conj().T @ np.diag((j - 2) * sqrt(pi/8)) @ F
    K = sum(np.kron(np.kron(np.eye(2**i), P @ P), np.eye(2**(2-i)))
            for i in range(3)) / 2
    X = np.array([[1]])
    for _ in range(4):
        X = np.kron(X, np.array([[1, 1], [1, -1]]) / sqrt(2))
    np.testing.assert_allclose(X.T @ K @ X, np.diag(hp) / 2, atol=1e-12, rtol=0)
    return np.array(hp) / 2


def _markers(cell, left, x0, x1, tick_step, digest, count):
    """Return tick calibration and colored marker centers in original pixels."""
    data, = [o["data"]["image/png"] for o in cell["outputs"] if "image/png" in o.get("data", {})]
    raw = base64.b64decode("".join(data))
    if not sha256(raw).hexdigest().startswith(digest):
        raise ValueError("The PNG changed. Recalibrate before digitizing.")
    rgb = np.asarray(Image.open(BytesIO(raw)).convert("RGB"), dtype=int)
    ticks = np.where(rgb[20:240, left-2, :].max(axis=1) == 0)[0][::-1] + 20
    slope, zero = np.polyfit(np.arange(len(ticks)) * tick_step, ticks, 1)
    y, x = np.ogrid[-3:4, -3:4]
    disk = (x*x + y*y < 11).astype(int)
    # The translucent legend reduces the red intensity of the first markers.
    red = (rgb[:, :, 0] - rgb[:, :, 1]).clip(min=0)
    red[25:61, :left+130] = np.minimum(255, 5*red[25:61, :left+130])
    legend_dot = red[25:61, left+15:left+23]
    legend_dot[rgb[25:61, left+15:left+23, 1] < 100] = 0
    red = correlate(red, disk)
    blue = correlate((rgb[:, :, 2] - rgb[:, :, 1]).clip(min=0), disk)
    for guess in np.rint(np.linspace(x0, x1, count)).astype(int):
        cx = int(guess - 1 + np.argmax(blue[75:232, guess-1:guess+2].max(axis=0)))
        cy = int(29 + np.argmax(red[29:232, cx]))
        if red[cy, cx] <= 4500:
            cy = None
        yield cx, cy, float(zero), float(1/abs(slope))


def _uniforms(seed, n):
    """MT19937-64, returning unsigned 64-bit draws scaled by 2**-64.

    NumPy's MT19937 uses a different word size. This explicit recurrence
    makes the comparison reproducible without a compiler or a legacy Aer.
    """
    mask, low = (1 << 64) - 1, (1 << 31) - 1
    state = [seed & mask]
    for i in range(1, 312):
        prev = state[-1]
        state.append((6364136223846793005 * (prev ^ (prev >> 62)) + i) & mask)
    for k in range(n):
        i = k % 312
        v = (state[i] & ~low) | (state[(i + 1) % 312] & low)
        z = state[(i + 156) % 312] ^ (v >> 1)
        if v & 1:
            z ^= 0xB5026F5AA96619E9
        state[i] = z
        z ^= (z >> 29) & 0x5555555555555555
        z ^= (z << 17) & 0x71D67FFFEDA60000
        z ^= (z << 37) & 0xFFF7EEE000000000
        z ^= z >> 43
        yield min(z / (1 << 64), 1 - 2**-53)


def _sample(probs, uniforms):
    cdf = np.cumsum(probs)
    cdf[-1] = 1.0
    return np.bincount(np.searchsorted(cdf, uniforms, side="right"), minlength=16)


def seed_check(root=ROOT):
    """Test two initialization ranges and a 1024-shot shared X measurement.

    The first Aer call in either loop precedes the in-loop reset of the
    optimizer random seed. Subsequent points are the relevant comparison.
    The archived Qiskit backend configuration and solver history are incomplete.
    """
    from qiskit.circuit.library import n_local
    from qiskit.quantum_info import Statevector

    shots = 1024
    draws = np.fromiter(_uniforms(50, shots), dtype=float)
    circuit = n_local(4, "ry", "cz", entanglement="full", reps=3)
    x_circuit = circuit.copy()
    x_circuit.h(range(4))  # Measure all the commuting terms in the X basis.
    spectrum = _levels(_cells(root, "hawkingradipytsim.ipynb"))

    def probabilities(theta):
        return Statevector(x_circuit.assign_parameters(theta)).probabilities()

    # Independent cross-check against the two saved oscillator eigenstate
    # histograms in the computational basis. Do not confuse these histograms
    # with the energy estimates from separate Pauli measurements.
    matches = 0
    for cell in _cells(root, "workingcopyofharmonicosc.ipynb"):
        output = "".join("".join(o.get("text", [])) for o in cell.get("outputs", []))
        if "'eigenstate': {" not in output:
            continue
        text = output.split("'optimal_point'", 1)[0]
        theta = np.zeros(16)
        angles = re.findall(r"θ\[(\d+)\]\): ([\-\d.e+]+)", text)
        if len(angles) != 16:
            raise ValueError("Incomplete oscillator parameters.")
        for i, angle in angles:
            theta[int(i)] = float(angle)
        amps = ast.literal_eval(text.split("'eigenstate': ", 1)[1].split(",\n    'eigenvalue'", 1)[0])
        saved = np.array([amps.get(f"{j:04b}", 0)**2 * shots for j in range(16)])
        probs = Statevector(circuit.assign_parameters(theta)).probabilities()
        matches += int(np.allclose(saved, _sample(probs, draws), atol=1e-10, rtol=0))
    if matches != 2:
        raise ValueError("Sampler does not reproduce both archived oscillator count vectors.")

    theta_pi = np.random.default_rng(50).uniform(-pi, pi, 16)
    theta = 2 * theta_pi
    probs = probabilities(theta)
    counts = _sample(probs, draws)
    ideal = float(probs @ spectrum)
    spread = sqrt(float(probs @ (spectrum - ideal)**2) / shots)
    # A finite difference using identical draws can be zero even at a point
    # with a nonzero exact gradient. The parameter-shift rule applies to Ry.
    step = sqrt(np.finfo(float).eps)
    changes, gradient = [], []
    for direction in np.eye(16):
        probe = _sample(probabilities(theta + step*direction), draws)
        changes.append(not np.array_equal(counts, probe))
        plus = probabilities(theta + pi/2*direction)
        minus = probabilities(theta - pi/2*direction)
        gradient.append((plus - minus) @ spectrum / 2)
    return dict(seed=50, shots=shots, oscillator_matches=matches,
                ideal_pi=float(probabilities(theta_pi) @ spectrum),
                ideal_2pi=ideal, standard_error=spread,
                sampled_2pi=float(counts @ spectrum / shots),
                step=step, changed_count_vectors=sum(changes),
                gradient_norm=float(np.linalg.norm(gradient)))


def audit(root=ROOT):
    """Digitize 216 plotted points without executing the archived notebooks."""
    cells = _cells(root, "hawkingradipytsim.ipynb")
    spectrum = np.sort(_levels(cells))
    ground = float(spectrum[0])
    excited = float(spectrum[spectrum > ground + 1e-10][0])
    highest = float(spectrum[-1])
    sampled = seed_check(root)["sampled_2pi"]
    rows = []
    for cell, method, backend, left, x0, x1, tick, digest in SCANS:
        first = 10 if cell in (6, 7) else 1
        factor = 2.0
        markers = _markers(cells[cell], left, x0, x1, tick, digest, 40-first)
        for j, (cx, cy, zero, unit) in enumerate(markers, start=first):
            r = j / 10
            scale = 0.5 * (1 + 2.5 / r)**0.25
            factor *= scale
            lower, upper = ground * factor, highest * factor
            status = "resolved"
            if cy is None:
                status = "overlap"
            elif zero - cy < 2:
                status = "below_resolution"
            red = (zero - cy)*unit if status == "resolved" else None
            # Keep the location of an unresolved point without reporting a
            # spurious energy or dividing it by a potentially tiny factor.
            check = None
            if red is not None:
                if red > upper + 2*unit or red < lower - 2*unit:
                    check = "outside_loop_spectrum"
                elif abs(red - lower) <= 2*unit:
                    check = "near_loop_min"
                else:
                    check = "above_loop_min"
            fit = fit_residual = fit_status = None
            if cell == 4:
                radicand = FIT_B + FIT_C/r
                if radicand < 0:
                    fit_status = "no_real_root"
                else:
                    fit = FIT_A * radicand**0.25
                    if red is not None:
                        fit_residual = red - fit
                        fit_status = "outside_2px" if abs(fit_residual) > 2*unit else "within_2px"
                    else:
                        fit_status = "unresolved"
                    if abs(r - FIT_LIMIT) < 1e-6:
                        fit_status = "domain_edge"
            predicted = sampled * factor if cell in (4, 7) else None
            rows.append(dict(
                cell=cell, method=method, backend=backend, start=first / 10, r=r,
                x_px=cx, y_px=cy, zero_px=zero, pixel_unit=unit, status=status,
                red=red, reference=scale*ground, reference_max=scale*highest,
                loop_factor=factor, loop_min=lower, loop_excited=factor*excited, loop_max=upper,
                loop_check=check, gap_px=None if red is None else (red-lower)/unit,
                latent_K=None if red is None else red/factor, latent_K_2px=2*unit/factor,
                ratio=None if red is None else red/lower, ratio_2px=2*unit/lower,
                fit=fit, fit_residual=fit_residual, fit_status=fit_status,
                seed_prediction=predicted,
                seed_error_px=None if predicted is None or red is None else (red-predicted)/unit,
            ))
    return rows


def summarize(rows):
    """Describe the peak, outlier and resolution limits of an audit() result."""
    index = {(row["cell"], row["r"]): row for row in rows}
    small = [row for row in rows if row["r"] < 1 and row["red"] is not None]
    n_resolved = sum(row["red"] is not None for row in rows)
    peak, anomaly = index[4, 0.2], index[9, 0.3]
    plateau = [row for row in small if row["cell"] == 4 and row["r"] > 0.1]
    near = sum(row["loop_check"] == "near_loop_min" for row in small)
    above = sum(row["loop_check"] == "above_loop_min" for row in small)
    return "\n".join([
        f"{len(rows)} PNG markers across six plots, {n_resolved} resolved.",
        f"Below r=1, four scans give {len(small)} readings. The other two start at r=1.",
        f"Within two pixels of the loop minimum: {near}. Above it by more than two pixels: {above}.",
        f"SLSQP Aer at r=0.2: image {peak['red']:.3f}, reference {peak['reference']:.6f}, "
        f"loop range [{peak['loop_min']:.6f}, {peak['loop_max']:.6f}], fit {peak['fit']:.3f}.",
        f"Conditional seed-50 comparison at r=0.2–0.9: maximum discrepancy "
        f"{max(abs(row['seed_error_px']) for row in plateau):.2f} pixels. "
        f"The first point differs by {abs(index[4, 0.1]['seed_error_px']):.1f} pixels.",
        f"SPSA statevector at r=0.3: image {anomaly['red']:.3f}, loop minimum "
        f"{anomaly['loop_min']:.6f}, first excited energy {anomaly['loop_excited']:.6f}.",
        "Pixel thresholds describe image resolution only. The seed test is a hypothesis.",
    ])


def write_csv(rows, path):
    with Path(path).open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v
                             for k, v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Reconstruct the archived radius scans.")
    parser.add_argument("--out", type=Path, default=Path(__file__).with_suffix(".csv"))
    args = parser.parse_args()
    readings = audit()
    write_csv(readings, args.out)
    print(summarize(readings))
    print("Conditional sampler check:", seed_check())
