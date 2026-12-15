# SPDX-License-Identifier: AGPL-3.0-only
"""Run a downloaded experiment and take the counts back to the web page.

    python further/quantum_bridge.py experiment.json --out counts.json

The default is a seeded local simulation. Only adding --ibm BACKEND submits
a job. For that option use notebooks/requirements-ibm.txt in a separate
environment with a saved IBM account. Never put credentials in the JSON.

The processor samples momentum or occupation. The gravitational redshift,
energy weights, exact checks and any later flux integrals are classical.
"""
import argparse
import json
from math import atan, exp, fsum, hypot, isfinite, pi
from pathlib import Path

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit
from qiskit.circuit.library import QFTGate, StatePreparation
from qiskit.primitives import StatevectorSampler
from scipy.constants import c, elementary_charge, h

if __package__:
    from .particle import geometry
else:
    from particle import geometry


def _validate(s):
    if not isinstance(s, dict) or s.get("kind") not in ("packet", "hawking"):
        raise ValueError("Choose a packet or hawking experiment")
    fields = {"w"} if s["kind"] == "hawking" else {
        "mass_kg", "x", "rest_eV", "pr", "pt", "box_pm", "k0"}
    fields.update(("shots", "seed"))
    if s.keys() != fields | {"kind"}:
        raise ValueError("Expected kind and " + ", ".join(sorted(fields)))
    for key in fields:
        if type(s[key]) not in (int, float) or not -np.finfo(float).max <= s[key] <= np.finfo(float).max:
            raise ValueError(f"{key} must be a finite number")
    for key, lo, hi in (("shots", 2, 1_000_000), ("seed", 0, 2**32-1), ("k0", -4, 4)):
        if key in s and (type(s[key]) is not int or not lo <= s[key] <= hi):
            raise ValueError(f"{key} must be an integer in [{lo}, {hi}]")
    if s["kind"] == "hawking":
        if not .02 <= s["w"] <= .60:
            raise ValueError("Choose 0.02 <= w <= 0.60")
    else:
        _energy_grid(s)  # Check the physical domain before any job is submitted.


def _energy_grid(s):
    """Four bits in binary order correspond to modes 0,...,7,-8,...,-1."""
    g = geometry(s["mass_kg"], s["x"])
    a = g["lapse"]
    length = s["box_pm"] * 1e-12
    if length <= 0 or s["rest_eV"] < 0:
        raise ValueError("Use a positive box length and a nonnegative rest energy")
    # B |d ln(alpha)/dD| = B Rs/(2 R² alpha), with D proper distance.
    epsilon = (length / g["radius_m"]) / (2*a) / s["x"]
    if length >= g["proper_m"] or epsilon > 1e-4:
        raise ValueError("Choose a smaller box or move farther from the horizon")
    step = (h*c/elementary_charge)/length  # eV per mode, using h, not hbar
    k = [i if i < 8 else i-16 for i in range(16)]
    # pr offsets the grid. It does not change the prepared envelope.
    values = [a*hypot(s["rest_eV"], s["pr"]+step*i, s["pt"]) for i in k]
    if not all(map(isfinite, values)):
        raise ValueError("Energy outside floating-point range")
    return np.array(values)


def _packet(k0):
    j = np.arange(16)
    sigma = 2.
    psi = np.exp(-(j-7.5)**2/(4*sigma**2) + 2j*pi*k0*j/16)
    return psi / np.linalg.norm(psi)


def circuit(settings):
    """Return a measured circuit with a single classical register named meas."""
    _validate(settings)
    if settings["kind"] == "packet":
        qc = QuantumCircuit(4)
        qc.append(StatePreparation(_packet(settings["k0"])), range(4))
        qc.append(QFTGate(4).inverse(), range(4))
        qc.measure_all()
    else:
        qc = QuantumCircuit(6)
        q = exp(-8*pi*settings["w"])
        # Bit j contributes 2**j to n. The partner records the same bit.
        # The squared amplitudes therefore have ratio q**(2**j).
        for j in range(3):
            qc.ry(2*atan(q**(2**j/2)), j)
            qc.cx(j, j+3)
        output = ClassicalRegister(3, "meas")
        qc.add_register(output)
        qc.measure(range(3), output)  # Counts read q2 q1 q0, partner unobserved.
    return qc


def summary(result):
    """Mean, independent exact reference and one sampling SE, excluding bias."""
    s = result["settings"]
    _validate(s)
    if s["kind"] == "packet":
        values = _energy_grid(s)
        prob = abs(np.fft.fft(_packet(s["k0"]), norm="ortho"))**2
        bits, unit = 4, "eV"
    else:
        values = np.arange(8, dtype=float)
        weights = np.exp(-8*pi*s["w"]*values)
        prob = weights / weights.sum()
        bits, unit = 3, "quanta"

    counts, shots = result["counts"], s["shots"]
    keys = [format(i, f"0{bits}b") for i in range(2**bits)]
    if (not isinstance(counts, dict) or not counts.keys() <= set(keys)
            or any(type(n) is not int or n < 0 for n in counts.values())
            or sum(counts.values()) != shots):
        raise ValueError(f"Expected {shots} counts with {bits}-bit labels")
    freq = [counts.get(key, 0)/shots for key in keys]
    mean = fsum(float(v)*p for v, p in zip(values, freq))
    stderr = hypot(*[(v-mean)*(p/(shots-1))**.5 for v, p in zip(values, freq)])
    return dict(mean=mean, exact=float(prob @ values), stderr=stderr, unit=unit)


def run(settings, ibm=None):
    """Use a local simulator unless the caller explicitly names an IBM backend."""
    qc = circuit(settings)
    if ibm is None:
        sampler = StatevectorSampler(seed=settings["seed"])
        backend_name = "StatevectorSampler"
    else:
        if not isinstance(ibm, str) or not ibm.strip():
            raise ValueError("Specify a backend name with --ibm")
        try:
            from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        except ImportError as exc:
            raise RuntimeError("Use the separate notebooks/requirements-ibm.txt environment") from exc
        from qiskit.transpiler import generate_preset_pass_manager
        backend = QiskitRuntimeService().backend(ibm)
        pm = generate_preset_pass_manager(backend=backend, optimization_level=1,
                                          seed_transpiler=settings["seed"])
        qc = pm.run(qc)
        sampler = SamplerV2(mode=backend)
        backend_name = backend.name

    job = sampler.run([qc], shots=settings["shots"])
    counts = job.result()[0].data.meas.get_counts()
    return dict(settings=dict(settings), backend=backend_name,
                job_id=None if ibm is None else job.job_id(), counts=counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ibm", metavar="BACKEND", help="Submit to this IBM backend using a saved account")
    args = parser.parse_args()
    if args.experiment.resolve() == args.out.resolve():
        parser.error("Choose a separate output file for the counts")
    try:
        settings = json.loads(args.experiment.read_text(encoding="utf-8"))
        args.out.parent.mkdir(parents=True, exist_ok=True)
        result = run(settings, ibm=args.ibm)
        stats = summary(result)
        args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    except (ValueError, RuntimeError, OSError) as exc:
        parser.error(str(exc))
    print(result["backend"], result["job_id"] or "(local)")
    print(f"Mean {stats['mean']:.9g} +/- {stats['stderr']:.4g} {stats['unit']} "
          f"(sampling SE), exact {stats['exact']:.9g}")


if __name__ == "__main__":
    main()
