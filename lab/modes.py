# SPDX-License-Identifier: AGPL-3.0-only
"""Mass, photon occupation and two geometric cross-checks for the PHYS 400 lab.

From the repository root run python -m lab.modes --out fresh-modes
using lab/requirements-extended.txt. See lab/modes.ipynb for the sources.
"""
import argparse
import csv
from pathlib import Path
import math
import numpy as np
from scipy.constants import c, h, parsec, astronomical_unit as AU
from further import stellar

ROOT = Path(__file__).resolve().parents[1]
SOLAR_GM = 1.3271244e20
CMB_K = 2.72548
DATA = ROOT / "lab/data"
CASES = (
    ("demo", 10., 1000.),
    ("cygnus", 21.2, 2220.),
    ("gaia", 32.7, 590.),
    ("hundred", 100., 1000.),
    ("m87", 6.5e9, 16.8e6),
)
BUDGETS = (256, 1024, 4096, 16384)
REPEATS = 32


W, WEIGHT = stellar.number_peak()


def _positive(*x):
    if any(not math.isfinite(a) or a <= 0 for a in x):
        raise ValueError("Mass and distance must be finite and positive")


def source(m_solar=10., d_pc=1000., ne=.08):
    """Vacuum photon-number peak and specific energy flux at that frequency.

    ne is an illustrative electron density in cm^-3. The propagation flag
    does not correct the vacuum flux for absorption or predict detectability.
    """
    _positive(m_solar, d_pc)
    if ne < 0 or not math.isfinite(ne):
        raise ValueError("Invalid electron density")
    gm = SOLAR_GM*m_solar
    rs = 2*gm/c**2
    if d_pc*parsec < 100*rs:
        raise ValueError("Use the far field, d >= 100 Schwarzschild radii")
    ref = stellar.case(m_solar, ne)
    nu, temp = ref['peak_Hz'], ref['temperature_K']
    n = 1/math.expm1(8*math.pi*W)
    flux = h*nu*ref['peak_rate_per_Hz']/(4*math.pi*(d_pc*parsec)**2)
    fp = ref['plasma_Hz']
    bounds = ref['ogle'] or (None, None, None)
    return dict(m_solar=m_solar, d_pc=d_pc, temp_K=temp, rs_km=rs/1000,
                peak_Hz=nu, ratio_CMB=CMB_K/temp, plasma_Hz=fp, ne_crit_cm3=ref['critical_cm3'],
                peak_passes=int(nu>fp), w=W, bose=n, vacuum_W_m2_Hz=flux, rae_edge_ratio=250000/nu,
                ogle_strict=bounds[0], ogle_cautun=bounds[1], ogle_han=bounds[2])


def gaia_axis(m_solar=32.7, d_pc=590., days=4253.1, companion=.76):
    """Angular semimajor axis of the visible star in mas, dark companion.

    Compare to a0 = 27.39 ± 0.49 mas in the combined solution (Gaia, Table 2).
    These inputs share orbital information. This is a scale check.
    """
    _positive(m_solar,d_pc,days,companion)
    total = m_solar+companion
    a = (SOLAR_GM*total*(days*86400/(2*np.pi))**2)**(1/3)
    return 1000*a/AU*m_solar/total/d_pc


def angular_rg(m_solar=6.5e9, d_pc=16.8e6):
    """GM/(D c²) in microarcseconds. D is angular diameter distance."""
    _positive(m_solar,d_pc)
    return SOLAR_GM*m_solar/(c*c*d_pc*parsec)*180/np.pi*3600e6


def simulate():
    """One exact-cost Rotosolve fit per mode, independent ideal-gate Aer readouts.

    All masses share each fitted state at fixed w. 3 bits encode occupations
    0,...,7 on each side. The two polarizations enter the classical flux.
    """
    from qiskit import ClassicalRegister
    from qiskit.quantum_info import Statevector
    from qiskit_aer import AerSimulator
    from further import pair_vqe as pair

    backend = AerSimulator(method='statevector', max_parallel_threads=1)
    for mode, w in enumerate((.12, W, .6)):
        theta, history = pair.optimize(pair.parent(w, 3))
        circuit = pair.circuit(theta)
        vqe = float(Statevector.from_instruction(circuit).expectation_value(pair.number_op(3)).real)
        assert abs(vqe - pair.finite_mean(w, 3)) < 1e-12
        reg = ClassicalRegister(3, 'out')
        circuit.add_register(reg)
        circuit.measure([0,1,2],reg)
        for bi, shots in enumerate(BUDGETS):
            for trial in range(REPEATS):
                seed = 4002022+mode*10000+bi*100+trial
                raw = backend.run(circuit, shots=shots, seed_simulator=seed).result().get_counts()
                counts = [raw.get(f'{n:03b}',0) for n in range(8)]
                assert sum(counts) == shots
                yield dict(w=w, qubits=6, shots=shots, trial=trial, seed=seed,
                           theta0=theta[0], theta1=theta[1], theta2=theta[2], cost=history[-1],
                           bose=1/math.expm1(8*math.pi*w), vqe=vqe, aer=sum(n*k for n,k in enumerate(counts))/shots,
                           **{f'c{i}':v for i,v in enumerate(counts)})


def readouts(w=W, shots=4096):
    a = np.genfromtxt(DATA / "modes_counts.csv", delimiter=",", names=True)
    return a[(a["w"]==w)&(a["shots"]==shots)]


def save(path, records):
    rows = list(records)
    with path.open('w', encoding='utf-8', newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    folder=parser.parse_args().out
    folder.mkdir(parents=True,exist_ok=True)
    save(folder/"modes_sources.csv", (dict(case=key, **source(m,d)) for key,m,d in CASES))
    save(folder/"modes_counts.csv", simulate())
    print(f"w = {W}, three independent state fits, {3*len(BUDGETS)*REPEATS} Aer readouts.")
