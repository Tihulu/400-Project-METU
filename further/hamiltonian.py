# SPDX-License-Identifier: AGPL-3.0-only
"""Compare the archived equations and two explicit test-particle models.

Run from the checkout with Python 3.12 and reproduction/requirements.txt.
Results are from local eigensolvers and ideal Qiskit statevectors.
See hamiltonian.md for conventions, domains and boundary conditions.
"""
import argparse
import csv
from pathlib import Path
import re

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize_scalar
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

HERE = Path(__file__).resolve().parent
MASS = 5.0
GRID = np.arange(1, 101) / 10  # includes the 39 original samples


def paper_matrices():
    """Reconstruct Eqs. 9–12 and independently parse the archived Pauli terms."""
    j = np.arange(4)
    q = np.diag((j - 2) * np.sqrt(np.pi / 8))
    f = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    p = f.conj().T @ q @ f
    b = p @ p
    k = sum(np.kron(np.kron(np.eye(left), b), np.eye(4 // left))
            for left in (1, 2, 4)) / 2
    # Eq. 12, after combining repeated strings, before the outside factor.
    coeff = dict(IIII=9, XIII=1, IXII=3, IIXI=3, IIIX=2, XXII=2, IXXI=2, IIXX=2)
    pauli = SparsePauliOp.from_list([(word, n*np.pi/16) for word, n in coeff.items()])
    source = (HERE.parent / 'hawkingrad.py').read_text(encoding='utf-8')
    block = source.split('Hp = ', 1)[1].split('\n\n', 1)[0]
    terms = re.findall(r'\(([0-9.]+)\)\s*\*\s*([IX](?:\s*\^\s*[IX]){3})', block)
    old = SparsePauliOp.from_list([(re.sub('[^IX]', '', w), float(a)) for a, w in terms])
    return p, k, pauli.to_matrix(), old.to_matrix()


def geometry(rho, mass=MASS):
    """Signed lapse of the static chart. Use time energy only at rho > M/2."""
    if not (np.isfinite(rho) and rho > 0 and np.isfinite(mass) and mass >= 0):
        raise ValueError("Require finite rho > 0 and M >= 0")
    u = mass / (2 * rho)
    psi = 1 + u
    return psi, rho * psi**2, (1-u)/psi


def at_radius(rho, k, paper12, mass=MASS, m=1.0):
    """Keep the momentum grid fixed. No coefficient from a preceding sample."""
    if not np.isfinite(m) or m <= 0:
        raise ValueError("The particle mass must be positive and finite")
    psi, radius, alpha = geometry(rho, mass)
    scale = psi**0.25 / 2
    spatial = k / (m * psi**4)
    row = dict(rho=rho, R=radius, psi=psi, E5=np.linalg.eigvalsh(scale*k)[0],
               E12=np.linalg.eigvalsh(scale*paper12)[0],
               T_slice=np.linalg.eigvalsh(spatial)[0], E_inf=None, delta_inf=None)
    if alpha > 0:
        # Positive square root via spectral calculus. E_inf includes rest energy.
        t = row['T_slice']
        local = np.sqrt(m*m + 2*m*t)
        row.update(E_inf=alpha*local, delta_inf=alpha*2*m*t/(local+m))
    return row


def compare(radii=GRID, mass=MASS):
    _, k, paper12, old = paper_matrices()
    legacy = old.copy()
    for rho in radii:
        row = at_radius(rho, k, paper12, mass)
        legacy *= row['psi']**0.25 / 2
        # The 2022 loop ends at 3.9. Only this diagnostic depends on ordering.
        row['loop_min'] = np.linalg.eigvalsh(legacy)[0] if rho <= 3.9 else None
        yield row


def distance(R, mass=MASS):
    """Proper radial distance from the throat on the chosen exterior."""
    if mass <= 0 or np.any(np.asarray(R) < 2*mass):
        raise ValueError("Require M > 0 and R >= 2M")
    return np.sqrt(R*(R-2*mass)) + 2*mass*np.arccosh(np.sqrt(R/(2*mass)))


def shell(n, mass=MASS, m=1., inner=2.5, outer=6.):
    """s wave, Dirichlet walls at R/M = inner and outer, n interior nodes."""
    if not (mass > 0 and m > 0 and 2 < inner < outer and n >= 2):
        raise ValueError("Check positive masses, exterior walls and grid size")
    a, b = mass * inner, mass * outer
    sa, sb = distance(a, mass), distance(b, mass)
    h = (sb-sa)/(n+1)
    s = h*np.arange(1, n+1)
    R = np.array([brentq(lambda x: distance(x, mass)-sa-y, a, b) for y in s])
    diag = (2/h**2 + mass/R**3)/(2*m)
    off = np.full(n-1, -1/(2*m*h**2))
    return s, R, diag, off


def shell_reference(n, mass=MASS, m=1., inner=2.5, outer=6.):
    """Independent flux discretization in areal R with the volume weight."""
    r, h = np.linspace(inner*mass, outer*mass, n+2, retstep=True)
    mid = (r[:-1] + r[1:])/2
    flux = mid**2 * np.sqrt(1-2*mass/mid)
    w = r[1:-1]**2 / np.sqrt(1-2*mass/r[1:-1])
    d = (flux[1:]+flux[:-1]) / w
    e = -flux[1:-1] / np.sqrt(w[1:]*w[:-1])
    return lowest(d, e)/(2*m*h**2)


def lowest(d, e):
    return eigh_tridiagonal(d, e, select='i', select_range=(0, 0), eigvals_only=True)[0]


def convergence():
    for n in (16, 32, 64, 128, 256, 512, 1024):
        s, R, d, e = shell(n)
        flat = np.pi**2/(2*(s[0]*(n+1))**2)
        yield dict(n=n, flat_continuum=flat, proper=lowest(d, e), areal=shell_reference(n))


def trial(angle, transform):
    """Rotate q0 to mix modes 1 and 2, then apply the orthogonal sine matrix."""
    qc = QuantumCircuit(4)
    qc.ry(float(angle), 0)
    qc.unitary(transform, range(4), label='sine')
    return Statevector.from_instruction(qc)


def shell_vqe():
    """An ideal one-angle VQE on a nonconstant Hamiltonian. No hardware job."""
    _, _, d, e = shell(16)
    matrix = np.diag(d) + np.diag(e, 1) + np.diag(e, -1)
    op = SparsePauliOp.from_operator(Operator(matrix), atol=1e-13, rtol=0)
    j = np.arange(1, 17)
    sine = np.sqrt(2/17) * np.sin(np.pi * np.outer(j, j)/17)
    def energy(theta):
        return float(trial(theta, sine).expectation_value(op).real)
    result = minimize_scalar(energy, bounds=(-np.pi, np.pi), method='bounded',
                             options={'xatol': 1e-11})
    if not result.success:
        raise RuntimeError(result.message)
    return dict(angle=result.x, vqe=result.fun, exact=lowest(d, e), initial=energy(0),
                projected=np.linalg.eigvalsh(sine[:, :2].T @ matrix @ sine[:, :2])[0],
                terms=len(op), evaluations=result.nfev)


def save(path, records):
    rows = list(records)
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: '' if v is None else format(v, '.12g') for k,v in row.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE)
    output = parser.parse_args().out
    output.mkdir(exist_ok=True, parents=True)
    save(output/'hamiltonian.csv', compare())
    save(output/'shell.csv', convergence())
    print(shell_vqe())
