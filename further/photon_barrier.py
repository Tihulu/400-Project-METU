# SPDX-License-Identifier: AGPL-3.0-only
"""Schwarzschild electromagnetic barrier for primary photons at infinity.

    python further/photon_barrier.py --out results/photon_barrier.csv

I solve the spin-1 radial equation in G=c=1, with w=M*omega, areal
radius y=R/M and tortoise coordinate x=y+2 log(y/2-1). For each of
the two physical polarizations Maxwell's equation reduces to

    u_xx + (w**2 - U_l) u = 0,    U_l = (1-2/y) l(l+1)/y**2.

There is no radiative l=0 photon mode. For a real static potential the
transmission probabilities in the two directions agree. The table stores
T_l = |transmission amplitude|**2, and one polarization's angular sum

    W(w) = sum_{l=1}^15 (2l+1) T_l,     sigma_abs/M**2 = pi W(w)/w**2.

To count *both* polarizations multiply W by 2 exactly once in the
spontaneous primary Hawking number spectrum, 2 W/[2 pi expm1(8 pi w)]
per unit time and angular frequency. W itself need not be below one.
No black-hole spin, charge, incident radiation, secondary photons or
detector response enter the barrier calculation.

Maxwell modes, cross section and dipole limit: Crispino, Oliveira,
Higuchi & Matsas (2007), Eqs. (7), (10), (24)-(25),
https://doi.org/10.1103/PhysRevD.75.104012
Spin-dependent potential and transmission bound: Boonserm & Visser
(2008), Eqs. (3)-(5), (10), https://arxiv.org/abs/0806.2209
"""
import argparse
import csv
from functools import lru_cache
from math import exp, log
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

TABLE = Path(__file__).with_suffix('.csv')
LMAX = 15
LOW, HIGH = 1e-4, 2.0


def _outgoing(w, angular, radius, order):
    """Outgoing amplitude and x derivative, up to a common unit phase.

    Put u_out=exp(iwx) S(y). For f=1-2/y, L=l(l+1) this gives
      f S'' + (f' + 2iw) S' - L S/y**2 = 0       (primes in y).
    The series S=sum a_n/y**n starts at a_0=1 and a_{-1}=0, with
      2iw(n+1) a_{n+1}=[n(n+1)-L]a_n - 2(n**2-1)a_{n-1}.
    Recur on whole terms to avoid forming large inverse powers of w.
    """
    prev, term = 0., 1.
    s, ds = 1., 0.
    for n in range(order):
        num = (n*(n+1)-angular)*term - 2*(n*n-1)*prev/radius
        prev, term = term, num/(2j*w*(n+1)*radius)
        s = s + term
        ds = ds - (n+1)*term/radius
    return s, 1j*w*s + (1-2/radius)*ds


def modes(w, lmax=LMAX, *, left=-34., phase=40., order=20, rtol=2e-10):
    """Solve l=1..lmax together. Return probabilities and raw flux residuals.

    z=log(y/2-1) has dx/dz=y. A unit ingoing wave starts on the
    near-horizon side. Its initial phase is arbitrary. At y=phase/w
    match the wave and its x derivative to incoming and outgoing modes.
    """
    if not np.isfinite(w) or not 0 < w <= HIGH:
        raise ValueError('Require 0 < M omega <= 2')
    if not isinstance(lmax, (int, np.integer)) or not 1 <= lmax <= 20:
        raise ValueError('Use a positive integer multipole cutoff up to 20')
    if not left < 0 or phase <= 4*w or order < 1:
        raise ValueError('Check the matching radii and series order')
    ell = np.arange(1, lmax+1)
    angular = ell*(ell+1)
    radius = phase/w

    def rhs(z, state):
        gap = exp(z)
        y = 2*(1+gap)
        f = gap/(1+gap)
        u, v = state.reshape(2,-1)
        return np.concatenate((y*v, (f/y*angular - y*w*w)*u))

    right = log(radius/2-1)
    start = np.concatenate((np.ones(lmax), np.full(lmax, -1j*w)))
    sol = solve_ivp(rhs, (left,right), start, method='DOP853',
                    rtol=rtol, atol=rtol*.001, t_eval=[right])
    if not sol.success:
        raise ArithmeticError(sol.message)
    u, v = sol.y[:, -1].reshape(2,-1)
    s, d = _outgoing(w, angular, radius, order)
    det = s.conj()*d - s*d.conj()
    incoming = (u*d-s*v)/det
    outgoing = (s.conj()*v-u*d.conj())/det

    # Flux: |incoming|^2 - |outgoing|^2 = 1. Check the unnormalized
    # fractions before using this identity to keep T <= 1 at high w.
    residual = abs((1 + abs(outgoing)**2)/abs(incoming)**2 - 1)
    trans = 1/(1 + abs(outgoing)**2)
    if not np.all((trans > 0) & (residual < 1e-7)):
        raise ArithmeticError(f'Matching failed at w={w}, max error={residual.max()}')
    return trans, residual


def grid():
    """Sample the onset of the dipole and successive barriers more densely."""
    return np.r_[np.geomspace(LOW,.02,106,endpoint=False),
                 np.geomspace(.02,.16,140,endpoint=False),
                 np.arange(40,150)/250, np.arange(75,251)/125]


def sweep():
    for w in grid():
        trans, residual = modes(w)
        weighted = np.arange(3, 2*LMAX+2, 2) @ trans
        yield dict(w=w, weight=weighted,
                   **{f'T{i}':v for i,v in enumerate(trans,1)},
                   flux_error=residual.max())


def save(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='ascii', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.13g') for k,v in row.items()})


@lru_cache(maxsize=4)
def _load(path):
    data = np.genfromtxt(path, delimiter=',', names=True)
    x = data['w']
    total = sum((2*l+1)*data[f'T{l}'] for l in range(1,LMAX+1))
    if (x.ndim != 1 or x[0] != LOW or x[-1] != HIGH or
            not np.all(np.diff(x) > 0) or not np.all(data['weight'] > 0) or
            not np.all(data['flux_error'] < 1e-7) or
            not np.allclose(total,data['weight'],rtol=3e-12,atol=0)):
        raise ValueError('Invalid photon transmission table')
    return np.log(x), np.log(data['weight'])


def weight(w, path=TABLE):
    """Sum per polarization for scalar or array w. No high-energy extrapolation.

    Use piecewise linear interpolation in log w, log W. Continue the
    dipole power law below the first grid point, normalized continuously
    there. Its normalization differs from 64/3 by about 0.063%.
    """
    w = np.asarray(w, dtype=float)
    if np.any(~np.isfinite(w)) or np.any(w < 0) or np.any(w > HIGH):
        raise ValueError('Photon table covers 0 <= M omega <= 2')
    log_w, log_sum = _load(Path(path).resolve())
    interpolated = np.exp(np.interp(np.log(np.maximum(w,LOW)),log_w,log_sum))
    out = interpolated*np.minimum(1.,w/LOW)**4
    return float(out) if out.ndim == 0 else out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('results/photon_barrier.csv'))
    args = parser.parse_args()
    rows = list(sweep())
    save(args.out,rows)
    print(f'{len(rows)} frequencies, {LMAX} partial waves per polarization')
    print('Maximum raw flux residual',max(row['flux_error'] for row in rows))
    print('Low-frequency W / [(64/3) w^4]',weight(LOW,args.out)/(64/3*LOW**4))


if __name__ == '__main__':
    main()
