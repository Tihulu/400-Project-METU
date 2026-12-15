# SPDX-License-Identifier: AGPL-3.0-only
"""Compare a primary-photon population model with a published diffuse residual.

From the repository root, after installing the notebook requirements:
    python further/sky.py --mass-kg 2e12 --fraction 1e-7 --out results/sky.csv

Source: Strong, Moskalenko & Reimer (2004), Table 2, rows 1–10.
https://arxiv.org/pdf/astro-ph/0405441#page=4 . egret.csv holds bin edges
in MeV and bin-integrated intensities in photons cm^-2 s^-1 sr^-1. The
10° < |b| < 80° 'total' fit is the default. The alternative all-sky fit
uses the same sky. The two fits are not independent samples.

Population integral: Ballesteros et al., https://arxiv.org/abs/1906.10113
Eqs. 1–2. Flat matter + Lambda background, rounded Planck 2018 parameters
https://arxiv.org/abs/1807.06209 . Cold dark matter only, no baryons in
the PBH fraction. I integrate the transparent low-z component, with no
Galactic halo, mass evolution, secondary photons or source subtraction.
This is a forward calculation and a check of scale, not a likelihood.
"""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.constants import c as C, G, hbar, e, k, parsec

if __package__:
    from . import photon_barrier
else:
    import photon_barrier

HERE = Path(__file__).parent
SOLAR_KG = 1.3271244e20 / G
HBAR_MEV_S = hbar / (e*1e6)
K_MEV_K = k / (e*1e6)
H0 = 67400 / (1e6*parsec)  # 67.4 km s^-1 Mpc^-1
OMEGA_M, OMEGA_DM = .315, .265
LAMBDA = 1-OMEGA_M
RHO_DM = OMEGA_DM*3*H0**2/(8*np.pi*G)  # kg / m^3
WIEN = 100.0  # numerical endpoint E_em / (k_B T)
LIMIT = WIEN/(8*np.pi)


def _mass(mass_kg):
    if not np.isfinite(mass_kg) or mass_kg <= 0:
        raise ValueError("Mass must be positive and finite")
    return float(mass_kg)


def temperature(mass_kg):
    """Hawking temperature referred to infinity, in kelvin."""
    return hbar*C**3/(8*np.pi*G*k*_mass(mass_kg))


def w(mass_kg, energy_mev):
    """Dimensionless emitted frequency for an energy in MeV."""
    energy_mev = np.asarray(energy_mev, dtype=float)
    if not np.all(np.isfinite(energy_mev) & (energy_mev >= 0)):
        raise ValueError("Use finite, nonnegative energy in MeV")
    return (G*_mass(mass_kg)/(HBAR_MEV_S*C**3))*energy_mev


def transmission(u):
    """Angular sum per polarization. Geometric optics only above grid."""
    return np.where(u <= 2, photon_barrier.weight(np.minimum(2., u)), 27*u*u)


def photon_rate(mass_kg, energy_mev):
    """Primary photon number per second per MeV, both polarizations.

    At zero frequency W ~ w^4, so the limiting number spectrum vanishes.
    Zero above E/kT=100 means numerically omitted, not physical absence.
    """
    u = w(mass_kg,energy_mev)
    active = (u>0)&(u<LIMIT)
    safe = np.where(active, u, 1.)
    rate = transmission(safe)/(np.pi*HBAR_MEV_S*np.expm1(8*np.pi*safe))
    result = np.where(active, rate, 0.)
    return float(result) if result.ndim == 0 else result


@lru_cache(maxsize=12)
def _gauss(order):
    if not isinstance(order, int) or not 4 <= order <= 256:
        raise ValueError("Choose an integer quadrature order from 4 to 256")
    return np.polynomial.legendre.leggauss(order)


def _normalization(mass_kg,fraction,zmax):
    if not 1e12 <= _mass(mass_kg) <= 1e14:
        raise ValueError("Use 10^12 to 10^14 kg for this low-redshift population model")
    if not (0 <= fraction <= 1 and 0 < zmax <= 10):
        raise ValueError("Use 0 <= f <= 1 and 0 < zmax <= 10")
    return C*RHO_DM*fraction/(4*np.pi*mass_kg)*1e-4  # m^-2 -> cm^-2


def intensity(mass_kg, energy_mev, fraction=1., zmax=5., order=64):
    """Differential intensity at Earth. Photon number per cm² s sr MeV.

    In a comoving shell dt_obs/dt_em = 1+z and dE_em/dE_obs = 1+z.
    The two factors cancel in photon number per unit time and energy.
    This direct z quadrature provides an independent route for checks.
    """
    norm = _normalization(mass_kg,fraction,zmax)
    nodes, weights = _gauss(order)
    zz = (1+nodes)*zmax/2
    hubble = H0*np.sqrt(OMEGA_M*(1+zz)**3+LAMBDA)
    emitted = np.asarray(energy_mev)[...,None]*(1+zz)
    return norm*(photon_rate(mass_kg,emitted) @ (weights/hubble))*zmax/2


@lru_cache(maxsize=1)
def _occupations():
    # Only the dimensionless *bosonic occupation* is transferable from
    # the earlier study. Its spin-zero scattering and flux are never read.
    ideal = np.genfromtxt(HERE/'horizon_flux.csv',names=True,delimiter=',')
    sweep = np.genfromtxt(HERE/'field_shots.csv',names=True,delimiter=',')
    shot = sweep[(sweep['shots']==4096)&(sweep['error']==0)]
    if not (len(ideal)==30 and np.allclose(ideal['w'],shot['w'])
            and np.all(shot['repeats']==24) and np.all(ideal['n_vqe']>0)):
        raise ValueError("Different simulation grids")
    return ideal['w'],np.log(ideal['n_vqe']),shot['mean']


def _age(a):
    """H0 times the cosmic age at 1+z=a in the assumed flat cosmology."""
    return 2/(3*np.sqrt(LAMBDA))*np.arcsinh(np.sqrt(LAMBDA/OMEGA_M)/a**1.5)


def band(mass_kg, lo, hi, fraction=1., zmax=5., order=64):
    """Integrate one observed bin. Return full, shared, VQE and sampled.

    Swap the energy and redshift integrals. Put u=w(M,E_em) and b=w(M,1 MeV).
    At each u the allowed interval of 1+z is [max(1,u/(b hi)),
    min(1+zmax,u/(b lo))]. Its integral of dz/[(1+z) H(z)] is the
    difference of cosmic ages. Split at every change of integration
    boundary, at tabulated knots and at the edges of the circuit window.
    """
    norm = _normalization(mass_kg,fraction,zmax)
    if not (0 < lo < hi and np.isfinite(hi)):
        raise ValueError("Use positive increasing energy edges")
    nodes, weights = _gauss(order)
    b = w(mass_kg,1.)
    left, right = b*lo,min(b*hi*(1+zmax),LIMIT)
    if left>=right or fraction==0:
        return np.zeros(4)
    freq,log_n,shot = _occupations()
    knots = np.r_[b*hi,b*lo*(1+zmax),2.,freq,photon_barrier.grid()]
    edges = np.unique(np.r_[left,knots[(knots>left)&(knots<right)],right])
    half = np.diff(edges)[:,None]/2
    u = edges[:-1,None]+(1+nodes)*half
    lower = np.maximum(1.,u/(b*hi))
    upper = np.minimum(1+zmax,u/(b*lo))
    duration = (_age(lower)-_age(upper))/H0
    factor = (norm/(b*np.pi*HBAR_MEV_S))*duration*transmission(u)*half*weights
    bose = 1/np.expm1(8*np.pi*u)
    overlap = (u>=freq[0]) & (u<=freq[-1])
    v = u[overlap]
    wf = factor[overlap]
    return np.array([np.sum(factor*bose),np.sum(wf*bose[overlap]),
                     np.sum(wf*np.exp(np.interp(v,freq,log_n))),
                     np.sum(wf*np.interp(v,freq,shot))])


def observations():
    """Unscaled Table 2 numbers, converted from units of 10^-6 once."""
    with (HERE/'egret.csv').open(encoding="ascii") as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def compare(mass_kg=2e12, fraction=1e-7, zmax=5., order=64):
    """One row per bin. 'match' scales one component to the central value.

    It can exceed 1 and is not an allowed fraction or a confidence limit.
    A nonfinite match denotes absent numerical support, not a constraint.
    """
    _normalization(mass_kg,fraction,zmax)
    result=[]
    for d in observations():
        full, shared, ideal, measured = band(mass_kg,d['lo'],d['hi'],1.,zmax,order)
        obs=d['observed']
        result.append(dict(**d, mass_kg=mass_kg, fraction=fraction, zmax=zmax,
                           sigma=np.hypot(d['stat'],obs*d['sys_frac']),
                           model=fraction*full, ratio=fraction*full/obs,
                           match=obs/full if full>0 else np.inf,
                           shared=fraction*shared, vqe=fraction*ideal,
                           sampled=fraction*measured, support=int(full>0)))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mass-kg', type=float, default=2e12)
    parser.add_argument('--fraction', type=float, default=1e-7)
    parser.add_argument('--zmax', type=float, default=5.)
    parser.add_argument('--out',type=Path,default=Path('results/sky.csv'))
    args=parser.parse_args()
    rows=compare(args.mass_kg,args.fraction,args.zmax)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('w',encoding='ascii',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({**row,'match':row['match'] if row['support'] else ''})
    print(f'T at infinity: {temperature(args.mass_kg):.6g} K')
    print('Observed MeV       model       EGRET     model/EGRET')
    for d in rows:
        ratio = f"{d['ratio']:.5g}" if d['support'] else 'beyond numerical cutoff'
        print(f"{d['lo']:4.0f}–{d['hi']:5.0f}  {d['model']:11.4e}  {d['observed']:11.4e}   {ratio}")


if __name__ == '__main__':
    main()
