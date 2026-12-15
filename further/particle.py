# SPDX-License-Identifier: AGPL-3.0-only
"""Energy of a test particle in the Schwarzschild exterior.

Examples from the repository root
    python further/particle.py --out results/particle.csv
    python further/particle.py --particle electron --x 2 --p-radial -100000
    python further/particle.py --particle photon --energy-ev 2 --height-m 1000
    python further/particle.py --particle 1.5e6 --proper-m 50000 --p-transverse 2000
    python further/particle.py --particle proton --radius-m 90000 --canonical-radial 0 --L 1e13

The default source is a ten-solar-mass neutral, nonrotating black hole.
Use kg for its mass and metres for lengths. A numeric particle mass is in
eV/c². Momenta are in eV/c, angular momentum in eV m/c, energies in eV.
The test approximation neglects spin, electromagnetic fields, radiation
reaction and backreaction. The photon option describes a ray. This script
evaluates a classical phase-space function, with no bound-state spectrum.

In the orbital plane f = 1 - Rs/R and alpha = sqrt(f). The positive branch
of the mass shell in Schwarzschild time gives, with the units above,

    H = -p_t = alpha * sqrt(rest_eV² + f*p_R² + L²/R²).

Here p_R and L are canonical. Static observers measure alpha*p_R and L/R.
H is conserved along a geodesic. Holding the local momenta fixed while
changing R compares different states. Veff here is H at p_R = 0, in eV.

References
    Bacchini et al. Eq. (12), https://arxiv.org/pdf/1801.02378#page=5
    Carroll §7, https://arxiv.org/pdf/gr-qc/9712019#page=181
    CODATA 2022, https://physics.nist.gov/cuu/Constants/index.html
    IAU 2015 nominal solar GM, https://arxiv.org/pdf/1605.09788#page=5
"""
import argparse
import csv
import json
from math import asinh, copysign, hypot, isclose, isfinite, sqrt, ulp
from numbers import Real
from pathlib import Path

from scipy.constants import c as C, G, physical_constants
from scipy.optimize import brentq

# The nominal solar *mass parameter* is exact. Its conversion to kg uses G.
SOLAR_KG = 1.3271244e20 / G
MASSES = {name: 1e6*physical_constants[name+' mass energy equivalent in MeV'][0]
          for name in ('electron', 'proton', 'muon', 'neutron')}
MASSES['photon'] = 0.
RADII = (1.0001, 1.001, 1.01, 1.1, 1.2, 1.5, 2., 3., 4., 5., 10., 20., 50., 100., 1000.)


def _number(value, name):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _positive(value, name):
    v = _number(value, name)
    if v <= 0:
        raise ValueError(f"{name} must be positive")
    return v


def rest_energy(particle):
    """Use a preset or the numerical rest mass in eV/c²."""
    if isinstance(particle, str):
        try:
            return MASSES[particle.strip().lower()]
        except KeyError:
            raise ValueError(f"Choose one of {', '.join(MASSES)} or a mass in eV/c²") from None
    m = _number(particle, 'particle mass')
    if m < 0:
        raise ValueError("Mass must be nonnegative")
    return m


def schwarzschild_radius(mass_kg):
    return _positive((2*G/C**2)*_positive(mass_kg, 'mass_kg'), 'Schwarzschild radius')


def _exterior(x):
    x = _number(x, 'R/Rs')
    if x <= 1:
        raise ValueError("Static observers require R/Rs > 1 at the precision used")
    return x


def geometry(mass_kg, x):
    """x = R/Rs. Proper distance follows a radial line at constant Schwarzschild t."""
    rs = schwarzschild_radius(mass_kg)
    x = _exterior(x)
    u = sqrt(x-1)
    return dict(mass_kg=float(mass_kg), x=x, rs_m=rs, radius_m=_positive(rs*x,'radius'),
                height_m=rs*(x-1), proper_m=_positive(rs*(u*sqrt(x)+asinh(u)), 'distance'),
                lapse=sqrt((x-1)/x))


def x_from_height(mass_kg, height_m):
    """Convert the areal coordinate difference R - Rs to x."""
    return _exterior(1 + _positive(height_m,'height_m')/schwarzschild_radius(mass_kg))


def x_from_proper(mass_kg, proper_m):
    """Invert the slice distance using u=sqrt(x-1) to resolve the near horizon."""
    d = _positive(_positive(proper_m, 'proper_m')/schwarzschild_radius(mass_kg), 'd/Rs')
    # d = u sqrt(1+u²) + asinh(u) increases continuously from zero.
    u = brentq(lambda z: z/d*hypot(1,z)+asinh(z)/d-1, 0., sqrt(d), xtol=1e-20)
    return _exterior(1 + u*u)


def hamiltonian(mass_kg, x, particle, p_R, L):
    """Positive time Hamiltonian H(R,p_R,L) in eV. Evaluated at canonical momenta."""
    g = geometry(mass_kg, x)
    a = g['lapse']
    return _number(a*hypot(rest_energy(particle), a*_number(p_R,'p_R'),
                           _number(L,'L')/g['radius_m']), 'Hamiltonian')


def effective(mass_kg, x, particle, L):
    """Minimum H at fixed R and L, i.e. the turning energy measured at infinity."""
    return hamiltonian(mass_kg, x, particle, 0., L)


def canonical_at(mass_kg, x, particle, p_R, L):
    """Same observables as at_radius, specifying the canonical momentum and L."""
    g = geometry(mass_kg, x)
    return at_radius(mass_kg, x, particle, _number(p_R,'p_R')*g['lapse'],
                     _number(L,'L')/g['radius_m'])


def at_radius(mass_kg, x, particle='electron', p_radial=0., p_transverse=0.):
    """A local preparation. Positive p_radial points outward. All momenta in eV/c."""
    g = geometry(mass_kg, x)
    a, r = g['lapse'], g['radius_m']
    m = rest_energy(particle)
    pr = _number(p_radial, 'p_radial')
    pt = _number(p_transverse, 'p_transverse')
    if m == pr == pt == 0:
        raise ValueError("A ray needs nonzero momentum")
    p = hypot(pr,pt)
    energy = _positive(hypot(m,p),'local energy')
    # Rationalized energy differences retain the nonrelativistic and weak-field limits.
    kinetic = p*(p/energy)/(1+m/energy)
    g.update(rest_eV=m, p_radial=pr, p_transverse=pt, p_R=_number(pr/a,'p_R'),
             L=_number(r*pt,'L'), local_eV=energy, kinetic_eV=kinetic,
             H_eV=a*energy, H_minus_rest_eV=a*kinetic-(m/g['x'])/(1+a),
             Veff_eV=a*hypot(m,pt), v_radial_c=pr/energy, v_transverse_c=pt/energy,
             dRdt_m_s=C*a*a*(pr/energy))
    return g


def free_at(mass_kg, x, particle, energy_eV, L=0., inward=True):
    """One allowed point at fixed E_infinity and L, on the selected radial branch.

    The same constants can label disjoint allowed intervals, or two sides
    of a turning point. This local test does not propagate across a barrier.
    """
    g = geometry(mass_kg, x)
    m = rest_energy(particle)
    E = _positive(energy_eV, 'energy_eV')
    a = g['lapse']
    pt = _number(_number(L,'L')/g['radius_m'], 'local transverse momentum')
    threshold = _number(a*hypot(m,pt), 'turning energy')
    if E < threshold-8*ulp(threshold):
        raise ValueError("Forbidden radius at the specified E_infinity and L")
    if E == m:
        # Regroup before subtracting. A fall from rest at infinity has
        # |p_local| = m/sqrt(x-1), even far beyond x = 1/machine_epsilon.
        p = _positive(m/sqrt(g['x']-1),'local momentum')
        if abs(pt) > p+8*ulp(p):
            raise ValueError("Forbidden radius at the specified E_infinity and L")
        radial = sqrt(max(0., p-abs(pt)))*sqrt(p)*sqrt(1+min(1.,abs(pt)/p))
    else:
        radial = sqrt(max(0.,E-threshold))*sqrt(E)*sqrt(1+threshold/E)/a
    state = at_radius(mass_kg, x, m, copysign(radial, -1 if inward else 1), pt)
    # Use the known constant for the energy difference to avoid subtracting
    # two nearly equal terms for infall. H_eV remains an independent check.
    state['H_minus_rest_eV'] = E - m
    return state


def circular_radii(mass_kg, particle, L):
    """Stationary x of Veff. If two, the inner orbit is unstable, the outer stable."""
    m, rs, ell = rest_energy(particle), schwarzschild_radius(mass_kg), abs(_number(L,'L'))
    if ell == 0:
        return ()
    if m == 0:
        return (1.5,)
    # x² - 2 lambda² x + 3 lambda² = 0, lambda = |L| / (m c Rs).
    lam = _positive(ell/rs/m, 'dimensionless angular momentum')
    if isclose(lam,sqrt(3),rel_tol=2e-15):
        return (3.,)  # marginally stable
    if lam < sqrt(3):
        return ()
    factor = 1 + sqrt(1-3/lam/lam)
    return (3/factor, _positive(lam*lam*factor, 'outer circular radius'))


def benchmark():
    """Compare held and infalling electrons outside the same ten-solar-mass hole."""
    mass = 10*SOLAR_KG
    for x in RADII:
        held = at_radius(mass, x)
        fall = free_at(mass, x, 'electron', held['rest_eV'])
        yield {**geometry(mass,x), 'rest_eV': held['rest_eV'], 'static_H_eV': held['H_eV'],
               **{'fall_'+k:fall[k] for k in ('H_eV','local_eV','p_radial','p_R',
                                               'v_radial_c','dRdt_m_s')}}


def main():
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--mass-kg', type=float, help='Default 10 solar masses')
    parser.add_argument('--particle', help='electron, proton, neutron, muon, photon or mass in eV/c²')
    position = parser.add_mutually_exclusive_group()
    position.add_argument('--x', type=float, help='R/Rs > 1, default 2')
    position.add_argument('--radius-m', type=float, help='Areal radius R in m')
    position.add_argument('--proper-m', type=float, help='Proper distance to horizon on static slice')
    position.add_argument('--height-m', type=float, help='Areal coordinate height R - Rs')
    parser.add_argument('--p-radial', type=float, help='Local radial momentum in eV/c')
    parser.add_argument('--p-transverse', type=float, help='Local transverse momentum in eV/c')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--energy-ev', type=float, help='Choose a geodesic with fixed E at infinity')
    mode.add_argument('--canonical-radial', type=float, help='Canonical p_R in eV/c')
    parser.add_argument('--L', type=float, help='Angular momentum in eV m/c with --canonical-radial or --energy-ev')
    parser.add_argument('--outward', action='store_true', help='Outgoing branch with --energy-ev')
    parser.add_argument('--out', type=Path, help='CSV for this point, or the reference scan if used alone')
    a = parser.parse_args()
    mass = 10*SOLAR_KG if a.mass_kg is None else a.mass_kg
    try:
        if a.proper_m is not None:
            x = x_from_proper(mass, a.proper_m)
        elif a.height_m is not None:
            x = x_from_height(mass, a.height_m)
        elif a.radius_m is not None:
            x = _exterior(a.radius_m/schwarzschild_radius(mass))
        else:
            x = 2. if a.x is None else a.x
        species = (a.particle or 'electron').lower()
        if species not in MASSES:
            species = float(species)
        if a.outward and a.energy_ev is None:
            parser.error('--outward requires --energy-ev')
        if ((a.energy_ev is not None or a.canonical_radial is not None)
                and (a.p_radial is not None or a.p_transverse is not None)):
            parser.error('Specify one of local momenta, canonical momenta or constants of motion')
        if a.energy_ev is not None:
            row = free_at(mass,x,species,a.energy_ev,a.L or 0.,not a.outward)
        elif a.canonical_radial is not None:
            row = canonical_at(mass,x,species,a.canonical_radial,a.L or 0.)
        else:
            if a.L is not None:
                parser.error('--L requires --canonical-radial or --energy-ev')
            row = at_radius(mass,x,species,a.p_radial or 0.,a.p_transverse or 0.)
    except ValueError as exc:
        parser.error(str(exc))
    if a.out is None:
        print(json.dumps(row,indent=2,allow_nan=False))
        return
    reference = not a.outward and all(v is None for k,v in vars(a).items() if k not in ('out','outward'))
    records = list(benchmark()) if reference else [row]
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('w',encoding='ascii',newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    print(f'{len(records)} rows written to {a.out}')


if __name__ == '__main__':
    main()
