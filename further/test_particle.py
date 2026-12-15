# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_particle.py."""
import csv
from math import hypot, nextafter, sqrt
from pathlib import Path
import unittest

from numpy.testing import assert_allclose
from scipy.integrate import quad

if __package__:
    from . import particle as p
else:
    import particle as p


M = 10*p.SOLAR_KG
RS = p.schwarzschild_radius(M)
ME = p.MASSES['electron']


class TestParticle(unittest.TestCase):
    def test_geometry_and_distance_inversion(self):
        # Integrate dℓ = Rs dx/sqrt(1-1/x) after x = 1+z² to remove the endpoint pole.
        self.assertAlmostEqual(RS, 29532.500761, places=5)
        for mass in (1e11, M, M*1e8):
            for x in (nextafter(1.,2.), 1.0001, 1.5, 2, 10, 500.):
                g = p.geometry(mass,x)
                d = quad(lambda z: 2*hypot(1,z), 0, sqrt(x-1),epsrel=1e-12)[0]
                assert_allclose(g['proper_m']/g['rs_m'],d,rtol=5e-14)
                self.assertGreater(g['proper_m'],g['height_m'])
                assert_allclose(p.x_from_height(mass,g['height_m']),x,rtol=2e-15)
                assert_allclose(p.x_from_proper(mass,g['proper_m']),x,rtol=3e-15)

    def test_isotropic_radius_connection(self):
        # In the original isotropic chart R = rho*(1+Rs/(4*rho))^2.
        for rho in (0.30*RS, RS, 2*RS, 40*RS):
            u = RS/(4*rho)
            g = p.geometry(M, rho*(1+u)**2/RS)
            self.assertAlmostEqual(g['lapse'],(1-u)/(1+u),places=13)

    def test_masses_and_local_momenta(self):
        for name,rest in list(p.MASSES.items())+[(123.,123.)]:
            state = p.at_radius(M,2,name,-3000,4000)
            self.assertEqual(rest,state['rest_eV'])
            self.assertAlmostEqual(state['local_eV'],hypot(rest,5000))
            assert_allclose(state['H_eV'],state['local_eV']/sqrt(2),rtol=3e-16)
            assert_allclose(state['p_R'],-3000*sqrt(2))
            self.assertEqual(state['L'],4000*2*RS)
            h = p.hamiltonian(M,2,name,state['p_R'],state['L'])
            assert_allclose(h,state['H_eV'],rtol=1e-15)
            canonical = p.canonical_at(M,2,name,state['p_R'],state['L'])
            for key in ('local_eV','H_eV','p_radial','p_transverse','p_R','L'):
                assert_allclose(canonical[key],state[key],rtol=1e-15)

    def test_canonical_equations(self):
        # Differentiating H with respect to the canonical momenta reproduces
        # physical velocities after restoring the conversion factor c.
        x, pr, L = 2.3, .7*ME, -.24*ME*RS
        g = p.geometry(M,x)
        h = lambda a,b:p.hamiltonian(M,x,ME,a,b)
        dp, dL = 1.e-5*ME, 1.e-5*ME*RS
        speed = (h(pr+dp,L)-h(pr-dp,L))/(2*dp)
        omega = (h(pr,L+dL)-h(pr,L-dL))/(2*dL)
        state = p.at_radius(M,x,ME,g['lapse']*pr,L/g['radius_m'])
        assert_allclose(speed,state['dRdt_m_s']/p.C,rtol=5e-10)
        assert_allclose(omega*g['radius_m'],g['lapse']*state['v_transverse_c'],rtol=5e-10)

    def test_held_versus_infall(self):
        for x in p.RADII+(1.e25,):
            held = p.at_radius(M,x)
            fall = p.free_at(M,x,'electron',ME)
            self.assertEqual(held['kinetic_eV'],0.)
            self.assertEqual(fall['H_minus_rest_eV'],0.)
            assert_allclose(held['H_eV'],ME*sqrt((x-1)/x))
            assert_allclose(fall['H_eV'],ME,rtol=1e-15)
            assert_allclose(fall['v_radial_c'],-1/sqrt(x),rtol=1e-15)
            assert_allclose(fall['p_radial'],-ME/sqrt(x-1),rtol=1e-15)
            assert_allclose(fall['dRdt_m_s'],-p.C*((x-1)/x)/sqrt(x),rtol=1e-15)
        assert_allclose(p.at_radius(M,2)['H_eV'],361330.823212,rtol=1e-11)

    def test_photon_and_angular_barrier(self):
        E = 1.6
        g = p.free_at(M,2,'photon',E,inward=False)
        assert_allclose(g['local_eV'],sqrt(2)*E)
        assert_allclose(g['v_radial_c'],1.)
        assert_allclose(g['dRdt_m_s'],.5*p.C)
        # Null rays with impact parameter above 3 sqrt(3) Rs/2 have a forbidden gap.
        L = 3*RS*E
        for x in (1.001,10.):
            ray = p.free_at(M,x,'photon',E,L)
            assert_allclose(ray['H_eV'],E)
            assert_allclose(hypot(ray['v_radial_c'],ray['v_transverse_c']),1.)
        with self.assertRaises(ValueError):
            p.free_at(M,1.5,'photon',E,L)
        self.assertEqual(p.circular_radii(M,'photon',L),(1.5,))

    def test_marginal_orbit_and_turning_points(self):
        self.assertEqual(p.circular_radii(M,ME,ME*RS),())
        L = sqrt(3)*ME*RS
        self.assertEqual(p.circular_radii(M,'electron',L),(3.,))
        assert_allclose(p.effective(M,3,ME,L)/ME,sqrt(8/9))
        # λ=2 gives an unstable circular orbit at 2 Rs, stable at 6 Rs.
        L = 2*ME*RS
        assert_allclose(p.circular_radii(M,ME,-L),[2,6])
        for x,kind in ((2, -1), (6, 1)):
            E = p.effective(M,x,ME,L)
            state = p.free_at(M,x,ME,E,L)
            self.assertAlmostEqual(state['v_radial_c'],0.,places=12)
            for dx in (-.05,.05):
                self.assertGreater(kind*(p.effective(M,x+dx,ME,L)-E),0.)
            with self.assertRaises(ValueError):
                p.free_at(M,x,ME,.99*E,L)

    def test_weak_field_and_small_momentum(self):
        # Subtracting two rounded total energies would return zero here.
        g = p.at_radius(M,1.e20,'electron',1.e-6)
        assert_allclose(g['kinetic_eV'],1.e-12/(2*ME),rtol=1.e-14)
        assert_allclose(g['H_minus_rest_eV'],g['kinetic_eV']-ME/(2.e20),rtol=1.e-14)

    def test_bundled_data(self):
        with Path(p.__file__).with_suffix('.csv').open(encoding='ascii') as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(len(saved),15)
        for actual, expected in zip(p.benchmark(),saved,strict=True):
            self.assertEqual(actual.keys(),expected.keys())
            for key, value in actual.items():
                assert_allclose(value,float(expected[key]),rtol=3e-14)

    def test_invalid_inputs(self):
        for args in ((M,1.),(M,.3),(0,2.),(M,2.,-1.),(M,2.,'photon'),(M,2.,'missing'),
                     (M,2.,float('nan')),(M,2.,'electron',float('inf'))):
            with self.assertRaises(ValueError):
                p.at_radius(*args)
        for convert in (p.x_from_height,p.x_from_proper):
            for d in (0.,-1.,1.e-25*RS):
                with self.assertRaises(ValueError):
                    convert(M,d)
        with self.assertRaises(ValueError):
            p.free_at(M,3.,'photon',0.)


if __name__ == '__main__':
    unittest.main()
