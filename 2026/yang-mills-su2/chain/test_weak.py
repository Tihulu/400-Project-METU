"""Independent consistency checks for the open-strip comparison."""
from fractions import Fraction as Q
from math import cos, log, sin, sqrt, tan
import unittest
import numpy as np

if __package__:
    from . import weak
else:
    import weak


SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
I2 = np.eye(2, dtype=complex)


def group(v):
    r = np.linalg.norm(v)
    return cos(r)*I2+1j*sin(r)/r*np.einsum('a,aij->ij', v, SIGMA)


def coordinates(g):
    vec = np.einsum('aij,ji->a', SIGMA, g).imag/2
    mag = np.linalg.norm(vec)
    return np.arctan2(mag, g.trace().real/2)/mag*vec


def loops(links):
    n = (len(links)-1)//3
    top, bottom, rung = links[:n], links[n:2*n], links[2*n:]
    prefix = I2
    out = []
    for i in range(n):
        local = rung[i] @ top[i] @ rung[i+1].conj().T @ bottom[i].conj().T
        out.append(coordinates(prefix @ local @ prefix.conj().T))
        prefix = prefix @ bottom[i]
    return np.array(out)


def action(q, p):
    l, r = [], []
    for z, v in zip(q, p):
        a = np.linalg.norm(z)
        parallel = (v@z)*z/a**2
        mid = parallel+a/tan(a)*(v-parallel)
        l.append(mid-np.cross(z, v))
        r.append(mid+np.cross(z, v))
    l, r = np.array(l), np.array(r)
    bottom = np.array([-r[i]+(l[i+1:]-r[i+1:]).sum(axis=0)
                       for i in range(len(q))])
    rungs = np.vstack([l, np.zeros(3)])-np.vstack([np.zeros(3), r])
    return np.vstack([l, bottom, rungs])


class WeakStrip(unittest.TestCase):
    def test_full_gauge_derivatives(self):
        # Perturb each original link without imposing the residual singlet
        # constraint. This checks the entire differential in a tree frame.
        rnd = np.random.default_rng(35843)
        eps = 1.e-6
        for n in (1, 2, 5):
            q = rnd.standard_normal((n, 3))*.08
            p = rnd.standard_normal((n, 3))
            links = [group(z) for z in q]+[I2]*(2*n+1)
            np.testing.assert_allclose(loops(links), q, atol=1.e-14)
            actual = np.empty((3*n+1, 3))
            for k in range(3*n+1):
                old = links[k]
                for a, axis in enumerate(np.eye(3)):
                    links[k] = group(eps*axis) @ old
                    plus = loops(links)
                    links[k] = group(-eps*axis) @ old
                    minus = loops(links)
                    actual[k, a] = ((plus-minus)*p).sum()/(2*eps)
                links[k] = old
            np.testing.assert_allclose(actual, action(q, p), atol=2.e-9, rtol=1.e-9)

    def test_local_comparison(self):
        rnd = np.random.default_rng(893)
        for n in (1, 2, 7, 19):
            scale = 1/(100*n**1.5)
            q = rnd.standard_normal((n, 3))
            q *= scale/np.linalg.norm(q)
            p = rnd.standard_normal((n, 3))
            base = np.vstack([p, -p, np.diff(np.vstack([np.zeros(3), p, np.zeros(3)]), axis=0)])
            self.assertLessEqual(np.linalg.norm(action(q, p)-base),
                                 np.linalg.norm(base)/(20*n))
            norms = np.linalg.norm(q, axis=1)
            haar = np.prod((np.sin(norms)/norms)**2)
            self.assertGreaterEqual(haar+1.e-14, 1-scale**2/3)
            potential = 4*(np.sin(norms/2)**2).sum()
            self.assertGreaterEqual(potential, (1-scale**2/12)*scale**2-1.e-18)

    def test_exact_margins(self):
        margins = weak.margins()
        self.assertEqual(margins['gap'], Q(5483, 5000))
        for n in (1, 2, 3, 11, 64, 10**6):
            rho_sq = Q(1, 10000*n**3)
            self.assertEqual(weak.threshold(n)/rho_sq, Q(1, 100*n))
            d = Q(1, 20*n)
            j = 1-rho_sq/3
            cmin, cmax = j*(1-d)**2, (1+d)**2/j
            self.assertGreaterEqual(cmin, 1-margins['lower_loss']/n)
            self.assertLessEqual(cmax, 1+margins['upper_loss']/n)
            gap = 2*cmin-(cmax-cmin)*Q(13*n, 5)-Q(171, 1000*n)
            self.assertGreaterEqual(gap, margins['gap'])

    def test_flat_spectrum(self):
        for n in (1, 2, 3, 12, 128):
            edges = np.diff(np.vstack([np.zeros(n), np.eye(n), np.zeros(n)]), axis=0)
            metric = 2*np.eye(n)+edges.T @ edges
            frequencies = np.sqrt(np.linalg.eigvalsh(metric)/2)
            np.testing.assert_allclose(frequencies, weak.frequencies(n), atol=1.e-14)
            e0, e1 = weak.oscillator_levels(n)
            self.assertAlmostEqual(e1-e0, 2*frequencies[0], places=12)
            self.assertAlmostEqual(e0, 1.5*sum(frequencies), places=11)
        self.assertAlmostEqual(weak.limiting_gap(1), 2*sqrt(2))
        self.assertAlmostEqual(weak.limiting_gap(2), sqrt(6))
        self.assertGreater(weak.limiting_gap(31), weak.limiting_gap(32))
        self.assertGreater(weak.limiting_gap(32), 2)

    def test_fixed_length_floor(self):
        for n in (1, 2, 5, 8, 32):
            w = weak.threshold(n)
            self.assertEqual(weak.log_floor(n, w), 0)
            self.assertLess(weak.log_floor(n), weak.log_floor(n, 2*w))
            self.assertLess(weak.log_floor(n, 2*w), weak.log_floor(n, 1))
            self.assertAlmostEqual(weak.log_floor(n, 1),
                                   log(1.5)-64*n+(6*n+2)*log(0.6))
        for n in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                weak.threshold(n)
        for x in (0, -1, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                weak.log_floor(3, x)


if __name__ == '__main__':
    unittest.main()
