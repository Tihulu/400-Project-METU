"""Finite-volume strong-coupling bound derived in SU2-Gap-Note.tex.
x = g_0^2. The trace is unnormalized. eta > 0 controls its coefficient.
Returned numbers are in lattice units. None means this test is inconclusive.
"""
from math import sqrt, isfinite
from fractions import Fraction as Q
import csv
from pathlib import Path


def source(x, eta=1.):
    if not (isfinite(x) and isfinite(eta) and x>0 and eta>0):
        raise ValueError('x and eta must be finite and positive')
    return 32*eta/x**2


def volume_bound(x, eta=1.):
    """Use a smaller invariant ball where possible. No link cutoff."""
    A = source(x,eta)
    if x < 6*sqrt(eta):
        return None
    d = 1 - 7*A/12
    c = 7*A*A/32
    r = 2*c/(d+sqrt(d*d-4*c/3))
    return x*(3-A-r)/2


def minimum_norm(x, eta=1.):
    """Necessary M for an exact log vacuum, if some link has four faces."""
    A = source(x,eta)
    return 2*A/(1+sqrt(1+4*A/3))


def method_obstructed(x, eta=1.):
    """Only excludes the particular estimate based on M<3."""
    return source(x,eta)>=6


def endpoint_checks():
    A = Q(8,9)
    r = Q(2,3)
    counts = (4*9, 12*3, 72*6)
    assert Q(sum(counts),48**2)==Q(7,32)
    assert Q(7,32)*A*A + Q(7,12)*A*r + r*r/3 == r
    assert Q(7,12)*A + 2*r/3 == Q(26,27) < 1
    assert (3-A-r)/2 == Q(13,18)


def run():
    endpoint_checks()
    path = Path(__file__).parent/'data'/'bound.csv'
    with path.open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['eta','x','A','lower_bound_a_gap','M_min_if_four_faces','status'])
        for eta in [1.,2.]:
            for x in [.25,.5,1.,2.,2.5,3.,4.,5.,6.,6.5,7.,8.,9.,10.,12.,16.]:
                result=volume_bound(x,eta)
                status = ('proved_in_draft' if result is not None else
                          'M_lt_3_impossible_with_four_faces' if method_obstructed(x,eta)
                          else 'inconclusive')
                out.writerow([eta,x,source(x,eta),result,minimum_norm(x,eta),status])


if __name__ == '__main__':
    run()
