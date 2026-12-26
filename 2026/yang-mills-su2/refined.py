"""A second Picard step for the untruncated, finite open SU(2) lattice.
See REFINEMENT.md. Inputs x = g0^2, eta as in bound.py. Output a times the
gap, evaluated in floating point. None indicates an inconclusive estimate.
"""
import csv
from fractions import Fraction as Q
from math import isfinite, sqrt
from pathlib import Path

K = Q(23, 39)    # N(y) / B upper bound
H = Q(47, 56)    # R(y) / B upper bound
BETA = Q(71, 78)  # N output discount
X_MIN = Q(23, 4)  # minimum x / sqrt(eta) used in the proposition


def majorant(A):
    """Return B, C, L for q(r) = C + L*r + BETA*r^2/3. Supports Fractions."""
    B = 7*A*A/32
    C = (K+H)*A*B/3 + (1+H)*K*B*B/6
    L = (A + K*B + BETA*(3*A/4 + H*B))/3
    return B, C, L


def endpoint_checks():
    """Verify the channel counts and proposition endpoint with exact arithmetic."""
    # (anchored cost in t^2, output energy, twice the anchor spin)
    rows = [(4*9, Q(8), 2), (12*3, Q(13, 2), 2),
            (72*3, Q(9, 2), 1), (72*3, Q(13, 2), 1)]
    total = sum(cost for cost, _, _ in rows)
    assert total == 504 and Q(total, 48**2) == Q(7, 32)
    cas = lambda j: Q(j*(j+2), 4)
    theta = lambda j: 8*cas(j)/(j+1)
    assert sum(cost*theta(j)/E for cost, E, j in rows) == K*total
    assert sum(cost*(1-cas(j)/E) for cost, E, j in rows) == H*total
    assert BETA == (1+Q(32, 39))/2
    A, r = 32/X_MIN**2, Q(1, 2)
    B, C, L = majorant(A)
    # These differences are the exact three margins quoted in the note.
    margins = (r-C-L*r-BETA*r*r/3, 1-L-2*BETA*r/3,
               (3-A-K*B-BETA*r)/2-Q(13, 18))
    assert all(m > 0 for m in margins)
    return margins


def refined_bound(x, eta=1.):
    """Smaller-root lower estimate in lattice units. See endpoint_checks for proof."""
    if not (isfinite(x) and isfinite(eta) and x > 0 and eta > 0):
        raise ValueError('x and eta must be finite and positive')
    scale = sqrt(eta)
    if x < float(X_MIN)*scale:
        return None
    A = 32*(scale/x)**2
    B, C, L = majorant(A)
    d = 1-L
    # Rationalized smaller root avoids subtracting close numbers for large x.
    r = 2*C/(d+sqrt(d*d-4*BETA*C/3))
    return (x/2)*(3-A-K*B-BETA*r)


def run():
    endpoint_checks()
    path = Path(__file__).parent / 'data' / 'refined.csv'
    path.parent.mkdir(exist_ok=True)
    with path.open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['eta', 'x', 'lower_bound_a_gap', 'status'])
        for eta in [1, 2]:
            for x in [1, 2, 4, 5, 5.5, 5.75, 5.8, 6, 7, 8, 9, 10, 12, 16]:
                gap = refined_bound(x, eta)
                writer.writerow([eta, x, gap,
                                 'inconclusive' if gap is None else 'proved_in_draft'])


if __name__ == '__main__':
    run()
