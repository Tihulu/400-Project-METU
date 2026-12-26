"""Untruncated strong-coupling estimate on every finite open SU(2) strip.

See STRONG.md for the analytic argument. The exact checks and the illustrative
floating point calculator use only the Python standard library.
"""
from fractions import Fraction as Q
from math import isfinite, sqrt

X_MIN = Q(10, 3)
A_MAX = 16 / X_MIN**2
BETA = Q(71, 78)
RADII = (Q(17, 25), Q(87, 200), Q(57, 100), Q(9, 25))
WEIGHT = (RADII[2] + RADII[3]) / 2
SLOPE = Q(291, 400)


def majorant(A):
    """Return rows (constant, linear, quadratic) for M_V, M_H, N_V, N_H."""
    A = Q(A)
    r, d, b, c = RADII
    B = A*A / 12
    lv = A*(3*r / 4 + (b + 2*c) / 4) / 3
    lh = A*(3*d / 4 + (2*b + c) / 8) / 3
    qv, qh = r*WEIGHT / 3, d*WEIGHT / 3
    return ((B, lv, qv),
            (11*B / 16, lh, qh),
            (33*B / 52, BETA*lv, BETA*qv),
            (127*B / 312, BETA*lh, BETA*qh))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def endpoint_checks():
    """Check channel totals, all comparisons of constants and contraction."""
    require(BETA == (1 + Q(32, 39)) / 2, 'output factor')
    # Four types: equal faces, shared anchor, external anchor with
    # the common edge in spin zero or one, respectively.
    weights = (Q(2, 3), Q(32, 39), Q(2, 3), Q(6, 13))
    costs = ((2*9, 2*3, 4*3, 4*3), (9, 0, 4*3, 4*3))
    for row, m, n in zip(costs, (Q(1), Q(11, 16)), (Q(33, 52), Q(127, 312))):
        require(Q(sum(row), 24**2) == m / 12, 'M anchoring')
        require(sum(a*b for a, b in zip(row, weights)) / 24**2 == n / 12,
                'N anchoring')
    _, _, b, c = RADII
    require(0 < c < b and Q(2, 3) <= 3*BETA / 4, 'mixed cost')
    require(b*b <= 2*(BETA*WEIGHT)**2, 'large input on a rung')
    rows = majorant(A_MAX)
    image = tuple(R - C - L - D for R, (C, L, D) in zip(RADII, rows))
    derivative = tuple(R - L - 2*D for R, (_, L, D) in zip(RADII, rows))
    require(min(image+derivative) > 0, 'invariance and contraction')
    require((3 - 3*A_MAX / 4 - WEIGHT) / 2 == SLOPE, 'gap at endpoint')
    # Lower comparison for the drift obstruction on 0 < x <= 6/5.
    z, upper = Q(6, 5), Q(17, 12)
    require(z*z < 2 < upper**2 and 3*upper*z < 8, 'weak endpoint')
    require(24*(4/z**2-3*upper/z+Q(7, 6)) > 9, 'weak drift obstruction')
    return image, derivative


def exact_bound(x, eta=1):
    """Exact rational evaluation. Supply Fraction(10,3) for the endpoint."""
    x, eta = Q(x), Q(eta)
    if x <= 0 or eta <= 0:
        raise ValueError('x and eta must be positive')
    A = 16*eta/(x*x)
    if A > A_MAX:
        return None
    return x*(3 - 3*A/4 - WEIGHT*(A/A_MAX)**2)/2


def bound(x, eta=1):
    """Floating point illustration. None means no estimate from this test."""
    x, eta = float(x), float(eta)
    if not (isfinite(x) and isfinite(eta) and x > 0 and eta > 0):
        raise ValueError('x and eta must be finite and positive')
    root = sqrt(eta)
    if x < float(X_MIN)*root:
        return None
    A = 16*(root/x)**2
    return (x/2)*(3 - 3*A/4 - float(WEIGHT)*(A/float(A_MAX))**2)


if __name__ == '__main__':
    image, derivative = endpoint_checks()
    print('Radius margins:', *image)
    print('Derivative margins:', *derivative)
    print('Lipschitz bound:', 1-min(d/r for d, r in zip(derivative, RADII)))
    print('Every finite open strip, x >= (10/3) sqrt(eta): aGap >= 291 x / 400')
    for x in [X_MIN, Q(7, 2), 4, 5, 6, 10]:
        value = exact_bound(x)
        print(f'x={str(x):>4}   eta=1   bound={value}   approx. {float(value):.8f}')
