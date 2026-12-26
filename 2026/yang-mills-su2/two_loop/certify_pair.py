"""Exact rational certificate for two open SU(2) squares sharing one link.

Run without arguments to verify the bundled witness. --build regenerates it.
No floating point eigensolver, sampled gap or numerical input is used.
See README.md for the form comparison, spin tails and analytic pieces.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm
from pathlib import Path

TARGET = Q(27, 16)
START, STOP = Q(1, 8), Q(2)
SIZE = 32                   # number of retained Gegenbauer indices
GRID = 2**24                # dyadic thresholds for the scaled energy x*h
TABLE = Path(__file__).with_name("intervals.csv")
FIELDS = ("left", "right", "radial0_lo", "radial1_lo", "angular0_lo",
          "trial0_hi", "aGap_lo")
REDUCED = Q(3, 4)


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def analytic_checks():
    """Downward rational bounds for the hand proof in README.md."""
    lo2, hi2 = Q(1414213, 10**6), Q(1414214, 10**6)
    lo115, lo6 = Q(10723805, 10**6), Q(2449489, 10**6)
    require(0 < lo2**2 < 2 < hi2**2 and lo115**2 < 115 and lo6**2 < 6, 'radicals')
    require(10*lo115-Q(230, 3) > (Q(9, 7)+3*hi2)**2, 'first analytic branch')
    require(Q(547, 600)*lo2 > Q(9, 7), 'second analytic branch')
    weak = 5*lo6/2-3*hi2-Q(235, 192)*START
    strong = 9*STOP/8-Q(64, 75)/STOP**3
    require(weak > TARGET and strong > TARGET, 'tails')
    return weak, strong


def jacobi(x, ell, lower, size=SIZE):
    """Diagonal times d, common denominator d, and squared off-diagonals.

    The lower head has a -1 boundary correction, the upper head is a Ritz
    compression. Rotor coefficient q=3/4 for comparison and 1 for the trial.
    """
    x = Q(x)
    if ell not in (0, 1) or size < 2 or x <= 0:
        raise ValueError("invalid rotor parameters")
    k = (REDUCED if lower else 1)*x*x/2
    d = lcm(k.denominator, GRID)
    diag = [2*d + (k.numerator*(d//k.denominator))*(n+ell)*(n+ell+2)
            for n in range(size)]
    if lower:
        diag[-1] -= d
    off2 = [((n+1)*(n+2*ell+2), (n+ell+1)*(n+ell+2))
            for n in range(size-1)]
    return diag, d, off2


def count(matrix, level):
    """Number of head eigenvalues strictly below level, by Sturm signs.

    Integer determinants equal the scaled leading principal minors times
    positive row denominators. An internal zero is skipped. The final zero
    (if present) is excluded from the strict count.
    """
    diag, d, off2 = matrix
    level = Q(level)
    if d % level.denominator:
        raise ValueError("level is not on the chosen grid")
    a = level.numerator*(d//level.denominator)
    prev, cur = 1, diag[0]-a
    sign = -1 if cur < 0 else 1
    changes = int(cur < 0)
    last_den = 1
    for i, (num, den) in enumerate(off2, 1):
        nxt = (diag[i]-a)*den*cur - d*d*num*last_den*prev
        if nxt and (nxt < 0) != (sign < 0):
            changes += 1
            sign = -sign
        last_den = den
        prev, cur = cur, nxt
    return changes


def tail_floor(x, ell, size=SIZE):
    return REDUCED*Q(x)**2*(size+ell)*(size+ell+2)/2


def locate(matrix, index):
    """Two adjacent grid points bracketing eigenvalue index (zero-based)."""
    diag, d, _ = matrix
    if not 0 <= index < len(diag):
        raise ValueError('eigenvalue index outside the head')
    # Rayleigh on the first index+1 rows and row radius at most 2.
    ceil = max(diag[:index+1])//d + 3
    a, b = 0, ceil*GRID
    require(count(matrix, 0) <= index < count(matrix, ceil), 'initial bracket')
    while b-a > 1:
        m = (a+b)//2
        if count(matrix, Q(m, GRID)) <= index:
            a = m
        else:
            b = m
    return Q(a, GRID), Q(b, GRID)


@lru_cache(None)
def lower_levels(x):
    radial = jacobi(x, 0, True)
    return (locate(radial, 0)[0], locate(radial, 1)[0],
            locate(jacobi(x, 1, True), 0)[0])


@lru_cache(None)
def trial_upper(x):
    return locate(jacobi(x, 0, False), 0)[1]


def interval_bound(right, a, b, c, u):
    return (min(a+b, 2*c)-2*u)/right


def split(left, right, depth=0):
    a, b, c = lower_levels(left)
    u = trial_upper(right)
    value = interval_bound(right, a, b, c, u)
    if value >= TARGET:
        yield left, right, a, b, c, u, value
        return
    require(depth < 18, 'criterion failed at maximum depth')
    mid = (left+right)/2
    yield from split(left, mid, depth+1)
    yield from split(mid, right, depth+1)


def generate():
    for k in range(-3, 1):
        yield from split(Q(2)**k, Q(2)**(k+1))


def verify(rows):
    """Check coverage and each inequality from scratch, without bisection."""
    analytic_checks()
    last = START
    values = []
    for row in rows:
        left, right, a, b, c, u, value = map(Q, row)
        require(last == left < right <= STOP, 'noncontiguous coverage')
        require(0 <= a <= b <= tail_floor(left, 0), 'radial tail')
        require(0 <= c <= tail_floor(left, 1), 'angular tail')
        radial = jacobi(left, 0, True)
        require(count(radial, a) == 0 and count(radial, b) <= 1, 'radial head')
        require(count(jacobi(left, 1, True), c) == 0, 'angular head')
        require(count(jacobi(right, 0, False), u) >= 1, 'trial upper')
        require(interval_bound(right, a, b, c, u) == value >= TARGET, 'gap')
        values.append(value)
        last = right
    require(last == STOP, 'missing final endpoint')
    return len(values), min(values)


def read(path=TABLE):
    with Path(path).open(encoding='utf-8', newline='') as f:
        reader = csv.reader(f)
        require(tuple(next(reader)) == FIELDS, 'wrong columns')
        return [tuple(map(Q, row)) for row in reader]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', action='store_true')
    args = parser.parse_args()
    if args.build:
        data = list(generate())
        verify(data)
        with TABLE.open('w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(FIELDS)
            writer.writerows(data)
    number, bound = verify(read())
    print('Certified intervals:', number)
    print('Minimum interval bound:', bound)
    print('Whole positive axis, eta=1: aGap >=', TARGET)
