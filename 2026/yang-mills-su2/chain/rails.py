"""Three- and four-plaquette all-x checks, with extensions to longer chains.

Run as 'python chain/rails.py' to check the supplied dyadic energy witnesses.
Adding --build regenerates them. Uses only the Python standard library.
The all-spin comparison and the N>=5 obstruction are in RAILS.md.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm
from pathlib import Path
import sys

if __name__ == '__main__' or not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from two_loop.certify_pair import GRID, count, locate, require

END, INNER, TRIAL = Q(3, 4), Q(1, 2), Q(1)
SIZE = 32
TABLE = Path(__file__).with_name('rails.csv')
# At and above each threshold, up to the next threshold, verify lengths
# 3..n_max. Below 1/16 the two short chains use analytic estimates.
STEPS = ((Q(1, 16), 4), (Q(5, 8), 5), (Q(1), 6), (Q(3, 2), 10),
         (Q(2), 20), (Q(5, 2), 40), (Q(3), 80))
STOP = Q(10, 3)
HEADER = ('left', 'right', 'max_n', 'end0', 'end1', 'end_ang',
          'inner0', 'inner1', 'inner_ang', 'trial_upper',
          'lower_n3', 'lower_n4', 'lower_max_n')


def short_tail(n):
    """Rational lower estimate on 0<x<=1/16 for n=3 or 4."""
    if n not in (3, 4):
        raise ValueError('only N=3,4 have this positive weak estimate')
    # 1.224744 < sqrt(3/2), 1.414214 > sqrt(2).
    a, b = Q(1224744, 10**6), Q(1414214, 10**6)
    require(a*a < Q(3, 2) and b*b > 2, 'invalid radical bounds')
    # A radial excitation on an end costs at least the interior estimate.
    require(2*(a-1) > Q(169, 384*16), 'end vs interior')
    intercept = 3*a+Q(3, 2)*(n-2)+2-Q(3, 2)*b*n
    slope = Q(7*n, 12)-Q(27*(n+1), 64)-Q(169, 192)
    require(slope < 0, 'endpoint choice')
    return intercept+slope/16


def matrix(x, q, ell):
    """Scaled Jacobi head. Correct the lower head at the last diagonal."""
    k = q*x*x/2
    d = lcm(k.denominator, GRID)
    diag = [2*d+int(d*k)*j*(j+2) for j in range(ell, SIZE+ell)]
    if q != TRIAL:
        diag[-1] -= d
    off = [((n+1)*(n+2*ell+2), (n+ell+1)*(n+ell+2)) for n in range(SIZE-1)]
    return diag, d, off


@lru_cache(None)
def lower(x, q):
    d = matrix(x, q, 0)
    return locate(d, 0)[0], locate(d, 1)[0], locate(matrix(x, q, 1), 0)[0]


@lru_cache(None)
def upper(x):
    return locate(matrix(x, TRIAL, 0), 0)[1]


def result(n, right, end, inner, trial):
    """The angular case needs at least two nontrivial site representations."""
    if n < 3:
        raise ValueError('expected N>=3')
    a, b, c = end
    i, j, k = inner
    extras = [b-a, j-i, 2*(c-a), c-a+k-i]
    if n >= 4:
        extras.append(2*(k-i))
    return (2*a+(n-2)*i+min(extras)-n*trial)/right


def cell_values(nmax, right, end, inner, trial):
    # Beyond n=4 the expression is affine, so endpoints suffice for the range.
    return tuple(result(n, right, end, inner, trial) for n in (3, 4, nmax))


def adequate(values):
    g3, g4, glast = values
    return g3 >= Q(3, 4) and min(g4, glast) >= Q(1, 8)


def split(l, u, nmax, depth=0):
    e, i, v = lower(l, END), lower(l, INNER), upper(u)
    values = cell_values(nmax, u, e, i, v)
    if adequate(values):
        yield l, u, nmax, *e, *i, v, *values
        return
    require(depth < 18, f'cannot certify N={nmax} at [{l}, {u}]')
    mid = (l+u)/2
    yield from split(l, mid, nmax, depth+1)
    yield from split(mid, u, nmax, depth+1)


def generate():
    for (l, nmax), (u, _) in zip(STEPS, STEPS[1:]+((STOP, 0),)):
        yield from split(l, u, nmax)


def levels_ok(x, q, abc):
    a, b, c = abc
    require(0 <= a <= b and a <= c, 'threshold order')
    require(b <= q*x*x*SIZE*(SIZE+2)/2, 'radial tail')
    require(c <= q*x*x*(SIZE+1)*(SIZE+3)/2, 'angular tail')
    d = matrix(x, q, 0)
    require(count(d, a) == 0 and count(d, b) <= 1, 'radial levels')
    require(count(matrix(x, q, 1), c) == 0, 'angular level')


def verify(rows):
    """Verify exact inertia, tail separation, cell coverage and length ranges."""
    require(short_tail(3) >= Q(3, 4) and short_tail(4) >= Q(1, 8), 'weak endpoint')
    previous = STEPS[0][0]
    values = []
    for row in rows:
        l, u, nmax, a, b, c, i, j, k, trial, *claims = map(Q, row)
        require(previous == l < u <= STOP, 'bad interval')
        stage = max(m for m,(start,_) in enumerate(STEPS) if start <= l)
        require(nmax == STEPS[stage][1], 'length mismatch')
        require(u <= (STEPS[stage+1][0] if stage+1 < len(STEPS) else STOP), 'crosses threshold')
        end, inner = (a,b,c), (i,j,k)
        levels_ok(l, END, end)
        levels_ok(l, INNER, inner)
        require(count(matrix(u, TRIAL, 0), trial) >= 1, 'trial level')
        bounds = cell_values(int(nmax), u, end, inner, trial)
        require(adequate(bounds) and bounds == tuple(claims), 'lower bounds')
        values.append(bounds)
        previous = u
    require(previous == STOP, 'missing last endpoint')
    return len(values), tuple(map(min, zip(*values)))


def read():
    with TABLE.open(encoding='utf-8', newline='') as f:
        items = csv.reader(f)
        require(tuple(next(items)) == HEADER, 'unexpected columns')
        return [tuple(map(Q, row)) for row in items]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', action='store_true')
    if parser.parse_args().build:
        rows = list(generate())
        verify(rows)
        with TABLE.open('w', newline='', encoding='utf-8') as f:
            w = csv.writer(f)
            w.writerow(HEADER)
            w.writerows(rows)
    print('Tail floors:', short_tail(3), short_tail(4))
    print('Interval count and minimum lower estimates:', verify(read()))
