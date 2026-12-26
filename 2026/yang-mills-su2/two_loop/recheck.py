"""Independent audit of intervals.csv via reverse rational elimination.

This checks the middle interval only. The analytic comparisons and tails
are on pages 11-14 of the note. Run with Python 3.10+, no dependencies.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def inertia(x, angular, reduced, threshold):
    """Reverse LDL^T elimination on C_n^(angular+1), 0 <= n < 32."""
    t = x*x*(Q(3, 8) if reduced else Q(1, 2))
    last = 31+angular
    if reduced:
        check(t*(last+1)*(last+3) > threshold, 'tail not separated')
    pivot = 2+t*last*(last+2)-threshold-int(reduced)
    check(pivot, 'singular pivot')
    negative = int(pivot < 0)
    for k in reversed(range(angular, last)):
        hopping_sq = 1-Q(angular*(angular+1), (k+1)*(k+2))
        pivot = 2+t*k*(k+2)-threshold-hopping_sq/pivot
        check(pivot, 'singular pivot')
        negative += int(pivot < 0)
    return negative


def audit():
    next_x = Q(1, 8)
    smallest = None
    count = 0
    with Path(__file__).with_name('intervals.csv').open(encoding='utf8', newline='') as f:
        items = csv.reader(f)
        next(items)
        for line in items:
            x, y, a, b, c, u, gap = map(Q, line)
            check(x == next_x < y, 'interval discontinuity')
            check(inertia(x, 0, True, a) == 0, 'radial ground')
            check(inertia(x, 0, True, b) == 1, 'radial excitation')
            check(inertia(x, 1, True, c) == 0, 'relative angular excitation')
            check(inertia(y, 0, False, u) == 1, 'trial')
            check(gap*y+2*u == min(a+b, 2*c) and 16*gap >= 27, 'gap inequality')
            next_x = y
            count += 1
            smallest = gap if smallest is None else min(smallest, gap)
    check(next_x == 2 and count == 470, 'incomplete cover')
    return count, smallest


if __name__ == '__main__':
    print('Reverse rational elimination:', *audit())
