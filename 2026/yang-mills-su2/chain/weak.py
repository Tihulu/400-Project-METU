"""Explicit weak-coupling bounds for a finite open SU(2) ladder.

All inequalities in margins() use integer or rational arithmetic. The mode
frequencies and log summaries are numerical displays of analytic formulas.
Read WEAK.md for the comparison proof, quantifiers and normalization.
"""
from fractions import Fraction as Q
from math import cos, factorial, isfinite, log, pi, sqrt


def _length(n):
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError('n must be a positive integer')


def threshold(n):
    """Upper endpoint x = g_0^2 of the proven weak interval at eta = 1."""
    _length(n)
    return Q(1, 10**6*n**4)


def frequencies(n):
    """Normal frequencies of the comparison oscillator, each triply repeated."""
    _length(n)
    return tuple(sqrt(2-cos(pi*k/(n+1))) for k in range(1, n+1))


def limiting_gap(n):
    """Fixed-length limit as x goes to zero, in the singlet sector."""
    _length(n)
    return 2*sqrt(2-cos(pi/(n+1)))


def oscillator_levels(n):
    """First two invariant oscillator levels for the shifted Hamiltonian."""
    omega = frequencies(n)
    ground = 1.5*sum(omega)
    return ground, ground+2*omega[0]


def margins():
    """Check the uniform constants used in WEAK.md, exploiting 1/N <= 1."""
    def require(condition, label):
        if not condition:
            raise ArithmeticError(label)

    # delta <= d/N, 1-J <= j/N and tau <= t/N.
    d, j, t = Q(1, 20), Q(1, 30000), Q(1, 100)
    require(6**2 <= 2*(100*d)**2, 'relative derivative error')
    require(Q(1, 10**4*3) == j and Q(1, 10**4)*t == threshold(1), 'radius')
    c_minus_loss, c_plus_loss = Q(101, 1000), Q(103, 1000)
    require(2*d+j <= c_minus_loss, 'lower form comparison')
    require((2*d+d*d+j)/(1-j) <= c_plus_loss, 'upper form comparison')

    # pi^2 < 10 and sqrt(3) < 26/15.
    require(Q(22, 7)**2 < 10 and Q(26, 15)**2 > 3, 'elementary constants')
    energy = Q(13, 5)
    require(Q(3, 2)*Q(26, 15) <= energy, 'oscillator vacuum')
    require(energy+2*Q(26, 15) < 1/(10*t), 'outer potential')
    mass = 1-2*energy*t
    require(mass == Q(237, 250), 'cutoff trial mass')
    ims, trial = Q(83, 1000), Q(88, 1000)
    require(Q(15, 2)*(1+d)**2*t <= ims, 'localization loss')
    require(Q(15, 2)*(1+c_plus_loss)*t/mass <= trial, 'trial loss')
    gap = 2*(1-c_minus_loss)-(c_minus_loss+c_plus_loss)*energy-ims-trial
    require(gap == Q(5483, 5000) > 1, 'gap')

    # The one-link heat kernel at t = 8/x differs from one by <1/4.
    exp3_lo = sum(Q(3**i, factorial(i)) for i in range(9))
    require(exp3_lo > 20 and 4/(exp3_lo-4) < Q(1, 4), 'heat kernel')
    return dict(lower_loss=c_minus_loss, upper_loss=c_plus_loss,
                trial_mass=mass, ims_loss=ims, trial_loss=trial, gap=gap)


def log_floor(n, x=None):
    """Natural log of a valid lower bound. Omit x for one bound at all x>0.

    At x <= threshold(n) use the simplified weak bound 1. Otherwise use the
    elementary heat-kernel comparison alone, without the strong-coupling
    refinement in the main note. The formulas are rigorous, their display
    here is rounded to floating point.
    """
    w = threshold(n)
    if x is None:
        x = w
    elif not isfinite(x) or x <= 0:
        raise ValueError('x must be positive and finite')
    elif x <= w:
        return 0.0
    y = float(x)
    return log(1.5)+log(y)-64*n/y/y+2*(3*n+1)*log(0.6)


if __name__ == '__main__':
    print('Rational gap in weak interval:', margins()['gap'])
    print('N  weak endpoint     fixed-N limit    log(all-x floor)')
    for length in (1, 2, 3, 4, 8, 16, 32, 64):
        print(f'{length:2} {float(threshold(length)):14.6e} '
              f'{limiting_gap(length):15.10f} {log_floor(length):19.9e}')
