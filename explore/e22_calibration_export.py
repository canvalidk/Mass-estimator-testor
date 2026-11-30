"""One-sided 95% calibration for the mathematical E21 common-instrument rule."""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import lru_cache
from math import isfinite

import numpy as np
from scipy.special import betaincinv

from explore.e22_common_arc import exact_rational


Q = Fraction
HALF = Q(1, 2)
ALPHA = Q(1, 20)
CHI2_UPPER_95 = Q("3.841459")
DOWN = Context(prec=42, rounding=ROUND_FLOOR)
UP = Context(prec=42, rounding=ROUND_CEILING)
SCALE = 10**27


def _decimal(x, upper):
    ctx = UP if upper else DOWN
    return ctx.divide(Decimal(x.numerator), Decimal(x.denominator))


def _power(x, r, upper):
    """Directed bound for a rational base and exponent."""
    if r == 0 or x == 1:
        return Q(1)
    if not x:
        if r < 0:
            raise ZeroDivisionError
        return Q(0)
    if r == 1:
        return x
    inner_upper = upper if r > 0 else not upper
    base = _decimal(x, inner_upper)
    if base == 1:
        return Q(1)
    adjacent = UP.next_plus if upper else DOWN.next_minus
    if r == HALF:
        return Q(adjacent(DOWN.sqrt(base)))
    # Decimal ln, sqrt and exp are correctly rounded to nearest. Include
    # the adjacent representable number on the necessary side.
    log_value = DOWN.ln(base)
    log_bound = UP.next_plus(log_value) if inner_upper else DOWN.next_minus(log_value)
    exponent = _decimal(Q(log_bound) * r, upper)
    return Q(adjacent(DOWN.exp(exponent)))


def _tick(x, upper):
    """Round a bounded ordinate to a shared denominator before summing."""
    n, d = x.numerator * SCALE, x.denominator
    return -(-n // d) if upper else n // d


@lru_cache(maxsize=32)
def _angle_nodes(cells):
    """Enclose sin²(pi*j/(2*cells)) by repeated square roots (dyadic mesh)."""
    if cells < 2 or cells & (cells-1):
        raise ValueError("cells must be a power of two >= 2")
    cosines = [(Q(1), Q(1)), (Q(-1), Q(-1))]
    while len(cosines) <= cells:
        n = len(cosines)-1
        nodes = [None]*(2*n+1)
        nodes[::2] = cosines
        for j in range(1, n+1, 2):
            lo, hi = cosines[j]
            left = (_power((1+lo)/2, HALF, False), _power((1+hi)/2, HALF, True))
            nodes[j] = left
            nodes[2*n-j] = (-left[1], -left[0])
        cosines = nodes
    return tuple(((1-hi)/2, (1-lo)/2) for lo, hi in cosines)


def central_tail(d, u, a, *, cells=256, upper=True):
    """Directed Darboux bound for P(G² sin²(theta) - uG > a)."""
    d, u, a = map(exact_rational, (d, u, a))
    if min(d, u) <= 0 or a < 0:
        raise ValueError("require positive df and Student coefficient, nonnegative shoulder")
    nodes = _angle_nodes(cells)
    ticks = 0
    for bounds in (nodes[1:] if upper else nodes[:-1]):
        z = bounds[int(upper)]
        root = _power(u*u+4*a*z, HALF, not upper)
        inv_g = 2*z/(u+root)
        base = 1-1/(1+2*inv_g)**2
        ticks += _tick(_power(base, d/2, upper), upper)
    return Q(ticks, SCALE*cells)


@lru_cache(maxsize=32)
def _beta_nodes(p, cells):
    return tuple((_power(Q(i, cells), 1/p, False), _power(Q(i, cells), 1/p, True))
                 for i in range(cells+1))


def _beta_part(p, q, t, cells, upper):
    # Incomplete beta on t <= 1/2. Substitution v=t*s^(1/p) removes
    # the singular density at zero. The remaining integrand is monotone.
    if q == 1:
        return _power(t, p, upper)/p
    nodes = _beta_nodes(p, cells)
    increasing = q < 1
    right = (increasing == upper)
    ticks = 0
    for pair in (nodes[1:] if right else nodes[:-1]):
        s = pair[int(right)]
        ticks += _tick(_power(1-t*s, q-1, upper), upper)
    return _power(t, p, upper) * max(0,ticks) / (p*SCALE*cells)


def _student_bounds(d, cells):
    p = d/2
    total = [sum((_beta_part(p, HALF, HALF, cells, up),
                  _beta_part(HALF, p, HALF, cells, up))) for up in (False, True)]
    y = betaincinv(float(p), .5, .05)
    if not 0 < y < 1:
        raise ArithmeticError("Student proposal outside numerical range")
    proposal = Q.from_float(float((1-y)/y))
    result = []
    for upper in (False, True):
        factor = 1+Q(1, cells)
        for _ in range(14):
            u = proposal * factor if upper else proposal/factor
            t = 1/(1+u)
            if t <= HALF:
                value = _beta_part(p, HALF, t, cells, upper)/total[int(not upper)]
            else:
                value = 1-_beta_part(HALF, p, 1-t, cells, not upper)/total[int(upper)]
            if (upper and value <= ALPHA) or (not upper and value >= ALPHA):
                result.append(u)
                break
            factor = 1+2*(factor-1)
        else:
            raise ArithmeticError("Student bracket inconclusive at this resolution")
    return result


@dataclass(frozen=True)
class CoefficientBounds:
    u_lower: Fraction
    u_upper: Fraction
    a_upper: Fraction


def _shoulder_proposal(d, u):
    # These floating-point operations only propose a point to verify.
    z = np.sin((np.arange(128)+.5)*np.pi/256)**2
    def probability(a):
        r = 2*z/(u+np.sqrt(u*u+4*a*z))
        return np.mean((4*r*(1+r)/(1+2*r)**2)**(d/2))
    lo, hi = 0., u*(1+u)
    while probability(hi) > .05:
        hi *= 2
        if not isfinite(hi):
            raise ArithmeticError("no finite shoulder proposal")
    for _ in range(35):
        mid = (lo+hi)/2
        if probability(mid) > .05:
            lo = mid
        else:
            hi = mid
    return Q.from_float(hi)


@lru_cache(maxsize=128)
def coefficient_bounds_95(count, *, cells=256):
    """Return provable rational coefficient bounds at the supplied exact count.

    Use 9/8 <= count <= 1025. ArithmeticError requests a conservative caller
    fallback. Cells control certificate resolution and do not change the level.
    """
    count = exact_rational(count)
    if not Q(9, 8) <= count <= 1025:
        raise ArithmeticError("count outside the verified evaluator range")
    _angle_nodes(cells)
    d = count-1
    ul, uh = _student_bounds(d, cells)
    proposal = _shoulder_proposal(float(d), float(ul))
    factor = 1+Q(1, cells)
    for _ in range(16):
        a = proposal * factor
        if central_tail(d, ul, a, cells=cells, upper=True) <= ALPHA:
            return CoefficientBounds(ul, uh, a)
        factor = 1+2*(factor-1)
    raise ArithmeticError("shoulder certificate inconclusive at this resolution")
