"""Continuous mass cost for two scalar readings measured on different instruments.

On either unit chart, m=x or m=1/x, each summand is a ratio of two
quadratics. Their sum P/Q has positive Q. Stationary costs therefore come
from P'Q-PQ' (degree at most six), and a level L cuts P-LQ (degree at most
four). The negative charts complete the projective line for the unconstrained
minimum. Rational Sturm sequences isolate distinct roots, including tangencies,
without sampling the mass axis. Coefficients use the exact values of supplied
numbers, including binary floats. Reported costs and endpoints are rounded to
floats; distinct extremely close roots can therefore display the same value.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import zip_longest
import math

import numpy as np


@dataclass(frozen=True)
class HeterogeneousCost:
    physical_minimum: float
    line_minimum: float
    physical_maximum: float
    intervals: tuple | None
    best_mass: float
    line_maximum: float


def _fraction(value):
    try:
        value = Fraction(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("readings, covariance entries and finite levels must be real numbers") from exc
    # Convert fixed-width NumPy integer scalars before polynomial arithmetic.
    return Fraction(int(value.numerator), int(value.denominator))


def _trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def _add(p, q, factor=1):
    return _trim([a + factor*b for a, b in zip_longest(p, q, fillvalue=0)])


def _multiply(p, q):
    result = [0] * (len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return _trim(result)


def _derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def _primitive(p):
    if not p:
        return []
    den = math.lcm(*(c.denominator for c in p))
    integers = [int(c*den) for c in p]
    div = math.gcd(*integers)
    return [c//div for c in integers]


def _value(p, x):
    value = 0
    for c in reversed(p):
        value = value*x+c
    return value


def _sign(p, x):
    # Sign of the homogeneous integer polynomial at x=n/d, avoiding divisions.
    n, d = x.as_integer_ratio()
    value, power = p[-1], d
    for c in reversed(p[:-1]):
        value = n*value + power*c
        power *= d
    return (value > 0) - (value < 0)


def _sturm(p):
    seq = [p, _derivative(p)]
    while len(seq[-1]) > 1:
        rem, divisor = seq[-2], seq[-1]
        while len(rem) >= len(divisor):
            shift = len(rem)-len(divisor)
            lead = rem[-1] if divisor[-1] > 0 else -rem[-1]
            rem = _primitive(_add([v*abs(divisor[-1]) for v in rem], [0]*shift+divisor, -lead))
        if not rem:
            break
        seq.append([-v for v in rem])
    return seq


def _quotient(p, divisor):
    rem = p.copy()
    result = [0] * (len(p)-len(divisor)+1)
    while len(rem) >= len(divisor):
        i = len(rem)-len(divisor)
        result[i] = Fraction(rem[-1], divisor[-1])
        rem = _add(rem, [0]*i+divisor, -result[i])
    assert not rem
    return _primitive(result)


def _refine(p, lo, hi, resolved):
    """A strict bracket (or exact dyadic root) for the single root in (lo,hi]."""
    right = _sign(p, hi)
    if right == 0:
        return hi, hi
    first, last = lo, hi
    while (lo == first or hi == last or (hi-lo)*2**64 > lo
           or (resolved is not None and not resolved(lo, hi))):
        mid = (lo+hi)/2
        sign = _sign(p, mid)
        if sign == 0:
            return mid, mid
        if sign == right:
            hi = mid
        else:
            lo = mid
    return lo, hi


def _interior_roots(poly, resolved=None):
    """Disjoint rational enclosures of distinct roots strictly between 0 and 1."""
    p = _primitive(poly)
    while p and p[0] == 0:
        p = p[1:]
    while len(p) > 1 and sum(p) == 0:
        p = _quotient(p, [-1, 1])
    if len(p) < 2:
        return []
    seq = _sturm(p)
    if len(seq[-1]) > 1:  # Remove the gcd with p' for ordinary signed crossings.
        p = _quotient(p, seq[-1])
        seq = _sturm(p)

    def variations(x):
        signs = [v for s in seq if (v := _sign(s, x))]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    left, right = Fraction(0), Fraction(1)
    pending = [(left, right, variations(left), variations(right))]
    roots = []
    while pending:
        lo, hi, v_lo, v_hi = pending.pop()
        if v_lo == v_hi:
            continue
        if v_lo-v_hi == 1:
            roots.append(_refine(p, lo, hi, resolved))
            continue
        mid = (lo+hi)/2
        v_mid = variations(mid)
        pending.extend([(mid, hi, v_mid, v_hi), (lo, mid, v_lo, v_mid)])
    return roots


def _merge(pieces):
    merged = []
    for lo, hi in sorted(pieces):
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return merged


def _sublevel(poly, outward=False):
    zero, one = Fraction(0), Fraction(1)
    if not poly:
        return [(zero, one)]
    cuts = [(zero, zero), *_interior_roots(poly), (one, one)]
    boundaries = cuts if outward else [((lo+hi)/2, (lo+hi)/2) for lo, hi in cuts]
    pieces = boundaries[1:-1]
    for x in (zero, one):
        if _value(poly, x) <= 0:
            pieces.append((x, x))
    for i, (left, right) in enumerate(zip(cuts, cuts[1:])):
        if _value(poly, (left[1]+right[0])/2) < 0:
            pieces.append((boundaries[i][0], boundaries[i+1][1]))
    return _merge(pieces)


def _float_endpoint(value, lower):
    rounded = float(value)
    if lower and rounded > value:
        return math.nextafter(rounded, -math.inf)
    if not lower and rounded < value:
        return math.nextafter(rounded, math.inf)
    return rounded


def _cost_resolved(lo, hi, residuals, dens, exact_fits, cut_tolerance):
    # Bound each row on the root bracket. Extremely close readings or nearly
    # singular covariances can require more bits for a cost than for its mass.
    if any(lo <= x <= hi for x in exact_fits):
        return True
    lower, upper = Fraction(0), Fraction(0)
    for residual, den in zip(residuals, dens):
        left, right = (_value(residual, x) for x in (lo, hi))
        n_lo = 0 if left*right <= 0 else min(left*left, right*right)
        n_hi = max(left*left, right*right)
        d_ends = [_value(den, x) for x in (lo, hi)]
        vertex = -den[1]/(2*den[2])
        d_lo = _value(den, vertex) if lo < vertex < hi else min(d_ends)
        lower += n_lo/max(d_ends)
        upper += n_hi/d_lo
    width = upper-lower
    resolved = width*2**58 <= lower or upper < Fraction(1, 2**1075)
    return resolved and (cut_tolerance is None or width <= cut_tolerance)


def heterogeneous_cost(force, acceleration, covariances, *, level=None, rise=None):
    """Two-row entry point used by the conditional determinant comparison."""
    if np.shape(force) != (2,):
        raise ValueError("expected two scalar readings and two 2x2 covariance matrices")
    return scalar_cost_profile(force, acceleration, covariances, level=level, rise=rise)


def scalar_cost_profile(force, acceleration, covariances, *, level=None, rise=None):
    """Return extrema and optionally invert an absolute cost or a nonnegative rise.

    Supply two or three scalar force/acceleration pairs and one positive-definite 2x2
    covariance per pair in (force, acceleration) order. The physical domain
    includes both 0 and infinity. The whole line includes negative slopes.
    ``best_mass`` is one physical minimizer, with zero on a flat curve.
    With ``level`` the cut uses the supplied absolute cost. With ``rise`` it
    uses an exact rational upper bound on the physical minimum plus the supplied
    rise, before any conversion to float. Because that bound is the actual cost
    at a rational mass (possibly a boundary), inversion always retains a mass.
    For a positive finite rise the excess over the ideal cutoff is at most
    rise/2**48, including when the rise lies below one ulp of the baseline.
    With zero rise, irrational minimizing costs can require a conservative
    enclosure whose cut exceeds the minimum by at most 2**-58 in absolute
    units. Rise-mode mass endpoints round outwards from rational root brackets.
    All reported extrema and absolute-level endpoints have float precision.
    """
    if level is not None and rise is not None:
        raise ValueError("supply either level or rise")
    force, acceleration, cov = (np.asarray(v, dtype=object) for v in (force, acceleration, covariances))
    if force.shape not in ((2,), (3,)) or acceleration.shape != force.shape or cov.shape != (*force.shape, 2, 2):
        raise ValueError("expected two or three scalar readings with a 2x2 covariance per row")
    rows = []
    for f, a, c in zip(force, acceleration, cov):
        ff, fa, af, aa = map(_fraction, c.flat)
        if ff <= 0 or fa != af or ff*aa <= fa*fa:
            raise ValueError("each covariance must be symmetric positive definite")
        rows.append((_fraction(f), _fraction(a), ff, fa, aa))
    finite_level = None if level in (None, math.inf, -math.inf) else _fraction(level)
    finite_rise = None if rise in (None, math.inf) else _fraction(rise)
    if finite_rise is not None and finite_rise < 0:
        raise ValueError("rise must be nonnegative")
    cut_tolerance = None if finite_rise is None else (
        finite_rise/2**48 if finite_rise else Fraction(1, 2**58))
    physical_values, line_values, charts = [], [], []
    for sign in (1, -1):
        for reciprocal in (False, True):
            nums, dens, fits, residuals = [], [], [], []
            for f, a, ff, fa, aa in rows:
                constant, linear = (f, -sign*a) if not reciprocal else (-sign*a, f)
                residuals.append([constant, linear])
                nums.append(_multiply([constant, linear], [constant, linear]))
                dens.append([aa, -2*sign*fa, ff] if reciprocal else [ff, -2*sign*fa, aa])
                if linear and 0 < -constant/linear < 1:
                    fits.append(-constant/linear)  # Captures shared exact fits at rational roots.
            p, q = [], [1]
            for numerator, denominator in zip(nums, dens):
                p = _add(_multiply(p, denominator), _multiply(q, numerator))
                q = _multiply(q, denominator)
            deriv = _add(_multiply(_derivative(p), q), _multiply(p, _derivative(q)), -1)
            exact_fits = [x for x in fits if _value(p, x) == 0]
            def resolved(lo, hi):
                return _cost_resolved(lo, hi, residuals, dens, exact_fits, cut_tolerance if sign > 0 else None)

            critical = [(lo+hi)/2 for lo, hi in _interior_roots(deriv, resolved)]
            points = [Fraction(0), Fraction(1), *critical, *fits]
            values = [_value(p, x)/_value(q, x) for x in points]
            line_values.extend(values)
            if sign < 0:
                continue
            masses = [(1/x if x else math.inf) for x in points] if reciprocal else points
            physical_values.extend(zip(values, masses))
            charts.append((p, q, reciprocal))
    minimum, best_mass = min(physical_values)
    if finite_rise is not None:
        finite_level = minimum + finite_rise
    pieces = []
    if finite_level is not None:
        for p, q, reciprocal in charts:
            for lo, hi in _sublevel(_add(p, q, -finite_level), outward=rise is not None):
                if reciprocal:
                    lo, hi = (1/hi if hi else math.inf), (1/lo if lo else math.inf)
                pieces.append((lo, hi))
    elif level == math.inf or rise == math.inf:
        pieces = [(0, math.inf)]
    intervals = None
    if rise is not None:
        intervals = tuple(_merge((_float_endpoint(lo, True), _float_endpoint(hi, False))
                                 for lo, hi in _merge(pieces)))
    elif level is not None:
        intervals = tuple((float(lo), float(hi)) for lo, hi in _merge(pieces))
    return HeterogeneousCost(float(minimum), float(min(line_values)),
                             float(max(physical_values)[0]), intervals, float(best_mass), float(max(line_values)))
