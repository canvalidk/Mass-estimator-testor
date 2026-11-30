"""A finite, continuously padding-neutral, cost-ordered scalar mass comparison.

The state is additive in second and fourth moments. The count affects the upper
angular tail; the lower tail uses a dimension-independent Gaussian bound.
Optimization uses Bernstein enclosures on the two compact unit mass charts.
The returned cost bounds hold with the numerical calibration constants fixed.
"""
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from itertools import count
import math

from scipy.special import betaincinv, betainccinv, erfinv, ndtri_exp

from explore.e20_grouping_cost import outward_mass_intervals
from explore.e20_heterogeneous_cost import _add, _fraction, _multiply, _sublevel

_DEN = [1, 0, 1]
_DEN2 = [1, 0, 2, 0, 1]


@dataclass(frozen=True)
class FadingAngularState:
    # Moment order is f**(degree-j)*a**j, j=0,...,degree.
    second: tuple
    fourth: tuple
    count: Fraction
    prob_zero: Fraction
    prob_one: Fraction

    @classmethod
    def from_rows(cls, rows):
        second, fourth = [Fraction(0)]*3, [Fraction(0)]*5
        effective, zero, one = Fraction(0), Fraction(1), Fraction(0)
        for force, acceleration in rows:
            force, acceleration = _fraction(force), _fraction(acceleration)
            chance = min(1, force*force+acceleration*acceleration)
            effective += chance
            one, zero = one*(1-chance)+zero*chance, zero*(1-chance)
            for moments, degree in ((second, 2), (fourth, 4)):
                for j in range(degree+1):
                    moments[j] += force**(degree-j)*acceleration**j
        return cls(tuple(second), tuple(fourth), effective, zero, one)

    def __add__(self, other):
        if not isinstance(other, FadingAngularState):
            return NotImplemented
        return FadingAngularState(tuple(a+b for a, b in zip(self.second, other.second)),
                                  tuple(a+b for a, b in zip(self.fourth, other.fourth)),
                                  self.count+other.count, self.prob_zero*other.prob_zero,
                                  self.prob_one*other.prob_zero+self.prob_zero*other.prob_one)


@dataclass(frozen=True)
class FadingAngularResult:
    intervals: tuple
    cost_lower: Fraction
    cost_upper: Fraction


def _bernstein(poly, degree):
    return tuple(sum((poly[j]*Fraction(math.comb(i, j), math.comb(degree, j))
                      for j in range(min(i+1, len(poly)))), Fraction(0)) for i in range(degree+1))


def _bisect(coefficients):
    level = coefficients
    left, right = [level[0]], [level[-1]]
    while len(level) > 1:
        level = tuple((a+b)/2 for a, b in zip(level, level[1:]))
        left.append(level[0])
        right.append(level[-1])
    return tuple(left), tuple(reversed(right))


def _perp_fourth(moments, h, s):
    # Sum [u_i*(h*v_i-s*u_i)]². Here u=a+xf and v=f-xa lack the
    # common angle denominator. The expression inside the square is a
    # linear combination of f², fa and a², explaining the five moments.
    factors = (_add(_multiply([0, 1], h), _multiply([0, 0, 1], s), -1),
               _add(_multiply([1, 0, -1], h), _multiply([0, 2], s), -1),
               _add(_multiply([0, -1], h), s, -1))
    result = []
    for i, left in enumerate(factors):
        for j, right in enumerate(factors):
            result = _add(result, _multiply(left, right), moments[i+j])
    return result


def _chart(second, fourth, determinant, good_odds, bad_odds, lower_z2, shell_ratio):
    ff, fa, aa = second
    k, h = [ff, -2*fa, aa], [aa, 2*fa, ff]
    s = [fa, ff-aa, -fa]
    h2 = _multiply(h, h) if determinant else [1]
    den = _multiply(_DEN2, h2)
    cost = _multiply(_multiply(k, _DEN), h2)
    fitted = _multiply(_multiply(h, _DEN), h2)
    cross2 = _multiply(_multiply(s, s), h2)
    lower_scale = _perp_fourth(fourth, h, s) if determinant else []

    # Each branch score is the minimum of a short list of rational functions.
    # Go below zero on a sufficiently bad ratio so a remote mass cannot
    # set the cutoff for nearby masses through the cost ordering.
    good_bases = (cost, _add(_add(fitted, fitted), cost, -1))
    bad_bases = (cost, _add(_add(cost, cost), fitted, -1))
    good_extra = _add(cross2, den, -good_odds*determinant)
    bad_extra = _add(cross2, den, -bad_odds*determinant)
    low_extra = _add(cross2, lower_scale, -lower_z2)
    good = [*good_bases, *(_add(base, good_extra, -1) for base in good_bases)]
    radial_limit = _add([2*a/shell_ratio for a in fitted], cost, -1)
    bad = [*bad_bases, *(_add(base, bad_extra, -1) for base in bad_bases),
           *(_add(base, low_extra) for base in bad_bases), radial_limit]
    degree = max(map(len, [den, *good, *bad]))-1
    return tuple(_bernstein(poly, degree) for poly in [den, *good, *bad])


def _bounds(cell, maximum):
    # Positive rational Bernstein weights bound each arm by the min/max
    # of its coefficient ratios. Shared denominator is positive pointwise.
    den, *arms = cell
    def endpoint(i):
        return max(min(arm[i] for arm in arms[:4]), min(arm[i] for arm in arms[4:]))/den[i]
    lower = max(endpoint(0), endpoint(-1))
    if min(den) <= 0:
        return lower, maximum
    ceiling = [max(a/b for a, b in zip(arm, den)) for arm in arms]
    return lower, min(maximum, max(min(ceiling[:4]), min(ceiling[4:])))


def _physical_bounds(second, tolerance):
    ff, fa, aa = second
    gap2 = (ff-aa)**2+4*fa**2
    bits = max(1, tolerance.denominator.bit_length()-tolerance.numerator.bit_length()+4)
    scale = 1 << bits
    k = math.isqrt((gap2.numerator*scale**2)//gap2.denominator)
    low = Fraction(k, scale)
    high = low if low*low == gap2 else Fraction(k+1, scale)
    lo = ((ff+aa-high)/2, (ff+aa-low)/2) if fa>0 else (min(ff, aa),)*2
    hi = ((ff+aa+low)/2, (ff+aa+high)/2) if fa<0 else (max(ff, aa),)*2
    return lo, hi


def fading_angular_set(rows, *, alpha=.05, lower_tail_share=.5, tolerance=1e-7):
    """Outward mass intervals and a bracket of the clipped mathematical cutoff.

    Supply force/acceleration pairs with identity channel errors, or their
    FadingAngularState. The absolute cost bracket has width at most tolerance.
    """
    if not 0 < alpha < 1 or not 0 < lower_tail_share < 1:
        raise ValueError("error size and lower-tail share must be strictly between zero and one")
    tol = _fraction(tolerance)
    if tol <= 0:
        raise ValueError("tolerance must be a positive finite cost")
    state = rows if isinstance(rows, FadingAngularState) else FadingAngularState.from_rows(rows)
    low, high = _physical_bounds(state.second, tol)
    confirmation = 1-state.prob_zero-state.prob_one
    z2 = _fraction(ndtri_exp(math.log(alpha)-math.log(2))**2)
    if not confirmation or low[0]+z2/confirmation >= high[1]:
        return FadingAngularResult(((0., math.inf),), *high)
    floor_lo, floor_hi = (v+z2/confirmation for v in low)

    df = max(1., float(state.count-1))
    def upper_odds(size):
        complement = betaincinv(df/2, .5, size)
        if complement <= 0:
            raise ArithmeticError("upper angular calibration exceeds numerical quantile range")
        return _fraction(betainccinv(.5, df/2, size))/_fraction(complement)
    # A separate norm test uses part of the error only on H<K. The
    # translated-ball ratio makes this valid at every fixed stacked radius.
    adverse_share = alpha/2
    shell_ratio = min(_fraction(alpha)/18, Fraction(1, 36))
    good, bad = upper_odds(alpha), upper_odds(adverse_share*(1-lower_tail_share))
    lower_z2 = _fraction(2*erfinv(adverse_share*lower_tail_share)**2)
    ff, fa, aa = state.second
    determinant = ff*aa-fa*fa
    lower = min(floor_lo, high[0])
    serial = count()
    queue = []
    def enqueue(cell):
        nonlocal lower
        bottom, top = _bounds(cell, high[1])
        lower = max(lower, bottom)
        if top > lower:
            heappush(queue, (-top, next(serial), cell))

    for second, fourth in ((state.second, state.fourth), (state.second[::-1], state.fourth[::-1])):
        enqueue(_chart(second, fourth, determinant, good, bad, lower_z2, shell_ratio))
    while queue and -queue[0][0] > lower+tol:
        _, _, cell = heappop(queue)
        children = [_bisect(arm) for arm in cell]
        for child in zip(*children):
            enqueue(child)
    upper = min(high[1], max(floor_hi, -queue[0][0] if queue else lower, lower))
    if upper >= high[1]:
        return FadingAngularResult(((0., math.inf),), lower, upper)
    pieces = []
    for first, last, reciprocal in ((ff, aa, False), (aa, ff, True)):
        for l, r in _sublevel([first-upper, -2*fa, last-upper], outward=True):
            if reciprocal:
                l, r = (1/r if r else math.inf), (1/l if l else math.inf)
            pieces.append((l, r))
    return FadingAngularResult(outward_mass_intervals(pieces), lower, upper)
