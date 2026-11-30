"""Mergeable scalar comparison using the actual heterogeneous physical cost.

With d predeclared covariance shapes the state takes 2d+3 real coordinates:
one baseline, two rational residues per shape and two confirmation probabilities.
The shape keys must also travel when they are not known from a common menu.
Arithmetic in the pooled cost and probability combination is rational; a
single-row Gaussian comparison probability and the calibration constants are
evaluated numerically. Bit lengths grow with the data.

The mathematical cut is max((1+t)s, k0+g), with projective minimum s,
closed-physical minimum k0 and g=z^2/r. The count-free pair theorem covers
the first term at every shared fluke radius. The second keeps a neighborhood
of every physical best. This defines its own rule at every count.
"""

from dataclasses import dataclass
from fractions import Fraction
import math

from scipy.special import ndtri_exp

from explore.e20_grouping_cost import ScalarCostCurve, confirmation_chance, outward_mass_intervals
from explore.e20_grouping_radial import count_free_multiplier
from explore.e20_heterogeneous_cost import (
    _add, _derivative, _fraction, _interior_roots, _multiply, _sublevel, _value,
)


def _chart(curve, sign, reciprocal):
    """P/Q on the compact chart and a rational uniform bound on |(P/Q)'|."""
    p = [curve.baseline]
    q = [Fraction(1)]
    lipschitz = Fraction(0)
    for (u, v), (c, b) in curve.terms:
        numerator = [0, sign * b, c] if reciprocal else [c, sign * b, 0]
        den = [1, -2 * sign * v, u] if reciprocal else [u, -2 * sign * v, 1]
        p = _add(_multiply(p, den), _multiply(q, numerator))
        q = _multiply(q, den)
        # Every denominator is a positive quadratic. Its exact chart minimum
        # gives a global derivative bound for this individual residue.
        vertex = max(Fraction(0), min(Fraction(1), -Fraction(den[1], 2 * den[2])))
        low = _value(den, vertex)
        lipschitz += ((abs(numerator[1]) + 2 * abs(numerator[2])) / low
                      + sum(map(abs, numerator)) * (abs(den[1]) + 2 * den[2]) / low**2)
    return p, q, lipschitz


def _chart_minimum(chart, tolerance):
    """A realizable upper bound within tolerance, or a certified exact zero."""
    p, q, lipschitz = chart
    if not p or not p[0] or not sum(p):
        return Fraction(0)
    if _interior_roots(p):
        # The true cost is nonnegative and the chart denominator positive.
        return Fraction(0)
    if tolerance is None:
        # An unrepresentably large radial multiplier requires only zero vs
        # positive on the projective chart. An endpoint witnesses positivity.
        return p[0] / q[0]
    derivative = _add(_multiply(_derivative(p), q), _multiply(p, _derivative(q)), -1)
    roots = _interior_roots(derivative, lambda lo, hi: lipschitz * (hi-lo) <= tolerance)
    candidates = [Fraction(0), Fraction(1), *((lo+hi)/2 for lo, hi in roots)]
    return min(_value(p, x) / _value(q, x) for x in candidates)


def _physical_sublevel(charts, level):
    pieces = []
    for chart, reciprocal in charts:
        p, q, _ = chart
        for lo, hi in _sublevel(_add(p, q, -level), outward=True):
            if reciprocal:
                lo, hi = (1/hi if hi else math.inf), (1/lo if lo else math.inf)
            pieces.append((lo, hi))
    return outward_mass_intervals(pieces)


@dataclass(frozen=True)
class GroupedScalarRise:
    curve: ScalarCostCurve
    prob_zero: Fraction
    prob_one: Fraction

    @classmethod
    def empty(cls):
        return cls(ScalarCostCurve(), Fraction(1), Fraction(0))

    @classmethod
    def reading(cls, force, acceleration, covariance):
        curve = ScalarCostCurve.reading(force, acceleration, covariance)
        f, a = _fraction(force), _fraction(acceleration)
        (ff, fa), (_, aa) = (tuple(map(_fraction, row)) for row in covariance)
        energy = (aa*f*f - 2*fa*f*a + ff*a*a) / (ff*aa - fa*fa)
        chance = confirmation_chance(energy)
        return cls(curve, 1 - chance, chance)

    def __add__(self, other):
        if not isinstance(other, GroupedScalarRise):
            return NotImplemented
        return GroupedScalarRise(self.curve + other.curve,
                                 self.prob_zero * other.prob_zero,
                                 self.prob_one * other.prob_zero + self.prob_zero * other.prob_one)

    def _cut_and_charts(self, alpha):
        t = count_free_multiplier(alpha)
        confirmed = 1 - self.prob_zero - self.prob_one
        if not confirmed:
            return math.inf, ()
        gaussian = Fraction(float(ndtri_exp(math.log(alpha) - math.log(2)))**2) / confirmed
        slack = gaussian / 2**48
        physical = [(_chart(self.curve, 1, reciprocal), reciprocal) for reciprocal in (False, True)]
        multiplier = None if math.isinf(t) else 1 + Fraction(t)
        # k0 must be resolved even when t overflows. If it is finite, the
        # tighter tolerance below also bounds the error in (1+t)s.
        tolerance = slack if multiplier is None else slack / multiplier
        best = min(_chart_minimum(chart, tolerance) for chart, _ in physical)
        scatter = best
        if scatter:
            for reciprocal in (False, True):
                negative = _chart(self.curve, -1, reciprocal)
                value = _chart_minimum(negative, tolerance if multiplier is not None else None)
                scatter = min(scatter, value)
                if not scatter:
                    break
        if scatter and multiplier is None:
            return math.inf, ()
        radial = scatter * multiplier if scatter else Fraction(0)
        return max(radial, best + gaussian), physical

    def cutoff(self, *, alpha=.05):
        """Upper cut within g/2**48 of the exact cut for computed finite constants."""
        return self._cut_and_charts(alpha)[0]

    def mass_set(self, *, alpha=.05):
        """Outward enclosures of all physical components, including 0 and infinity."""
        level, charts = self._cut_and_charts(alpha)
        if level == math.inf:
            return ((0., math.inf),)
        return _physical_sublevel(charts, level)
