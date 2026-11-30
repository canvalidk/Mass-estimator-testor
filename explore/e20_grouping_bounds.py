"""A bounded-size conservative mass set for any finite list of scalar instruments.

The declared mass unit fixes the channel chart shared by all blocks. The state
carries two symmetric 2x2 matrices and two confirmation probabilities. The set
encloses a covered physical-cost comparison; it does not determine the exact
physical best on general heterogeneous instruments. See e20_grouping.md.
"""
from dataclasses import dataclass
from fractions import Fraction
import math

from scipy.special import ndtri_exp

from explore.e20_grouping_cost import confirmation_chance, outward_mass_intervals
from explore.e20_grouping_radial import count_free_multiplier
from explore.e20_heterogeneous_cost import _fraction, _sublevel, _trim


_ZERO = (Fraction(0),)*3


def _minima_upper(gram):
    ff, fa, aa = gram
    trace = ff + aa
    if not trace:
        return Fraction(0), Fraction(0)
    # Rational lower bound on the square root, hence an upper bound on the
    # smaller eigenvalue. The determinant form preserves exact rank one.
    square = (ff-aa)**2 + 4*fa**2
    den = square.denominator
    lower_root = Fraction(math.isqrt((square.numerator*den) << 128), den << 64)
    scatter = 2*(ff*aa - fa**2)/(trace + lower_root)
    physical = scatter if fa >= 0 else min(ff, aa)
    return scatter, physical


def _mass_intervals(gram, cap, unit):
    ff, fa, aa = gram
    polynomial = [ff-cap, -2*fa, aa-cap]
    pieces = []
    for reciprocal in (False, True):
        poly = list(reversed(polynomial)) if reciprocal else polynomial.copy()
        for lo, hi in _sublevel(_trim(poly), outward=True):
            if reciprocal:
                lo, hi = (1/hi if hi else math.inf), (1/lo if lo else math.inf)
            pieces.append((unit*lo if lo != math.inf else math.inf,
                           unit*hi if hi != math.inf else math.inf))
    return outward_mass_intervals(pieces)


@dataclass(frozen=True)
class ScalarGramBounds:
    """Use the same positive declared mass unit for each block to be joined."""

    mass_unit: Fraction
    lower: tuple
    upper: tuple
    prob_zero: Fraction
    prob_one: Fraction

    @classmethod
    def empty(cls, mass_unit):
        unit = _fraction(mass_unit)
        if unit <= 0:
            raise ValueError("mass unit must be positive")
        return cls(unit, _ZERO, _ZERO, Fraction(1), Fraction(0))

    @classmethod
    def reading(cls, force, acceleration, covariance, *, mass_unit):
        empty = cls.empty(mass_unit)
        unit = empty.mass_unit
        (ff, fa), (af, aa) = (tuple(map(_fraction, row)) for row in covariance)
        if fa != af or ff <= 0 or ff*aa <= fa**2:
            raise ValueError("expected a symmetric positive definite covariance")
        ff, fa = ff/unit**2, fa/unit
        f, a = _fraction(force)/unit, _fraction(acceleration)
        determinant = ff*aa-fa**2
        upper_eigen = min(ff+aa, max(ff, aa)+abs(fa))
        lower_eigen = determinant/upper_eigen
        dyad = (f*f, f*a, a*a)
        energy = (aa*f*f - 2*fa*f*a + ff*a*a)/determinant
        # Exact arithmetic after the individual Gaussian CDF evaluation makes
        # regrouping reproducible even when the partition is changed.
        chance = confirmation_chance(energy)
        return cls(unit, tuple(x/upper_eigen for x in dyad), tuple(x/lower_eigen for x in dyad),
                   1-chance, chance)

    def __add__(self, other):
        if not isinstance(other, ScalarGramBounds):
            return NotImplemented
        if self.mass_unit != other.mass_unit:
            raise ValueError("blocks require the same declared mass unit")
        return ScalarGramBounds(self.mass_unit,
                                tuple(a+b for a, b in zip(self.lower, other.lower)),
                                tuple(a+b for a, b in zip(self.upper, other.upper)),
                                self.prob_zero*other.prob_zero,
                                self.prob_zero*other.prob_one + self.prob_one*other.prob_zero)

    def mass_set(self, *, alpha=.05):
        multiplier = count_free_multiplier(alpha)
        confirmed = 1 - self.prob_zero - self.prob_one
        if not confirmed:
            return ((0., math.inf),)
        scatter, physical = _minima_upper(self.upper)
        if scatter and math.isinf(multiplier):
            return ((0., math.inf),)
        gaussian = float(ndtri_exp(math.log(alpha)-math.log(2)))**2
        radial = scatter*(1 + Fraction(multiplier)) if scatter else Fraction(0)
        cap = max(radial, physical + Fraction(gaussian)/confirmed)
        return _mass_intervals(self.lower, cap, self.mass_unit)
