"""A mergeable, unit-free enclosure of the scalar physical-cost confidence set.

Eighteen rational coefficients enclose the entire curve at every candidate.
Two confirmation probabilities complete the state. Only the scalar cost
bounds are exact on arbitrary rational declarations. The Gaussian, radial
and mass-endpoint evaluations use the same conventions as the E20 references.
"""
from dataclasses import dataclass
from fractions import Fraction
import math

from scipy.special import ndtri_exp

from explore.e20_grouping_cost import confirmation_chance, outward_mass_intervals
from explore.e20_grouping_radial import count_free_multiplier
from explore.e20_heterogeneous_cost import (_add, _derivative, _fraction, _interior_roots,
                                            _multiply, _sublevel, _trim, _value)


def _scale(poly, value):
    return [value * c for c in poly]


def _chart(poly, degree, sign, reciprocal):
    coefficients = [value * sign**k for k, value in enumerate(poly)]
    coefficients += [0] * (degree+1-len(coefficients))
    return _trim(coefficients[::-1] if reciprocal else coefficients)


def _sum_tuple(left, right):
    return tuple(a+b for a, b in zip(left, right))


def _quadratic_products(dual):
    first, cross, second = dual
    determinant = _add(_multiply(first, second), _multiply(cross, cross), -1)
    # n=(1,-m), so n' adj(B) n = B22 + 2m B12 + m² B11.
    normal = _add(_add(second, [0, *_scale(cross, 2)]), [0, 0, *first])
    return determinant, normal


@dataclass(frozen=True)
class ScalarCostSandwich:
    dual: tuple
    denominator: tuple
    prob_zero: Fraction
    prob_one: Fraction

    @classmethod
    def empty(cls):
        zero = Fraction(0)
        return cls(((zero,)*3,)*3, (zero,)*9, Fraction(1), zero)

    @classmethod
    def reading(cls, force, acceleration, covariance):
        f, a = _fraction(force), _fraction(acceleration)
        (ff, fa), (af, aa) = (tuple(map(_fraction, row)) for row in covariance)
        determinant = ff*aa-fa*fa
        if ff <= 0 or fa != af or determinant <= 0:
            raise ValueError("expected a symmetric positive-definite row covariance")
        b = (f*f, -2*f*a, a*a)
        g = (ff, -2*fa, aa)
        dual = tuple(tuple(_scale(b, v/determinant)) for v in (aa, -fa, ff))
        denominator = _scale(_multiply(b, _multiply(_multiply(g, g), g)), 1/determinant**2)
        denominator += [0]*(9-len(denominator))
        energy = (aa*f*f-2*fa*f*a+ff*a*a)/determinant
        chance = confirmation_chance(energy)
        return cls(dual, tuple(denominator), 1-chance, chance)

    def __add__(self, other):
        if not isinstance(other, ScalarCostSandwich):
            return NotImplemented
        return ScalarCostSandwich(tuple(_sum_tuple(x, y) for x, y in zip(self.dual, other.dual)),
                                  _sum_tuple(self.denominator, other.denominator),
                                  self.prob_zero*other.prob_zero,
                                  self.prob_one*other.prob_zero + self.prob_zero*other.prob_one)

    def bounds(self, mass):
        """Return rational lower and upper costs at a projective mass."""
        determinant, normal = _quadratic_products(self.dual)
        at_infinity = mass == math.inf or mass == -math.inf
        m = Fraction(0) if at_infinity else _fraction(mass)

        def evaluate(poly, degree):
            if at_infinity:
                return poly[degree] if len(poly) > degree else Fraction(0)
            return _value(poly, m)

        h = evaluate(normal, 4)
        if h == 0:
            return Fraction(0), Fraction(0)
        return h**2/evaluate(self.denominator, 8), evaluate(determinant, 4)/h

    def upper_minima(self):
        """Rational upper enclosures for the projective and physical minima of U."""
        determinant, normal = _quadratic_products(self.dual)
        # A shared finite exact fit makes each diagonal of B proportional to
        # the same squared linear expression. Include its rational zero exactly.
        a, b, c = self.dual[0]
        shared_fit = -b/(2*c) if c and b*b == 4*a*c else None
        physical = min(self.bounds(0)[1], self.bounds(math.inf)[1])
        if not physical or (shared_fit is not None and shared_fit >= 0):
            return Fraction(0), Fraction(0)
        all_masses = Fraction(0) if shared_fit is not None else physical
        for sign in (1, -1):
            if sign < 0 and all_masses == 0:
                break
            for reciprocal in (False, True):
                num = _chart(determinant, 4, sign, reciprocal)
                den = _chart(normal, 4, sign, reciprocal)
                stationary = _add(_multiply(_derivative(num), den), _multiply(num, _derivative(den)), -1)
                points = [Fraction(1), *((lo+hi)/2 for lo, hi in _interior_roots(stationary))]
                for x in points:
                    d = _value(den, x)
                    value = _value(num, x)/d if d else Fraction(0)
                    all_masses = min(all_masses, value)
                    if sign > 0:
                        physical = min(physical, value)
        return all_masses, physical

    def sublevel(self, level):
        """Invert the lower bound L on the entire closed physical ray."""
        _, normal = _quadratic_products(self.dual)
        if level == math.inf:
            return ((0., math.inf),)
        level = _fraction(level)
        if level < 0:
            return ()
        # If D=0 all measured residuals vanish here, so 0 <= level holds.
        polynomial = _add(_multiply(normal, normal), self.denominator, -level)
        pieces = []
        for reciprocal in (False, True):
            chart = _chart(polynomial, 8, 1, reciprocal)
            for lo, hi in _sublevel(chart, outward=True):
                if reciprocal:
                    lo, hi = (1/hi if hi else math.inf), (1/lo if lo else math.inf)
                pieces.append((lo, hi))
        return outward_mass_intervals(pieces)

    def mass_set(self, *, alpha=.05):
        """Enclose a fixed-radius covered physical cost sublevel at any finite count."""
        t = count_free_multiplier(alpha)
        r = 1-self.prob_zero-self.prob_one
        if not r:
            return ((0., math.inf),)
        scatter, physical = self.upper_minima()
        if scatter and math.isinf(t):
            return ((0., math.inf),)
        radial = scatter*(1+Fraction(t)) if scatter else Fraction(0)
        gaussian = Fraction(float(ndtri_exp(math.log(alpha)-math.log(2)))**2)
        return self.sublevel(max(radial, physical + gaussian/r))
