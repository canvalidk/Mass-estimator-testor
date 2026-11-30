"""Exact additive information in the scalar cost for a known menu of instrument shapes."""
from dataclasses import dataclass
from fractions import Fraction
import math
import sys

from explore.e20_heterogeneous_cost import _float_endpoint, _fraction, _merge


def confirmation_chance(energy):
    """Round the per-reading Gaussian comparison once, before exact block pooling."""
    return Fraction(-math.expm1(-float(energy/2))) if energy < 1600 else Fraction(1)


def outward_mass_intervals(pieces):
    """Convert physical components to outward floats, also beyond the largest float."""
    def endpoint(value, lower):
        try:
            return _float_endpoint(value, lower)
        except OverflowError:
            return sys.float_info.max if lower else math.inf

    return tuple(_merge((endpoint(lo, True), endpoint(hi, False)) for lo, hi in _merge(pieces)))


@dataclass(frozen=True)
class ScalarCostCurve:
    """One baseline and two residues per distinct occupied covariance shape.

    A declared shape is (force variance / acceleration variance, covariance /
    acceleration variance). Distinct labels with proportional covariances share
    a shape. With a fixed known menu the shape keys are declarations.
    """
    baseline: Fraction = Fraction(0)
    terms: tuple = ()

    @classmethod
    def reading(cls, force, acceleration, covariance):
        f, a = _fraction(force), _fraction(acceleration)
        (ff, fa), (af, aa) = (tuple(map(_fraction, row)) for row in covariance)
        if fa != af or ff <= 0 or ff*aa <= fa**2:
            raise ValueError("expected symmetric positive definite covariance")
        u, v = ff/aa, fa/aa
        baseline = a*a/aa
        c = f*f/aa - baseline*u
        b = -2*f*a/aa + 2*baseline*v
        return cls(baseline, (((u,v), (c,b)),) if c or b else ())

    def __add__(self, other):
        if not isinstance(other, ScalarCostCurve):
            return NotImplemented
        terms = dict(self.terms)
        for key, (c, b) in other.terms:
            old_c, old_b = terms.get(key, (0, 0))
            merged = old_c+c, old_b+b
            if any(merged):
                terms[key] = merged
            else:
                terms.pop(key, None)
        return ScalarCostCurve(self.baseline+other.baseline, tuple(sorted(terms.items())))

    def cost(self, mass):
        if mass in (math.inf, -math.inf):
            return self.baseline
        m = _fraction(mass)
        return self.baseline + sum((c+b*m)/(m*m-2*v*m+u) for (u,v),(c,b) in self.terms)
