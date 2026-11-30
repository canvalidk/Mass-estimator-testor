"""Circle probabilities and a continuum upper bound on the fourfold-variance hill."""
import math
from fractions import Fraction

import numpy as np
import pytest

from explore.e20_determinant_tail import conditional_determinant_tail, harmonic_tail_bracket
from explore.e20_heterogeneous_cost import heterogeneous_cost


FOURFOLD = [np.eye(2), np.diag([4., 1.])]


@pytest.mark.parametrize("threshold", [0., .001, .5, .95, 1., 2.])
@pytest.mark.parametrize("coefficients", [(0, 1, 0), (Fraction(3, 5), Fraction(4, 5), 0),
                                         (0, 0, -1)])
def test_known_arcsine_probabilities(threshold, coefficients):
    exact = 2/math.pi * math.asin(min(1., threshold))
    lo, hi = harmonic_tail_bracket(*coefficients, threshold)
    assert lo <= exact <= hi
    assert hi-lo < 2e-13


def test_orbits_with_an_atom_or_a_multiple_root():
    assert harmonic_tail_bracket(0, 0, 0, 0) == (1., 1.)
    assert harmonic_tail_bracket(0, 1, -.5, 0) == (0., 0.)
    lo, hi = harmonic_tail_bracket(0, 1, -.5, .001)
    angle = 2*np.pi*np.arange(65536)/65536
    brute = np.mean(np.abs(np.sin(angle)-.5*np.sin(2*angle)) <= .001)
    assert lo-8/angle.size <= brute <= hi+8/angle.size


def test_exact_collinearity_and_all_normal_atoms_on_correlated_instruments():
    covs = [[[2, 1], [1, 2]], [[7, -1], [-1, 3]]]
    assert conditional_determinant_tail([6, 10], [3, 5], covs, 2) == (1., 1.)
    assert conditional_determinant_tail([6, 10], [3, 5], covs, .5) == (0., 0.)
    common = [covs[0], covs[0]]
    # At m=0 the raw normal direction on each instrument is Sigma*(1,0).
    assert conditional_determinant_tail([4, 6], [2, 3], common, 0) == (1., 1.)


@pytest.mark.parametrize("m,expected", [
    (0., .0084315569363), (.26, .0689120515762), (.274, .0375280948575),
    (.365978721295, .0251235670167), (.5, .0379273643047),
    (1., .0544473350045), (math.inf, .0104354549526),
])
def test_fourfold_conditional_values(m, expected):
    lo, hi = conditional_determinant_tail([10, 10], [-3, -3.1], FOURFOLD, m)
    assert hi-lo < 2e-13
    assert lo == pytest.approx(expected, abs=2e-11)


def _sqrt_bound(x, upper):
    scale = 10**12
    root = math.isqrt(x.numerator * scale**2 // x.denominator)
    return Fraction(root + int(upper), scale)


def _orbit_box(left, right):
    # Rational interval enclosure for every mass in [left,right]. The row
    # residual norms have positive quadratic denominators on this chart.
    acceleration = Fraction(31, 10)
    d1_lo, d1_hi = 1+left**2, 1+right**2
    d2_lo, d2_hi = 4+left**2, 4+right**2
    k_lo = (10+3*left)**2/d1_hi + (10+acceleration*left)**2/d2_hi
    k_hi = (10+3*right)**2/d1_lo + (10+acceleration*right)**2/d2_lo
    a_lo = _sqrt_bound(k_lo*d1_lo, False) * (4*acceleration-10*right)/d2_hi
    a_hi = _sqrt_bound(k_hi*d1_hi, True) * (4*acceleration-10*left)/d2_lo
    slope = (10*left-3, 10*right-3)
    factor = (_sqrt_bound(k_lo*d2_lo, False)/d1_hi, _sqrt_bound(k_hi*d2_hi, True)/d1_lo)
    products = [x*y for x in slope for y in factor]
    c_lo = 3*k_lo*left/(2*_sqrt_bound(d1_hi*d2_hi, True))
    c_hi = 3*k_hi*right/(2*_sqrt_bound(d1_lo*d2_lo, False))
    return [(a_lo, a_hi), (min(products), max(products)), (c_lo, c_hi)]


def test_entire_fourfold_high_cost_region_is_conditionally_rejected():
    # The stationary polynomial / level solver checks that K>137.83 only
    # inside this interval. Verify the enclosing interval including its ends.
    f, a = [10, 10], [-3, Fraction(-31, 10)]
    covs = [[[1, 0], [0, 1]], [[4, 0], [0, 1]]]
    low_cost = heterogeneous_cost(f, a, covs, level=Fraction(13783, 100)).intervals
    left, right = Fraction(2744, 10000), Fraction(464, 1000)
    assert len(low_cost) == 2
    assert low_cost[0][0] == 0 and low_cost[1][1] == math.inf
    assert left < low_cost[0][1] < low_cost[1][0] < right
    pending = [(left, right)]
    while pending:
        lo, hi = pending.pop()
        box = _orbit_box(lo, hi)
        mid = [(a+b)/2 for a, b in box]
        error = sum((b-a)/2 for a, b in box)
        # At every mass in the cell, |f_mass|<=1 implies |f_mid|<=1+error.
        if harmonic_tail_bracket(*mid, 1+error)[1] >= .0375:
            assert hi-lo > Fraction(1, 10**7)
            center = (lo+hi)/2
            pending.extend([(lo, center), (center, hi)])
