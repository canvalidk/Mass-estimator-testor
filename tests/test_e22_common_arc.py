from fractions import Fraction as F
from math import inf
import random

import pytest

from explore.e22_common_arc import CommonArc


def test_zero_fit_at_tiny_mass_and_arbitrarily_narrow_sublevel():
    tiny = F(123, 10**16)
    acceleration = 10**70
    arc = CommonArc.from_rows([(tiny * acceleration, acceleration)])
    least, largest = arc.extrema()
    assert least == (0, 0)
    assert arc.minimizers() == ((tiny, tiny),)
    assert arc.intervals(0) == ((tiny, tiny),)
    assert arc.intervals(largest[1]) == ((0, inf),)
    (left, right), = arc.intervals(F(3842, 1000))
    assert left < tiny < right
    assert right-left < F(5, 10**70)
    assert arc.cost(left) >= F(3842, 1000)
    assert arc.cost(right) >= F(3842, 1000)


def test_endpoint_tie_isolated_infinity_and_two_islands():
    arc = CommonArc.from_rows([(1, -1)])
    assert arc.extrema() == ((1, 1), (2, 2))
    assert arc.minimizers() == ((0, 0), (inf, inf))
    assert arc.intervals(1) == ((0, 0), (inf, inf))
    assert arc.intervals(F(8,5)) == ((0, F(1,3)), (3, inf))
    assert arc.intervals(2) == ((0, inf),)
    constant = CommonArc.from_rows([(2, 0), (0, 2)])
    assert constant.minimizers() == ((0, inf),)
    assert constant.intervals(3) == ()
    assert constant.intervals(4) == ((0, inf),)
    falling = CommonArc.from_rows([(1, 0)])
    assert falling.intervals(0) == ((inf, inf),)


def test_both_stationary_points_are_inside_a_correlated_physical_arc():
    # The denominator is positive at all slopes but the whitened physical arc
    # is almost a full projective line; both eigenvectors are inside it.
    arc = CommonArc.from_rows([(1, 1), (1, 2)], (2, F(199,100), 2))
    least, greatest = arc.extrema(100)
    assert 0 < least[0] < least[1] < min(arc.cost(0), arc.cost(inf))
    assert max(arc.cost(0), arc.cost(inf)) < greatest[0] < greatest[1]
    for lo, hi in (least, greatest):
        assert (hi-lo)/lo < F(1, 2**97)
    assert arc.intervals(greatest[1]) == ((0, inf),)
    assert arc.intervals(least[0]) == ()
    draw = random.Random(207)
    for _ in range(150):
        mass = F(draw.randrange(501), 100)
        cut = F(draw.randrange(301), 100)
        # The arithmetic enclosures at 100 bits cannot span a nonzero gap
        # between these sampled rationals; a retained equality is included.
        inside = any(a <= mass <= b for a, b in arc.intervals(cut, 100))
        assert inside == (arc.cost(mass) <= cut)


def test_exact_pooling_for_proportional_covariances_and_null_data():
    shape = (2, F(-1,3), 3)
    first = CommonArc.from_rows([(F(7,3), -2, F(7,5))], shape)
    second = CommonArc.from_rows([(3, 1, F(4,7))], shape)
    pooled = CommonArc.from_rows([(F(7,3), -2, F(7,5)), (3, 1, F(4,7))], shape)
    assert pooled == first + second == second + first
    assert pooled + CommonArc.from_rows([], shape) == pooled
    assert pooled + CommonArc.from_rows([(0, 0)], (4, F(-2,3), 6)) == pooled
    for m in [0, F(1,8), 1, 23, inf]:
        assert pooled.cost(m) == first.cost(m)+second.cost(m)
    with pytest.raises(ValueError, match="shapes"):
        _ = pooled + CommonArc.from_rows([(1, 2)], (1, 0, 1))
