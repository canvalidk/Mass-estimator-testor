"""End-to-end exact-cost grouped scalar rise against independent raw-row calculations."""

from fractions import Fraction as F
import math

import pytest
from scipy.optimize import brentq
from scipy.special import ndtri_exp

from explore.e20_grouping_radial import count_free_multiplier
from explore.e20_grouping_rise import GroupedScalarRise


UNIT = ((1, 0), (0, 1))
WIDE = ((16, 0), (0, 1))


def direct_cost(rows, mass):
    if mass == math.inf:
        return sum(a*a / cov[1][1] for _, a, cov in rows)
    return sum((f-mass*a)**2 / (cov[0][0]-2*mass*cov[0][1]+mass**2*cov[1][1])
               for f, a, cov in rows)


def pool(rows):
    return sum((GroupedScalarRise.reading(*row) for row in rows), GroupedScalarRise.empty())


def test_heterogeneous_exact_order_regression_has_two_outward_roots():
    rows = [(4, 4, UNIT), (4, 4, WIDE)]
    state = pool(rows)
    cutoff = state.cutoff()
    assert state.curve.cost(0) == 17 and state.curve.cost(2) == 4
    assert 3.84 < cutoff < 3.85
    (lo, hi), = state.mass_set()
    assert (lo, hi) == pytest.approx((.4765828626363616, 1.9701254566624902))
    assert state.curve.cost(lo) >= cutoff and state.curve.cost(hi) >= cutoff
    root = lambda m: direct_cost(rows, m) - float(cutoff)
    assert lo == pytest.approx(brentq(root, 0, 1), abs=1e-12)
    assert hi == pytest.approx(brentq(root, 1, 2), abs=1e-12)


def test_exact_total_cost_and_confirmation_still_lose_pair_agreement():
    first = [(11.5, 8.5, UNIT), (3.5, 8.5, UNIT)]
    second = [(a, f, cov) for f, a, cov in first]
    common = [(11.5, 8.5, UNIT)]
    left, right = pool(first + common), pool(second + common)
    assert left == right
    assert left.mass_set() == ((0., math.inf),)


def test_five_distinct_shapes_and_zero_padding_are_grouping_independent():
    rows = [(1, 2, ((3, 1), (1, 2))), (2, 4, ((7, 1), (1, 3))), (3, 6, UNIT),
            (5, 10, WIDE), (7, 14, ((2, -1), (-1, 5)))]
    single = [GroupedScalarRise.reading(*row) for row in rows]
    baseline = pool(rows)
    assert len(baseline.curve.terms) == 5
    for block in (pool(rows[::-1]), (single[3]+single[1]) + (single[2]+single[4]+single[0]),
                  pool(rows + [(0, 0, ((5, -3), (-3, 2)))])):
        assert block == baseline
    (lo, hi), = baseline.mass_set()
    threshold = float(baseline.cutoff())
    assert lo < .5 < hi
    for m in (0, .25, .31, .49, .5, .7, .75, 2, 10, math.inf):
        assert (lo <= m <= hi) == (direct_cost(rows, m) <= threshold)
    assert (lo, hi) == pytest.approx((.30985086929956507, .7444821480626023))


def test_certified_outward_minimum_slack_on_radially_dominated_data():
    rows = [(4, 4, UNIT), (4, 4, UNIT), (4, 4, UNIT), (4+F(1, 40000), 4, UNIT)]
    state = pool(rows)
    # A common profile gives independent, closed algebraic minima. The
    # smaller eigenvalue is accurately enclosed by rational square-root
    # brackets (all forces/accelerations are codirectional at strong signal).
    ff = sum(f*f for f, _, _ in rows)
    aa = sum(a*a for _, a, _ in rows)
    cross = sum(f*a for f, a, _ in rows)
    delta = (ff-aa)**2 + 4*cross**2
    scale = 2**120
    root_floor = math.isqrt(delta.numerator * delta.denominator * scale**2)
    root_lo = F(root_floor, delta.denominator * scale)
    root_hi = F(root_floor + 1, delta.denominator * scale)
    det = ff*aa - cross**2
    s_lo = 2*det / (ff+aa+root_hi)
    s_hi = 2*det / (ff+aa+root_lo)
    confirmed = 1 - state.prob_zero - state.prob_one
    g = F(float(ndtri_exp(math.log(.05)-math.log(2)))**2) / confirmed
    factor = 1 + F(count_free_multiplier(.05))
    assert factor*s_lo > s_hi + g
    cut = state.cutoff()
    assert factor*s_lo <= cut <= factor*s_hi + g/2**48


def test_opposed_exact_ratio_recovers_both_boundary_components_and_empty_signal_keeps_ray():
    rows = [(4, -4, UNIT)] * 2
    state = pool(rows)
    intervals = state.mass_set()
    assert len(intervals) == 2
    assert intervals[0][0] == 0 and math.isinf(intervals[1][1])
    assert intervals[0][1] < 1 < intervals[1][0]
    assert state.curve.cost(-1) == 0
    assert abs(intervals[1][0] * intervals[0][1] - 1) < 1e-12
    assert pool([]).mass_set() == ((0., math.inf),)
    assert pool([(4, -4, UNIT)]).mass_set() == ((0., math.inf),)
    # With positive scatter and an unrepresentable multiplier, the specified
    # conservative floating reference covers the ray.
    assert pool([(1, 2, UNIT), (1, 1, WIDE)]).mass_set(alpha=5e-324) == ((0., math.inf),)
