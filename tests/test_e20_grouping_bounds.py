"""All-count Gram bounds, conditional guarantees checked separately by the radial tests."""
from fractions import Fraction
import math

import numpy as np
import pytest

from explore.e20_grouping_bounds import ScalarGramBounds, _mass_intervals
from explore.e20_heterogeneous_cost import heterogeneous_cost

I = ((1, 0), (0, 1))
ROWS = [(11.5, 8.5, I), (3.5, 8.5, I), (11.5, 8.5, I)]


def pooled(rows, unit=1):
    return sum((ScalarGramBounds.reading(f, a, c, mass_unit=unit) for f, a, c in rows),
               start=ScalarGramBounds.empty(unit))


def test_join_is_associative_and_zero_is_exact_identity():
    rows = [*ROWS, (3, 2, ((2, .5), (.5, 1))), (2e-18, 1e-18, I)]
    left = pooled(rows[:2]) + (pooled(rows[2:4]) + pooled(rows[4:]))
    assert left == pooled(rows[::-1]) == pooled(rows) + pooled([(0, 0, ((100, 0), (0, .1)))])
    assert pooled(rows[0:1]).prob_one + pooled(rows[0:1]).prob_zero == 1
    assert pooled(rows[0:1]).mass_set() == ((0., math.inf),)
    with pytest.raises(ValueError, match="mass unit"):
        left + pooled(rows, unit=2)


def test_both_grams_bound_each_continuous_cost_with_correlated_instruments():
    rows = [(10, 2, ((8, 3), (3, 2))), (-1, 3, ((2, -1), (-1, 3)))]
    obj = pooled(rows, unit=4)
    for m in [0., .01, 1., 5., 30., 1e9]:
        x = m/4
        def snapshot(gram):
            p, q, r = gram
            return float((p-2*q*x+r*x*x)/(1+x*x))
        raw = sum((f-m*a)**2/(c[0][0]-2*m*c[0][1]+m*m*c[1][1]) for f,a,c in rows)
        assert snapshot(obj.lower) <= raw + 1e-12 <= snapshot(obj.upper) + 2e-12


def test_a_single_fixed_size_state_yields_informative_sets_on_exact_agreement():
    for strength in [10., 100., 1000.]:
        rows = [(strength, strength, I), (strength, strength, ((4, 0), (0, 1)))]
        (lo, hi), = pooled(rows).mass_set()
        assert 0 < lo < 1 < hi
        assert hi-lo < 7/strength
        scaled = [(4*f, a, ((16*c[0][0], 4*c[0][1]), (4*c[1][0], c[1][1]))) for f,a,c in rows]
        np.testing.assert_allclose(pooled(scaled, unit=4).mass_set(), [(4*lo, 4*hi)])
    # The large all-count multiplier loses much of the resolution on the
    # near-agreeing opposed comparison. Both colliding blocks give full sets.
    assert pooled(ROWS).mass_set() == ((0., math.inf),)
    assert pooled([(a, f, c) for f,a,c in ROWS[:2]] + ROWS[-1:]).mass_set() == ((0., math.inf),)


def test_outward_mass_endpoint_beyond_binary64_range():
    import sys

    unit = Fraction(10**400)
    # In the unit chart a rank-one Gram fits exactly at m/unit = 1.
    assert _mass_intervals((1, 1, 1), 0, unit) == ((sys.float_info.max, math.inf),)


def test_mass_chart_includes_disconnected_regions_and_tangent_infinity():
    gram = tuple(map(Fraction, (2, -1, 1)))
    for cap in (1, 2, Fraction(5, 2)):
        got = _mass_intervals(gram, cap, Fraction(1))
        # Synthetic rows produce precisely the same rational Gram.
        direct = heterogeneous_cost([1, 1], [-1, 0], [I, I], level=cap)
        np.testing.assert_allclose(got, direct.intervals, atol=1e-12)
