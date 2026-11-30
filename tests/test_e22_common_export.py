"""End-to-end checks for the one-body outward quote on a common instrument."""

from fractions import Fraction as Q
import math
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import chi2

from explore.e21_positive_sublevel import State
from explore.e22_common_export import CommonEvidence, common_quote_95, _count_lower
from met.ours34 import Reading, scalar


def test_agreement_truth_survives_a_force_unit_change():
    quotes = []
    for scale in (1, 2.**-47):
        rows = [scalar(10*scale, 8, scale, 1)]*3
        result = common_quote_95(rows)
        truth = Q(5, 4)*Q(scale)
        assert result.minimizers == ((truth, truth),)
        ((lo, hi),) = result.intervals
        assert lo < truth < hi
        quotes.append((lo/Q(scale), hi/Q(scale)))
    assert quotes[0] == quotes[1]
    assert [float(x) for x in quotes[0]] == pytest.approx([1.04537347, 1.50566672])


def test_noisy_vector_blocks_match_raw_projector_and_pool_exactly():
    shape = np.array([[2., .5], [.5, 3.]])
    spatial = np.array([[2., -.5], [-.5, 1.]])
    cov = np.kron(shape, spatial)
    rows = [Reading(f, a, cov) for f, a in (
        ([10, 4], [6, 3]), ([11, 2], [7, 1]), ([9, -3], [6, -1]))]
    parts = [CommonEvidence.from_reading(row) for row in rows]
    st = CommonEvidence.from_readings(rows)
    assert st == (parts[2]+parts[1])+parts[0] == parts[0]+(parts[1]+parts[2])
    actual = common_quote_95(st, cells=128)
    assert actual == common_quote_95(iter(rows), cells=128)
    assert len(actual.intervals) == 1 and 0 < actual.intervals[0][0] < actual.intervals[0][1] < math.inf
    baseline = State.from_readings(rows, grid=17)
    for m in (0, .2, 1.4, 3, math.inf):
        assert float(st.arc.cost(m)) == pytest.approx(baseline.eval_k(math.atan(m)), abs=1e-11)
    assert float(st.count_lower) == pytest.approx(baseline.M_eff)
    swapped = common_quote_95([r.swapped() for r in rows], cells=128)
    lo, hi = actual.intervals[0]
    invlo, invhi = swapped.intervals[0]
    assert float(1/hi) == pytest.approx(float(invlo), rel=1e-13)
    assert float(1/lo) == pytest.approx(float(invhi), rel=1e-13)


def test_restricted_covariance_uses_precision_pullback():
    # Measured transverse coordinates affect the projected in-span observations.
    cov = [[3, 1, 0, 0], [1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 2]]
    row = Reading([4, 6], [5, 2], cov, [[1], [0]])
    st = CommonEvidence.from_reading(row)
    other = State.from_readings([row], grid=17)
    for m in (0, 1, 1.5, math.inf):
        assert float(st.arc.cost(m)) == pytest.approx(other.eval_k(math.atan(m)))
    assert st.arc.cost(0) == Q(2, 5)  # effective force 4-6/2 and variance 3-1/2


def test_geometry_rejection_and_zero_identity():
    noncommon = Reading([1, 2], [3, 4], np.diag([1, 1, 1, 2]))
    with pytest.raises(ValueError, match="common-rotation"):
        common_quote_95([noncommon])
    row = scalar(10, 8, 1, 1)
    with pytest.raises(ValueError, match="shapes"):
        common_quote_95([row, scalar(5, 2, 1, 2)])
    st = CommonEvidence.from_reading(row)
    zero = CommonEvidence.from_reading(scalar(0, 0, 1, 1))
    assert st + zero == st
    assert common_quote_95([row]).intervals == ((0, math.inf),)
    assert common_quote_95([]).intervals == common_quote_95([scalar(0, 0, 1, 1)]).intervals


def test_two_distinct_axis_geometries_in_one_fixed_vector_instrument():
    epsilon = 1/16
    dims = (1, 2)
    cov = np.array([[[1+j*j/epsilon**2, j/epsilon**2],
                     [j/epsilon**2, 1/epsilon**2]] for j in dims])
    force, acceleration = [11, -8], [3, 7]
    rows = [Reading([f], [a], s) for f, a, s in zip(force, acceleration, cov)]
    packed_cov = np.block([[np.diag(cov[:, i, j]) for j in range(2)] for i in range(2)])
    block = Reading(force, acceleration, packed_cov)
    scalar_costs = State.from_readings(rows, grid=7)
    vector_costs = State.from_readings([block], grid=7)
    for mass in (0, 1, 1.1, 2, 3, math.inf):
        t = math.atan(mass)
        assert scalar_costs.eval_k(t) == pytest.approx(vector_costs.eval_k(t), rel=1e-10)
    with pytest.raises(ValueError, match="common-rotation"):
        CommonEvidence.from_reading(block)
    # At the earlier radius-four witness the packed block has E >= 96²;
    # exp(x) > x³/6 verifies the same count-minus-one bound algebraically.
    x = Q(96**2, 2)
    assert 2*(1+x)*6/x**3 < Q(1, 100)


def test_count_enclosure_and_fading_count_option():
    # exp(-x) > 1-x and < 1-x+x²/2 at positive x.
    x = Q(1, 10**14)
    assert x-x*x/2 <= _count_lower(2*x, 1) < x
    for k in (1, 2, 3):
        for energy in (Q(7, 3), Q(512), Q(100000)):
            count = _count_lower(energy, k)
            assert 0 < count < k
            assert float(count) == pytest.approx(k*chi2.cdf(float(energy), 2*k))
    rows = [scalar(3, 3, 1, 1), scalar(.03, .03, 1, 1)]
    assert common_quote_95(rows).intervals != ((0, math.inf),)
    assert common_quote_95(rows, continuous_floor=True).intervals == ((0, math.inf),)


def test_small_positive_scatter_uses_a_finite_low_count_bound():
    rows = [scalar(3, 3, 1, 1), scalar(.3125, .3125, 1, 1), scalar(2.**-100, 0, 1, 1)]
    state = CommonEvidence.from_readings(rows)
    assert 1 < state.count_lower < Q(9, 8)
    assert state.arc.extrema()[0][0] > 0
    quote = common_quote_95(state)
    assert "universal" in quote.reason
    ((lo, hi),) = quote.intervals
    assert 0 < lo < 1 < hi < math.inf


def test_large_finite_mass_and_infinity_remain_distinct():
    truth = 2**54
    rows = [scalar(truth, a, 1, 1) for a in (1.25, 1, 1)]
    quote = common_quote_95(rows)
    ((lo, hi),) = quote.intervals
    assert 0 < lo <= truth < hi == math.inf


def test_large_series_can_still_give_a_finite_quote():
    state = CommonEvidence.from_readings([scalar(12, 10, 1, 1), scalar(10, 10, 1, 1)])
    for _ in range(10):
        state = state + state
    assert state.count_lower > 1025
    ((lo, hi),) = common_quote_95(state).intervals
    assert 0 < lo < hi < math.inf


def test_numeric_array_inputs_use_unbounded_integers():
    row = SimpleNamespace(force=np.array([2**45]), acceleration=np.array([1]),
                          cov=np.eye(2, dtype=np.int64))
    assert CommonEvidence.from_reading(row).arc.cost(0) == 2**90
