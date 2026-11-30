"""Energy constraints on the actual number of scalar readings in one body."""

from fractions import Fraction as F
import math

import numpy as np
import pytest

from explore.e22_calibration_export import CHI2_UPPER_95, central_tail, coefficient_bounds_95
from explore.e22_common_export import CommonEvidence
from explore.e22_scalar_dimension import (
    ORTHOGONAL_THREE_UPPER_95, quote_scalar_evidence_95, scalar_dimension_bounds,
    scalar_dimension_quote_95,
)
from met.ours34 import isotropic, scalar


def exp_minus_interval(x):
    # The next omitted terms decrease in magnitude on 0 < x < 2.
    terms = [(-x)**j / math.factorial(j) for j in range(16)]
    return sum(terms), sum(terms[:-1])


def test_forced_four_rows_reject_a_mass_kept_at_every_count_only_comparison():
    rows = [scalar(1.25, 1, 1, 1)]*2 + [scalar(1, 1.25, 1, 1)]*2
    state = CommonEvidence.from_readings(rows)
    lo, hi = exp_minus_interval(F(41, 32))
    assert F('2.88') < 4*(1-hi) <= 4*(1-lo) < F('2.90')
    assert state.count_lower > F('2.88')
    three_row_energy_lo, _ = exp_minus_interval(F(41, 24))
    assert 3*(1-three_row_energy_lo) < F('2.46')
    ((k, ku), (ell, ellu)) = state.arc.extrema()
    assert k == ku == F(1, 8) and ell == ellu == F(41, 8)
    u_three = F(361, 39)
    assert central_tail(2, u_three, 1300, cells=256, upper=False) > F(1, 20)
    assert k*(1+u_three) + 1300*k*k/(ell-k) > ell
    four = coefficient_bounds_95(4)
    assert k*(1+four.u_upper) + four.a_upper*k*k/(ell-k) < F('1.26')
    assert k+CHI2_UPPER_95 < F('3.97') < F('4.62') < state.arc.cost(F(1, 20))
    real, integer = scalar_dimension_bounds(F(41, 4), state.count_lower, rank=2)
    assert 4-F(1, 2**60) < real <= 4 and integer == 4
    for comparison in (False, True):
        quote = scalar_dimension_quote_95(rows, integer=comparison)
        ((left, right),) = quote.intervals
        assert F(1, 20) < left < 1 < right < 20


def test_fixed_rank_two_gram_from_padding_to_equal_energies():
    # The Gram stays I on the path. At its starting point an arbitrary
    # number of zero rows is compatible. At the far end four slots are forced.
    counts = []
    for t in np.linspace(0., .5, 21):
        rows = np.array([[math.sqrt(1-t), 0], [0, math.sqrt(1-t)],
                         [math.sqrt(t), 0], [0, math.sqrt(t)]])
        np.testing.assert_allclose(rows.T @ rows, np.eye(2), atol=1e-14)
        counts.append(sum(-np.expm1(-np.sum(rows*rows, axis=1)/2)))
    f = lambda energy: -math.expm1(-energy/2)
    assert counts[0] == pytest.approx(2*f(1))
    assert np.all(np.diff(counts) > 0)
    assert counts[-1] == pytest.approx(4*f(.5))
    assert counts[-1] > 3*f(2/3)


def test_orthogonal_arc_refinement_keeps_the_higher_dimension_references():
    four = coefficient_bounds_95(4)
    assert four.u_upper < F("3.4") < F(361, 39)
    assert four.a_upper < 227 < ORTHOGONAL_THREE_UPPER_95 == F("299.16")
    rows = [scalar(f, a, 1, 1) for f, a in [(11, 10), (10, 9), (12, 8)]]
    old = scalar_dimension_quote_95(rows, cells=1024, fixed_arc=False)
    new = scalar_dimension_quote_95(rows, cells=1024)
    ((a, b),), ((l, h),) = old.intervals, new.intervals
    assert a < l < 1 < h < b
    assert float(l) == pytest.approx(.74853236, abs=1e-7)
    assert float(h) == pytest.approx(2.11005306, abs=1e-7)
    pooled = CommonEvidence.from_readings(rows[:1]) + CommonEvidence.from_readings(rows[1:])
    assert quote_scalar_evidence_95(pooled, cells=1024) == new
    correlated = [scalar(11, 10, 1, 1, corr=.5)]*3
    assert (scalar_dimension_quote_95(correlated)
            == scalar_dimension_quote_95(correlated, fixed_arc=False))


def test_dimension_bounds_at_a_single_row_and_at_integer_thresholds():
    for n in (1, 2, 3, 4, 8):
        rows = [scalar(1, 2, 2, 1, corr=.5)]*n
        # E_i=(.25-1+4)/(.75)=13/3 in these correlated noise units.
        state = CommonEvidence.from_readings(rows)
        real, integer = scalar_dimension_bounds(n*F(13, 3), state.count_lower, rank=1)
        assert n-F(1, 2**58) < real <= n and integer == n
    assert scalar_dimension_quote_95(rows[:1]).intervals == ((0, math.inf),)
    assert scalar_dimension_quote_95([]).intervals == ((0, math.inf),)
    assert scalar_dimension_quote_95([scalar(0, 0, 1, 1)]).intervals == ((0, math.inf),)
    padded = [scalar(0, 0, 2, 1, corr=.5), *rows]
    assert scalar_dimension_quote_95(padded) == scalar_dimension_quote_95(rows)
    with pytest.raises(ValueError, match="scalar"):
        scalar_dimension_quote_95([isotropic([1, 2], [3, 4], 1, 1)])
