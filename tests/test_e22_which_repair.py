"""Constructive bounds for the forcing and nonuniqueness arguments."""

from fractions import Fraction as F
from math import factorial

from explore.e22_calibration_export import central_tail, coefficient_bounds_95
from explore.e22_common_export import CommonEvidence
from met.ours34 import scalar


def test_fractional_substitution_changes_an_observable_mass_at_95_percent():
    state = CommonEvidence.from_readings([scalar(50, 50, 1, 1)] * 2 + [scalar(1, -1, 1, 1)])
    assert state.arc.extrema() == ((2, 2), (5001, 5001))
    assert state.count_lower > F("2.63")
    exp_minus_one_lo = sum(F((-1)**j, factorial(j)) for j in range(8))
    assert 3-exp_minus_one_lo < F("2.633")
    assert 3-(3-state.count_lower)**2 > F("2.86")
    original = coefficient_bounds_95(F("2.633"))
    tightened = coefficient_bounds_95(F("2.86"))
    old_lo = 2*(1+original.u_lower)
    new_hi = 2*(1+tightened.u_upper) + 4*tightened.a_upper/4999
    cost = state.arc.cost(F("1.12"))
    assert new_hi < F("27.28") < cost < F("37.26") < old_lo


def test_integer_boundary_lowering_gives_excess_even_after_a_physical_arc_loss():
    # M=3, d=2. This uses the exact Student odds and a reduced second
    # coefficient. The zero-push physical arc can approach the full line.
    tail_lo = central_tail(2, F(361, 39), 1650, cells=256, upper=False)
    assert tail_lo - F(2, 3*8192) > F(1, 20)
