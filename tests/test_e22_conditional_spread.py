"""Common-instrument spread shapes at nominal 95%, with directed central integrals."""

from fractions import Fraction as F

from explore.e22_calibration_export import (
    _angle_nodes, _power, _tick, SCALE, central_tail, coefficient_bounds_95,
)
from explore.e22_common_export import CommonEvidence
from met.ours34 import scalar


def half_power_tail_bound(u, a, upper, cells=256):
    # M=2. At fixed z=sin²(theta), v=1/sqrt(Gcrit) solves a*v³+u*v²=z.
    nodes = _angle_nodes(cells)
    ticks = 0
    for pair in (nodes[1:] if upper else nodes[:-1]):
        z = pair[int(upper)]
        lo, hi = F(0), F(1)
        for _ in range(24):
            mid = (lo+hi)/2
            if mid**2*(u+a*mid) <= z:
                lo = mid
            else:
                hi = mid
        v = hi if upper else lo
        survival = _power(1-1/(1+2*v*v)**2, F(1,2), upper)
        ticks += _tick(survival, upper)
    return F(ticks, SCALE*cells)


def test_shape_coefficients_and_bridge_nesting_at_two_dimensions():
    u2 = coefficient_bounds_95(2)
    assert 160 < u2.u_lower < u2.u_upper < 163
    alpha = F(1,20)
    assert central_tail(1, 163, 550000, upper=False) > alpha
    assert central_tail(1, 160, 630000, upper=True) < alpha
    assert half_power_tail_bound(163, 15000, False) > alpha
    assert half_power_tail_bound(160, 18000, True) < alpha
    three = coefficient_bounds_95(3)
    assert three.u_upper + three.a_upper / 160 < 160


def test_two_covered_quotes_reverse_on_observable_finite_costs():
    # Both use the same regularized floor, which equals q_chi at c > 1.5.
    for amplitude, m, first_accept in [(290, F(1,5), True), (500, F(11,5), False)]:
        state = CommonEvidence.from_readings([scalar(amplitude, 0, 1, 1),
                                              scalar(0, 10, 1, 1)])
        assert F(3,2) < state.count_lower < 2
        assert state.arc.extrema() == ((100, 100), (amplitude**2, amplitude**2))
        spread = F(amplitude**2, 100) - 1
        cost_rise = state.arc.cost(m)/100-1
        if first_accept:
            assert 163+18000/_power(spread, F(1,2), False) < cost_rise < 160+550000/spread
        else:
            assert 163+630000/spread < cost_rise < 160+15000/_power(spread, F(1,2), True)


def test_fast_decay_exceeds_the_rejection_budget_at_all_directions_of_a_translated_shell():
    # p=2, M=3, 95%. h(x) falls with x. On this shell x at the
    # reference cosine quantile stays between q and q+1/16.
    d, q, delta = 2, F(722,39), F(1,16)
    x = q+delta
    h_at_x = x*(d+q) / ((d+x)*delta)
    v = 101
    assert (v-1)**2 > h_at_x
    # Lower bound on (x-q)G², uniform over that interval. Even an
    # allowance of 100,000/G² is insufficient at this signal/radius.
    assert ((q*q+d*q)/d)**2 / delta > d*100000
