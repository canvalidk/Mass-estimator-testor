"""Physical-arc calibration against closed-form scalar and zero-energy laws."""
import math

import pytest
from scipy.stats import chi2

from met.ours37e import isotropic, ours37e, p_value
from met.ours37e_clr import exact_clr_p_arc


def scalar_reference(c, tau, left, right):
    """Intersect the strips |t*cos(delta) + z*sin(delta)| < sqrt(t²+c)."""
    t = math.sqrt(tau)
    radius = math.hypot(t, math.sqrt(c))
    free = math.atan2(math.sqrt(c), t)

    def crossing(forward, backward):
        if forward >= free or math.pi - backward <= free:
            return math.sqrt(c)
        candidates = []
        if forward:
            # (radius - t*cos(forward))/sin(forward), rationalized near zero
            candidates.append((c/(radius + t) + 2*t*math.sin(forward/2)**2) / math.sin(forward))
        if backward:
            candidates.append((radius + t*math.cos(backward)) / math.sin(backward))
        return min(candidates)

    return sum(0.5*math.erfc(crossing(a, b)/math.sqrt(2))
               for a, b in [(left, right), (right, left)])


@pytest.mark.parametrize("arc", [0.3, math.pi/2, 2*math.pi/3, math.pi])
def test_scalar_arc_against_independent_gaussian_strip_intersection(arc):
    for left in [0.0, 0.11*arc, 0.62*arc, arc]:
        for tau in [0.0, 1e-31, 0.7, 4.2, 1e6]:
            for c in [0.3, 3.4]:
                expected = scalar_reference(c, tau, left, arc-left)
                assert exact_clr_p_arc(c, tau, left, arc, 1) == pytest.approx(expected, abs=2e-13)


@pytest.mark.parametrize("n", [1, 3, 12])
@pytest.mark.parametrize("left,right", [(0, 2*math.pi/3), (0.2, 1.7), (0.4, 0.3)])
def test_zero_along_energy_checks_interior_right_angle(n, left, right):
    reach = min(max(left, right), math.pi/2)
    expected = chi2.sf(3.5 / math.sin(reach)**2, n)
    for tau in (0., 1e-31):
        actual = exact_clr_p_arc(3.5, tau, left, left+right, n)
        assert actual == pytest.approx(expected, abs=4e-6)


@pytest.mark.parametrize("dimension", [1, 3])
@pytest.mark.parametrize("mass,t", [(5e-15, 1e16), (1e-18, 1e20)])
def test_resolvable_interior_candidate_at_both_ends(dimension, mass, t):
    force = (t*mass+1.8,) + (0.,)*(dimension-1)
    acc = (t,) + (0.,)*(dimension-1)
    for f, a, m in [(force, acc, mass), (acc, force, 1/mass)]:
        readings = [isotropic(f, a, 1., 1.)]
        p = p_value(readings, m)
        # In dimension 1 this is the exact two-sided Gaussian probability.
        # Each extra independent component only increases the available gain.
        assert p >= math.erfc(1.8/math.sqrt(2)) - 2e-14
        if dimension == 1:
            assert p == pytest.approx(math.erfc(1.8/math.sqrt(2)), abs=2e-14)
        assert any(lo <= m <= hi for lo, hi in ours37e(readings)["intervals"])


@pytest.mark.parametrize("magnitude", [1e7, 1e9])
def test_finite_lr_rise_above_large_boundary_minimum(magnitude):
    mass = 3.0 / magnitude**2
    readings = [isotropic([-magnitude], [magnitude], 1., 1.)]
    # K(m)-K(0) simplifies before either absolute cost is rounded.
    gain = 2*magnitude**2 * mass/(1+mass**2)
    tau = magnitude**2 * (1-mass)**2/(1+mass**2)
    left = math.atan(mass)
    expected = scalar_reference(gain, tau, left, math.pi/2-left)
    assert p_value(readings, mass) == pytest.approx(expected, abs=1e-13)
    assert expected < 0.008
    assert not any(lo <= mass <= hi for lo, hi in ours37e(readings)["intervals"])


def test_large_common_cost_cannot_turn_an_informative_curve_flat():
    reading = isotropic([1e7, 0, 0], [-1e-6, 1e7, 0], 1., 1.)
    result = ours37e([reading])
    assert 0 < result["p_at"](1.0) < 0.005
    assert not any(lo <= 1 <= hi for lo, hi in result["intervals"])
