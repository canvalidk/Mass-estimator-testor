"""Sharp refit gains and their distinction from a gamma-only report."""

from fractions import Fraction as F
import math

import pytest


def test_one_scalar_attains_the_sharp_refit_gain():
    # H = diag(1,5), P = (24/25) outer((2,-1),(2,-1)).
    scale = F(24, 25)
    a, b, c = 1 + 4*scale, -2*scale, 5 + scale
    x, y = F(4, 5), F(3, 5)
    eigenvalue = F(17, 5)
    assert (a*x+b*y, b*x+c*y) == (eigenvalue*x, eigenvalue*y)
    assert eigenvalue < a+c-eigenvalue
    energy, gap = 5*scale, 4
    assert x*x+y*y == 1 and y == energy/(2*gap)
    assert a-eigenvalue == energy**2/(4*gap) == F(36, 25)


@pytest.mark.parametrize("energy", [0.05, 1.0, 3.9])
@pytest.mark.parametrize("alpha", [0.05, 0.4, 0.95])
def test_exact_noise_quantile_by_inverting_the_two_angle_branches(energy, alpha):
    # The old minimum is at the center of a quadrant, so e < D keeps it physical.
    gap = 4.0
    angle = math.pi*alpha/2
    predicted = (energy*math.cos(angle))**2 / (
        2*(gap+math.sqrt(gap**2-(energy*math.sin(angle))**2))
    )

    def gain(orientation):
        # A single row perpendicular to its minimum eigenline.
        f, a = -math.sqrt(energy)*math.sin(orientation), math.sqrt(energy)*math.cos(orientation)
        h00, h01, h11 = 1+f*f, f*a, 1+gap+a*a
        return (h00-h11+math.hypot(h00-h11, 2*h01))/2

    def crossing(lo, hi, rising):
        for _ in range(55):
            mid = (lo+hi)/2
            if (gain(mid) < predicted) == rising:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2

    peak = math.acos(-energy/(2*gap))/2
    left = crossing(0, peak, True)
    right = crossing(peak, math.pi/2, False)
    assert 2*(right-left)/math.pi == pytest.approx(alpha, abs=2e-10)


def test_same_physical_extrema_and_count_have_different_refit_gains():
    def f(x):
        return -math.expm1(-float(x)/2)

    gains = []
    for gap, s_squared in [(F(4), F(1, 2)), (F(5, 2), F(4, 5))]:
        assert 1+gap*s_squared == 3
        assert f(1)+f(1+gap) < 4/3 < 2*f(1+gap/2)
        assert 1 < 4*gap**2*s_squared  # energy 1 is in the quadratic regime
        gains.append(1/(4*gap))
    assert gains == [F(1, 16), F(1, 10)]
