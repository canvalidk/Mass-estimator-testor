"""Check the physical arc independently of the scalar regressions in test_ours37e."""
import math

import pytest
from scipy.stats import chi2
from scipy.integrate import quad

from met.ours37e_clr import exact_clr_p_arc


@pytest.mark.parametrize("n", [1, 3, 12])
@pytest.mark.parametrize("left,right", [(0, 2*math.pi/3), (0.2, 1.7), (0.4, 0.3)])
def test_zero_along_energy_checks_interior_right_angle(n, left, right):
    reach = min(max(left, right), math.pi/2)
    expected = chi2.sf(3.5 / math.sin(reach)**2, n)
    for tau in (0., 1e-31):
        actual = exact_clr_p_arc(3.5, tau, left, left+right, n)
        assert actual == pytest.approx(expected, abs=4e-6)


@pytest.mark.parametrize("left,right", [(0, 1.1), (0.3, 0.6), (0.2, 1.9), (2.2, 0)])
@pytest.mark.parametrize("tau,rise", [(0.4, 0.9), (10., 3.84), (110., 5.7)])
def test_three_component_tail_via_cotangent_minimum(left, right, tau, rise):
    # For n=3 the orthogonal residual energy is exponential with mean two.
    # Given the scalar normal z, minimize its required energy directly over
    # x = cot(delta) on the two allowed rays, without the production panels.
    def density(z):
        cross = math.sqrt(tau) * z
        vertex = cross / rise
        candidates = []
        if left:
            candidates.append(min(vertex, -1/math.tan(left)))
        if right:
            candidates.append(max(vertex, 1/math.tan(right)))
        threshold = min(rise*(1+x*x) + tau - 2*cross*x - z*z for x in candidates)
        return math.exp(-0.5*(z*z + max(0., threshold))) / math.sqrt(2*math.pi)

    expected, err = quad(density, -12, 12, points=range(-11, 12), epsabs=1e-11, limit=300)
    assert err < 2e-8
    assert exact_clr_p_arc(rise, tau, left, left+right, 3) == pytest.approx(expected, abs=2e-7)
