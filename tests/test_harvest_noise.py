"""T98–T99. Fixed examples and analytic checks on the E15–E19 claims."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import chi2, f, norm

from met.conditional_lr import conditional_test, zero_safe
from met.full import isotropic
from met.ours37e_clr import exact_clr_p_arc


def test_local_score_slice_has_the_same_null_coordinates_on_mixed_designs():
    # S = b.V, C = |b|^2 even when b is assembled from unlike blocks.
    b = np.array([1., 3., -4.])
    v = np.array([5., 0., 2.])
    c = b @ b
    x = (b @ v) / math.sqrt(c)
    w = v @ v - x*x
    # A single instrument at unit mass has angular speed 1/2.
    u1 = np.array([2 * math.sqrt(c), 0])
    v1 = np.array([x, math.sqrt(w)])
    np.testing.assert_allclose([v1 @ v1, (u1 @ v1)/2, (u1 @ u1)/4],
                               [v @ v, b @ v, c])


def test_interior_minimum_does_not_identify_the_linear_combination():
    # m=1, s=1 and 2. Both blocks have one fitted coordinate 1/2.
    u = np.array([.5, .5])
    d = np.array([.5, .4])
    z = norm.isf(.025)
    a = d*u / np.linalg.norm(d*u)
    b = np.array([-a[1], a[0]])
    v = 3*b
    assert np.linalg.norm(u) < z
    assert abs(a @ v) < 1e-12 and b @ v > z
    # At any minimum |v| <= |u|. Both scores must then pass this weak block.
    assert np.linalg.norm(v) > np.linalg.norm(u)
    for direction in (a, b):
        assert 2*norm.sf(z / np.linalg.norm(direction)) == pytest.approx(.05)


def test_weighted_rise_rejects_the_unweighted_minimum_without_tail_simulation():
    rows = [isotropic([20], [2], 1, 1)] + [isotropic([.2], [2], 1, 1)] * 100
    assert conditional_test(rows, 1, draws=9, seed=42)["statistic"] == pytest.approx(0)
    w, v = 242/243, 2.42/3.42
    a, b, d = 242*(w+v), 198*(w-v), 162*(w+v)
    rise = (d-a + math.hypot(d-a, 2*b))/2
    assert 0 < math.atan2(2*b, a-d)/2 < math.pi/4
    obs = conditional_test(rows, 1, weight=zero_safe, draws=9, seed=42)
    assert obs["statistic"] == pytest.approx(rise)
    threshold = math.sqrt(rise*(a+rise-180) / (242*(w*w+v*v)))
    assert chi2.sf(180, 101) + 2*norm.sf(threshold) < .00014


def test_equal_parts_change_the_gaussian_rise_tail_at_fixed_curve():
    # (5,1) against 1. Split into n equal-energy shares. The best fit is exact.
    p = [exact_clr_p_arc(8, 18, math.pi/4, math.pi/2, n) for n in (1, 10, 50)]
    assert p == pytest.approx([.004677735, .03186572, .98708457], abs=3e-6)
    assert p[0] == pytest.approx(2*norm.sf(math.sqrt(8)))


@pytest.mark.parametrize("domain", ["positive", "line"])
def test_conditioning_on_radius_can_keep_the_peak_and_reject_a_tiny_offset(domain):
    def test_row(f0, a0):
        row = isotropic([f0, 0], [a0, 0], 1, 1)
        return conditional_test([row], 1, null="spherical", domain=domain,
                                draws=99, seed=42)

    peak = test_row(10, -10)
    assert peak["statistic"] == pytest.approx(100 if domain == "positive" else 200)
    assert peak["p_value"] == 1
    tiny = test_row(1.001, .999)
    assert tiny["statistic"] == pytest.approx(2e-6)
    assert tiny["p_value"] == .01  # add-one correction for zero exceedances


def test_vector_dimension_alone_does_not_exclude_ties():
    # A base row with U=0. At m=1 the two ends are equally good.
    # With the second force epsilon and acceleration 0 the rise is 1+|B|.
    for eps in (0., .01, .001):
        for angle in (.2, 1.1, 2.3):
            u = np.array([0., 0., eps/math.sqrt(2), 0.])
            v = np.array([math.sqrt(2), 0., eps*math.cos(angle)/math.sqrt(2),
                          eps*math.sin(angle)/math.sqrt(2)])
            ends = [(v + sign*u) / math.sqrt(2) for sign in (-1, 1)]
            rise = v @ v - min(end @ end for end in ends)
            assert rise == pytest.approx(1 + eps**2 * abs(math.cos(angle))/2)
            assert (rise < 1 + eps**2/2) == (eps > 0)


def test_positive_arc_rise_at_a_stationary_peak_is_below_a_median():
    # U.V=0, |V|^2>|U|^2. Opposite redraws have opposite cross terms.
    for theta in [.01, .31, math.pi/4, 1.2]:
        def rise(b):
            def value(d):
                return 7*math.sin(d)**2 + b*math.sin(2*d)
            return max(value(-theta), value(math.pi/2-theta), 0.)
        for cross in (.01, 1., 2.):
            assert max(rise(cross), rise(-cross)) >= rise(0) - 1e-12


def test_two_row_fixed_cut_lower_bound_and_limit():
    # t = smaller/larger eigenvalue. 2 sqrt(t)/(1+t) is uniform.
    cut = f.isf(.05, 1, 1)
    limit = (cut/(1+cut))**3.5 / math.sqrt(cut)
    bound = 4*limit/(math.pi*(1+limit**2))
    assert bound == pytest.approx(.09748543, abs=1e-8)

    def rejection(power):
        def integrand(y):
            t = (y/(1+math.sqrt(1-y*y)))**2
            ratio = cut*t/(1-t)**(power+1)
            return (2/math.pi)*math.acos(math.sqrt(min(1., ratio)))
        # For all p >= 0, rejection is impossible above this reduced range.
        return quad(integrand, 0, 2/math.sqrt(1+cut), epsabs=1e-9)[0]

    assert .101 > rejection(0) > rejection(6) > bound
    # Even finite powers can suppress the pure-noise event. For t >= .0004
    # the statistic is bounded by the value at .0004.
    assert (1-.0004)**10001 / .0004 < cut
    assert 2*math.sqrt(.0004)/(1+.0004) < .05


def test_same_strength_peak_does_not_ensure_a_vanishing_hill_tail():
    # With U.V=0 and K/H=1+1/M the candidate is a strict maximum.
    tails = [f.sf(1+1/m, m, m) for m in (2, 10, 100, 1000)]
    assert min(tails) > .39
    assert tails[-1] > .49


def test_e19_grid_can_miss_a_perfect_mass():
    # E19 probe at d8ae4ad, two identical unit-noise rows, zero realized error.
    # Even the closest interior grid points fail BOTH score checks. At the
    # endpoints the sign points into the arc, so the one-sided checks fail too.
    grid = np.linspace(0, math.pi/2, 361)
    truth = 180.5*math.pi/720
    u = 1e5*np.cos(truth-grid)
    v = 1e5*np.sin(truth-grid)
    assert u.min() > 0 and v[0] > 0 > v[-1]
    assert (2*v*v).min() == pytest.approx(95192.792655, rel=1e-9)
    assert np.allclose((2*u*v)**2 / ((2*u*u)*(2*v*v)), 1)
    assert 2*norm.sf(math.sqrt(2)*abs(v).min()) < .001
    assert 2*(1e5*math.sin(truth-truth))**2 == 0
