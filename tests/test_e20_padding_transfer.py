"""Full-share zero-padding transfer for the total cost of three scalar readings."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import chi2

from explore.e20_heterogeneous_determinant import determinant_rise_set
from explore.e20_padding_transfer import three_scalar_padding_cap


IDENTITY = np.eye(2)
COV = np.array([IDENTITY, [[1., -.4], [-.4, .8]], [[2., .3], [.3, .6]]])


@pytest.mark.parametrize("alpha,tau", [(.05, .5), (.1, .07), (.02, .8)])
def test_zero_partner_keeps_full_share_of_occupied_coherent_pair(alpha, tau):
    result = three_scalar_padding_cap([20., 20., 0.], [10., 10., 0.], COV,
                                      alpha=alpha, tau=tau)
    # Each occupied reading has overwhelming noise-only energy, so its
    # confirmation probability rounds to one. Its physical ratio is two.
    wanted = chi2.isf(alpha, 1)
    assert result.pair_caps[2] == pytest.approx(wanted)
    assert result.absolute_cap == pytest.approx(wanted)
    assert result.face_caps[2] == pytest.approx(wanted)
    assert result.bulk_cap >= wanted
    if alpha == .05:
        assert wanted == pytest.approx(3.841458821)
        assert chi2.isf(alpha/3, 1) == pytest.approx(5.731139282)


def test_small_correlated_third_reading_pays_only_its_own_maximum():
    baseline = chi2.isf(.05, 1)
    for small in (0., .1, .01, 1e-5):
        result = three_scalar_padding_cap([20., 20., small], [10., 10., small/2], COV)
        # For the third covariance the normal maximizing its single-row
        # residual cost over the positive arc lies at the zero-mass endpoint.
        assert result.singleton_maxima[2] == pytest.approx(small**2/2)
        assert result.absolute_cap == pytest.approx(baseline + small**2/2, abs=2e-12)


@pytest.mark.parametrize("second_variance,wanted", [
    (2., 166.502375),
    (4., 138.4917623514),
])
def test_opposed_pair_exclusions_survive_zero_or_fading_third_slot(second_variance, wanted):
    covs = [IDENTITY, np.diag([second_variance, 1.]), IDENTITY]
    for small in (0., .001):
        result = three_scalar_padding_cap([10., 10., small], [-3., -3.1, 0.], covs)
        assert result.absolute_cap == pytest.approx(wanted + small**2, abs=3e-8)
        assert result.face_caps[2] == pytest.approx(result.absolute_cap)


def test_perpendicular_occupied_coordinate_and_fading_third_row():
    # At candidate zero the second retained row has fitted coordinate zero.
    # The earlier fitted-coordinate weighting changed the angular probability
    # abruptly here. The full cost bound recovers the unpadded pair.
    pair = determinant_rise_set([100., 5.], [100., 0.], [IDENTITY]*2, preserve_common=True)
    expected = min(pair.physical_maximum, pair.physical_minimum + pair.rise_allowance)
    exact = three_scalar_padding_cap([100., 5., 0.], [100., 0., 0.], [IDENTITY]*3)
    assert exact.absolute_cap == pytest.approx(expected)
    for small in (.001, 1e-5):
        near = three_scalar_padding_cap([100., 5., 0.], [100., 0., small], [IDENTITY]*3)
        assert near.absolute_cap == pytest.approx(expected, abs=1.01*small**2 + 1e-10)


@pytest.mark.parametrize("row,maximum", [((1., -1.), 16/7), ((1., 1.), 1.), ((0., 0.), 0.)])
def test_two_empty_slots_preserve_the_full_physical_ray(row, maximum):
    covs = [[[2., .5], [.5, 1.]], IDENTITY, IDENTITY]
    result = three_scalar_padding_cap([row[0], 0., 0.], [row[1], 0., 0.], covs)
    assert result.absolute_cap == pytest.approx(maximum)


def test_three_strong_rows_use_the_simultaneously_valid_cover():
    accel = np.array([100., 75., -50.])
    alpha, tau = .05, .5
    result = three_scalar_padding_cap(2*accel, accel, COV, alpha=alpha, tau=tau)
    # Each pair is exactly coherent at this mass and has confirmation one.
    # All three singleton alternatives are much larger than the half triangle.
    assert result.bulk_cap == pytest.approx(1.5*chi2.isf(alpha*(1-tau)/3, 1))
    assert result.absolute_cap == result.bulk_cap < min(result.face_caps)
    assert np.max(result.pair_caps) == pytest.approx(chi2.isf(alpha, 1))


def test_two_valid_tube_allocations_disagree_at_a_finite_mass():
    rows = [10., 10., 10.]
    narrow = three_scalar_padding_cap(rows, rows, [IDENTITY]*3, tau=.1)
    wide = three_scalar_padding_cap(rows, rows, [IDENTITY]*3, tau=.9)
    cost_at_rival = 3*10**2*(1-1.3)**2/(1+1.3**2)
    assert narrow.absolute_cap == pytest.approx(8.87470182696)
    assert wide.absolute_cap == pytest.approx(14.82691806822)
    assert narrow.absolute_cap < cost_at_rival < wide.absolute_cap


def test_pooling_restores_one_gaussian_allowance_on_three_exactly_agreeing_rows():
    rows = [10., 10., 10.]
    floor = chi2.isf(.05, 1)
    for tau in (.1, .9):
        pooled = three_scalar_padding_cap(rows, rows, [IDENTITY]*3,
                                          tau=tau, pool_resolution=True)
        assert pooled.absolute_cap == pytest.approx(math.exp(-100)*floor, rel=1e-12, abs=0.)
        assert max(floor, pooled.absolute_cap) == floor


def test_pooling_with_a_fading_row_converges_to_the_previous_full_share():
    old = chi2.isf(.05, 1)
    for small in (.01, .001, .0001, 0.):
        result = three_scalar_padding_cap([20., 20., small], [10., 10., small/2],
                                          COV, pool_resolution=True)
        energy = float(np.array([small, small/2]) @ np.linalg.solve(COV[2], [small, small/2]))
        assert math.exp(-energy/2)*old-1e-13 <= result.absolute_cap <= old + small**2/2 + 1e-13
        assert result.absolute_cap == pytest.approx(old, abs=2*small**2+1e-13)


def test_pooled_nonneutrality_of_the_split_after_applying_the_global_floor():
    # Symmetric perturbations yield an exact profile with the minimum at
    # unit mass. The physical k0 and selected rival cost are independent
    # of the estimator's inversion and of the confidence-share allocation.
    d = .005
    f = np.array([10.+d, 10., 10.-d])
    a = f[::-1]
    k0 = 4*d**2
    rival = 1.3
    rival_cost = (300*(1-rival)**2 + 2*d**2*(1+rival)**2)/(1+rival**2)
    floor = k0 + chi2.isf(.05, 1)
    final = []
    for tau in (.1, .9):
        cap = three_scalar_padding_cap(f, a, [IDENTITY]*3, tau=tau, pool_resolution=True)
        final.append(max(floor, cap.absolute_cap))
    np.testing.assert_allclose(final, [3.84155882069, 106.74727946127], rtol=1e-9)
    assert final[0] < rival_cost < final[1]


def test_weak_third_row_reverses_which_pooled_split_is_sharper():
    d = .05
    f = [10.+d, 10.-d, .25]
    a = [10.-d, 10.+d, .25]
    floor = 4*d**2 + chi2.isf(.05, 1)
    rival = 1.25
    rival_cost = ((200+.25**2)*(1-rival)**2 + 2*d**2*(1+rival)**2)/(1+rival**2)
    thresholds = [max(floor, three_scalar_padding_cap(f, a, [IDENTITY]*3, tau=tau,
                                                       pool_resolution=True).absolute_cap)
                  for tau in (.1, .9)]
    np.testing.assert_allclose(thresholds, [7.43697030094, 3.95475004622], rtol=1e-9)
    assert thresholds[1] < rival_cost < thresholds[0]


def test_disk_small_ball_bound_for_shifted_signals():
    # Integrate the S5 marginal density 2(1-x²-y²)/pi over the translated
    # disk with radius b. Its centered probability calibrates three faces.
    tau = .5
    b = three_scalar_padding_cap([0., 0., 0.], [0., 0., 0.], COV, tau=tau).tube_radius
    assert b**2*(2-b**2) == pytest.approx(tau/3)

    def translated_probability(distance):
        left, right = max(-1., distance-b), min(1., distance+b)
        if left >= right:
            return 0.
        def vertical(x):
            height = math.sqrt(max(0., min(1-x*x, b*b-(x-distance)**2)))
            return 4/math.pi*((1-x*x)*height-height**3/3)
        return quad(vertical, left, right, epsabs=2e-10)[0]

    assert translated_probability(0.) == pytest.approx(tau/3)
    for distance in (.125, .9, 1.1, 4.):
        assert translated_probability(distance) < tau/3


def test_units_and_row_order_preserve_cap_and_diagnostics():
    f, a = np.array([20., 20., .01]), np.array([10., 10., .005])
    result = three_scalar_padding_cap(f, a, COV)
    order = [2, 0, 1]
    scale = np.diag([4., .5])
    changed = three_scalar_padding_cap(4*f[order], .5*a[order], scale @ COV[order] @ scale)
    assert changed.absolute_cap == pytest.approx(result.absolute_cap)
    for key in ("face_caps", "pair_caps", "singleton_maxima", "energies"):
        np.testing.assert_allclose(getattr(changed, key), np.asarray(getattr(result, key))[order])
