"""The combined determinant transfer on matched, opposed and growing inputs."""
import math
from decimal import Decimal

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import chi2

from explore.e20_determinant_tail import conditional_determinant_tail
from explore.e20_heterogeneous_angular_cap import angular_rise_cap
from explore.e20_heterogeneous_cost import heterogeneous_cost
from explore.e20_heterogeneous_determinant import determinant_rise_set
from explore.e20_transverse_rise import transverse_rise_set


IDENTITY = np.eye(2)
PRECISE = np.diag([.01, 1e-12])
FORCE = np.array([10., 10.])
ACCEL = np.array([-3., -3.1])
FOURFOLD = np.array([IDENTITY, np.diag([4., 1.])])
SHARE = .0375


def transferred(force, acceleration, covariances):
    return determinant_rise_set(force, acceleration, covariances, preserve_common=True)


def opposed_cost(mass, variance):
    return ((10 + 3*mass)**2 / (1 + mass**2)
            + (10 + 3.1*mass)**2 / (variance + mass**2))


def contains(result, mass):
    return any(left <= mass <= right for left, right in result.intervals)


@pytest.mark.parametrize("force,acceleration,cov,scale", [
    ([5.5, 5.6], [1., 1.], PRECISE, 1.),
    ([5., 6.], [1., 1.], PRECISE, 1.),
    ([50., 5.05], [10., 1.], IDENTITY, 1.),
    (FORCE, ACCEL, IDENTITY, 1.),
    ([8., 1.75], [3., -2.], [[1., .25], [.25, .75]], 2.),
])
def test_matched_channel_shape_recovers_all_predecessor_components(force, acceleration, cov, scale):
    # The common reference accepts a single covariance. Absorb each row's
    # independently declared SD multiplier into both of its channels.
    sd = np.array([1., scale])
    previous = transverse_rise_set(np.asarray(force)/sd, np.asarray(acceleration)/sd, cov,
                                   reading_dimensions=[1, 1], precision="conditional-rise")
    current = transferred(force, acceleration, [cov, np.asarray(cov)*scale**2])
    np.testing.assert_allclose(current.intervals, previous.intervals, rtol=1e-9, atol=1e-9)
    assert current.rise_allowance == pytest.approx(previous.rise_allowance, rel=2e-9)
    assert current.physical_minimum == pytest.approx(previous.physical_minimum, abs=1e-8)


def test_approaching_a_common_shape_preserves_opposed_set():
    matched = transferred(FORCE, ACCEL, [IDENTITY, IDENTITY])
    nearby = transferred(FORCE, ACCEL, [IDENTITY, np.diag([1 + 1e-7, 1.])])
    assert len(nearby.intervals) == 1
    assert nearby.intervals[0] == pytest.approx(matched.intervals[0], rel=1e-7)
    assert nearby.rise_allowance == pytest.approx(matched.rise_allowance, rel=1e-7)


def test_decimal_readings_reach_the_angular_enclosure():
    result = transferred([Decimal("10"), Decimal("10")],
                         [Decimal("-3"), Decimal("-3.1")], FOURFOLD)
    assert not contains(result, .36598)
    assert contains(result, .274)


@pytest.mark.parametrize("alpha", [1e-180, 5e-324])
def test_tiny_declared_tail_is_conservative(alpha):
    result = determinant_rise_set(FORCE, ACCEL, FOURFOLD, alpha=alpha, preserve_common=True)
    assert result.intervals == ((0., math.inf),)


def test_absolute_hill_removes_twofold_peak_that_passes_conditional_draw():
    covs = [IDENTITY, np.diag([2., 1.])]
    peak = .3708065
    # The exact angular comparison accepts the peak. The predeclared
    # absolute hill excludes it on the actual raw residual-cost curve.
    p_lo, _ = conditional_determinant_tail(FORCE, ACCEL, covs, peak)
    assert p_lo > SHARE
    threshold = (1 - .0125) * (10**2 + 3**2 + 10**2/2 + 3.1**2)
    assert opposed_cost(peak, 2) > threshold
    left = brentq(lambda m: opposed_cost(m, 2) - threshold, 0., peak)
    right = brentq(lambda m: opposed_cost(m, 2) - threshold, peak, 1.)
    result = transferred(FORCE, ACCEL, covs)
    np.testing.assert_allclose(result.intervals, [(0., left), (right, math.inf)], atol=2e-9)
    assert not contains(result, peak)
    assert determinant_rise_set(FORCE, ACCEL, covs).intervals == ((0., math.inf),)


@pytest.fixture(scope="module")
def fourfold_result():
    return transferred(FORCE, ACCEL, FOURFOLD)


def test_fourfold_cell_bound_keeps_angular_pass_and_excludes_actual_maximum(fourfold_result):
    profile = heterogeneous_cost(FORCE, ACCEL, FOURFOLD)
    cap = angular_rise_cap(FORCE, ACCEL, FOURFOLD, profile, SHARE,
                           mass_cells=4096, redraw_cells=4096)
    peak = .365978721295
    for m in (.274, .5, 1.):
        p_lo, _ = conditional_determinant_tail(FORCE, ACCEL, FOURFOLD, m)
        assert p_lo > SHARE
        assert opposed_cost(m, 4) - profile.physical_minimum <= cap
        assert contains(fourfold_result, m)
    assert opposed_cost(peak, 4) == pytest.approx(profile.physical_maximum, abs=1e-10)
    assert cap < opposed_cost(peak, 4) - profile.physical_minimum
    assert not contains(fourfold_result, peak)
    (low, left), (right, high) = fourfold_result.intervals
    assert low == 0. and high == math.inf and .274 < left < peak < right < .5
    for endpoint in (left, right):
        assert opposed_cost(endpoint, 4) == pytest.approx(
            fourfold_result.physical_minimum + fourfold_result.rise_allowance, abs=2e-9)


def test_row_order_physical_units_and_channel_exchange_on_two_components(fourfold_result):
    original = fourfold_result.intervals
    reordered = transferred(FORCE[::-1], ACCEL[::-1], FOURFOLD[::-1])
    scale = np.diag([4., .5])
    changed = transferred(4*FORCE, .5*ACCEL, scale @ FOURFOLD @ scale)
    # Swapping channels reciprocates each positive mass and exchanges 0/infinity.
    exchange = transferred(ACCEL, FORCE, FOURFOLD[:, ::-1, ::-1])
    np.testing.assert_allclose(reordered.intervals, original, rtol=1e-10)
    np.testing.assert_allclose(changed.intervals, 8*np.asarray(original), rtol=1e-10)
    (_, left), (right, _) = original
    np.testing.assert_allclose(exchange.intervals, [(0., 1/right), (1/left, math.inf)], rtol=1e-10)
    for result in (reordered, changed, exchange):
        assert result.rise_allowance == pytest.approx(fourfold_result.rise_allowance, rel=1e-11)


def test_perfect_heterogeneous_agreement_contracts_at_declared_precision():
    scaled_widths = []
    for strength in (100., 1000.):
        # Different push magnitudes and signs are allowed on the same mass.
        a = strength * np.array([1., -.5])
        result = transferred(2*a, a, FOURFOLD)
        assert result.physical_minimum == 0.
        assert result.rise_allowance == pytest.approx(chi2.ppf(.95, 1))
        (left, right), = result.intervals
        assert 0 < left < 2 < right < math.inf
        scaled_widths.append(strength*(math.atan(right) - math.atan(left)))
    assert scaled_widths[1] == pytest.approx(scaled_widths[0], rel=.001)


def test_fixed_noise_on_both_rows_contracts_by_moderate_signal_strength():
    # Dividing the determinant harmonic by sqrt(K) keeps its certified
    # allowance small within each angular cell. Without that factor the
    # interval contained [0,70] at strengths 1,000 and 100,000.
    expected = [
        (100., (.87291696, 1.14210425)),
        (1_000., (.98675153, 1.01358783)),
        (100_000., (.99986655, 1.00013556)),
    ]
    for strength, interval in expected:
        result = transferred([strength + .25, 1.5*strength - .375],
                             [strength - .25, 1.5*strength + .125], FOURFOLD)
        (actual,) = result.intervals
        width = interval[1] - interval[0]
        np.testing.assert_allclose(actual, interval, rtol=0, atol=max(6e-9, width*1e-5))
        assert contains(result, 1.)


@pytest.mark.parametrize("second_signal", [0., 1.5])
def test_eventual_contraction_with_fixed_nonzero_noise(second_signal):
    scaled_widths = []
    for strength in (1e8, 1e9):
        if second_signal == 0:
            force2, acceleration2 = .75, -.5
        else:
            force2, acceleration2 = second_signal*strength - .375, second_signal*strength + .125
        result = transferred([strength + .25, force2], [strength - .25, acceleration2], FOURFOLD)
        (left, right), = result.intervals
        assert 0 < left < 1 < right < math.inf
        assert right - left < 1e-6
        scaled_widths.append(strength*(math.atan(right) - math.atan(left)))
    assert scaled_widths[1] == pytest.approx(scaled_widths[0], rel=.05)


@pytest.mark.parametrize("weak", [0., 1e-6])
def test_fading_second_scalar_restores_full_ray(weak):
    result = transferred([10., weak], [10., -weak], FOURFOLD)
    assert result.intervals == ((0., math.inf),)
