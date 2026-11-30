"""Two scalar instrument declarations through the normal experimental entry point."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import chi2

from explore.e20_transverse_rise import RiseSet, transverse_rise_set


def scalar_pair(force, acceleration, covariance, *, alpha=.05):
    return transverse_rise_set(force, acceleration, covariance, reading_dimensions=(1, 1),
                               precision="conditional-rise", alpha=alpha)


@pytest.mark.parametrize("force,acceleration,cov", [
    ([10, 10], [-3, -3.1], np.eye(2)),
    ([5.5, 5.6], [1, 1], np.diag([.01, 1e-12])),
    ([50, 5.05], [10, 1], np.eye(2)),
])
def test_redeclaring_one_instrument_twice_preserves_common_comparison(force, acceleration, cov):
    common = scalar_pair(force, acceleration, cov)
    separate = scalar_pair(force, acceleration, np.stack([cov, cov]))
    assert isinstance(separate, RiseSet)
    assert np.asarray(separate.intervals) == pytest.approx(np.asarray(common.intervals), rel=2e-8)
    assert separate.rise_allowance == pytest.approx(common.rise_allowance, rel=2e-8)
    assert separate.physical_minimum == pytest.approx(common.physical_minimum)
    assert separate.transverse_scatter == pytest.approx(common.transverse_scatter)
    assert separate.confirmation_probability == pytest.approx(common.confirmation_probability)
    assert separate.effective_count == pytest.approx(common.effective_count)
    assert separate.radial_dimension == common.radial_dimension == 2
    if acceleration[0] < 0:
        assert separate.intervals[0] == pytest.approx((3.40095391, math.inf))


def test_unequal_instrument_precisions_with_proportional_covariances():
    # Dividing the second reading by its own error scale gives the same mass
    # cost and per-reading noise comparison on the common instrument.
    cov = np.array([[1., .15], [.15, .4]])
    split = scalar_pair([12., 24.1], [3., 6.], [cov, 4*cov])
    common = scalar_pair([12., 12.05], [3., 3.], cov)
    assert np.asarray(split.intervals) == pytest.approx(np.asarray(common.intervals), rel=2e-8)
    assert split.confirmation_probability == pytest.approx(common.confirmation_probability)
    assert split.rise_allowance == pytest.approx(common.rise_allowance)


def test_two_genuinely_different_instruments_use_each_rows_own_cost_and_energy():
    covs = np.array([np.eye(2), np.diag([4., 1.])])
    scales = [10., 2.]
    alpha = .1
    result = scalar_pair(scales, scales, covs, alpha=alpha)
    energies = [200., 5.]
    activation = -np.expm1(-np.array(energies)/2)
    assert result.confirmation_probability == pytest.approx(np.prod(activation))
    assert result.effective_count == pytest.approx(sum(activation))
    assert result.radial_dimension == 2
    assert result.transverse_scatter == result.physical_minimum == 0.
    gaussian_floor = chi2.isf(alpha, 1)/np.prod(activation)
    assert result.rise_allowance == pytest.approx(gaussian_floor)

    def margin(m):
        return (1-m)**2*(100/(1+m*m)+4/(4+m*m))-gaussian_floor

    (interval,) = result.intervals
    assert interval == pytest.approx((brentq(margin, 0., 1.), brentq(margin, 1., 10.)))


def test_zero_row_matches_a_single_scalar_and_keeps_noise_metadata():
    covs = np.array([np.eye(2), np.diag([4., 1.])])
    single = transverse_rise_set([3.], [1.], np.eye(2), reading_dimensions=[1], precision="conditional-rise")
    paired = scalar_pair([3., 0.], [1., 0.], covs)
    assert paired.intervals == single.intervals == ((0., math.inf),)
    assert paired.transverse_scatter == 0 and paired.rise_allowance == math.inf
    assert paired.effective_count == pytest.approx(-math.expm1(-5.))
    assert paired.confirmation_probability == 0 and paired.radial_dimension is None


@pytest.mark.parametrize("cov,dimensions,precision", [
    ([np.eye(2)]*2, [2], "conditional-rise"),
    ([np.eye(2)]*2, [1., 1.], "conditional-rise"),
    ([np.eye(2)]*2, None, "conditional-rise"),
    ([np.eye(2)]*2, [1, 1], "weighted"),
    ([np.eye(2)]*3, [1, 1], "conditional-rise"),
    ([np.eye(2), [[1, 1], [1, 1]]], [1, 1], "conditional-rise"),
])
def test_explicit_per_reading_declarations_check_supported_type(cov, dimensions, precision):
    with pytest.raises(ValueError):
        transverse_rise_set([1., 2.], [1., 2.], cov, reading_dimensions=dimensions, precision=precision)
