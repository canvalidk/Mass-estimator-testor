"""Checks of the two-instrument radial certificate and its transfer."""
import math

import numpy as np
import pytest
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar
from scipy.special import beta

from explore.e20_fractional_rise import fractional_log_odds, full_line_tail
from explore.e20_heterogeneous_radius import scalar_radial_multiplier


def test_exact_common_profile_and_independent_scale():
    shape = np.array([[1.5, .25], [.25, .75]])
    wanted = math.exp(fractional_log_odds(2, .0125))
    assert scalar_radial_multiplier([shape / 8, shape * 128], .0125) == wanted
    tiny = np.diag([1e-300, 1e300])
    assert scalar_radial_multiplier([tiny, tiny]) == math.exp(fractional_log_odds(2))


@pytest.mark.parametrize("alpha", [.0125, .05, .6])
def test_universal_bound_and_coverage_constant(alpha):
    covs = [np.diag([1e-250, 1e250]), np.diag([1e250, 1e-250])]
    coefficient = 4 * math.sqrt(2) * beta(.5, .75) * math.sqrt(2 + math.sqrt(2)) / math.pi
    t = scalar_radial_multiplier(covs, alpha)
    assert math.isfinite(t)
    assert coefficient / (1 + t)**.25 == pytest.approx(alpha, rel=1e-13)


def test_transfer_continuously_recovers_common_limit():
    common = scalar_radial_multiplier([np.eye(2), np.eye(2)])
    perturbations = [1e-14, 1e-9, 1e-6, .001, .01, 1]
    bounds = [scalar_radial_multiplier([np.eye(2), np.diag([1 + p, 1])])
              for p in perturbations]
    assert common < bounds[0] < common + 1e-5
    assert all(left < right for left, right in zip(bounds, bounds[1:]))
    assert 830 < bounds[3] < 833


def test_each_moderate_transfer_has_an_independent_probability_certificate():
    first = np.array([[1.5, .25], [.25, .75]])
    second = first + np.array([[.003, .0008], [.0008, 0]])
    lam = eigvalsh(second, first)
    shape_distance = .5 * math.log(lam[1] / lam[0])
    eta, condition = math.tanh(shape_distance / 4), math.exp(shape_distance / 2)
    alpha = .05
    t = scalar_radial_multiplier([first, second], alpha)
    eps = 1 / math.sqrt(1 + t)

    # For a candidate multiplier, independently find an allocation that makes
    # the actual common tail plus the small-projection probability <= alpha.
    def size(delta):
        reference_eps = condition * eps + (1 + condition * eps) * eta / math.sqrt(delta)
        return delta + full_line_tail(max(0.0, 1 - reference_eps**2), 2)

    best = minimize_scalar(size, bounds=(1e-12, alpha), method="bounded",
                           options={"xatol": 1e-12}).fun
    assert best <= alpha + 1e-11
    assert best > .04


def test_covariance_congruence_row_scaling_and_permutation():
    first = np.array([[1.5, .25], [.25, .75]])
    second = first + np.array([[.003, .0008], [.0008, 0]])
    change_units = np.array([[3, -.5], [1, 2]])
    original = scalar_radial_multiplier([first, second])
    transformed = [change_units @ second @ change_units.T / 64,
                   change_units @ first @ change_units.T * 8]
    assert scalar_radial_multiplier(transformed) == pytest.approx(original, rel=1e-12)


@pytest.mark.parametrize("covs", [
    [np.eye(2)], [np.eye(2), np.diag([1, 0])],
    [np.eye(2), [[1, 1], [0, 1]]], [np.eye(2), [[1, 2], [2, 1]]],
    [np.eye(2), np.diag([1, np.inf])],
])
def test_invalid_covariances(covs):
    with pytest.raises(ValueError):
        scalar_radial_multiplier(covs)


@pytest.mark.parametrize("alpha", [0, 1, np.nan])
def test_invalid_size(alpha):
    with pytest.raises(ValueError):
        scalar_radial_multiplier([np.eye(2), np.eye(2)], alpha)
