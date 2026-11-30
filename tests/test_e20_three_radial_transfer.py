import math

import numpy as np
import pytest
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar
from scipy.special import betainc

from explore.e20_three_radial_transfer import three_radial_multiplier, three_radial_share


def common_rejection(epsilon):
    """Closed zero-signal whole-line tail for s/K < epsilon squared."""
    if epsilon >= 1:
        return 1.
    return -math.expm1(.5*math.log1p(-epsilon**2)-1.5*math.log1p(epsilon**2))


@pytest.mark.parametrize("alpha", [.0125, .05, .2, .7])
def test_exact_common_cutoff_at_proportional_shapes(alpha):
    shape = np.array([[1., -.25], [-.25, .625]])
    t = three_radial_multiplier([shape, .25*shape, 16*shape], alpha)
    assert common_rejection(1/math.sqrt(1+t)) == pytest.approx(alpha, rel=2e-12)


def test_small_shape_change_has_continuous_matched_limit():
    common = three_radial_multiplier([np.eye(2)]*3)
    assert common == pytest.approx(37.748, rel=2e-4)
    bounds = [three_radial_multiplier([np.eye(2), np.eye(2), np.diag([1+x, 1.])])
              for x in (1e-13, 1e-6, .001, .01)]
    assert common < bounds[0] < common + 1e-6
    assert all(a < b for a, b in zip(bounds, bounds[1:]))


@pytest.mark.parametrize("alpha", [.0125, .05, .3])
def test_coupling_certificate_by_independent_optimization(alpha):
    cov = np.array([[[1., .25], [.25, 1.]], [[1.002, .249], [.249, 1.]],
                    [[.995, .25], [.25, 1.001]]])
    t = three_radial_multiplier(cov, alpha)
    assert math.isfinite(t)
    epsilon = 1/math.sqrt(1+t)
    distortion = max(math.sqrt(np.ptp(eigvalsh(a, b)) / eigvalsh(a, b)[0] + 1)
                     for i, a in enumerate(cov) for b in cov[:i])
    eta = (distortion-1)/(distortion+1)

    def bound(b):
        ec = distortion*epsilon*(1+eta/b)+eta/b
        return betainc(1.5, 1.5, b*b) + common_rejection(ec)

    best = minimize_scalar(bound, bounds=(1e-9, .85), method="bounded")
    assert best.fun <= alpha + 3e-11
    assert best.fun > .85*alpha


def test_independent_row_scale_order_and_common_channel_transform():
    cov = np.array([np.eye(2), [[1., .01], [.01, .98]], np.diag([1.01, .99])])
    t = three_radial_multiplier(cov)
    transform = np.array([[3., .5], [1., .9]])
    equivalent = (transform @ cov @ transform.T)*np.array([.25, 8, 2])[:, None, None]
    assert three_radial_multiplier(equivalent[[2, 0, 1]]) == pytest.approx(t, rel=1e-11)


def test_transfer_can_be_vacuous():
    assert math.isinf(three_radial_multiplier([np.eye(2), np.eye(2), np.diag([100., .01])]))


def test_allocated_share_depends_continuously_on_declared_shapes():
    values = [three_radial_share([np.eye(2), np.eye(2), np.diag([v, 1.])], .025)
              for v in (1., 1+1e-10, 1.01, 1.1, 2.)]
    assert values[0] == .0125
    assert values[1] == pytest.approx(.0125, rel=2e-8)
    assert all(a > b for a, b in zip(values, values[1:]))
    assert values[-1] == 0.


def test_allocated_share_vanishes_continuously_at_distortion_limit():
    from scipy.special import betaincinv
    budget = .05
    b = math.sqrt(betaincinv(1.5, 1.5, budget))
    limit = b/math.sqrt(1+three_radial_multiplier([np.eye(2)]*3, budget))
    for part in (.99, .999999, 1.000001):
        variance = ((1+part*limit)/(1-part*limit))**2
        actual = three_radial_share([np.eye(2), np.eye(2), np.diag([variance, 1.])], budget)
        assert actual == pytest.approx(.5*budget*max(0., 1-part), abs=3e-15)


def test_invalid_declarations():
    with pytest.raises(ValueError):
        three_radial_multiplier([np.eye(2)]*2)
    with pytest.raises(ValueError):
        three_radial_multiplier([np.eye(2), np.eye(2), np.diag([1., -1.])])
    with pytest.raises(ValueError):
        three_radial_multiplier([np.eye(2)]*3, alpha=0.)
