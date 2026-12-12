"""T94. Coupled projections, including within-trial cross-covariances."""
import numpy as np
import pytest

from met.coupled import action_reaction, collision_ratio, common_acceleration
from met.ours37e import ours37e, p_value


@pytest.mark.parametrize("d", [1, 2, 3])
@pytest.mark.parametrize("m1,m2", [(.01, 4.99), (2., 3.), (4.99, .01)])
def test_three_distinct_estimands(d, m1, m2):
    u = np.arange(1., d+1)
    total = common_acceleration(m1*u, u, m2*u, u, np.eye(4*d))
    reduced = action_reaction(u, u/m1, -u/m2, np.eye(3*d))
    ratio = collision_ratio(u/m1, -u/m2, np.eye(2*d))
    for row, slope in [(total, m1+m2), (reduced, 1/(1/m1+1/m2)), (ratio, m1/m2)]:
        np.testing.assert_allclose(row.force, np.multiply(slope, row.acceleration))
        assert p_value([row], slope) == pytest.approx(1., abs=1e-6)
        assert any(lo <= slope <= hi for lo, hi in ours37e([row])["intervals"])


def test_total_covariance_and_weight_include_all_cross_terms():
    # Independent components plus one shared scalar error in the four sensors.
    common = np.array([2., -1., 3., 4.])
    cov = np.diag([1., 4., 9., 1.])+np.outer(common, common)
    row = common_acceleration([10], [1], [15], [2], cov, weight=.2)
    assert row.force == (25.,)
    assert row.acceleration == pytest.approx((1.8,))
    # Shared error coefficients are 2+3 and -.2+3.2.
    np.testing.assert_allclose(row.cov, [[10+25, 15], [15, .8+9]])
    # A change of split at fixed total with common acceleration is invisible.
    assert row == common_acceleration([5010], [1], [-4985], [2], cov, weight=.2)


def test_average_matches_precision_weights_for_anisotropic_independent_sensors():
    cov = np.eye(8)
    c1 = cov[2:4, 2:4] = [[2., .5], [.5, 1.]]
    c2 = cov[6:, 6:] = [[1., -.4], [-.4, 3.]]
    a1, a2 = [3., 1.], [-2., 4.]
    row = common_acceleration([0, 0], a1, [0, 0], a2, cov)
    p1, p2 = np.linalg.inv(c1), np.linalg.inv(c2)
    expected = np.linalg.inv(p1+p2)
    np.testing.assert_allclose(row.acceleration, expected @ (p1 @ a1 + p2 @ a2))
    np.testing.assert_allclose(np.array(row.cov)[2:, 2:], expected)


def test_average_uses_the_declared_correlation_between_accelerometers():
    cov = np.eye(4)
    cov[1, 1] = 4.
    cov[1, 3] = cov[3, 1] = .5
    row = common_acceleration([3], [6], [4], [2], cov)
    # w=(1-.5)/(4+1-2*.5)=.125
    assert row.acceleration == pytest.approx((2.5,))
    assert row.cov[1][1] == pytest.approx(.9375)


def test_force_difference_cancels_common_noise_and_preserves_sensor_correlation():
    cov = np.eye(3)+np.outer([2, 3, 3], [2, 3, 3])
    row = action_reaction([5], [4], [-1], cov)
    np.testing.assert_allclose(row.cov, [[5., 0.], [0., 2.]])
    cov = np.eye(3)+np.outer([2, 3, 1], [2, 3, 1])
    row = action_reaction([5], [4], [-1], cov)
    np.testing.assert_allclose(row.cov, [[5., 4.], [4., 6.]])


def test_collision_reverses_covariance_sign_and_inverts_ratio():
    cov = np.array([[2., .6], [.6, 1.]])
    first = collision_ratio([2.4], [-2.1], cov)
    second = collision_ratio([-2.1], [2.4], cov[::-1, ::-1])
    np.testing.assert_allclose(first.cov, [[1., -.6], [-.6, 2.]])
    for r in (.2, .5, 1., 4., 30.):
        assert p_value([first], r) == pytest.approx(p_value([second], 1/r), abs=1e-9)


def test_zero_common_push_erases_the_parameter_from_the_projected_mean():
    for m1, m2 in [(1., 1.), (7., 21.)]:
        row = common_acceleration([m1*0.], [0.], [m2*0.], [0.], np.eye(4))
        assert (row.force, row.acceleration) == ((0.,), (0.,))
    # Same noise law at either total. A particular noisy draw need not be zero.
    noisy = common_acceleration([1.], [-1.], [.1], [.3], np.eye(4))
    assert 0. < p_value([noisy], 2.) < 1.


def test_bad_design_rejected_even_if_projection_would_hide_it():
    with pytest.raises(ValueError, match="positive definite"):
        action_reaction([1], [1], [1], np.diag([1., 1., 0.]))
    with pytest.raises(ValueError, match="joint covariance"):
        collision_ratio([1], [1], [[1, .9], [0, 1]])
    with pytest.raises(ValueError, match="joint covariance"):
        collision_ratio([1], [1], np.eye(4))
    with pytest.raises(ValueError, match="weight"):
        common_acceleration([1], [1], [1], [1], np.eye(4), weight=1.2)
