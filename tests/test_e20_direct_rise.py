"""Independent integration and inversion checks for the direct-location case."""
import math

import numpy as np
import pytest
from scipy.stats import norm, t

from explore.e20_direct_rise import DirectLocation


def reading_at_candidate(n, boundary, coordinate, radius=2.0):
    along = np.ones(n) / np.sqrt(n)
    transverse = np.array([1, -1] + [0] * (n - 2)) / np.sqrt(2)
    mass = boundary / np.sqrt(n)
    values = mass + coordinate * along + np.sqrt(radius**2 - coordinate**2) * transverse
    return DirectLocation.from_readings(values, [1] * n), mass


@pytest.mark.parametrize("n", [2, 3, 7])
@pytest.mark.parametrize("boundary, coordinate", [
    (0.0, -1.3), (0.0, 1.3), (0.4, -1.1), (0.4, 1.1),
    (0.4, -0.3), (1.10, 1.10), (4.0, -1.9),
])
def test_rank_matches_integration_over_directions_and_standard_normal(n, boundary, coordinate):
    sample, m = reading_at_candidate(n, boundary, coordinate)
    p_shell, p_gauss = sample.pvalues(m)
    # Optimize the quadratic for each simulated coordinate on the positive ray.
    # Evaluate inclusive tails by weighted midpoint integration, with no tail
    # formula, branch thresholds or random generator shared with the reference.
    def drop(z):
        shift = np.maximum(z, -boundary)
        return z**2 - (z - shift)**2

    observed = drop(coordinate)
    theta = (np.arange(50_000) + 0.5) * math.pi / 50_000
    weights = np.sin(theta)**(n - 2)
    reference_shell = np.average(drop(2 * np.cos(theta)) >= observed, weights=weights)
    z = np.linspace(-10.0, 10.0, 100_001)
    ref_gauss = np.average(drop(z) >= observed, weights=np.exp(-0.5 * z*z))
    assert p_shell == pytest.approx(reference_shell, abs=7e-5)
    assert p_gauss == pytest.approx(ref_gauss, abs=1e-4)


def test_near_and_far_whole_intervals_and_one_sided_cutoff():
    near = DirectLocation.from_readings([5.5, 5.6], [.1, .1])
    far = DirectLocation.from_readings([5, 6], [.1, .1])
    two_sided = t.ppf(.975, 1)
    one_sided = t.ppf(.95, 1)
    near_ref = (5.55 - .05 * two_sided, 5.55 + .05 * two_sided)
    far_ref = (5.5 - .5 * one_sided, 5.5 + .5 * two_sided)
    for interpretation in ("spherical", "joined"):
        assert near.interval(calibration=interpretation) == pytest.approx(near_ref)
        assert far.interval(calibration=interpretation) == pytest.approx(far_ref)
    assert far.pvalues(0)[0] == pytest.approx(math.atan(1 / 11) / math.pi)
    assert far.interval(calibration="gaussian") == pytest.approx(
        (5.5 - .1 * norm.ppf(.975) / math.sqrt(2), 5.5 + .1 * norm.ppf(.975) / math.sqrt(2)))


@pytest.mark.parametrize("values", [[-3, -2.7, -2], [-1, 0, 1], [0.3, 1.2, 3]])
def test_every_returned_mass_in_one_interval(values):
    sample = DirectLocation.from_readings(values, [1, 1, 1])
    best = max(0, sample.mean)
    for choice, component in [("spherical", 0), ("gaussian", 1), ("joined", None)]:
        lo, hi = sample.interval(calibration=choice)
        axis = np.unique(np.r_[np.linspace(0, max(4, hi * 1.1), 301), best])
        p = np.array([sample.pvalues(m) for m in axis])
        p = p.max(axis=1) if component is None else p[:, component]
        assert np.all(np.diff(p[axis <= best]) >= -1e-12)
        assert np.all(np.diff(p[axis >= best]) <= 1e-12)
        assert np.array_equal(p > .05, (axis >= lo) & (axis <= hi))


def test_declared_gaussian_floor_restores_neighborhood_on_exact_agreement():
    sample = DirectLocation.from_readings([2.3] * 3, [.2, .4, .1])
    assert sample.scatter == 0
    assert sample.interval(calibration="spherical") == (2.3, 2.3)
    assert sample.pvalues(2.3) == (1, 1)
    assert sample.pvalues(2.301)[0] == 0
    assert sample.interval() == pytest.approx(sample.interval(calibration="gaussian"))
    lo, hi = sample.interval()
    assert lo < 2.3 < hi


def test_negative_center_and_boundary_jump_keep_a_finite_neighborhood():
    sample = DirectLocation.from_readings([-3, -3.1], [1, 1])
    shell, gaussian = sample.pvalues(0)
    assert (shell, gaussian) == (1, 1)
    z0 = abs(sample.precision * sample.mean)
    right_limit = .5 + math.atan(sample.scatter / z0) / math.pi
    assert sample.pvalues(1e-13)[0] == pytest.approx(right_limit, abs=2e-7)
    for calibration in ("spherical", "gaussian", "joined"):
        lo, hi = sample.interval(calibration=calibration)
        assert lo == 0 and hi > 1e-4


def test_unequal_sds_change_the_best_and_preserve_units():
    sample = DirectLocation.from_readings([2, 6, 4], [1, 2, 2])
    assert sample.mean == pytest.approx(3.)
    assert sample.precision == pytest.approx(math.sqrt(1.5))
    assert sample.scatter**2 == pytest.approx(3.5)
    rescaled = DirectLocation.from_readings([14, 42, 28], [7, 14, 14])
    assert rescaled.pvalues(3.5) == pytest.approx(sample.pvalues(.5))
    assert rescaled.interval() == pytest.approx([7 * end for end in sample.interval()])
