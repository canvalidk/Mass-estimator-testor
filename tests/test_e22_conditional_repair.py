import math

import numpy as np
import pytest

from explore.e22_conditional_repair import check_candidate, outer_mass_set


UNIT = np.stack([np.eye(2), np.eye(2)])


def test_angular_enclosure_contains_analytic_one_third_probability():
    # At m=0, H=K=1. At an alternative angle t the cost is 1-cos(theta)sin(2t).
    # Observed cos(theta)=1/2, so exactly one third of residual directions qualify.
    check = check_candidate([[.5, 1.], [math.sqrt(.75), 0.]], UNIT, 0.,
                            mass_cells=512, circle_cells=512)
    assert check.cost == pytest.approx(1.)
    assert check.fitted_energy == pytest.approx(1.)
    assert check.lower_rank <= 1 / 3 <= check.upper_rank
    assert check.upper_rank - check.lower_rank < .025
    assert check.reference_keeps


def test_heterogeneous_correlated_shapes_and_an_exact_fit():
    covariance = np.array([[[2., .3], [.3, 1.]], [[.7, -.2], [-.2, 1.5]]])
    rows = [[8., 8.], [4., 4.]]
    bad = check_candidate(rows, covariance, 0., mass_cells=512, circle_cells=512)
    assert bad.cost == pytest.approx(64 / 2 + 16 / .7)
    assert bad.upper_rank < .025
    assert not bad.reference_keeps
    best = check_candidate(rows, covariance, 1.)
    assert best.cost == pytest.approx(0., abs=1e-25)
    assert best.reference_keeps


@pytest.mark.parametrize('mass', [0., 1., math.inf])
def test_zero_row_reduces_to_one_scalar(mass):
    check = check_candidate([[9., 4.], [0., 0.]], UNIT, mass)
    assert check.reference_keeps and check.upper_rank == 1.


def test_radial_check_excludes_mass_orthogonal_to_strong_fit():
    # At m=0 both measured forces lie entirely in the residual space. Every
    # randomized direction fits m=infinity algebraically, so angular evidence
    # alone cannot exclude m=0. The radial gate does exclude it.
    result = check_candidate([[10., 0.], [3., 0.]], UNIT, 0.)
    assert result.fitted_energy == 0.
    assert result.upper_rank == 1.
    assert not result.reference_keeps


def test_full_outer_interval_with_two_different_correlated_instruments():
    covariance = np.array([[[2., .3], [.3, 1.]], [[.7, -.2], [-.2, 1.5]]])
    observed = [[24., 24.], [12., 12.]]
    result = outer_mass_set(observed, covariance, candidate_cells=256, mass_cells=256, circle_cells=256)
    assert result.cutoff_upper >= 3.84145  # A neighborhood of the exact fit is mandatory.
    (lo, hi), = result.mass_intervals
    assert 0 < lo < 1. < hi < math.inf
    for mass in np.linspace(.1, 4., 91):
        residual_covector = np.array([1., -mass])
        variance = covariance @ residual_covector @ residual_covector
        cost = np.sum((np.asarray(observed) @ residual_covector)**2 / variance)
        if cost <= result.cutoff_upper:
            assert lo <= mass <= hi


def test_whole_ray_for_full_inversion_after_zero_deletion():
    assert outer_mass_set([[1., 3.], [0., 0.]], UNIT).mass_intervals == ((0., math.inf),)


@pytest.mark.parametrize("value", [1e-6, 1e-3, .1])
def test_strengthened_floor_recovers_one_row_continuously(value):
    rows = [[3., 3.], [value, value]]
    result = outer_mass_set(rows, UNIT)
    assert result.mass_intervals == ((0., math.inf),)
    # The bare conditional rank is zero at mass zero on aligned nonzero
    # rows: only two residual directions give an exactly collinear draw.
    # Its fixed floor alone would exclude that mass for every value > 0.
    assert 9 + value**2 > 3.842
