"""Independent quantile and selected-band checks on the equal-push protocol."""

import math

import pytest
from scipy.integrate import quad

from explore.e20_repeat_radial import conditional_mean_cutoffs, shell_repeat_band


@pytest.mark.parametrize("contrast", [0., .04, 3.])
@pytest.mark.parametrize("alpha", [.05, .2])
def test_conditional_quantiles_recover_their_levels_from_residual_laws(contrast, alpha):
    n, nu, radius = 3, 5, 4.
    cut = conditional_mean_cutoffs(n, contrast, radius=radius, student_df=nu, alpha=alpha)
    assert math.erf(cut.gaussian/math.sqrt(2)) == pytest.approx(1-alpha)

    # Uniform disk probability from its Cartesian slice lengths.
    disk_radius = math.sqrt(2*n+2-contrast)
    disk_area = 4*quad(lambda x: math.sqrt(disk_radius**2-x*x), 0., cut.uniform_ball)[0]
    assert disk_area/(math.pi*disk_radius**2) == pytest.approx(1-alpha)

    # Integrate out the other mean coordinate from the original spherical t
    # density. The remaining signed marginal has the indicated exponent.
    exponent = -(nu+2*n-1)/2
    def marginal(x):
        return (1+x*x/(nu-2+contrast))**exponent
    central = quad(marginal, 0., cut.student)[0] / quad(marginal, 0., math.inf)[0]
    assert central == pytest.approx(1-alpha)

    circle_radius = math.sqrt(radius**2-contrast)
    assert 2/math.pi*math.asin(cut.shell/circle_radius) == pytest.approx(1-alpha)


def test_three_rows_with_same_declared_covariance_admit_all_three_width_directions():
    # With equal true pushes, c=0 is the exact-repeat limit. For c=2 the
    # rows may be (9,10), (10,10), (11,10), so the tolerance is in noise units.
    near = conditional_mean_cutoffs(3, 0., radius=math.sqrt(6))
    spread = conditional_mean_cutoffs(3, 2., radius=math.sqrt(6))
    assert near.gaussian == spread.gaussian
    assert near.uniform_ball > spread.uniform_ball
    assert near.student < spread.student
    assert near.shell > spread.shell


def test_compact_support_and_selection_boundary():
    edge = conditional_mean_cutoffs(3, 4., radius=2.)
    assert edge.shell == 0 < edge.uniform_ball
    outside = conditional_mean_cutoffs(3, 8.1, radius=2.)
    assert outside.shell is None and outside.uniform_ball is None
    assert outside.gaussian > 0 and outside.student > 0
    assert conditional_mean_cutoffs(3, 8., radius=4.).uniform_ball == 0
    assert conditional_mean_cutoffs(2, 0., radius=0.).shell == 0


@pytest.mark.parametrize("rows", [2, 3, 6])
def test_positive_band_coverage_bounds_against_quadrature(rows):
    radius, tolerance, mean_cut = 10., 1., 1.96
    band = shell_repeat_band(rows, radius=radius, tolerance=tolerance, mean_cut=mean_cut)
    dim = 2*(rows-1)
    expected_probability = quad(lambda s: dim*s**(dim-1)/radius**dim, 0., tolerance)[0]
    assert band.probability == pytest.approx(expected_probability, rel=2e-13, abs=0.)
    conditional = quad(lambda s: dim*s**(dim-1)/tolerance**dim *
                       (2/math.pi)*math.asin(mean_cut/math.sqrt(radius**2-s**2)),
                       0., tolerance)[0]
    lo, hi = band.mean_coverage_bounds
    assert lo < conditional < hi < .13
    stronger = shell_repeat_band(rows, radius=100., tolerance=tolerance, mean_cut=mean_cut)
    assert stronger.mean_coverage_bounds[1] < .013


def test_shell_band_degenerate_and_full_support():
    assert shell_repeat_band(2, radius=0., tolerance=1., mean_cut=0.).mean_coverage_bounds == (1., 1.)
    whole = shell_repeat_band(2, radius=3., tolerance=5., mean_cut=4.)
    assert whole.probability == 1. and whole.mean_coverage_bounds == (1., 1.)
    with pytest.raises(ValueError):
        shell_repeat_band(2, radius=10., tolerance=0., mean_cut=1.)
    with pytest.raises(ValueError):
        conditional_mean_cutoffs(1, 0., radius=1.)
    with pytest.raises(ValueError):
        conditional_mean_cutoffs(2, 0., radius=1., student_df=2.)
