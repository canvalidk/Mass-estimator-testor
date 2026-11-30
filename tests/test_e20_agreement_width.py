"""Direct angular checks for the agreement-width bounds and precision controls."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import f, norm

from explore.e20_direct_rise import DirectLocation
from explore.e20_transverse_rise import transverse_rise_set


def rectangle_probability(radius, w, b, disk):
    """Integrate |W|<=w, |Z|>b by rays in a single quadrant.

    The disk radial CDF at x is (x/R)^2; the circle puts all weight at R.
    This implementation does not use the analytic maximum or maximizing radius.
    """
    if radius <= b:
        return 0.0

    def radial_probability(theta):
        low = b / math.cos(theta)
        high = min(radius, w / math.sin(theta))
        if disk:
            return max(0.0, (high/radius)**2 - (low/radius)**2)
        return float(low < radius <= high)

    cuts = sorted({math.asin(min(1.0, w/radius)), math.acos(b/radius), math.atan(w/b)})
    return 2/math.pi * quad(radial_probability, 0, math.pi/2, points=cuts)[0]


@pytest.mark.parametrize("w,b", [(.3, 2.4), (1, 1), (3.1, .7)])
@pytest.mark.parametrize("disk,factor", [(False, 1), (True, 2)])
def test_maximized_rectangle_at_its_predicted_radius(w, b, disk, factor):
    result = minimize_scalar(lambda r: -rectangle_probability(r, w, b, disk),
                             bounds=(b, 5*(w+b)), method="bounded",
                             options={"xatol": 1e-10})
    assert result.success
    assert result.x == pytest.approx(math.hypot(w, factor*b), rel=2e-7)
    assert -result.fun == pytest.approx(2/math.pi * math.atan(w/(factor*b)), abs=2e-8)


@pytest.mark.parametrize("alpha", [.01, .05, .2])
def test_floor_is_sharp_at_each_disagreement_but_half_slope_loses_coverage(alpha):
    w = 1.0
    cot = 1 / math.tan(math.pi * alpha / 2)
    floor = .5 * cot * w
    best_radius = math.hypot(w, 2*floor)
    # B(t)=floor up to w and infinity above w has this rejection rectangle.
    assert rectangle_probability(best_radius, w, floor, True) == pytest.approx(alpha)
    assert rectangle_probability(best_radius, w, .999*floor, True) > alpha
    # Taking every pointwise infimum at once instead makes an angular wedge.
    angles = (np.arange(200_000) + .5) * (math.pi / 2 / 200_000)
    rejected = np.mean(np.cos(angles) > .5 * cot * np.sin(angles))
    assert rejected == pytest.approx(2/math.pi * math.atan(2/cot), abs=4e-6)
    assert rejected > alpha


def test_gaussian_exact_agreement_and_shell_precision_floor_for_direct_pair():
    x, sd = 5.5, 0.1
    direct = DirectLocation.from_readings([x, x], [sd, sd])
    half = norm.isf(.025) * sd / math.sqrt(2)
    assert direct.interval(calibration="spherical") == (x, x)
    assert direct.interval(calibration="gaussian") == pytest.approx((x-half, x+half))
    assert direct.interval() == pytest.approx((x-half, x+half))


def fieller_score_squared(mass, forces, accelerations, cov):
    residual_sum = sum(fi - mass*ai for fi, ai in zip(forces, accelerations))
    residual_variance = cov[0, 0] - 2*mass*cov[0, 1] + mass**2 * cov[1, 1]
    return residual_sum**2 / (len(forces) * residual_variance)


@pytest.mark.parametrize("sigma_a,correlation", [(1e-6, 0.), (.04, .35)])
def test_fieller_endpoints_on_agreeing_gaussian_measurements(sigma_a, correlation):
    forces = [5.5, 5.5]
    accelerations = [1., 1.]
    sigma_f = .1
    cov = np.array([[sigma_f**2, sigma_f*sigma_a*correlation],
                    [sigma_f*sigma_a*correlation, sigma_a**2]])
    z = norm.isf(.025)
    mean_f, mean_a, n = np.mean(forces), np.mean(accelerations), len(forces)
    # Ratio-of-means confidence set from its quadratic form, independent of
    # the residual-sum implementation above. This control has a strong denominator.
    coeffs = [mean_a**2 - z**2*cov[1, 1]/n,
              -2*mean_a*mean_f + 2*z**2*cov[0, 1]/n,
              mean_f**2 - z**2*cov[0, 0]/n]
    lo, hi = sorted(np.roots(coeffs))
    assert 0 < lo < mean_f/mean_a < hi
    for bound in (lo, hi):
        assert fieller_score_squared(bound, forces, accelerations, cov) == pytest.approx(z**2)
    if sigma_a == 1e-6:
        direct_half = z*sigma_f/math.sqrt(n)
        assert (lo, hi) == pytest.approx((5.5-direct_half, 5.5+direct_half), abs=3e-10)


@pytest.mark.parametrize("sigma_a,gaussian,df_one,df_two", [
    (1e-6, (5.361410, 5.638590), (4.601536, 6.398464), (5.1957565, 5.8042435)),
    (.1, (4.81804, 6.39738), (2.81553, 54.24972), (4.18955, 7.93252)),
])
def test_exactly_agreeing_eiv_pair_exposes_the_student_df_choice(sigma_a, gaussian, df_one, df_two):
    forces, accelerations = [5.5, 5.5], [1., 1.]
    cov = np.diag([.1**2, sigma_a**2])
    counted = transverse_rise_set(forces, accelerations, cov, reading_dimensions=(1, 1))
    assert counted.effective_count == pytest.approx(2)
    assert counted.transverse_scatter < 1e-20

    def bounds(cutoff):
        # For identical aligned readings K_+=0 and the summed squared
        # corrections coincide with the ratio-of-means residual statistic.
        def margin(mass):
            return fieller_score_squared(mass, forces, accelerations, cov) - cutoff
        return brentq(margin, 0, 5.5), brentq(margin, 5.5, 100)

    counted_bounds = bounds(f.isf(.05, 1, counted.effective_count-1))
    assert counted.intervals[0] == pytest.approx(counted_bounds, abs=1e-7)
    assert bounds(norm.isf(.025)**2) == pytest.approx(gaussian, abs=5e-6)
    assert counted_bounds == pytest.approx(df_one, abs=5e-6)
    assert bounds(f.isf(.05, 1, 2*(counted.effective_count-1))) == pytest.approx(df_two, abs=5e-6)


def test_equal_ratios_at_vanishing_push_do_not_behave_like_identical_rows():
    covariance = np.eye(2)
    for epsilon in (1., .01, 1e-6, 1e-12):
        readings = [10., 10. * epsilon]
        score = fieller_score_squared(.1, readings, readings, covariance)
        assert score > 40 > norm.isf(.025)**2
    single = transverse_rise_set([10.], [10.], covariance, reading_dimensions=[1])
    padded = transverse_rise_set([10., 0.], [10., 0.], covariance, reading_dimensions=[1, 1])
    assert single.intervals == padded.intervals == ((0., math.inf),)


def test_gaussian_average_and_raw_difference_are_uncorrelated_with_correlated_channels():
    covariance = np.array([[4., -.7], [-.7, .25]])
    # Gaussian independence of the average from the entire raw difference
    # lets us select on any band of differences in the measured two channels.
    average = np.hstack((np.eye(2), np.eye(2))) / 2
    difference = np.hstack((np.eye(2), -np.eye(2)))
    experiment = np.kron(np.eye(2), covariance)
    assert np.allclose(average @ experiment @ difference.T, 0.)
    assert np.allclose(average @ experiment @ average.T, covariance / 2)
