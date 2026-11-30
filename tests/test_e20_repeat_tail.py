"""Independent shell and public ours36 checks for the repeat-selection argument."""
import math

import numpy as np
import pytest
from scipy.special import betainc
from scipy.stats import norm

from explore.e20_repeat_tail import (
    matched_repeat_fraction, matched_repeat_probability, ours36_repeat_coverage,
    ours36_gaussian_repeat_bounds, strong_push_repeat_coverage,
)
from met.ours36 import State, scalar


@pytest.mark.parametrize("rows", [2, 3, 5])
def test_matched_tail_against_independent_raw_sphere_draws(rows):
    rng = np.random.default_rng(19117+rows)
    error = rng.standard_normal((140000, rows, 2))
    error /= np.sqrt(np.sum(error**2, axis=(1, 2)))[:, None, None]
    # Candidate axis is the second coordinate. Add fixed unequal pushes
    # in its direction, independently of the observations or their radii.
    delta = np.arange(rows, dtype=float) - (rows-1)/2
    delta /= np.linalg.norm(delta)
    k = np.sum(error[:, :, 0]**2, axis=1)
    for strength in (0., .55, 1.1):
        measured = error.copy()
        measured[:, :, 1] += strength*delta
        t = np.sum((measured-measured.mean(axis=1, keepdims=True))**2, axis=(1, 2))
        p = matched_repeat_probability(rows, .5, true_contrast_over_radius=strength)
        estimate = np.mean(t < .5*k)
        assert abs(estimate-p) <= 6*math.sqrt(p*(1-p)/len(t)) + 4/len(t)


def test_matched_calibration_and_translation_limits():
    assert matched_repeat_probability(2, 1.) == pytest.approx(.5)
    assert matched_repeat_probability(3, 1.) == pytest.approx(1-1/math.sqrt(2))
    assert matched_repeat_probability(3, .5, true_contrast_over_radius=2.) == 0.
    for n in (2, 3, 8, 20):
        u = matched_repeat_fraction(n, .05)
        p = matched_repeat_probability(n, u)
        assert p <= .05
        assert .05-p < 1/4096 or u == 1
        assert u >= .05**(1/(n-1)) - 1e-14
        assert matched_repeat_probability(n, u, true_contrast_over_radius=.25) < p
    with pytest.raises(ValueError):
        matched_repeat_fraction(1, .05)


@pytest.mark.parametrize("n,radius", [(2, 1.), (2, 10.), (3, 3.), (3, 10.)])
def test_ridge_formula_matches_actual_ours36_at_a_grid_mass(n, radius):
    # m=1 is an exact angular node, eliminating the grid-coverage issue.
    h = math.pi*ours36_repeat_coverage(n, radius)/2
    for angle in [0.02, .08, .5, 1.23, h-1e-6, h+1e-6]:
        if not 0 < angle < math.pi/2:
            continue
        phi = angle+math.pi/4
        f, a = np.cos(phi)*radius/math.sqrt(n), np.sin(phi)*radius/math.sqrt(n)
        state = State.from_readings([scalar(f, a, 1., 1.) for _ in range(n)], grid=3)
        assert (state.p_at_mass(1) > .05) == (angle < h)
    assert ours36_repeat_coverage(3, 10.) == pytest.approx(.12867805127000928)
    assert ours36_repeat_coverage(3, 100.) < .013


def test_large_genuine_equal_push_does_not_rescue_fixed_shell_selected_coverage():
    n, radius = 3, 10.
    h = math.pi*strong_push_repeat_coverage(n, radius)/2
    assert 0.12867 < 2*h/math.pi < 0.12869
    # The common true signal is (100,100) in every row, at true mass 1.
    for angle in [h-.0001, h+.0001, math.pi/4, math.pi-h+.0001]:
        phi = angle+math.pi/4
        row = 100 + radius*np.array([math.cos(phi), math.sin(phi)])/math.sqrt(n)
        st = State.from_readings([scalar(*row, 1., 1.)]*n, grid=3)
        assert (st.p_at_mass(1.) > .05) == (abs(math.sin(angle)) < math.sin(h))


def test_gaussian_selected_coverage_crosses_nominal_at_seven_repeats():
    # The Gaussian centroid is independent of all contrasts. A quantile bin
    # of its Rayleigh norm has mass 1/bins; monotonicity gives both endpoints.
    bins = 32768
    bounds = [ours36_gaussian_repeat_bounds(n, bins=bins) for n in range(2, 8)]
    assert all(hi-lo == pytest.approx(1/bins) for lo, hi in bounds)
    assert all(lo > .95 for lo, _ in bounds[:-1])
    assert .94967 < bounds[-1][0] < bounds[-1][1] < .94972
    assert bounds[1][0] < .95699 < bounds[1][1]
    with pytest.raises(ValueError):
        ours36_gaussian_repeat_bounds(3, alpha=.5)


def test_whole_ray_cost_bound_uses_the_two_physical_endpoints():
    # At zero true push reflecting all force coordinates preserves the shell
    # and repeat selection, and pairs the two signs of the Gram cross term.
    rows = np.array([[4.1, 3.], [4., 2.95], [3.9, 3.05]])
    reflected = rows*np.array([-1, 1])
    for sample in (rows, reflected):
        assert np.sum((sample-sample.mean(axis=0))**2) == pytest.approx(.025)
        assert np.sum(sample**2) == pytest.approx(np.sum(rows**2))
    ff, fa, aa = rows[:, 0]@rows[:, 0], rows[:, 0]@rows[:, 1], rows[:, 1]@rows[:, 1]
    assert fa > 0 and reflected[:, 0]@reflected[:, 1] == -fa
    for m in [0., .001, .25, 1., 3., 1e6]:
        assert (ff-2*m*fa+m*m*aa)/(1+m*m) <= max(ff, aa)


def test_positive_width_band_with_true_coverage_at_most_two_thirds():
    radius, delta, rows = 10., .1, 3
    eig_minor_maximum = delta**2
    gram_determinant_maximum = radius**2*eig_minor_maximum
    minimum_axis_energy = (radius**2-delta**2)/4
    gaussian_p = 2*norm.sf(math.sqrt(minimum_axis_energy -
                                     gram_determinant_maximum/minimum_axis_energy))
    student_p = betainc(.5, .5, gram_determinant_maximum/minimum_axis_energy**2)
    count_lower = rows*(1-math.exp(-.5*(math.sqrt(radius**2-delta**2)/math.sqrt(rows)-delta)**2))
    assert count_lower > 2 and max(gaussian_p, student_p) < .026 < .05-.05/4
    assert (delta/radius)**(2*(rows-1)) == pytest.approx(1e-8)
    # Verify the original scoring routine inside the rigorously rejected
    # angular sector, with actual, unequal two-channel readings.
    rng = np.random.default_rng(771)
    for _ in range(30):
        contrast = rng.normal(size=(rows, 2))
        contrast -= contrast.mean(axis=0)
        contrast *= delta*rng.uniform(.1, 1.)/np.linalg.norm(contrast)
        angle = rng.uniform(math.pi/6, math.pi/3) + math.pi/4
        center = np.array([math.cos(angle), math.sin(angle)])
        center *= math.sqrt((radius**2-np.sum(contrast**2))/rows)
        observed = center + contrast
        state = State.from_readings([scalar(f, a, 1., 1.) for f, a in observed], grid=3)
        assert state.p_at_mass(1.) < .05
