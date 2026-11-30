"""Signed GLS geometry, mass decisions, and face recovery of the repeat comparison."""

from fractions import Fraction
from itertools import product
import math

import numpy as np
import pytest

from explore.e20_repeat_contrast import repeat_contrast_set, signed_repeat_tube
from explore.e20_repeat_tail import matched_repeat_fraction, matched_repeat_probability

I = ((1, 0), (0, 1))
H = ((2, 1), (1, 3))


def _tube(rows, covs, **kwargs):
    return signed_repeat_tube(*zip(*rows), covs, **kwargs)


def _set(rows, covs, **kwargs):
    return repeat_contrast_set(*zip(*rows), covs, **kwargs)


def _brute_signed_gls(rows, covs):
    precisions = np.linalg.inv(np.asarray(covs, dtype=float))
    pooled = precisions.sum(axis=0)
    candidates = []
    for signs in product((1, -1), repeat=len(rows)-1):
        sample = np.asarray(rows) * np.array([1, *signs])[:, None]
        rhs = np.einsum("nij,nj->i", precisions, sample)
        center = np.linalg.solve(pooled, rhs)
        residuals = sample-center
        candidates.append(np.einsum("ni,nij,nj->", residuals, precisions, residuals))
    return min(candidates)


@pytest.mark.parametrize("rows,covs", [
    ([(1, 2), (3, -3), (0, 0), (9, 2), (0, -1)], [I, H, I, H, ((3, -1), (-1, 1))]),
    ([(0, 0), (0, 0)], [H, I]),
    ([(10, 10), (-10, -10), (10, 10)], [H, I, H]),
    ([(10, 10), (-20, -20), (30, 30)], [I, I, I]),
    ([(4, -2), (3, 1), (5, 3), (-1, 1)], [I, H, ((7, 3), (3, 5)), I]),
])
def test_signed_dispersion_recovers_brute_gls_and_is_frame_invariant(rows, covs):
    tube = _tube(rows, covs)
    assert float(tube.dispersion) == pytest.approx(_brute_signed_gls(rows, covs), abs=1e-11)
    transform = np.array([[2, -1], [1, 3]], dtype=int)
    altered = [(-1)**i * (transform @ row) for i, row in enumerate(rows)]
    covariances = [transform @ cov @ transform.T for cov in covs]
    assert _tube(altered[::-1], covariances[::-1]) == tube


def test_fraction_distinguishes_proportional_shapes_and_sign_search():
    data = [(8, 10), (10, 10), (11, 9)]
    matched = _tube(data, [H, [[6, 3], [3, 9]], H])
    assert matched.calibration == "matched"
    assert matched.fraction == matched_repeat_fraction(3, .05/4)
    arbitrary = _tube(data, [I, H, I])
    assert arbitrary.calibration == "universal"
    assert arbitrary.fraction == pytest.approx(.5*math.sqrt(.05))
    universal = _tube(data, [H]*3, calibration="universal")
    assert universal.fraction == arbitrary.fraction < matched.fraction


@pytest.mark.parametrize("variances", [[1, 1], [1, 1, 1], [2, 3, 3]])
def test_sign_search_reaches_its_union_upper_bound_at_zero_signal_when_tubes_are_disjoint(variances):
    weights = 1/np.asarray(variances, dtype=float)
    weights /= weights.sum()
    dim = len(weights)
    signs = np.array([[1, *s] for s in product((1, -1), repeat=dim-1)])
    unit_axes = signs*np.sqrt(weights)
    # Two projection costs sum to at least the least eigenvalue of the sum
    # of complements, times R². This gives an independent matrix check of
    # the angular separation used by the analytic disjoint-events proof.
    projectors = [np.eye(dim)-np.outer(v, v) for v in unit_axes]
    separation = min(np.linalg.eigvalsh(x+y)[0]
                     for i, x in enumerate(projectors) for y in projectors[:i])
    assert separation == pytest.approx(2*min(weights))
    u = matched_repeat_fraction(dim, .05/len(signs))
    assert 2*u < separation
    # At zero pushes every one of these disjoint events has the central law.
    assert .0499 < len(signs)*matched_repeat_probability(dim, u) <= .05


def test_standalone_bound_overlooks_distinct_coherent_pushes_then_scatter_restores_precision():
    repeated = [(10, 10)]*3
    ratio = [(10, 10), (20, 20), (30, 30)]
    near_ratio = [(10.1, 10), (19.8, 20), (30.2, 30)]
    assert _tube(repeated, [I]*3).dispersion == 0
    assert _tube(ratio, [I]*3).dispersion == 400
    assert _set(ratio, [I]*3, scatter_share=0).intervals == ((0., math.inf),)
    assert _set(near_ratio, [I]*3, scatter_share=0).intervals == ((0., math.inf),)
    np.testing.assert_allclose(_set(repeated, [I]*3).intervals, [[.85138459, 1.17455732]])
    np.testing.assert_allclose(_set(ratio, [I]*3).intervals, [[.92851892, 1.07698398]])
    np.testing.assert_allclose(_set(near_ratio, [I]*3).intervals, [[.90951795, 1.104289]])


@pytest.mark.parametrize("scatter_share", [0, .5])
@pytest.mark.parametrize("insert_at", [0, 1, 2])
def test_exact_zero_and_continuous_face_recover_this_familys_entire_pair(scatter_share, insert_at):
    first = [(9, 10), (10, 10)]
    pair = _set(first, [I, I], scatter_share=scatter_share)
    rows, covs = first.copy(), [I, I]
    # Mismatch in the zero slot switches the triple's raw reference, so its
    # own tube fraction differs at padding. The reported whole pair must agree.
    rows.insert(insert_at, (0, 0))
    covs.insert(insert_at, H)
    padded = _set(rows, covs, scatter_share=scatter_share)
    assert padded.absolute_cutoff == pair.absolute_cutoff and padded.intervals == pair.intervals
    assert padded.tube.calibration != pair.tube.calibration
    rows[insert_at] = (Fraction(1, 100_000), Fraction(-1, 100_000))
    near = _set(rows, covs, scatter_share=scatter_share)
    np.testing.assert_allclose(near.intervals, pair.intervals, rtol=0., atol=1e-8)


def test_readout_can_distinguish_declarations_with_identical_old_row_cost_curves():
    from explore.e20_grouping_moments import ScalarMomentState

    wide = ((4, 0), (0, 4))
    assert ScalarMomentState.reading(10, 10, I) == ScalarMomentState.reading(20, 20, wide)
    repeated = [(10, 10), (10, 10)]
    scaled = [(10, 10), (20, 20)]
    assert _tube(repeated, [I, I]).dispersion == 0
    assert _tube(scaled, [I, wide]).dispersion == 40
    np.testing.assert_allclose(_set(repeated, [I, I], scatter_share=0).intervals,
                               [[.82071064, 1.21845624]])
    assert _set(scaled, [I, wide], scatter_share=0).intervals == ((0., math.inf),)


@pytest.mark.parametrize("u", [(Fraction(3, 5), Fraction(4, 5)),
                               (Fraction(-3, 5), Fraction(4, 5))])
def test_appended_strong_probe_recovers_the_previous_support_function(u):
    rows = [(1, 0), (0, 2), (1, 1)]
    n = len(rows)
    strength = 100
    def updated(level):
        probe = (level*u[0], level*u[1])
        return _tube([*rows, probe], [I]*(n+1), calibration="universal").dispersion

    # Away from a cusp the finite collection of signed sums has one
    # extremizer for all sufficiently large strengths. Differencing at L
    # and 2L cancels its constant term, so on this control recovery is exact.
    increase = updated(2*strength)-updated(strength)
    h = (n*3*strength**2-(n+1)*increase)/(2*strength)
    assert h == sum(abs(u[0]*f+u[1]*a) for f, a in rows)


def test_zero_faces_keep_whole_ray_and_physical_best_survives_anti_alignment():
    assert _set([(0, 0), (0, 0)], [I, H]).intervals == ((0., math.inf),)
    assert _set([(0, 0), (10, 10), (0, 0)], [I, H, I]).intervals == ((0., math.inf),)
    opposed = _set([(10, -10), (-10, 10)], [I, I])
    assert opposed.tube.dispersion == 0
    assert opposed.intervals[0][0] == 0. and opposed.intervals[-1][-1] == math.inf
    assert len(opposed.intervals) == 2
    with pytest.raises(ValueError, match="two or three"):
        _set([(2, 2)]*4, [H]*4)
