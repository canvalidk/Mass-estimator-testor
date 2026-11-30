"""Matched-unit scalar coverage, sharpness and boundary controls for projected padding."""
from fractions import Fraction
import math

import numpy as np
import pytest
from scipy.stats import beta

from explore.e20_conditional_rise import strong_signal_half_width
from explore.e20_heterogeneous_cost import _multiply, _value
from explore.e20_ordered_angle import OrderedAngularComparison
from explore.e20_projected_padding import (
    _angular_branches, _coordinate_band_bound, _extrema, _raw_selection_fraction,
    projected_padding_set, raw_energy_padding_set,
)


VARIED = [(11, 10), (10, 9), (12, 8)]


def test_fading_fourth_row_recovers_the_actual_three_row_rule():
    base = projected_padding_set(VARIED)
    np.testing.assert_allclose(base.intervals, [(.7825401131000078, 1.9981860002871505)])
    assert projected_padding_set([*VARIED[:1], (0, 0), *VARIED[1:]]) == base
    for eps in (Fraction(1, 10), Fraction(1, 1000), Fraction(1, 10**12)):
        result = projected_padding_set([*VARIED, (eps, eps)])
        # Accepted seed masses are identical. Every cost changes by [0,2 eps²].
        assert -Fraction(1, 2**59) <= result.cutoff-base.cutoff <= 2*eps**2+Fraction(1, 2**59)
        lo, hi = result.intervals[0]
        assert lo < 1.75 < hi
    assert not OrderedAngularComparison.from_rows([*VARIED, (.001, .001)]).accepts(1.75)


def test_padding_many_directions_and_swapping_channels():
    base = projected_padding_set(VARIED)
    extra = [(Fraction(1, 32), Fraction(-1, 16)), (Fraction(-1, 8), 0), (0, Fraction(1, 64))]
    changed = projected_padding_set([*extra, *VARIED])
    energy = sum(f*f+a*a for f, a in extra)
    assert 0 <= changed.cutoff-base.cutoff <= energy+Fraction(1, 2**59)
    swapped = projected_padding_set([(a, f) for f, a in [*extra, *VARIED]])
    lo, hi = changed.intervals[0]
    np.testing.assert_allclose(swapped.intervals, [(1/hi, 1/lo)], rtol=1e-14)


def test_all_strong_interior_pushes_reach_the_sharp_coefficient():
    phi = .41
    v = np.array([math.sin(phi), math.cos(phi)])
    normal = np.array([v[1], -v[0]])
    strengths, perturbations = np.array([1., -1., 2.]), np.array([1., 1., 0.])
    scale = 20000.
    rows = scale*strengths[:, None]*v + perturbations[:, None]*normal
    result = projected_padding_set(rows)
    half_width = strong_signal_half_width(3, 2.)
    (lo, hi), = result.intervals
    np.testing.assert_allclose((np.arctan([lo, hi])-phi)*scale*np.linalg.norm(strengths),
                               [-half_width, half_width], rtol=1e-7)


@pytest.mark.parametrize("length", [.5, 10.])
def test_active_subset_angular_branch_has_its_declared_rejection_length(length):
    # Fitted coordinates are held at (2,1.5,.1); only the first two are
    # active. On their conditional residual circle the angle is uniform.
    # The last coordinate can have any residual without influencing their test.
    size = 1600
    rejected = 0
    for theta in 2*np.pi*(np.arange(size)+.5)/size:
        # At mass 0 the fitted channel is acceleration and the residual is force.
        rows = [(length*math.cos(theta), 2.), (length*math.sin(theta), 1.5)]
        subset = OrderedAngularComparison.from_rows(rows)
        keep = any(all(_value(p, 0) <= 0 for p in branch)
                   for branch in _angular_branches(subset, False))
        rejected += not keep
    assert abs(rejected/size-.05) <= 4/size


def test_isolated_irrational_contact_and_distinct_nearby_tangencies():
    # Allowed mass chart is the single point x=1/sqrt(2), which has K=2/3.
    # The endpoints and every rational between them fail both squared tests.
    f = [-1, 0, 2]
    contact = _multiply(f, f)
    tol = Fraction(1, 2**64)
    values = _extrema([1, 0, 0], [0, -1], [contact], tol, 1)
    assert len(values) == 1
    assert Fraction(2, 3) <= values[0] <= Fraction(2, 3)+tol
    near = [Fraction(-1)-Fraction(1, 10**26), 0, 2]
    assert _extrema([1, 0, 0], [0, -1], [contact, _multiply(near, near)], tol, 1) == []


def test_candidate_projection_can_hide_a_strong_badly_fitting_push():
    # At m=.305 both large readings have projection below one. A true candidate
    # receives the vacuous one-coordinate reference there. Ordering then fills
    # through the stationary worst mass inside the projection gap.
    rows = [(10, -3), (10, -3.1)]
    assert projected_padding_set(rows).intervals == ((0., math.inf),)
    assert not OrderedAngularComparison.from_rows(rows).accepts(.305)


@pytest.mark.parametrize("rows", [[], [(0, 0)], [(8, 2)], [(2, 0), (0, 2)]])
def test_empty_singleton_or_flat_cost_gives_the_entire_ray(rows):
    assert projected_padding_set(rows).intervals == ((0., math.inf),)


def test_confidence_and_gate_must_be_declared_valid():
    for options in ({"threshold": 0}, {"threshold": math.nan}, {"alpha": 1}, {"lower_tail_share": 0}):
        with pytest.raises(ValueError):
            projected_padding_set(VARIED, **options)

def test_whole_row_gate_covers_fading_and_keeps_the_stationary_worst_out():
    base = raw_energy_padding_set(VARIED)
    assert base.retained_fraction == 1 and base.active_count == 3
    assert base.intervals == projected_padding_set(VARIED).intervals
    for eps in (Fraction(1, 10), Fraction(1, 10**12), Fraction(0)):
        added = raw_energy_padding_set([*VARIED, (eps, -eps)])
        assert added.retained_fraction == 1 and added.active_count == 3
        assert abs(added.cutoff-base.cutoff-2*eps**2) < Fraction(1, 2**59)
        assert added.intervals[0][0] < 1.75 < added.intervals[0][1]
    opposed = raw_energy_padding_set([(10, -3), (10, -3.1)])
    assert float(opposed.retained_fraction) == pytest.approx(.8718803407781)
    (zero, before), (after, infinity) = opposed.intervals
    assert zero == 0 and infinity == math.inf
    assert before == pytest.approx(.30483572023) and after == pytest.approx(.30517824854)
    assert before < .3050069762 < after


def test_raw_gate_crossing_at_positive_energy_is_an_actual_discontinuity():
    base = [(10, 10)]*3
    for eps in (Fraction(1, 100), Fraction(1, 10**14)):
        lower = raw_energy_padding_set([*base, (1-eps, 0)])
        upper = raw_energy_padding_set([*base, (1+eps, 0)])
        assert lower.active_count == 3 and lower.retained_fraction == 1
        assert .8 < lower.intervals[0][0] < 1 < lower.intervals[0][1] < 1.2
        assert upper.active_count == 4 and upper.retained_fraction == 0
        assert upper.intervals == ((0., math.inf),)


def test_leverage_correction_bounds_the_mask_probability_on_each_redraw():
    # At mass zero hold fitted coordinates and residual length fixed; select
    # observations with each whole squared row energy at least one. All
    # directions on the remaining arcs have their conditional frequency weight.
    from types import SimpleNamespace
    u = np.array([.25, -.13])
    radius = 5.
    grid = 4096
    angles = 2*np.pi*(np.arange(grid)+.5)/grid
    vs = radius*np.column_stack((np.cos(angles), np.sin(angles)))
    mask = np.all(vs*vs+u*u >= 1., axis=1)
    # The two forbidden pairs of small-coordinate arcs are disjoint here.
    exact_mask = 1-sum(2/math.pi*math.asin(math.sqrt(1-z*z)/radius) for z in u)
    assert mask.mean() == pytest.approx(exact_mask, abs=.001)
    for v in vs[mask][::9]:
        rows = tuple((Fraction(f), Fraction(a)) for f, a in zip(v, u))
        ff = sum(f*f for f, _ in rows)
        fa = sum(f*a for f, a in rows)
        aa = sum(a*a for _, a in rows)
        gram = SimpleNamespace(dimension=2, ff=ff, fa=fa, aa=aa)
        fraction = _raw_selection_fraction(rows, gram, 1)
        assert 0 <= fraction <= exact_mask
    # Test the larger oracle size alpha * P(mask) as a control. The actual
    # bound only reduces it. At H<K either extreme can reject.
    q = (vs@u)**2/(radius**2*(u@u))
    cdf = 2/np.pi*np.arcsin(np.sqrt(np.clip(q, 0., 1.)))
    reject = (cdf < .025*exact_mask) | (1-cdf < .025*exact_mask)
    assert (reject & mask).sum()/mask.sum() <= .05+.001


@pytest.mark.parametrize("dimension", [2, 3, 4, 11, 50])
def test_certified_discarded_band_bound_dominates_the_exact_beta_probability(dimension):
    for x in (Fraction(0), Fraction(1, 10**16), Fraction(1, 100), Fraction(1, 7),
              Fraction(1, 2), Fraction(3, 4), Fraction(1)):
        actual = beta.cdf(float(x), .5, (dimension-1)/2)
        assert actual <= float(_coordinate_band_bound(x, dimension))+1e-15


def test_raw_cut_null_and_collinear_cases():
    assert raw_energy_padding_set([]).intervals == ((0., math.inf),)
    assert raw_energy_padding_set([(.1, .3), (.4, -.2)]).intervals == ((0., math.inf),)
    # The selected rows have rank one, so the instrument floor covers the
    # common direction even when all rows are actually noiseless.
    result = raw_energy_padding_set([(6, 8), (6, 8), (Fraction(63, 100), Fraction(84, 100))])
    assert result.active_count == 3
    assert 0 < result.intervals[0][0] < .75 < result.intervals[0][1] < 2


def test_raw_mask_keeps_sharp_strong_local_width():
    angle = .41
    v = np.array([math.sin(angle), math.cos(angle)])
    n = np.array([v[1], -v[0]])
    q = np.array([1., -1., 2.])
    rows = 20000*q[:, None]*v + np.array([1., 1., 0.])[:, None]*n
    result = raw_energy_padding_set(rows)
    assert result.retained_fraction == 1
    lo, hi = result.intervals[0]
    half = strong_signal_half_width(3, 2.)
    np.testing.assert_allclose((np.arctan([lo, hi])-angle)*20000*np.linalg.norm(q),
                               [-half, half], rtol=1e-7)
