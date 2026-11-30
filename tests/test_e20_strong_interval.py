"""T82 (48): local interval in original score units, and its sharp scatter coefficient."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.stats import beta, norm, t

from explore.e20_conditional_rise import (
    conditional_rise_p, conditional_rise_with_floor, profile_rise, strong_signal_half_width,
)
from met.ours36 import Reading, State, _SpanPre, adapt_reading, scalar
from explore.e20_ordered_angle import OrderedAngularComparison
from met.ours36 import _hill_p, _t45_bsafe_p, _tjoint_bsafe_p


def gram(rows, angle):
    along = rows @ np.array([math.sin(angle), math.cos(angle)])
    across = rows @ np.array([math.cos(angle), -math.sin(angle)])
    return along @ along, across @ across, along @ across


def test_ordinary_scatter_can_change_original_decision_at_identical_relative_fit():
    repeated = np.tile([10., 10.], (3, 1))
    offsets = np.array([[2/math.sqrt(3), 0], [-1/math.sqrt(3), 1], [-1/math.sqrt(3), -1]])
    spread = repeated+offsets
    np.testing.assert_allclose(spread.T@spread-repeated.T@repeated, 2*np.eye(2), atol=2e-13)
    for angle in np.linspace(0., math.pi/2, 17):
        assert profile_rise(*gram(repeated, angle), angle) == pytest.approx(
            profile_rise(*gram(spread, angle), angle), abs=3e-13)
    results = [State.from_readings([scalar(f, a, 1, 1) for f, a in rows])
               for rows in (repeated, spread)]
    assert results[0].p_at_mass(1.3) < .05 < results[1].p_at_mass(1.3)


def test_given_three_readings_separate_the_two_finite_sample_calibrations():
    rows = np.array([(11., 10.), (10., 9.), (12., 8.)])
    state = State.from_readings([scalar(f, a, 1, 1) for f, a in rows])
    angle = math.atan(2.)
    h, k, cross = gram(rows, angle)
    score_size, hill_size = state._hill_split(.05, "asymptotic", .005)
    original_score = max(_t45_bsafe_p(cross, h, angle),
                         _tjoint_bsafe_p(k, cross, h, state.M_eff, angle))
    assert original_score > score_size and _hill_p(k, h+k, state.M_eff) > hill_size
    assert state.p_at_mass(2.) > .05
    # In three residual dimensions the signed cosine is uniform on [-1,1].
    exact = 1-648/math.sqrt(2889*161)
    assert conditional_rise_with_floor(h, k, cross, angle, 3) == pytest.approx(exact)
    assert .04985 < exact < .04987
    n = np.array([9., -11.])/math.sqrt(202)
    assert np.sum(((rows-rows.mean(axis=0))@n)**2) == pytest.approx(301/101)


@pytest.mark.parametrize("scatter", [0., 2., 301/101])
def test_two_local_edges_against_conditional_reference_on_growing_scalar_pushes(scatter):
    angle = .72
    v = np.array([math.sin(angle), math.cos(angle)])
    normal = np.array([v[1], -v[0]])
    offsets = np.array([1., -1., 0.])*math.sqrt(scatter/2)
    weights = np.array([1., 1., 2.])
    strength = 5000
    rows = strength*weights[:, None]*v + offsets[:, None]*normal
    half = strong_signal_half_width(3, scatter)
    scale = strength*np.linalg.norm(weights)
    for sign in (-1, 1):
        for factor in (.997, 1.003):
            candidate = angle + sign*factor*half/scale
            tail = conditional_rise_with_floor(*gram(rows, candidate), candidate, 3)
            assert (tail > .05) == (factor < 1)


def test_local_geometry_and_original_edges_on_unequal_correlated_vector_and_scalar_blocks():
    phi = .67
    def design(k, angle):
        return np.vstack((math.sin(angle)*np.eye(k), math.cos(angle)*np.eye(k)))
    covariances = (np.array([[3., .3, .5, -.2], [.3, 1.5, .1, .2],
                             [.5, .1, 1., -.1], [-.2, .2, -.1, 2.]]),
                   np.array([[.8, .3], [.3, 2.5]]))
    pushes = (np.array([1.2, -.8]), np.array([.6]))
    noises = (np.array([.1, -1.4, .9, .3]), np.array([1.6, -.2]))
    strength = 10000
    pres, tangents, residuals, whiteners, signals = [], [], [], [], []
    for cov, q, noise in zip(covariances, pushes, noises):
        k = len(q)
        chol = np.linalg.cholesky(cov)
        whitener = np.linalg.inv(chol)
        physical = design(k, phi)@q
        obs = strength*physical + chol@noise
        pres.append(_SpanPre(adapt_reading(Reading(obs[:k], obs[k:], cov.tolist()))))
        b = whitener@design(k, phi)
        projector = np.eye(2*k)-b@np.linalg.pinv(b)
        tangents.extend(projector@whitener@design(k, phi+math.pi/2)@q)
        residuals.extend(projector@noise)
        whiteners.append(whitener)
        signals.append(whitener@obs)

    tangent_len = np.linalg.norm(tangents)
    z = np.dot(residuals, tangents)/tangent_len
    transverse = np.linalg.norm(residuals)**2-z*z
    dimension = sum(map(len, pushes))
    hill_share = .05/dimension**2
    score_size = (.05-hill_share)/(1-hill_share)
    half = strong_signal_half_width(dimension, transverse, score_size=score_size)
    for sign in (-1, 1):
        for factor in (.997, 1.003):
            offset = z+sign*factor*half
            angle = phi+offset/(strength*tangent_len)
            k, score, var = np.sum([pre.eval_phi_pq(math.sin(angle), math.cos(angle))
                                    for pre in pres], axis=0)
            assert score/math.sqrt(var) == pytest.approx(z-offset, abs=.003)
            assert k == pytest.approx(transverse+(z-offset)**2, rel=.002)
            p_score = max(_t45_bsafe_p(score, var, angle),
                          _tjoint_bsafe_p(k, score, var, dimension, angle))
            energy = sum(np.dot(x, x) for x in signals)
            assert _hill_p(k, energy, dimension) > hill_share
            assert (p_score > score_size) == (factor < 1)

    # Independently refit physical mass using the whitened candidate designs.
    def cost(angle):
        value = 0.
        for q, whitener, obs in zip(pushes, whiteners, signals):
            b = whitener@design(len(q), angle)
            residual = obs-b@np.linalg.lstsq(b, obs, rcond=None)[0]
            value += residual@residual
        return value
    best = minimize_scalar(cost, bounds=(0., math.pi/2), method="bounded", options={"xatol": 1e-13})
    assert best.fun == pytest.approx(transverse, abs=.001)
    assert (best.x-phi)*strength*tangent_len == pytest.approx(z, abs=.001)


@pytest.mark.parametrize("dimension", [2, 3, 6])
def test_sharp_local_coefficient_over_all_stacked_shell_radii(dimension):
    df = dimension-1
    sharp = t.isf(.025, df)/math.sqrt(df)
    def miss(radius, coefficient):
        critical = coefficient**2/(1+coefficient**2)
        floor_fraction = norm.isf(.025)**2/radius**2
        if floor_fraction >= 1:
            return 0.
        def tail(u):
            threshold = max(critical, floor_fraction/u)
            return beta.sf(threshold, .5, df/2)*beta.pdf(u, dimension/2, dimension/2)
        split = min(1., floor_fraction/critical)
        return quad(tail, floor_fraction, 1., points=[split], epsabs=2e-9)[0]
    assert miss(1., sharp) == 0
    assert miss(5., sharp) < .05
    assert miss(10000., sharp) == pytest.approx(.05, abs=2e-7)
    assert miss(10000., .98*sharp) > .05


def test_finite_angular_redraw_equals_score_when_every_best_line_is_inside_arc():
    angle = .64
    h, k = 90., 2.
    assert math.atan(math.sqrt(k/h)) < min(angle, math.pi/2-angle)
    for cosine in (-.97, -.52, 0., .3, .75, 1.):
        cross = cosine*math.sqrt(h*k)
        assert conditional_rise_p(h, k, cross, angle, 5) == pytest.approx(
            beta.sf(cosine**2, .5, 2), abs=1e-10)


def test_conditional_rise_with_floor_still_keeps_the_opposed_hilltop():
    rows = np.array([[10., -3.], [10., -3.1]])
    theta = math.atan(.3050069762)
    h, k, cross = gram(rows, theta)
    assert abs(cross) < 1e-7
    assert conditional_rise_with_floor(h, k, cross, theta, 2) == pytest.approx(.5, abs=1e-7)

@pytest.mark.parametrize("rows", [
    [(11., 10.), (10., 9.), (12., 8.)], [(5., 0.), (0., 2.)],
    [(6., -1.), (1., 4.)], [(3., 3.), (6., 6.)],
])
def test_ordered_angular_cut_against_independent_angular_inversion(rows):
    comparison = OrderedAngularComparison.from_rows(rows)
    samples = np.array(rows)
    angles = np.linspace(0, math.pi/2, 12001)
    along = samples[:, :1]*np.sin(angles)+samples[:, 1:]*np.cos(angles)
    residual = samples[:, :1]*np.cos(angles)-samples[:, 1:]*np.sin(angles)
    h, k = np.sum(along**2, axis=0), np.sum(residual**2, axis=0)
    cross = np.sum(along*residual, axis=0)
    df = len(rows)-1
    if np.linalg.matrix_rank(samples) == 1:
        angular = np.zeros(len(k), dtype=bool)
    else:
        squared = np.clip(cross**2/(h*k), 0, 1)
        upper, lower = beta.sf(squared, .5, df/2), beta.cdf(squared, .5, df/2)
        angular = np.where(h >= k, upper >= .05, np.minimum(upper, lower) >= .025)
    keep = (k <= k.min()+norm.isf(.025)**2) | angular
    top = max(k[keep])
    for idx in range(0, len(angles), 317):
        if abs(k[idx]-top) > .025:  # Dense independent grid has sampled endpoints.
            mass = math.tan(angles[idx])
            assert comparison.accepts(mass) == (k[idx] < top)


def test_ordered_rule_checks_both_edges_of_the_hilltop_and_the_users_mass_interval():
    opposed = OrderedAngularComparison.from_rows([(10, -3), (10, -3.1)])
    assert all(opposed.accepts(v) for v in (.30480, .30522, math.inf))
    assert all(not opposed.accepts(v) for v in (.30482, .3050069762, .30519))
    varied = OrderedAngularComparison.from_rows([(11, 10), (10, 9), (12, 8)])
    for mass, keep in ((.78253, False), (.78255, True), (1.99817, True), (1.9982, False)):
        assert varied.accepts(mass) == keep
    repeated = OrderedAngularComparison.from_rows([(10, 10)]*3)
    for mass, keep in ((.85137, False), (.8514, True), (1.17454, True), (1.17457, False)):
        assert repeated.accepts(mass) == keep


def test_sharing_the_bad_half_leaves_a_real_choice_and_padding_remains_discontinuous():
    rows = [(5, 0), (0, 2)]
    assert OrderedAngularComparison.from_rows(rows, lower_tail_share=.1).accepts(.02)
    assert not OrderedAngularComparison.from_rows(rows, lower_tail_share=.9).accepts(.02)
    rows = [(11, 10), (10, 9), (12, 8)]
    base = OrderedAngularComparison.from_rows(rows)
    assert base.accepts(1.75)
    assert OrderedAngularComparison.from_rows([*rows, (0, 0)]) == base
    for eps in (1e-4, 1e-12, 1e-24):
        assert not OrderedAngularComparison.from_rows([*rows, (eps, eps)]).accepts(1.75)


def test_closed_cost_envelope_retains_the_sharp_local_edges_and_excludes_distant_masses():
    phi = .41
    u = np.array([math.sin(phi), math.cos(phi)])
    n = np.array([u[1], -u[0]])
    q = np.array([1., -1., 2.])
    noise = np.array([1., 1., 0.])  # transverse to q
    scale = 10000.
    rows = scale*q[:, None]*u + noise[:, None]*n
    half = strong_signal_half_width(3, 2)
    for share in (.01, .5, .99):
        rule = OrderedAngularComparison.from_rows(rows, lower_tail_share=share)
        for sign in (-1, 1):
            for factor in (.998, 1.002):
                m = math.tan(phi + sign*factor*half/(scale*np.linalg.norm(q)))
                assert rule.accepts(m) == (factor < 1)
        assert not any(rule.accepts(m) for m in (0, .05, 2, math.inf))


def test_exact_rank_one_flat_cost_and_single_row_conventions():
    assert OrderedAngularComparison.from_rows([]).accepts(math.inf)
    assert OrderedAngularComparison.from_rows([(0, 0), (3, 1)]).accepts(0)
    flat = OrderedAngularComparison.from_rows([(5, 0), (0, 5)])
    assert all(flat.accepts(m) for m in (0, .8, 1, 12, math.inf))
    rank_one = OrderedAngularComparison.from_rows([(10, -3)]*2)
    assert rank_one.accepts(math.inf) and not rank_one.accepts(.3)


def test_replacing_five_declared_coordinates_by_two_can_overspend_the_lower_tail_alone():
    # On the unfavorable half, fixing U and the residual norm leaves a
    # uniform direction on the four-sphere, with squared cosine Beta(.5,2).
    trial_threshold = beta.ppf(.025, .5, .5)
    exceedance = beta.cdf(trial_threshold, .5, 2)
    s = math.sin(math.pi/80)
    assert exceedance == pytest.approx((3*s-s**3)/2)
    assert exceedance > .058
