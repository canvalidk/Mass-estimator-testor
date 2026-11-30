import numpy as np
import pytest

from explore.e22_grouped_state import ScalarGroup, conditional_cost, draw_group_coordinates


def test_grouped_cost_agrees_with_the_same_draw_refitted_row_by_row():
    rng = np.random.default_rng(715)
    rows = [rng.normal(size=(4, 2)), rng.normal(size=(1, 2))]
    charts = [np.array([[1, .6], [.2, 1]]), np.array([[1, -2], [0, .15]])]
    groups = [ScalarGroup.from_whitened(chart, z) for chart, z in zip(charts, rows)]
    candidate = .71
    frames = [group.frame(candidate) for group in groups]
    radius = np.sqrt(sum(group.cost(candidate) for group in groups))
    direction = rng.normal(size=5)
    direction /= np.linalg.norm(direction)
    weights, cosines, draws = [], [], []
    for (signal, normal), data, direction_part in zip(frames, rows, np.split(direction, [4])):
        fitted = data @ signal
        weights.append(np.linalg.norm(direction_part)**2)
        cosines.append(fitted @ direction_part / np.linalg.norm(fitted) / np.linalg.norm(direction_part))
        draws.append(np.outer(fitted, signal) + radius * np.outer(direction_part, normal))
    for angle in np.linspace(0, np.pi/2, 71):
        raw_cost = sum(np.linalg.norm(draw @ group.frame(angle)[1])**2
                       for draw, group in zip(draws, groups))
        assert conditional_cost(groups, candidate, angle, weights, cosines) == pytest.approx(raw_cost)


def test_merge_zero_rows_and_draw_sphere_coordinates():
    chart = np.eye(2)
    left = ScalarGroup.from_whitened(chart, [[2, 1], [0, 0]])
    right = ScalarGroup.from_whitened(chart, [[-1, 3], [2, 4]])
    joined = left.merge(right)
    assert joined.count == 3
    np.testing.assert_array_equal(joined.gram, [[9, 7], [7, 26]])
    rng = np.random.default_rng(72)
    for _ in range(20):
        weights, cosines = draw_group_coordinates([left, joined], rng)
        assert weights.sum() == pytest.approx(1)
        assert abs(cosines[0]) == 1 and abs(cosines[1]) <= 1
    empty = ScalarGroup.from_whitened(chart, [])
    assert empty.merge(joined).count == 3
    with pytest.raises(ValueError, match="empty"):
        draw_group_coordinates([empty], rng)


def test_finite_equal_state_pair_and_opposite_final_sets():
    d, b, a, eps = 100.0, 2.0, .01, 1e-4
    charts = [np.array([[1., -1.], [0., 1.]]), np.array([[1., 1.], [0., eps]])]
    curves, counts = [], []
    for isotropic in ((b, a), (a, b)):
        rows = [np.eye(2)*np.sqrt(energy) for energy in isotropic]
        rows[0] = np.vstack([rows[0], np.tile([0, np.sqrt(d/6)], (6, 1))])
        groups = [ScalarGroup.from_whitened(chart, data) for chart, data in zip(charts, rows)]
        assert [group.count for group in groups] == [8, 2]
        energies = np.r_[np.sum(rows[0]**2, axis=1), np.sum(rows[1]**2, axis=1)]
        counts.append(-np.expm1(-np.sort(energies)/2).sum())
        masses = np.array([0., .5, 1., 2., 3., 7.9, 8., 10., np.inf])
        curve = np.array([sum(group.cost(np.arctan(mass)) for group in groups) for mass in masses])
        squared = (masses[:-1] - 1)**2
        expected = a+b+d*np.r_[squared/(squared+1), 1.]
        np.testing.assert_allclose(curve, expected, atol=2e-12)
        curves.append(curve)
        h, k_candidate = energies.sum()-curve[-1], curve[-1]
        assert 1/360 < h/k_candidate < 1
        assert curve[-2] > a+b+98
        assert curve[6] == pytest.approx(a+b+98)
    np.testing.assert_allclose(curves[0], curves[1], rtol=1e-14)
    assert counts[0] == counts[1]
    slack = eps*(d+2*(b+a))
    c_lower = (b+d-slack)/(d+b+a)
    upper_a = 4*(1-c_lower)+2/(98-slack)
    lower_b = 1-((d+a+slack)/(d+b+a))**4
    assert upper_a < .0213 < .025 < .075 < lower_b


def test_witness_gain_bounds_on_individual_conditional_draws():
    # Refit the actual group Grams at physical alternatives. The bound in
    # the proof treats the first group's line as completely unrestricted.
    rng = np.random.default_rng(507)
    charts = [np.array([[1., -1.], [0., 1.]]), np.array([[1., 1.], [0., 1e-4]])]
    for first_energy, second_energy in ((2., .01), (.01, 2.)):
        rows = [np.vstack([np.sqrt(first_energy)*np.eye(2),
                           np.tile([0., np.sqrt(100/6)], (6, 1))]),
                np.sqrt(second_energy)*np.eye(2)]
        groups = [ScalarGroup.from_whitened(chart, data) for chart, data in zip(charts, rows)]
        slack = sum(np.trace(group.gram) for group in groups)*1e-4
        for mass in (8., 10., np.inf):
            candidate = np.arctan(mass)
            radius = np.sqrt(sum(group.cost(candidate) for group in groups))
            direction = rng.normal(size=10)
            direction /= np.linalg.norm(direction)
            pseudo = []
            for group, z, part in zip(groups, rows, np.split(direction, [8])):
                signal, normal = group.frame(candidate)
                draw = np.outer(z @ signal, signal) + np.outer(radius*part, normal)
                pseudo.append(ScalarGroup.from_whitened(group.whitening, draw))
            first_residual = radius**2 * np.sum(direction[:8]**2)
            max_first_gain = first_residual - np.linalg.eigvalsh(pseudo[0].gram)[0]
            minimum_on_grid = min(sum(group.cost(t) for group in pseudo)
                                  for t in np.linspace(0, np.pi/2, 121))
            assert radius**2-minimum_on_grid <= max_first_gain+slack
            if mass == np.inf:
                at_one = sum(group.cost(np.pi/4) for group in pseudo)
                assert abs(radius**2-at_one-(first_residual-first_energy)) <= slack
