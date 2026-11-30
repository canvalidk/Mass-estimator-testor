"""Finite shared-shell rejection certificate for the exact E21 rule."""

import math

import pytest

from explore.e21_positive_sublevel import Reading, e21_probe, lump_known


def test_repaired_conditional_rank_pays_for_both_fits_in_the_limit():
    from scipy.stats import f
    large, small = 32., 2.
    assert (large/small)**2 > f.ppf(.95, 1, 1)
    assert large**2 > 3.842
    assert 4 / math.pi * math.atan(small/large) == pytest.approx(.0794741, abs=1e-6)
    critical = 1 / math.tan(math.pi * .05 / 4)
    assert critical**2 == pytest.approx(f.ppf(.975, 1, 1))


def residual_cost(mass, center, first_error, second_error, push, epsilon):
    """Squared distance computed in the declared whitening coordinates."""
    along = (3 - center) * push + first_error
    across = push * epsilon + second_error
    return ((mass - center) * across - epsilon * along) ** 2 / (
        (mass - center) ** 2 + epsilon**2
    )


def test_uniform_certificate_bounds_and_event_measure():
    # Each inequality below is an envelope for every direction in the event,
    # independently of a mass grid, numerical calibration or sampled errors.
    student_tail_bound = (1 / 200) ** 0.495 / (
        0.495 * math.pi * math.sqrt(1 - 1 / 200)
    )
    wishart_tail_bound = (16 / 4e6) ** (0.99 / 4)
    assert max(student_tail_bound, wishart_tail_bound) < 0.047
    epsilon, push, radius = 1e-6, 10_000, 100
    assert 2 * (1 - math.exp(-((push - radius) ** 2) / 2)) - 1 >= 0.99
    assert (22 - radius * epsilon) / math.sqrt(1 + epsilon**2) > 22 - 0.001
    assert epsilon * (2 * push + radius) / (22 - push * epsilon) < 0.001
    assert epsilon * (2.001 * push + radius) / 0.999 < 0.021
    assert (radius / 16 + 0.021) ** 2 < 40
    assert (2 * push - radius) ** 2 / 40 - 1 > 9.8e6
    assert 4e6 / 9.8e6 < 0.41
    assert 1 + (200 + 0.41) / 0.99 < 204
    assert 44 < (22 - 0.001) ** 2
    assert 204 * (1 / 16 + 0.021 / 22) ** 2 / (1 - 0.001 / 22) ** 2 < 0.822
    event_probability = 0.9 * 4 / math.pi * math.atan(1 / 16)
    assert event_probability == pytest.approx(0.07152668749994702)
    assert 1 - event_probability < 0.928474


@pytest.mark.parametrize("fit_first", [False, True])
@pytest.mark.parametrize("sign", [-1, 1])
def test_finite_two_well_algebra(fit_first, sign):
    epsilon, push, radius = 1e-6, 10_000, 100
    large, small = sign * 36, -sign * 2
    v_errors = (large, small) if fit_first else (small, large)
    x_length = math.sqrt(radius**2 - large**2 - small**2)
    x_errors = (0.6 * x_length, -0.8 * x_length)
    assert math.hypot(*x_errors, *v_errors) == pytest.approx(radius)

    idx = 0 if fit_first else 1
    center = idx + 1
    witness = center + epsilon * ((3 - center) * push + x_errors[idx]) / (
        epsilon * push + v_errors[idx]
    )
    assert abs(witness - center) < 0.001

    def cost(mass):
        return sum(
            residual_cost(mass, i + 1, x_errors[i], v_errors[i], push, epsilon)
            for i in range(2)
        )

    assert cost(witness) < (abs(small) + 0.021) ** 2
    assert cost(1) >= 19_900**2
    assert cost(3) > 204 * cost(witness)
    assert cost(3) > 3.842 + cost(witness)


def test_necessary_limiting_cutoff_and_selection_cost():
    # The squared ratio of two polar coordinates is F(1,1).
    original = 1 / math.tan(math.pi * 0.05 / 2) ** 2
    adjusted = 1 / math.tan(math.pi * 0.025 / 2) ** 2
    assert original == pytest.approx(161.4476387975882)
    assert adjusted == pytest.approx(647.7890114778442)
    for threshold, probability in [(original, 0.1), (adjusted, 0.05)]:
        miss = 4 / math.pi * math.atan(1 / math.sqrt(threshold))
        assert miss == pytest.approx(probability)


def test_radius_four_uniform_rejection_certificate():
    epsilon, push, radius = 1e-5, 100, 4
    u_lower = 1.996
    assert math.sqrt(4 * 256 / 257) > u_lower
    assert 2 * (1 - math.exp(-96**2 / 2)) - 1 >= 0.99
    assert (u_lower - radius * epsilon) / math.sqrt(1 + epsilon**2) > u_lower - 0.001
    assert epsilon * (2 * push + radius) / (u_lower - push * epsilon) < 0.0011
    assert epsilon * (2.0011 * push + radius) / 0.9989 < 0.0021
    assert (radius / 16 + 0.0021) ** 2 < 0.064
    assert 4e6 / ((2 * push - radius) ** 2 / 0.064 - 1) < 6.67
    assert 1 + (200 + 6.67) / 0.99 < 210
    assert 0.064 + 3.842 < (u_lower - 0.001) ** 2
    assert 210 * (1 / 16 + 0.0021 / u_lower) ** 2 / (1 - 0.001 / u_lower) ** 2 < 0.85
    miss_lower = 0.75 * 4 / math.pi * math.atan(1 / 16)
    assert miss_lower == pytest.approx(0.059605572916622516)
    assert 1 - miss_lower < 0.940395


@pytest.mark.parametrize("fit_first", [False, True])
def test_original_public_entry_point_can_select_either_wrong_mass(fit_first):
    # Less extreme conditioning than the certificate and moderate readout
    # sizes let the original Cholesky implementation reproduce both outcomes.
    epsilon, push, radius = 0.001, 300, 20
    large, small = 0.8 * radius, 0.01 * radius
    v_errors = (large, small) if fit_first else (small, large)
    x_errors = (math.sqrt(radius**2 - large**2 - small**2), 0)
    readings = []
    for center, x, v in zip((1, 2), x_errors, v_errors):
        force = 3 * push + x + center * v / epsilon
        acceleration = push + v / epsilon
        covariance = [
            [1 + center**2 / epsilon**2, center / epsilon**2],
            [center / epsilon**2, 1 / epsilon**2],
        ]
        readings.append(Reading([force], [acceleration], covariance))
    result = e21_probe(readings)
    true_cost = sum(
        residual_cost(3, i + 1, x_errors[i], v_errors[i], push, epsilon)
        for i in range(2)
    )
    computed_cost = result["state"].eval_k(math.atan(3))
    assert computed_cost == pytest.approx(true_cost, rel=1e-7)
    assert true_cost > result["k_cut"]
    assert len(result["intervals"]) == 1
    lo, hi = result["intervals"][0]
    chosen_center = 1 if fit_first else 2
    assert chosen_center < lo < hi < chosen_center + 0.15
    known = 4.
    combined = lump_known(result["state"], known)
    assert combined["intervals"] == [(lo + known, hi + known)]
    assert not any(left <= 3 + known <= right for left, right in combined["intervals"])
