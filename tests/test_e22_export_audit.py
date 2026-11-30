"""Reproduce published E21 export behavior on fixed, common instruments."""
from fractions import Fraction
import math

import pytest

from explore.e21_positive_sublevel import e21_probe, exact_qF_and_A, scalar
from explore.e22_calibration_export import central_tail


def test_change_of_force_unit_can_exclude_the_exact_fit():
    scale = 2.0**-47
    unit = e21_probe([scalar(10, 8, 1, 1)] * 3)
    scaled = e21_probe([scalar(10 * scale, 8, scale, 1)] * 3)
    lo, hi = unit["intervals"][0]
    assert 1.0453 < lo < 1.0454 < 1.25 < 1.5056 < hi < 1.5057
    truth = 1.25 * scale
    assert scaled["state"].eval_k(math.atan(truth)) == 0
    assert scaled["k_cut"] > 3.84
    assert len(scaled["intervals"]) == 1
    lo, hi = scaled["intervals"][0]
    assert lo == hi < truth
    assert lo / scale == pytest.approx(1.21596008336)


def test_infinity_snap_excludes_a_finite_truth_on_a_positive_error_sphere():
    force = 2.0**54
    half_pi = math.pi / 2
    assert 1.10 < force * math.cos(half_pi) < 1.11
    assert math.sin(half_pi) == 1
    assert math.cos(math.nextafter(half_pi - 1e-15, 0.0)) > 1e-15
    assert force - .25 == force == force + .25
    # The argument in the note covers every direction. These use actual
    # six-dimensional sphere draws at the axes and an oblique direction.
    directions = [tuple(int(i == j) * sign for i in range(6))
                  for j in (0, 3) for sign in (1, -1)]
    directions.append((1 / math.sqrt(6),) * 6)
    for direction in directions:
        rows = [scalar(force + .25 * direction[i], 1 + .25 * direction[3+i], 1, 1)
                for i in range(3)]
        result = e21_probe(rows)
        assert result["m_eff"] == 3
        assert result["k_min"] < .4
        assert result["k_cut"] < 5
        assert result["intervals"] == [(math.inf, math.inf)]


def test_stored_calibration_positive_radius_miss_with_exact_physical_extrema():
    q, a = exact_qF_and_A(3, .05)
    assert q < 18.513 and a < 3332
    lower = central_tail(2, Fraction("18.514") / 2, Fraction(3333) / 2,
                         cells=512, upper=False)
    assert lower > Fraction("0.050226")
    # Two eigen-directions can fall in the omitted arc, which has length
    # less than 2^-13, and k<1 has probability at most 4/R^2.
    physical_lower = lower - Fraction(2, 8192 * 3) - Fraction(4, 1000**2)
    assert physical_lower > Fraction(".05014")
