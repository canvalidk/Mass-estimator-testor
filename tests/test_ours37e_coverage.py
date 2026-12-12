"""Independent raw-vector checks for the reduced common-instrument simulation."""
import math

import numpy as np
import pytest

from met.ours37e import exact_clr_p_arc, isotropic, p_value
from tools.ours37e_coverage import count_kept, physical_rise


@pytest.mark.parametrize("mass", (0.0, 0.4, 1.0, 10.0, math.inf))
def test_reduced_rise_matches_best_raw_fit(mass):
    rng = np.random.default_rng(29)
    phi = math.atan(mass)
    s, c = (1.0, 0.0) if math.isinf(mass) else (math.sin(phi), math.cos(phi))
    for push in (0.0, 4.0, 1000.0):
        force, acceleration = rng.normal(size=(2, 3))
        force[0] += s * push
        acceleration[0] += c * push
        T, S = s*force + c*acceleration, c*force - s*acceleration
        tau, residual, cross = T @ T, S @ S, T @ S
        rise = physical_rise(tau, residual, cross, phi)
        # Independent constrained fit from the leading raw singular vector.
        _, _, vt = np.linalg.svd(np.column_stack([force, acceleration]), full_matrices=False)
        direction = vt[0]
        if direction[0] * direction[1] > 0.0:
            errors = direction[1]*force - direction[0]*acceleration
            minimum = errors @ errors
        else:
            minimum = min(force @ force, acceleration @ acceleration)
        assert rise == pytest.approx(residual - minimum, abs=2e-10)
        measured = [isotropic(tuple(force), tuple(acceleration), 1.0, 1.0)]
        assert exact_clr_p_arc(rise, tau, phi, math.pi / 2, 3) == pytest.approx(
            p_value(measured, mass, grid=21), abs=2e-9)


def test_high_signal_gain_retains_residual_digits():
    assert physical_rise(1e30, 9.0, 2e15, 0.7) == pytest.approx(4.0)
    assert physical_rise(1e30, 9.0, -2e15, 0.0) == 0.0
    assert physical_rise(1e30, 9.0, 2e15, math.pi / 2) == 0.0


@pytest.mark.parametrize("dimension", (1, 3))
def test_chunk_size_preserves_seeded_counts(dimension):
    args = (1, dimension, 0.0, 1.0, 317, 37)
    result = count_kept(*args, batch_size=17)
    assert 0 < result < 317
    assert count_kept(*args, batch_size=317) == result
