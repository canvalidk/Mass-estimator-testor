"""Direct refits for the local conditional-rank calculations in E22.

A dense whitening matrix mixes spatial and channel coordinates in one k=2
instrument. Each pseudo-observation is refitted on the physical angle arc.
"""

import math

import numpy as np
import pytest
from scipy.stats import t as student


WHITEN = np.array([[1.0, 0.0, 0.0, 0.0],
                   [0.38, 1.35, 0.0, 0.0],
                   [-0.27, 0.19, 0.82, 0.0],
                   [0.17, -0.34, 0.29, 1.12]])
DUAL = np.linalg.inv(WHITEN).T
COND = np.linalg.cond(WHITEN)
AMPLITUDES = np.array([1.2, -0.7])


def normals(angles):
    # Normal frames before whitening transform contragrediently.
    angles = np.asarray(angles)[..., None, None]
    raw = np.concatenate((np.cos(angles) * np.eye(2),
                          -np.sin(angles) * np.eye(2)), axis=-2)
    return np.linalg.qr(DUAL @ raw)[0]


def circle_tail(w):
    return math.acos(np.clip(w, -1.0, 1.0)) / math.pi


def experiment(true_angle, z_score, scatter, strength, x):
    sine, cosine = math.sin(true_angle), math.cos(true_angle)
    signal = WHITEN @ np.r_[sine * AMPLITUDES, cosine * AMPLITUDES]
    derivative = WHITEN @ np.r_[cosine * AMPLITUDES, -sine * AMPLITUDES]
    n_true = normals(true_angle)
    tangent = n_true.T @ derivative
    speed = np.linalg.norm(tangent)
    tangent /= speed
    cross = np.array([-tangent[1], tangent[0]])
    # Add fitted as well as residual error, preserving the prescribed Z and B.
    error = 0.31 * signal + n_true @ (z_score * tangent + math.sqrt(scatter) * cross)
    data = strength * signal + error
    angle = true_angle + x / (strength * speed)
    basis = normals(angle)
    residual = basis.T @ data
    radius = np.linalg.norm(residual)
    fitted = data - basis @ residual

    # The singular-value inequality in E22 encloses every global minimizer for
    # every direction on this shell, including the observed one.
    bound = math.asin(min(1.0, 2 * COND * radius / np.linalg.norm(fitted)))
    grid = np.linspace(max(0.0, angle - bound), min(math.pi / 2, angle + bound), 721)
    alt_normals = normals(grid)
    circle = (np.arange(384) + 0.37) * (2 * math.pi / 384)
    directions = np.column_stack((np.cos(circle), np.sin(circle))) @ basis.T
    observations = np.vstack((data, fitted + radius * directions))
    coords = np.einsum("gij,di->gdj", alt_normals, observations)
    minima = np.min(np.sum(coords**2, axis=-1), axis=0)
    rank = np.mean(minima[1:] <= minima[0])
    return rank, minima[0], radius**2


@pytest.mark.parametrize("fraction", [0.85, 1.15])
def test_full_spd_interior_student_edge(fraction):
    alpha, z_score, scatter = 0.2, 0.45, 1.7
    halfwidth = student.ppf(1 - alpha / 2, df=1) * math.sqrt(scatter)
    x = z_score + fraction * halfwidth
    rank, best, cost = experiment(0.57, z_score, scatter, 8e4, x)
    expected_cost = scatter + (x - z_score)**2
    expected_rank = 2 * circle_tail(abs(x - z_score) / math.sqrt(expected_cost))
    assert best == pytest.approx(scatter, abs=0.002)
    assert cost == pytest.approx(expected_cost, rel=0.001)
    assert rank == pytest.approx(expected_rank, abs=0.009)
    assert bool(rank > alpha) == (fraction < 1)


def test_outward_error_at_boundary_has_two_different_tails():
    z_score, scatter, x = -1.25, 0.64, 3.0
    rank, best, cost = experiment(0.0, z_score, scatter, 8e4, x)
    expected_min = scatter + z_score**2
    expected_cost = scatter + (x - z_score)**2
    right = circle_tail(math.sqrt(1 - expected_min / expected_cost))
    left = circle_tail(math.sqrt(1 - scatter / expected_cost))
    assert cost == pytest.approx(expected_cost, rel=0.001)
    assert best == pytest.approx(expected_min, abs=0.002)
    assert rank == pytest.approx(right + left, abs=0.009)
    assert rank < 2 * right - 0.035


def test_endpoint_mass_between_the_conditional_and_original_edges():
    rank, best, cost = experiment(0.0, -1.0, 0.0, 8e4, 8.0)
    assert best == pytest.approx(1.0, abs=0.002)
    assert cost == pytest.approx(81.0, rel=0.001)
    assert 1 + student.ppf(0.95, df=1)**2 < cost < 1 + student.ppf(0.975, df=1)**2
    assert rank < 0.05


def test_moving_candidate_many_local_widths_away_loses_rank():
    strength = 4e4
    rank, _, cost = experiment(0.71, -0.5, 1.0, strength, math.sqrt(strength))
    assert cost > 0.95 * strength
    assert rank < 0.02
