"""Deterministic enclosures for the E22 shell reference and ordered mass set.

Two scalar rows with separate positive-definite 2-by-2 instrument covariances.
The angular discretization bounds are
analytic; the underlying floating-point linear algebra is not interval arithmetic.
"""

from dataclasses import dataclass
import math

import numpy as np
from scipy.stats import chi2


@dataclass(frozen=True)
class CandidateCheck:
    cost: float
    fitted_energy: float
    lower_rank: float
    upper_rank: float
    reference_keeps: bool


@dataclass(frozen=True)
class OuterSublevel:
    cutoff_upper: float
    mass_intervals: tuple


def _normals(cholesky, angles):
    # In whitened coordinates the physical residual covector is L.T @ (cos,-sin).
    directions = np.stack((np.cos(angles), -np.sin(angles)), axis=-1)
    normals = np.einsum('pj,ijk->pik', directions, cholesky)
    return normals / np.linalg.norm(normals, axis=-1, keepdims=True)


def _grid_minimum_distances(points, normals):
    projections = np.einsum('bij,pij->bpi', points, normals)
    return np.sqrt(np.min(np.sum(projections**2, axis=2), axis=1))


def _prepare(rows, covariances, alpha, mass_cells, circle_cells):
    rows = np.asarray(rows, dtype=float)
    covariances = np.asarray(covariances, dtype=float)
    if rows.shape != (2, 2) or covariances.shape != (2, 2, 2):
        raise ValueError('supply two scalar (force, acceleration) rows and their two covariances')
    if not np.isfinite(rows).all() or not np.isfinite(covariances).all():
        raise ValueError('readings and covariances must be finite')
    if not np.array_equal(covariances, covariances.transpose(0, 2, 1)):
        raise ValueError('covariances must be symmetric')
    if not 0 < alpha < 1 or min(mass_cells, circle_cells) < 2:
        raise ValueError('invalid confidence or number of angular cells')

    chol = np.linalg.cholesky(covariances)
    z = np.linalg.solve(chol, rows[..., None])[..., 0]
    phi = np.linspace(0., math.pi / 2, mass_cells + 1)
    normals = _normals(chol, phi)
    observed_upper = _grid_minimum_distances(z[None, ...], normals)[0]
    max_speed = np.max(np.linalg.cond(chol)) * np.linalg.norm(z)
    return (chol, z, normals, observed_upper, max_speed, not rows.any(axis=1).all())


def _cell_check(prepared, phi, half_width, alpha, circle_cells):
    chol, z, normals, observed_upper, max_speed, one_scalar = prepared
    normal = _normals(chol, np.array([phi]))[0]
    coefficients = np.sum(z * normal, axis=1)
    fitted = z - coefficients[:, None] * normal
    cost = float(coefficients @ coefficients)
    fitted_energy = float(np.sum(fitted**2))
    if one_scalar or (cost == 0 and half_width == 0):
        return CandidateCheck(cost, fitted_energy, 1., 1., True)
    # ||d n_i / d phi|| <= cond(L_i); the norm of any pseudo-observation is ||z||.
    mass_slack = max_speed * math.pi / (4 * (len(normals) - 1))
    observed_lower = max(0., observed_upper - mass_slack)
    radius = math.sqrt(cost)
    candidate_slack = half_width * max_speed
    circle_slack = 2 * radius * math.sin(math.pi / (2 * circle_cells)) + 3 * candidate_slack

    certain = possible = 0
    for start in range(0, circle_cells, 64):
        cells = np.arange(start, min(start + 64, circle_cells))
        theta = 2 * math.pi * (cells + .5) / circle_cells
        directions = np.stack((np.cos(theta), np.sin(theta)), axis=1)
        points = fitted[None, ...] + radius * directions[:, :, None] * normal[None, ...]
        distance = _grid_minimum_distances(points, normals)
        certain += np.count_nonzero(distance + circle_slack <= observed_lower)
        possible += np.count_nonzero(distance - mass_slack - circle_slack <= observed_upper)

    delta = alpha / 2
    radial_ratio = min(delta / 9, 1 / 36)
    h = math.sqrt(fitted_energy)
    threshold = alpha if h - candidate_slack >= radius + candidate_slack else alpha - delta
    lower_rank, upper_rank = certain / circle_cells, possible / circle_cells
    keep = h + candidate_slack >= math.sqrt(radial_ratio) * (radius - candidate_slack) and upper_rank > threshold
    return CandidateCheck(cost, fitted_energy, lower_rank, upper_rank, keep)


def check_candidate(rows, covariances, mass, *, alpha=.05, mass_cells=256, circle_cells=256):
    """Conservative reference check at one supplied mass on two scalar (force, acceleration) rows."""
    if not mass >= 0:
        raise ValueError('mass must be in [0, infinity]')
    prepared = _prepare(rows, covariances, alpha, mass_cells, circle_cells)
    return _cell_check(prepared, math.atan(mass), 0., alpha, circle_cells)


def outer_mass_set(rows, covariances, *, alpha=.05, candidate_cells=128, mass_cells=128, circle_cells=128):
    """Upper bound on the ordered cutoff and an outward enclosure of its sublevel.

    Candidate cells cover the reported mass; mass cells minimize the pseudo-data
    distance over alternative masses. A narrow pass between samples is included.
    The physical-cost-ordered result is K(m) <= cutoff_upper. The displayed
    union of complete angular cells may additionally enclose neighboring masses.
    """
    if candidate_cells < 2:
        raise ValueError('at least two candidate cells required')
    prepared = _prepare(rows, covariances, alpha, mass_cells, circle_cells)
    _, z, _, observed_upper, max_speed, one_scalar = prepared
    if one_scalar:
        return OuterSublevel(math.inf, ((0., math.inf),))
    boundaries = np.linspace(0., math.pi / 2, candidate_cells + 1)
    half_width = math.pi / (4 * candidate_cells)
    slack = max_speed * half_width
    # A single scalar supplies no directional comparison. Restore its whole
    # ray continuously when either of these two observations disappears.
    energies = np.sum(z**2, axis=1)
    total = float(np.sum(energies))
    confirmation = float(np.prod(-np.expm1(-0.5 * energies)))
    floor = chi2.isf(alpha, 1)
    if confirmation * total <= floor:
        return OuterSublevel(total, ((0., math.inf),))
    cutoff = observed_upper**2 + floor / confirmation
    cell_lower = []
    for lo, hi in zip(boundaries[:-1], boundaries[1:]):
        check = _cell_check(prepared, (lo + hi) / 2, half_width, alpha, circle_cells)
        distance = math.sqrt(check.cost)
        cell_lower.append(max(0., distance - slack)**2)
        if check.reference_keeps:
            cutoff = max(cutoff, (distance + slack)**2)

    cutoff = min(cutoff, total)  # Every physical cost is bounded by total energy.
    intervals = []
    for j, lower in enumerate(cell_lower):
        if lower <= cutoff:
            if j == 0 or cell_lower[j-1] > cutoff:
                intervals.append([math.tan(boundaries[j]), 0.])
            intervals[-1][1] = math.inf if j + 1 == candidate_cells else math.tan(boundaries[j+1])
    return OuterSublevel(cutoff, tuple(tuple(pair) for pair in intervals))
