"""Whole-pipeline controls for the fixed-grid high-signal limit in T82 (21)."""
import math

import pytest

from met.ours36 import isotropic, ours36


@pytest.mark.parametrize("index", [35, 180, 287])
@pytest.mark.parametrize("errors", [
    ((0., 0., 0.), (0., 0., 0.)),
    ((0.3, -0.2, 0.6), (-0.4, 0.7, 0.1)),
])
def test_only_grid_resolving_true_angle_keeps_strong_reading(index, errors):
    # Midpoints of the 361-node grid are nodes of the 721-node grid.
    # Keep the same physical datum, covariance and confidence level in both runs.
    phi = (index + 0.5) * math.pi / 720
    force = list(errors[0])
    accel = list(errors[1])
    force[0] += 100_000 * math.sin(phi)
    accel[0] += 100_000 * math.cos(phi)
    reading = isotropic(force, accel, 1., 1.)
    coarse = ours36([reading])
    fine = ours36([reading], grid=721)
    truth = math.tan(phi)

    assert coarse["intervals"] == []
    assert any(lo - 1e-12 <= truth <= hi + 1e-12 for lo, hi in fine["intervals"])
