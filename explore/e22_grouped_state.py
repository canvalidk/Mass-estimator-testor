"""Exact grouped scalar formulas for the E22 conditional reference experiment."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ScalarGroup:
    """One declared whitening chart, its retained row count, and its Gram matrix."""

    whitening: np.ndarray
    count: int
    gram: np.ndarray

    @classmethod
    def from_whitened(cls, whitening, rows):
        """Rows are already in the two coordinates of this common chart."""
        chart = np.asarray(whitening, dtype=float)
        data = np.asarray(rows, dtype=float)
        if data.shape == (0,):
            data = np.empty((0, 2))
        if data.ndim != 2 or data.shape[1] != 2 or not np.all(np.isfinite(data)):
            raise ValueError("each row must have two finite whitened coordinates")
        if chart.shape != (2, 2) or not np.all(np.isfinite(chart)) or np.linalg.slogdet(chart)[0] == 0:
            raise ValueError("the whitening chart must be an invertible 2 by 2 matrix")
        count = int(np.count_nonzero(np.any(data != 0, axis=1)))
        return cls(chart.copy(), count, data.T @ data)

    def merge(self, other):
        if not np.array_equal(self.whitening, other.whitening):
            raise ValueError("merging requires the same declared whitening chart")
        return ScalarGroup(self.whitening, self.count + other.count, self.gram + other.gram)

    def frame(self, angle):
        # The physical graph in (force, acceleration) coordinates is (sin t, cos t).
        signal = self.whitening @ np.array([np.sin(angle), np.cos(angle)])
        signal /= np.linalg.norm(signal)
        return signal, np.array([-signal[1], signal[0]])

    def cost(self, angle):
        _, normal = self.frame(angle)
        return float(normal @ self.gram @ normal)


def conditional_cost(groups, candidate, alternative, weights, cosines):
    """Cost in one conditional draw given its grouped squared lengths and cosines.

    Supply positive-count groups only. Reuse the same weights and cosines at
    every alternative when minimizing over the physical arc.
    """
    if not len(groups) == len(weights) == len(cosines):
        raise ValueError("each group needs a weight and a fitted-direction cosine")
    residual_sq = sum(group.cost(candidate) for group in groups)
    cost = 0.0
    for group, weight, cosine in zip(groups, weights, cosines):
        signal, normal = group.frame(candidate)
        _, alt_normal = group.frame(alternative)
        fitted_sq = max(0.0, float(signal @ group.gram @ signal))
        group_residual_sq = residual_sq * weight
        a, b = alt_normal @ signal, alt_normal @ normal
        cost += (a * a * fitted_sq + b * b * group_residual_sq
                 + 2 * a * b * np.sqrt(fitted_sq * group_residual_sq) * cosine)
    return float(cost)


def draw_group_coordinates(groups, rng):
    """Draw the independent group lengths and fitted-direction cosines."""
    counts = np.array([g.count for g in groups])
    if not len(counts) or np.any(counts < 1):
        raise ValueError("supply at least one group and omit empty groups")
    weights = rng.dirichlet(counts / 2)
    cosines = rng.choice([-1.0, 1.0], len(counts))
    multi = counts > 1
    cosines[multi] *= np.sqrt(rng.beta(0.5, (counts[multi] - 1) / 2))
    return weights, cosines
