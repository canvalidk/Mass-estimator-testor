"""Batched evaluation of the existing two-body conditional split search."""

import math


def count_exceedances(np, first, second, ratio1, ratio2, rf1, rf2, arc1, arc2, splits, threshold):
    """Use the same split grid, best bracket and 16 golden steps for every draw."""
    a1, b1, c1, min1 = np.asarray(first).T
    a2, b2, c2, min2 = np.asarray(second).T
    grid = np.asarray(splits)

    def axis(mass, rf, arc):
        phi = np.arctan(mass)
        if abs(rf - 1.0) > 1e-14 or abs(arc - math.pi / 2) > 1e-14:
            sin_phi = np.sin(phi) * rf
            theta = np.arctan2(sin_phi * math.sin(arc), np.cos(phi) + sin_phi * math.cos(arc))
            phi = np.where(phi >= math.pi / 2, arc, theta)
        return np.sin(phi), np.cos(phi)

    def cost(a, b, c, sn, cs):
        return np.maximum(0.0, a * cs * cs + b * sn * sn - 2.0 * c * sn * cs)

    def evaluate(u, *, grid_search=False):
        sn1, cs1 = axis(u * ratio1, rf1, arc1)
        sn2, cs2 = axis((1.0 - u) * ratio2, rf2, arc2)
        if grid_search:
            return (cost(a1[:, None], b1[:, None], c1[:, None], sn1, cs1)
                    + cost(a2[:, None], b2[:, None], c2[:, None], sn2, cs2))
        return cost(a1, b1, c1, sn1, cs1) + cost(a2, b2, c2, sn2, cs2)

    coarse = evaluate(grid, grid_search=True)
    best_i = coarse.argmin(axis=1)
    best = coarse[np.arange(len(best_i)), best_i]
    lo = grid[np.maximum(0, best_i - 1)]
    hi = grid[np.minimum(len(grid) - 1, best_i + 1)]
    invphi = (math.sqrt(5.0) - 1.0) / 2.0
    c = hi - invphi * (hi - lo)
    d = lo + invphi * (hi - lo)
    fc, fd = evaluate(c), evaluate(d)
    for _ in range(16):
        left = fc < fd
        lo, hi = np.where(left, lo, c), np.where(left, d, hi)
        new = np.where(left, hi - invphi * (hi - lo), lo + invphi * (hi - lo))
        fnew = evaluate(new)
        c, d = np.where(left, new, d), np.where(left, c, new)
        fc, fd = np.where(left, fnew, fd), np.where(left, fc, fnew)
    minimum = np.minimum(np.minimum(best, fc), np.minimum(fd, evaluate(0.5 * (lo + hi))))
    return int(np.count_nonzero(minimum - (min1 + min2) >= threshold))
