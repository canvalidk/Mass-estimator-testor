"""Batched version of the PR's seeded, mixed-instrument conditional refit."""

import math
import random
from collections import Counter

import numpy as np


def _geometry(cache):
    # Reused instruments share a single grid of projection bases. Keep rare
    # designs together by dimension to avoid a Python dispatch per reading.
    frequency = Counter(id(term[-1]) for term in cache["terms"])
    groups = {}
    offset = 0
    for index, term in enumerate(cache["terms"]):
        k = term[1]
        design = id(term[-1])
        group = (k, design if frequency[design] >= 4 else None)
        indices, columns = groups.setdefault(group, ([], []))
        indices.append(index)
        columns.append(range(offset, offset + k))
        offset += k

    packed = []
    for (k, design), (indices, columns) in groups.items():
        terms = [cache["terms"][i] for i in indices]
        if design is None:
            bf, ba, ff, aa, fa, grid = (np.asarray([term[j] for term in terms])
                                         for j in range(3, 9))
        else:
            arrays = map(np.asarray, terms[0][3:9])
            bf, ba, ff, aa, fa, grid = (np.broadcast_to(a, (len(terms), *a.shape)) for a in arrays)
        # Many different instruments are individually isotropic. At every
        # refit angle their normal equations are scalar multiples of I.
        eye = np.eye(k)
        isotropic = all(np.array_equal(g, g[:, :1, :1] * eye) for g in (ff, aa, fa))
        packed.append((indices, np.asarray(columns), bf, ba, ff, aa, fa, grid, isotropic))
    return packed, offset


def _draw_blocks(cache, draws, seed, count, block):
    """Cap working memory. Small normal arrays are shared by successive candidates."""
    key = (draws, seed, count)
    normal_cache = cache.get("normals")
    if normal_cache is not None and normal_cache[0] == key:
        for start in range(0, draws, block):
            yield normal_cache[1][start:start + block]
        return

    rng = random.Random(seed)

    def sample(n):
        return np.fromiter((rng.gauss(0.0, 1.0) for _ in range(n * count)),
                           dtype=float, count=n * count).reshape(n, count)

    if draws * count <= 500_000 and seed is not None:
        normals = sample(draws)
        cache["normals"] = key, normals
        for start in range(0, draws, block):
            yield normals[start:start + block]
    else:
        for start in range(0, draws, block):
            yield sample(min(draws - start, block))


def _refit_cost(angles, parts):
    """Cost at a different angle for each draw; all fixed-size solves are batched."""
    p, q = np.sin(angles)[:, None], np.cos(angles)[:, None]
    pp, pq, qq = p * p, p * q, q * q
    total = np.zeros(len(angles))
    for bf_z, ba_z, zd, bf, ba, ff, aa, fa, isotropic in parts:
        b = p[:, :, None] * bf_z + q[:, :, None] * ba_z
        if isotropic:
            g = pp * ff[:, 0, 0] + pq * fa[:, 0, 0] + qq * aa[:, 0, 0]
            coefficients = b / g[..., None]
        else:
            g = (pp[:, :, None, None] * ff + pq[:, :, None, None] * fa
                 + qq[:, :, None, None] * aa)
            coefficients = np.linalg.solve(g, b[..., None])[..., 0]
        fit = (p[:, :, None] * np.einsum("drk,rkt->drt", coefficients, bf)
               + q[:, :, None] * np.einsum("drk,rkt->drt", coefficients, ba))
        residual = zd - fit
        total += np.einsum("drt,drt->d", residual, residual)
    return total


def _batch_hits(normals, prepared, angles, threshold, candidate, curvature):
    k0 = np.einsum("dk,dk->d", normals, normals)
    active = k0 >= threshold
    if not np.any(active):
        return 0
    normals, k0 = normals[active], k0[active]
    costs = np.zeros((len(k0), len(angles)))
    parts = []
    for columns, base, perp, bf, ba, ff, aa, fa, grid, isotropic in prepared:
        zd = base + np.einsum("drk,rkt->drt", normals[:, columns], perp)
        energy = np.einsum("drt,drt->dr", zd, zd)
        projected = np.einsum("drt,rgkt->drgk", zd, grid)
        fitted = np.einsum("drgk,drgk->drg", projected, projected)
        residual = np.maximum(energy[:, :, None] - fitted, 0.0)
        if np.max(energy) > 1e8:
            d, r, g = np.nonzero((energy[:, :, None] > 1e8) & (residual < 1e-6 * energy[:, :, None]))
            error = zd[d, r] - np.einsum("ik,ikt->it", projected[d, r, g], grid[r, g])
            residual[d, r, g] = np.einsum("it,it->i", error, error)
        costs += residual.sum(axis=1)
        parts.append((np.einsum("drt,rkt->drk", zd, bf),
                      np.einsum("drt,rkt->drk", zd, ba), zd, bf, ba, ff, aa, fa, isotropic))

    best_i = costs.argmin(axis=1)
    best = costs[np.arange(len(costs)), best_i]
    hits = k0 - np.minimum(best, k0) >= threshold
    count = int(hits.sum())
    if hits.all():
        return count
    best_i = best_i[~hits]
    k0 = k0[~hits]
    parts = _subset(parts, ~hits)
    step = angles[1] - angles[0]
    radius = np.minimum(step, 2 * np.sqrt(k0 / curvature)) if curvature > 0 else np.full(len(k0), step)
    local = _polish(np.maximum(0., candidate - radius), np.minimum(angles[-1], candidate + radius), parts)
    local_hits = k0 - local >= threshold
    count += int(local_hits.sum())
    if local_hits.all():
        return count
    best_i = best_i[~local_hits]
    lo = np.maximum(0.0, angles[best_i] - step)
    hi = np.minimum(angles[-1], angles[best_i] + step)
    coarse = _polish(lo, hi, _subset(parts, ~local_hits))
    return count + int((k0[~local_hits] - coarse >= threshold).sum())


def _subset(parts, mask):
    return [(bf_z[mask], ba_z[mask], zd[mask], *fixed)
            for bf_z, ba_z, zd, *fixed in parts]


def _polish(lo, hi, parts):
    ratio = (math.sqrt(5.0) - 1.0) / 2
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc, fd = _refit_cost(c, parts), _refit_cost(d, parts)
    for _ in range(14):
        left = fc < fd
        lo, hi = np.where(left, lo, c), np.where(left, d, hi)
        c, d = np.where(left, hi - ratio * (hi - lo), d), np.where(left, c, lo + ratio * (hi - lo))
        trial = _refit_cost(np.where(left, c, d), parts)
        fc, fd = np.where(left, trial, fd), np.where(left, fc, trial)
    return np.minimum(np.minimum(fc, fd), _refit_cost(0.5 * (lo + hi), parts))


def batched_tail(cache, term_prep, observed, draws, seed, candidate, curvature):
    """The same finite-draw tail, with the expensive projections in array loops."""
    if "packed" not in cache:
        cache["packed"] = _geometry(cache)
    groups, count = cache["packed"]
    prepared = []
    for indices, columns, *fixed in groups:
        base = np.asarray([term_prep[i][2] for i in indices])
        perp = np.asarray([term_prep[i][3] for i in indices])
        prepared.append((columns, base, perp, *fixed))
    angles = np.asarray(cache["grid_phis"])
    # Largest temporary has (draws, readings, grid, k) entries.
    block = max(1, min(draws, 500_000 // (count * len(angles))))
    threshold = observed - 1e-9 * max(observed, 1.0)
    hits = sum(_batch_hits(v, prepared, angles, threshold, candidate, curvature)
               for v in _draw_blocks(cache, draws, seed, count, block))
    return (1.0 + hits) / (1.0 + draws)
