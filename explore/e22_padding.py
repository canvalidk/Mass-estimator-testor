"""Absolute-cost padding transfer and an exact-fit heterogeneous evaluation.

The transfer accepts covered continuous bulk and face cutoffs. The diagonal
evaluator computes these on perfectly agreeing data. General numerical
optimization of the regularized conditional cutoff is outside this module.
"""
import math
from dataclasses import dataclass
from functools import lru_cache

from scipy.special import betaincinv, ndtri


def resolution(alpha):
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    return float(ndtri(alpha / 2)) ** 2


def strict_level(alpha, tau):
    if not 0 < alpha < 1 or not 0 < tau < 1:
        raise ValueError("alpha and tau must lie in (0, 1)")
    return alpha * (1 - tau) / 2


@dataclass(frozen=True)
class PaddingTransfer:
    cutoff: float
    face_bounds: tuple
    boundary_lift: float
    bulk_cutoff: float
    full_level_weight: float
    switch_ratio: float


def transfer_cutoff(dimensions, energies, face_cutoffs, *, minimum, maximum,
                    full_bulk, strict_bulk, alpha=.05, tau=.5):
    """Return the transferred cap, given one delete-block cap per block.

    full_bulk uses alpha and strict_bulk uses strict_level(alpha, tau).
    face_cutoffs use alpha and are clipped to each subset's physical maximum.
    All caps are absolute costs. Dimensions are retained signal dimensions.
    """
    dims, energies, faces = map(tuple, (dimensions, energies, face_cutoffs))
    n = len(dims)
    if n < 2 or len(energies) != n or len(faces) != n:
        raise ValueError("one dimension, energy and face cap required per block")
    if any(not isinstance(k, int) or k < 1 for k in dims):
        raise ValueError("block dimensions must be positive integers")
    if any(not math.isfinite(x) or x < 0 for x in
           (*energies, *faces, minimum, maximum, full_bulk, strict_bulk)):
        raise ValueError("energies and costs must be finite and nonnegative")
    if minimum > maximum:
        raise ValueError("minimum exceeds maximum")
    eta = strict_level(alpha, tau)
    dimension = sum(dims)
    b2 = tuple(float(betaincinv(k, dimension-k, tau/n)) for k in dims)
    radial_fraction = float(betaincinv(dimension/2, dimension/2, eta))
    if min(*b2, radial_fraction) <= 0:
        raise ArithmeticError("padding quantile below floating-point range")
    switch_ratio = (2 + math.sqrt(max(b2)))**2 / radial_fraction
    bounds = tuple(max(cap + energy, energy / fraction)
                   for cap, energy, fraction in zip(faces, energies, b2))
    smallest = min(energies)
    if smallest == 0:
        lift = faces[energies.index(0)]
    else:
        weights = [smallest / energy for energy in energies]
        lift = math.exp(-smallest) * math.fsum(
            w * cap for w, cap in zip(weights, faces)) / math.fsum(weights)
    strict = max(full_bulk, strict_bulk)
    weight = min(1., max(0., smallest / strict / switch_ratio - 1)) if strict else 0.
    bulk = (1-weight)*strict + weight*full_bulk
    cutoff = min(maximum, max(minimum + resolution(alpha), lift, min(bulk, *bounds)))
    return PaddingTransfer(cutoff, bounds, lift, bulk, weight, switch_ratio)


def aligned_diagonal_cap(blocks, *, alpha=.05, tau=.5):
    """Exact-fit branch for diagonal instruments, all readings F=a.

    A block is a sequence of (common reading, force variance, acceleration
    variance) triples. The scalar and vector cases use the same transfer.
    """
    beta = strict_level(alpha, tau)
    blocks = tuple(tuple(tuple(row) for row in block) for block in blocks)
    if any(not block for block in blocks):
        raise ValueError("every listed block must have positive dimension")
    force_endpoint, accel_endpoint = [], []
    for block in blocks:
        for value, vf, va in block:
            if not all(map(math.isfinite, (value, vf, va))) or min(vf, va) <= 0:
                raise ValueError("finite readings and positive variances required")
        force_endpoint.append(math.fsum(value**2 / vf for value, vf, va in block))
        accel_endpoint.append(math.fsum(value**2 / va for value, vf, va in block))
    energies = [f + a for f, a in zip(force_endpoint, accel_endpoint)]

    @lru_cache(maxsize=None)
    def cutoff(indices):
        maximum = max(math.fsum(force_endpoint[i] for i in indices),
                      math.fsum(accel_endpoint[i] for i in indices))
        dims = [len(blocks[i]) for i in indices]
        if sum(dims) < 2:
            return maximum
        if dims == [1, 1]:
            chance = math.prod(-math.expm1(-energies[i]/2) for i in indices)
            return min(maximum, resolution(alpha)/chance) if chance else maximum
        full = min(maximum, resolution(alpha))
        if len(dims) == 1:
            return full
        faces = [cutoff(tuple(j for j in indices if j != i)) for i in indices]
        return transfer_cutoff(
            dims, [energies[i] for i in indices], faces, minimum=0., maximum=maximum,
            full_bulk=full, strict_bulk=min(maximum, resolution(beta)),
            alpha=alpha, tau=tau).cutoff

    return cutoff(tuple(range(len(blocks))))
