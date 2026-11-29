"""Invert a physical mass rise using the transverse scatter of one channel profile.

Research reference for e20_transverse_rise.md. Inputs are paired coordinates
with a common 2x2 covariance in (force, acceleration) order. The mass set is
inverted on the continuous closed physical arc.
"""
from dataclasses import dataclass
import math
import operator

import numpy as np
from scipy.special import betaincinv, gammainc

from explore.e20_fractional_rise import fractional_cutoff, fractional_log_odds
from explore.e20_gaussian_rise import gaussian_rise_cutoff


@dataclass(frozen=True)
class RiseSet:
    intervals: tuple
    physical_minimum: float
    transverse_scatter: float
    rise_allowance: float
    effective_count: float | None = None


def _counted_allowance(samples, reading_dimensions, scatter, alpha):
    """Count complete physical readings, then bound the radial and Student rises."""
    try:
        dimensions = tuple(operator.index(k) for k in reading_dimensions)
    except TypeError as exc:
        raise ValueError("reading dimensions must be positive integers") from exc
    if any(k < 1 for k in dimensions) or sum(dimensions) != len(samples):
        raise ValueError("positive reading dimensions must sum to the coordinate count")
    counts = []
    start = 0
    for k in dimensions:
        block = samples[start:start + k]
        energy = np.sum(block * block)
        counts.append(k * gammainc(k, energy / 2))
        start += k
    count = math.fsum(counts)
    if count <= 1:
        return math.inf, count

    df = count - 1
    # If F has the F(1,df) law, df/(df+F) is Beta(df/2,1/2).
    lower = betaincinv(df / 2, .5, alpha)
    if lower == 0:
        return math.inf, count
    upper = betaincinv(.5, df / 2, 1 - alpha) if lower > .5 else 1 - lower
    floor = df * upper / lower
    if scatter == 0 or not math.isfinite(floor):
        return floor, count
    log_radial = math.log(scatter) + fractional_log_odds(count, alpha)
    radial = math.exp(log_radial) if log_radial < math.log(np.finfo(float).max) else math.inf
    return max(floor, radial), count


def _endpoint_intervals(force, acceleration, corr, unit_ratio, allowance):
    """Solve the cost increment in the physical mass ratio at a boundary best.

    At least one endpoint increment is exactly zero. Keep it that way before
    adding the allowance, since it may be far below one ulp of the raw cost.
    """
    cost_difference = (force - acceleration) @ (force + acceleration)
    if cost_difference >= 0:  # Best at infinity.
        left, far = cost_difference, 0.0
        middle = 2 * (acceleration @ (corr * acceleration - force))
    else:                     # Best at zero.
        left, far = 0.0, -cost_difference
        middle = 2 * (force @ (corr * force - acceleration))

    # Keep a*x²+b*x+c <= 0 for x=m/unit_ratio.
    scale = max(left, far, abs(middle), allowance)
    a = (far - allowance) / scale
    b = (middle + 2 * corr * allowance) / scale
    c = (left - allowance) / scale
    full = ((0.0, math.inf),)
    if a == 0:
        if b == 0:
            return full  # At a boundary best the constant cannot be positive here.
        root = -c / b
        if b > 0:
            # The leading coefficient vanishes: infinity is exactly on the cut.
            return ((0.0, unit_ratio * max(0.0, root)), (math.inf, math.inf))
        return ((unit_ratio * max(0.0, root), math.inf),)
    disc = b*b - 4*a*c
    if disc <= 0:
        return full  # No distinct crossings with a minimum endpoint inside.
    q = -0.5 * (b + math.copysign(math.sqrt(disc), b))
    low, high = sorted((q / a, c / q))
    if a > 0:
        return ((unit_ratio * max(0.0, low), unit_ratio * high),)
    if high <= 0:
        return full
    right_interval = (unit_ratio * high, math.inf)
    if low < 0:
        return (right_interval,)
    return ((0.0, unit_ratio * low), right_interval)


def transverse_rise_set(force, acceleration, covariance, *, alpha=0.05, reading_dimensions=None):
    """Return closed mass intervals and costs in squared declared-noise units.

    Coordinates may be paired scalar readings or the spatial coordinates of a
    vector reading after removing a common spatial covariance. By default use
    the fixed-dimension Gaussian benchmark. Supplying the ordered dimensions
    of the physical readings selects the zero-neutral count / Student variant.
    """
    force = np.asarray(force, dtype=float)
    acceleration = np.asarray(acceleration, dtype=float)
    cov = np.asarray(covariance, dtype=float)
    if force.ndim != 1 or not force.size or force.shape != acceleration.shape:
        raise ValueError("force and acceleration must be nonempty paired vectors")
    if not (np.isfinite(force).all() and np.isfinite(acceleration).all()):
        raise ValueError("readings must be finite")
    if cov.shape != (2, 2) or not np.isfinite(cov).all() or not np.array_equal(cov, cov.T):
        raise ValueError("covariance must be a finite symmetric 2x2 matrix")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    try:
        chol = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as exc:
        raise ValueError("covariance must be positive definite") from exc

    samples = np.linalg.solve(chol, np.stack([force, acceleration])).T
    if not np.isfinite(samples).all():
        raise ValueError("whitened readings exceed floating-point range")
    # In whitened (F,a) coordinates measure angles from the a axis toward F.
    end = math.atan2(chol[1, 1], -chol[1, 0])
    unit_ratio = chol[0, 0] / math.sqrt(cov[1, 1])
    _, singular, axes = np.linalg.svd(samples, full_matrices=False)
    if singular[0] > math.sqrt(np.finfo(float).max):
        raise ValueError("squared whitened singular value exceeds floating-point range")
    scatter = singular[1]**2 if force.size > 1 else 0.0
    small = singular[1] if force.size > 1 else 0.0
    gap = (singular[0] - small) * (singular[0] + small)
    axis = math.atan2(axes[0, 0], axes[0, 1]) % math.pi
    min_fraction = (0.0 if axis <= end else
                    min(math.sin(axis)**2, math.sin(end - axis)**2))
    minimum = scatter + gap * min_fraction
    full = ((0.0, math.inf),)
    count = None
    if reading_dimensions is not None:
        allowance, count = _counted_allowance(samples, reading_dimensions, scatter, alpha)
    elif force.size == 1:
        return RiseSet(full, minimum, scatter, math.inf)
    else:
        fraction = fractional_cutoff(force.size, alpha)
        if fraction == 1:  # The reference quantile rounded to the limiting endpoint.
            return RiseSet(full, minimum, scatter, math.inf)
        radial_allowance = scatter * fraction / (1 - fraction)
        allowance = max(gaussian_rise_cutoff(force.size, alpha), radial_allowance)
    if gap == 0 or allowance >= gap:
        return RiseSet(full, minimum, scatter, allowance, count)
    if axis > end:
        force_std, accel_std = np.sqrt(np.diag(cov))
        intervals = _endpoint_intervals(force / force_std, acceleration / accel_std,
                                        chol[1, 0] / accel_std, unit_ratio, allowance)
        return RiseSet(intervals, minimum, scatter, allowance, count)

    half_angle = math.asin(math.sqrt(allowance / gap))

    def mass(angle):
        if angle <= 0:
            return 0.0
        if angle >= end:
            return math.inf
        return unit_ratio * math.sin(angle) / math.sin(end - angle)

    intervals = []
    for center in (axis - math.pi, axis, axis + math.pi):
        left = max(0.0, center - half_angle)
        right = min(end, center + half_angle)
        if left <= right:
            intervals.append((mass(left), mass(right)))
    return RiseSet(tuple(intervals), minimum, scatter, allowance, count)
