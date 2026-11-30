"""Invert a physical mass rise using the transverse scatter of one channel profile.

Research reference for e20_transverse_rise.md. Inputs are paired coordinates
with a common 2x2 covariance or two scalar readings with their own 2x2
covariances, all in (force, acceleration) order. The mass set is inverted on
the continuous closed physical arc.
"""
from dataclasses import dataclass
import math
import operator

import numpy as np
from scipy.special import betainccinv, betaincinv, gammainc, ndtri_exp

from explore.e20_fractional_rise import fractional_cutoff, fractional_log_odds
from explore.e20_gaussian_rise import gaussian_rise_cutoff
from explore.e20_heterogeneous_determinant import determinant_rise_set
from explore.e20_heterogeneous_cost import scalar_cost_profile
from explore.e20_padding_transfer import three_scalar_padding_cap
from explore.e20_three_radial_transfer import three_radial_multiplier, three_radial_share, three_shape_distortion
from explore.e20_three_angular_strip import three_strip_cap, three_strip_shares


@dataclass(frozen=True)
class RiseSet:
    intervals: tuple
    physical_minimum: float
    transverse_scatter: float
    rise_allowance: float
    effective_count: float | None = None
    confirmation_probability: float | None = None
    radial_dimension: float | None = None


def _reading_dimensions(reading_dimensions, size):
    try:
        dimensions = tuple(operator.index(k) for k in reading_dimensions)
    except TypeError as exc:
        raise ValueError("reading dimensions must be positive integers") from exc
    if any(k < 1 for k in dimensions) or sum(dimensions) != size:
        raise ValueError("positive reading dimensions must sum to the coordinate count")
    return dimensions


def _reading_probabilities(samples, reading_dimensions):
    """Gaussian noise-energy comparisons, one per complete physical reading."""
    dimensions = _reading_dimensions(reading_dimensions, len(samples))
    probabilities = []
    start = 0
    for k in dimensions:
        block = samples[start:start + k]
        half_energy = np.sum((.5 * block) * block)
        probabilities.append((k, float(gammainc(k, half_energy))))
        start += k
    return probabilities


def _confirmation_moments(probabilities):
    """Accumulate P(D>=2) and E[D | D>=2] without subtracting nearly equal CDFs."""
    zero, one, confirmed, moment = 1., 0., 0., 0.
    for dimension, chance in probabilities:
        # Previously confirmed rows stay confirmed. Unconfirmed outcomes can
        # cross into D>=2 from one, and from zero for a vector reading.
        from_one = chance * one
        from_zero = chance * zero if dimension > 1 else 0.
        moment += (dimension * chance * confirmed
                   + (dimension + 1) * from_one + dimension * from_zero)
        confirmed += from_one + from_zero
        one = (1 - chance) * one + (chance * zero if dimension == 1 else 0.)
        zero *= 1 - chance
    if confirmed == 0:
        return 0., None
    maximum = sum(k for k, _ in probabilities)
    return min(1., confirmed), min(maximum, max(2., moment / confirmed))


def _radial_allowance(scatter, dimension, alpha):
    if scatter == 0:
        return 0.
    log_radial = math.log(scatter) + fractional_log_odds(dimension, alpha)
    return math.exp(log_radial) if log_radial < math.log(np.finfo(float).max) else math.inf


def _conditional_rise_allowance(scatter, maximum_eigenvalue, best, dimension, alpha):
    """Bound the intersection of two radius-valid rise tests by one rise cutoff."""
    global_share = alpha / 4
    cap = min(_radial_allowance(scatter, dimension, global_share),
              max(0., maximum_eigenvalue - best))
    if cap == 0:
        return 0.
    explained_at_best = (maximum_eigenvalue - best) + scatter
    # The inequality J*(H_best-best-J) <= beta_odds*best*H_best
    # holds on the conditional reference event. Replacing J by its upper
    # bound only in the decreasing factor produces a continuous allowance.
    if explained_at_best <= best or explained_at_best - best <= cap:
        return cap
    remaining = (explained_at_best - best - cap) / explained_at_best
    conditional_share = alpha - global_share
    shape = (dimension - 1) / 2
    complement = betaincinv(shape, .5, conditional_share)
    if complement == 0:
        return cap
    quantile = betainccinv(.5, shape, conditional_share)
    return min(cap, best * (quantile / complement) / remaining)


def _counted_allowance(count, scatter, alpha):
    if count <= 1:
        return math.inf

    df = count - 1
    # If F has the F(1,df) law, df/(df+F) is Beta(df/2,1/2).
    lower = betaincinv(df / 2, .5, alpha)
    if lower == 0:
        return math.inf
    upper = betaincinv(.5, df / 2, 1 - alpha) if lower > .5 else 1 - lower
    floor = df * upper / lower
    if scatter == 0 or not math.isfinite(floor):
        return floor
    return max(floor, _radial_allowance(scatter, count, alpha))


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


def three_scalar_rise_set(force, acceleration, covariances, *, alpha=.05, tau=.5):
    """Invert the padding transfer on three scalar instruments at a fixed split."""
    if not 0 < alpha < 1 or not 0 < tau < 1:
        raise ValueError("alpha and tau must lie in (0, 1)")
    bulk_budget = alpha*(1-tau)
    radial_budget = three_radial_share(covariances, bulk_budget) if bulk_budget else 0.
    strip_budget = .5*(bulk_budget-radial_budget)
    shares = three_strip_shares(covariances, strip_budget) if strip_budget else (0.,)*3
    cap = three_scalar_padding_cap(force, acceleration, covariances, alpha=alpha, tau=tau,
                                   pool_resolution=True, reserved_budget=radial_budget+math.fsum(shares))
    # At an exact zero evaluate the equivalent two-row rise directly. This
    # preserves tiny increments that cannot be added to a large absolute cost
    # in floating point. The cap calculation already validated all three rows.
    empty = (np.asarray(force) == 0) & (np.asarray(acceleration) == 0)
    if empty.any():
        pair = np.delete(np.arange(3), np.flatnonzero(empty)[0])
        return transverse_rise_set(np.asarray(force)[pair], np.asarray(acceleration)[pair],
                                   np.asarray(covariances)[pair], alpha=alpha,
                                   reading_dimensions=(1, 1), precision="conditional-rise")
    profile = scalar_cost_profile(force, acceleration, covariances)
    probabilities = [(1, -math.expm1(-energy/2)) for energy in cap.energies]
    count = math.fsum(chance for _, chance in probabilities)
    confirmed, _ = _confirmation_moments(probabilities)
    floor = (float(ndtri_exp(math.log(alpha)-math.log(2)))**2 / confirmed
             if confirmed > 0 else math.inf)
    rise = cap.absolute_cap - profile.physical_minimum
    if radial_budget:
        multiplier = three_radial_multiplier(covariances, radial_budget)
        if math.isfinite(multiplier) and math.isfinite(floor):
            # When the transferred multiplier diverges at a finite shape
            # mismatch, its constraint must disappear even on collinear data.
            distortion = three_shape_distortion(covariances)
            radial_rise = multiplier * (profile.line_minimum + distortion**2 * floor)
            rise = min(rise, max(radial_rise, cap.boundary_cap-profile.physical_minimum))
    if any(shares):
        strip = three_strip_cap(force, acceleration, covariances, shares)
        rise = min(rise, max(strip, cap.boundary_cap)-profile.physical_minimum)
    allowance = max(floor, rise)
    intervals = ((0., math.inf),)
    if allowance < profile.physical_maximum-profile.physical_minimum:
        intervals = scalar_cost_profile(force, acceleration, covariances, rise=allowance).intervals
    return RiseSet(intervals, profile.physical_minimum, profile.line_minimum, allowance,
                   count, confirmed)


def transverse_rise_set(force, acceleration, covariance, *, alpha=0.05, reading_dimensions=None,
                        precision=None):
    """Return closed mass intervals and costs in squared declared-noise units.

    Coordinates may be paired scalar readings or the spatial coordinates of a
    vector reading after removing a common spatial covariance. By default use
    the fixed-dimension Gaussian benchmark. Supplying the ordered dimensions
    of the physical readings selects the zero-neutral count / Student variant.
    With dimensions, precision="confirmation" selects the intermediate joint
    quantile, "weighted" selects expected Gaussian rise, and "conditional-rise"
    also uses calibrated conditional directional information in the radial term.
    For two scalar instruments pass covariance=[C1, C2], reading_dimensions=[1, 1]
    and precision="conditional-rise". Here transverse_scatter is the minimum
    residual cost on the full projective line, including negative slopes.
    For the three-scalar comparison use precision="padding-transfer" and
    reading_dimensions=(1,1,1), with a shared covariance or one per row.
    """
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    if precision not in (None, "student", "confirmation", "weighted", "conditional-rise", "padding-transfer"):
        raise ValueError("unknown precision comparison")
    if precision is not None and reading_dimensions is None:
        raise ValueError("this precision comparison requires reading dimensions")
    cov = np.asarray(covariance, dtype=float)
    if precision == "padding-transfer":
        if _reading_dimensions(reading_dimensions, 3) != (1, 1, 1):
            raise ValueError("padding transfer requires three scalar reading dimensions (1, 1, 1)")
        if cov.shape == (2, 2):
            cov = np.broadcast_to(cov, (3, 2, 2))
        return three_scalar_rise_set(force, acceleration, cov, alpha=alpha)
    if cov.ndim == 3:
        if cov.shape != (2, 2, 2) or precision != "conditional-rise":
            raise ValueError('per-reading covariances require two scalar instruments and precision="conditional-rise"')
        if _reading_dimensions(reading_dimensions, 2) != (1, 1):
            raise ValueError("per-reading covariances require two scalar reading dimensions (1, 1)")
        result = determinant_rise_set(force, acceleration, covariance, alpha=alpha, preserve_common=True)
        return RiseSet(intervals=result.intervals, physical_minimum=result.physical_minimum,
                       transverse_scatter=result.line_minimum, rise_allowance=result.rise_allowance,
                       effective_count=result.effective_count, confirmation_probability=result.confirmation_probability,
                       radial_dimension=2. if result.confirmation_probability > 0 else None)
    force = np.asarray(force, dtype=float)
    acceleration = np.asarray(acceleration, dtype=float)
    if force.ndim != 1 or not force.size or force.shape != acceleration.shape:
        raise ValueError("force and acceleration must be nonempty paired vectors")
    if not (np.isfinite(force).all() and np.isfinite(acceleration).all()):
        raise ValueError("readings must be finite")
    if cov.shape != (2, 2) or not np.isfinite(cov).all() or not np.array_equal(cov, cov.T):
        raise ValueError("covariance must be a finite symmetric 2x2 matrix")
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
    count = probability = radial_dimension = None
    if reading_dimensions is not None:
        probabilities = _reading_probabilities(samples, reading_dimensions)
        count = math.fsum(k * chance for k, chance in probabilities)
        if precision in (None, "student"):
            allowance = _counted_allowance(count, scatter, alpha)
        else:
            probability, conditional_count = _confirmation_moments(probabilities)
            allowance = math.inf
            if precision in ("weighted", "conditional-rise") and probability > 0:
                radial_dimension = conditional_count
                floor = float(ndtri_exp(math.log(alpha) - math.log(2)))**2 / probability
                if precision == "conditional-rise":
                    radial = _conditional_rise_allowance(scatter, singular[0]**2, minimum,
                                                         radial_dimension, alpha)
                else:
                    radial = _radial_allowance(scatter, radial_dimension, alpha)
                allowance = max(floor, radial)
            elif precision == "confirmation" and count > 1 and probability > 1 - alpha:
                radial_dimension = count
                tail = (probability - (1 - alpha)) / probability
                floor = float(ndtri_exp(math.log(tail) - math.log(2)))**2
                allowance = max(floor, _radial_allowance(scatter, count, alpha))
    elif force.size == 1:
        return RiseSet(full, minimum, scatter, math.inf)
    else:
        fraction = fractional_cutoff(force.size, alpha)
        if fraction == 1:  # The reference quantile rounded to the limiting endpoint.
            return RiseSet(full, minimum, scatter, math.inf)
        radial_allowance = scatter * fraction / (1 - fraction)
        allowance = max(gaussian_rise_cutoff(force.size, alpha), radial_allowance)
    if gap == 0 or allowance >= gap:
        return RiseSet(full, minimum, scatter, allowance, count, probability, radial_dimension)
    if axis > end:
        force_std, accel_std = np.sqrt(np.diag(cov))
        intervals = _endpoint_intervals(force / force_std, acceleration / accel_std,
                                        chol[1, 0] / accel_std, unit_ratio, allowance)
        return RiseSet(intervals, minimum, scatter, allowance, count, probability, radial_dimension)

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
    return RiseSet(tuple(intervals), minimum, scatter, allowance, count, probability, radial_dimension)
