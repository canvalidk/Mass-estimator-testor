"""Physical-rise certificate for two scalar readings with arbitrary channel covariances."""
import math
from dataclasses import dataclass

import numpy as np
from scipy.special import ndtri_exp

from explore.e20_heterogeneous_cost import _fraction, heterogeneous_cost
from explore.e20_heterogeneous_angular_cap import angular_rise_cap
from explore.e20_heterogeneous_radius import _common_epsilon, _shape_distance, scalar_radial_multiplier
from explore.e20_fractional_rise import fractional_log_odds


@dataclass(frozen=True)
class DeterminantRise:
    """Final rise set and diagnostics.

    angular_cost_cap is the analytic bound on a joint reference pass before
    the optional cellwise refinement or the resolution and common allowances.
    physical_minimum + rise_allowance is the final reported cost threshold.
    """
    intervals: tuple
    physical_minimum: float
    rise_allowance: float
    angular_cost_cap: float
    confirmation_probability: float
    line_minimum: float
    effective_count: float
    physical_maximum: float


def determinant_rise_set(force, acceleration, covariances, *, alpha=.05, preserve_common=False):
    """Invert the two-stage determinant bound on the closed physical ray.

    Each row supplies a force, an acceleration and an SPD 2x2 covariance.
    The guarantee is for a shared spherical error in declared noise units.
    With preserve_common, use the combined transfer that continuously recovers
    the previous conditional-rise comparison when the profiles coincide.
    """
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    profile = heterogeneous_cost(force, acceleration, covariances)
    rows = np.column_stack((force, acceleration))
    covs = np.asarray(covariances, dtype=float)
    cholesky = np.linalg.cholesky(covs)
    white = np.linalg.solve(cholesky, np.asarray(rows, dtype=float)[..., None])[..., 0]
    energies = np.sum(white**2, axis=1)
    energy = float(sum(energies))
    if not math.isfinite(energy):
        raise ValueError("whitened energy exceeds floating-point range")
    reading_probabilities = -np.expm1(-energies/2)
    confirmation = float(np.prod(reading_probabilities))
    count = float(np.sum(reading_probabilities))
    best = profile.physical_minimum
    if confirmation == 0:
        return DeterminantRise(((0., math.inf),), best, math.inf, energy, 0.,
                               profile.line_minimum, count, profile.physical_maximum)

    # A determinant evaluated on rounded whitened rows can manufacture
    # transverse scatter on exactly coherent data. Cancel in the raw inputs.
    f1, f2 = (_fraction(x) for x in force)
    a1, a2 = (_fraction(x) for x in acceleration)
    determinant = abs(f1*a2 - f2*a1)
    log_kappa = _shape_distance(covariances)
    radial_share = alpha/4
    if radial_share == 0:
        # The declared split is below floating-point resolution.
        return DeterminantRise(((0., math.inf),), best, math.inf, energy,
                               confirmation, profile.line_minimum, count, profile.physical_maximum)
    angular_share = alpha - radial_share
    delta = math.sin(math.pi * angular_share/2)
    log_delta = math.log(delta)
    log_universal = 3*math.log(math.sin(math.pi/4 * angular_share)) - math.log(8*math.sqrt(2))
    log_angular_odds = math.log1p(-delta**2) - 2*log_delta
    explained = max(0., energy - best)
    anchor = 0.
    hill_share = radial_share
    radial_cap = math.inf
    if preserve_common:
        # The allocations depend only on the declared shapes. At equal shapes
        # the full radial share returns to the calibrated common scatter test.
        transfer_range = math.sqrt(radial_share) * _common_epsilon(radial_share)
        distortion = math.tanh(log_kappa/4)
        hill_fraction = (min(1., distortion/transfer_range) if transfer_range > 0
                         else float(distortion > 0))
        hill_share = radial_share * hill_fraction
        transverse_share = radial_share * (1 - hill_fraction)
        scatter = profile.line_minimum
        largest_rise = max(0., profile.line_maximum - best)
        radial_cap = largest_rise
        if transverse_share > 0 and scatter == 0:
            radial_cap = 0.
        elif transverse_share > 0:
            radial_cap = min(radial_cap, scalar_radial_multiplier(covs, transverse_share) * scatter)
        common_odds = fractional_log_odds(2, radial_share)
        anchor = min(largest_rise, _scaled_scatter(scatter, common_odds))
        gap = explained - best - anchor
        if gap > 0:
            anchor = min(anchor, _scaled_scatter(best, log_angular_odds) * (explained/gap))

    if not determinant:
        cap = 0.
    else:
        # P = |det(raw rows)| sqrt(kappa) / (det Sigma1 det Sigma2)^(1/4).
        log_determinant = math.log(determinant.numerator) - math.log(determinant.denominator)
        log_scale = .5*sum(math.log(x) for chol in cholesky for x in chol.diagonal())
        log_p = log_determinant + .5*log_kappa - log_scale
        # The single final rise already restores every minimum. It can use
        # the calibrated absolute hill directly. Keep the relative hill in
        # the standalone two-stage experiment for comparison.
        hill_gap = hill_share * (energy if preserve_common else explained)
        denominator = max(hill_gap, explained - radial_cap)
        cap = min(energy - hill_gap, best + radial_cap)
        # Use logs so a conservative bound larger than floating-point range
        # never needs to be formed. Keep the hill gap without E-cap cancellation.
        log_shear = (-math.inf if log_kappa == 0 else
                     log_kappa + math.log(-math.expm1(-log_kappa)) - math.log(2))
        for _ in range(2):
            if cap <= 0 or denominator <= 0:
                break
            log_near = float(np.logaddexp(log_p, log_shear + math.log(cap))) - log_delta
            log_ratio = log_shear + .5 * (math.log(cap)-math.log(denominator))
            log_cosine_bound = log_universal
            if log_ratio < 0:
                ratio = math.exp(log_ratio)
                if ratio + delta < 1:
                    slope = math.sqrt(1-(delta+ratio)**2) - 2*ratio
                    near_cosine = min(delta, math.pi * angular_share/2 * slope)
                    if near_cosine > 0:
                        log_cosine_bound = max(log_cosine_bound, math.log(near_cosine))
            log_product = 2*min(log_p-log_cosine_bound, log_near)
            log_bound = log_product - math.log(denominator)
            if preserve_common and denominator > best:
                # Also use the rise form J*(H0-best-J) <= T-best*H0.
                # T is an upper bound for K*H on the same angular event.
                # Divide by H0 first to avoid forming products of squared costs.
                log_scaled = log_product - math.log(explained)
                if log_scaled < math.log(np.finfo(float).max):
                    # A positive numerator as the denominator goes to zero
                    # joins the inactive bound continuously. At matched
                    # shapes the added slack is precisely the old rise test.
                    diff = max(_scaled_scatter(best, log_angular_odds),
                               math.exp(log_scaled)-best)
                    cap_from_rise = best + diff / ((denominator-best)/explained)
                    if cap_from_rise <= 0.:
                        cap = 0.
                        break
                    log_bound = min(log_bound, math.log(cap_from_rise))
            if log_bound < math.log(cap):
                cap = math.exp(log_bound)
                denominator = energy - cap
    floor = float(ndtri_exp(math.log(alpha) - math.log(2)))**2 / confirmation
    angular_rise = max(0., cap-best)
    if preserve_common and angular_rise > max(floor, anchor):
        # Both bounds enclose the same conditional-acceptance event. Taking
        # their minimum does not consume an additional error share.
        orbit_cap = angular_rise_cap(force, acceleration, covs, profile, angular_share,
                                    mass_cells=4096, redraw_cells=4096)
        angular_rise = min(angular_rise, orbit_cap)
    allowance = max(angular_rise, floor, anchor)
    if allowance >= profile.physical_maximum-best:
        intervals = ((0., math.inf),)
    else:
        intervals = heterogeneous_cost(force, acceleration, covariances, rise=allowance).intervals
    return DeterminantRise(intervals, best, allowance, cap, confirmation,
                           profile.line_minimum, count, profile.physical_maximum)


def _scaled_scatter(scatter, log_odds):
    if scatter == 0:
        return 0.
    log_value = math.log(scatter) + log_odds
    return math.exp(log_value) if log_value < math.log(np.finfo(float).max) else math.inf
