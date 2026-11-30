"""Padding-neutral absolute cost bound for three scalar force/acceleration readings."""
from dataclasses import dataclass
import math

import numpy as np

from explore.e20_heterogeneous_determinant import determinant_rise_set
from explore.e20_three_scalar_cover import _singleton_maximum


@dataclass(frozen=True)
class PaddingCap:
    """Costs indexed by the omitted row are ordered 0, 1, 2."""

    absolute_cap: float
    face_caps: tuple[float, float, float]
    bulk_cap: float
    pair_caps: tuple[float, float, float]
    singleton_maxima: tuple[float, float, float]
    energies: tuple[float, float, float]
    tube_radius: float
    boundary_cap: float


def three_scalar_padding_cap(force, acceleration, covariances, *, alpha=.05, tau=.5,
                            pool_resolution=False, reserved_budget=0.):
    """Bound the true total physical cost at each global error radius.

    The three pairs each use the full alpha in a neighborhood of their
    zero-padding face. Failure there implies the omitted row has small
    observed energy relative to the unknown shared radius. Its two-dimensional
    projected error density is radially decreasing. This gives the three face
    failures a combined budget of tau*alpha. Away from those faces retain
    the simultaneous pair cover with budget (1-tau)*alpha less any absolute
    budget reserved by the caller for other simultaneous tests. With
    pool_resolution=True, keep the strict joint pair events in the cover
    and leave the global resolution floor to the final mass-set calculation.
    """
    if not 0 < alpha < 1 or not 0 < tau < 1:
        raise ValueError("alpha and tau must both lie in (0, 1)")
    remaining = (1-tau)*alpha
    if not 0 <= reserved_budget <= remaining:
        raise ValueError("reserved_budget must lie between zero and (1-tau)*alpha")
    f, a, cov = (np.asarray(values, dtype=float)
                 for values in (force, acceleration, covariances))
    if f.shape != (3,) or a.shape != (3,) or cov.shape != (3, 2, 2):
        raise ValueError("expected three scalar readings and three 2x2 covariances")
    if not (np.isfinite(f).all() and np.isfinite(a).all() and np.isfinite(cov).all()):
        raise ValueError("expected finite readings and covariance entries")
    maxima = tuple(_singleton_maximum(f[i], a[i], cov[i]) for i in range(3))
    white = np.linalg.solve(np.linalg.cholesky(cov), np.column_stack((f, a))[..., None])[..., 0]
    energies = tuple(float(np.dot(row, row)) for row in white)
    if not math.isfinite(sum(energies)):
        raise ValueError("whitened energy exceeds floating-point range")

    # P(||two shell coordinates||²/R² <= s) = 2s-s² on the six-dimensional
    # error sphere. A translated disk has probability at most as large.
    share = tau/3
    radius_squared = share / (1 + math.sqrt(1-share))
    bulk_share = (remaining-reserved_budget)/3

    pair_caps, face_caps, bulk_pairs = [], [], []
    for k in range(3):
        pair = [i for i in range(3) if i != k]
        i, j = pair
        if (f[i] == 0 and a[i] == 0) or (f[j] == 0 and a[j] == 0):
            # A pair with only one occupied scalar row retains its entire ray.
            pair_cap = bulk_pair = maxima[i] + maxima[j]
        else:
            inputs = (f[pair], a[pair], cov[pair])
            full = determinant_rise_set(*inputs, alpha=alpha, preserve_common=True)
            pair_max = full.physical_maximum
            pair_cap = min(pair_max, full.physical_minimum + full.rise_allowance)
            bulk_pair = pair_max
            if bulk_share > 0 and (pool_resolution or pair_cap < pair_max):
                simultaneous = determinant_rise_set(*inputs, alpha=bulk_share, preserve_common=True)
                simultaneous_cap = min(pair_max, simultaneous.physical_minimum + simultaneous.rise_allowance)
                if pool_resolution:
                    # Both bounds contain every pass of the same strict
                    # pairwise reference event. As either row fades the
                    # confirmation goes to zero and the cap returns to A'.
                    analytic_cap = min(simultaneous_cap, max(simultaneous.physical_minimum,
                                                              simultaneous.angular_cost_cap))
                    r = simultaneous.confirmation_probability
                    bulk_pair = (1-r)*simultaneous_cap + r*analytic_cap
                else:
                    # Nesting the two cutoffs recovers the full-share pair
                    # on each padding face without assuming nesting in alpha.
                    bulk_pair = max(pair_cap, simultaneous_cap)
        pair_caps.append(pair_cap)
        bulk_pairs.append(bulk_pair)
        gate = 0.
        if energies[k] > 0:
            gate = energies[k] / radius_squared if radius_squared else math.inf
        face_caps.append(max(pair_cap + maxima[k], gate))

    # Cover all three rows by singletons, by one pair and one singleton,
    # or by taking one half of each of the three simultaneous pair bounds.
    covers = [math.fsum(maxima), math.fsum(x/2 for x in bulk_pairs)]
    covers.extend(cost + maximum for cost, maximum in zip(bulk_pairs, maxima))
    bulk_cap = min(covers)
    boundary_cap = max(math.exp(-energy/2)*cost for energy, cost in zip(energies, pair_caps))
    if pool_resolution:
        # This lower bound becomes the full pair cap on its padding face.
        # Away from zero it decays with the omitted row's declared energy.
        bulk_cap = max(bulk_cap, boundary_cap)
    return PaddingCap(min(bulk_cap, *face_caps), tuple(face_caps), bulk_cap,
                      tuple(pair_caps), maxima, energies, math.sqrt(radius_squared), boundary_cap)
