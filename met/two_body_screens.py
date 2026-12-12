"""Fixed-split statistics from E25 and E26 (T93), for checking proposals.

These are NOT p-values. The two conditional draws and the observation must
use the same along-line energies, weights, screen bounds and trigger cuts.
The caller must refit each profile for each draw. There is no fitted split,
grid maximum, or asserted continuous supremum in this module.
"""
import math

from scipy.special import chdtrc, chdtri, ndtri


def screened_profile(profile, joint, penalty):
    """E25. Profile rise at total M and sum of rises at split (s, M-s)."""
    if not (0 <= profile <= joint < math.inf and penalty >= 0):
        raise ValueError("require finite 0 <= profile <= joint and penalty >= 0")
    return max(profile, joint - penalty)


def _check_design(tau, n):
    if not (0 <= tau < math.inf and n >= 1 and int(n) == n):
        raise ValueError("expected finite squared energy and a positive component count")


def screen_bound(tau, n, *, epsilon=1e-4):
    """Upper bound on a conditional (1-epsilon) rise quantile, one geometry.

    T93 section 3. Use the conjugate of the small difference at high
    energy. For n = 1 the transverse chi-square term is identically zero.
    """
    _check_design(tau, n)
    if not 0 < epsilon < 1 or epsilon / 4 == 0:
        raise ValueError("epsilon must lie in (0, 1) with representable quarter tail")
    z = -float(ndtri(epsilon / 4))
    b = z*z + (float(chdtri(n-1, epsilon / 2)) if n > 1 else 0.)
    if tau <= b:
        return (b-tau)/2 + math.hypot((b-tau)/2, math.sqrt(tau)*z)
    # Divide numerator and denominator by tau to avoid overflow as well.
    delta = 0.5 * ((tau-b) / tau)
    return z*z / (math.hypot(delta, z/math.sqrt(tau)) + delta)


def push_weight(tau, n):
    """E26's proposed log interpolation, fixed before the residual redraw."""
    _check_design(tau, n)
    tail = chdtrc(n, tau)
    if tail >= .01:
        return 0.
    if tail <= .001:
        return 1.
    return math.log10(.01 / tail)


def marginal_score(weighted_profile, joint_parts, one_sided, bounds, cuts):
    """E26's additive boost at 95%, with strict triggers for possible ties.

    Each pair is in body order. Supply the weighted minimum over all splits,
    both individual rises at this split, their minima over [0,M], the two
    screen bounds and the two floored conditional trigger cutoffs. See T93.
    """
    d1, d2 = joint_parts
    h1, h2 = one_sided
    q1, q2 = bounds
    c1, c2 = cuts
    if not (0 <= h1 <= d1 < math.inf and 0 <= h2 <= d2 < math.inf
            and 0 <= weighted_profile <= d1+d2
            and 0 <= min(q1, q2, c1, c2)
            and all(map(math.isfinite, (q1, q2, c1, c2)))):
        raise ValueError("inconsistent rises, screen bounds or trigger cutoffs")
    e1, e2 = max(0., d1-q1), max(0., d2-q2)
    triggered = (h1 > 0 and h1+e1 > c1) or (h2 > 0 and h2+e2 > c2)
    return weighted_profile + e1 + e2 + (max(50., q1+q2) if triggered else 0.)
