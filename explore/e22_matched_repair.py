"""Covered positive-cost intervals for scalar readings with independent unit channel errors.

The proof also applies after rescaling a common diagonal instrument. Readings are
physical pairs (F, a). Cuts and crossings are evaluated in double precision.
"""

from dataclasses import dataclass
import math

from scipy.special import betaincinv, betaln, ndtri


@dataclass(frozen=True)
class MatchedSet:
    point: float
    point_is_convention: bool
    minimizers: tuple
    effective_count: float
    minimum: float
    maximum: float
    cutoff: float
    intervals: tuple


def _log_student_odds(df, alpha):
    # If Z² is the squared directional cosine, 1-Z² ~ Beta(df/2, 1/2).
    p = 0.5 * df
    y = float(betaincinv(p, 0.5, alpha))
    if y == 0.0:
        # In the underflow range, the omitted relative O(y) term is subnormal.
        return -(math.log(alpha) + math.log(p) + betaln(p, 0.5)) / p
    return -math.inf if y == 1.0 else math.log1p(-y) - math.log(y)


def covered_cutoff(minimum, maximum, count, alpha=0.05, fade_power=1.0):
    """Continuous common-instrument enlargement. See e22_ours37_proof.md."""
    if not 0.0 < alpha < 1.0 or not math.isfinite(fade_power) or fade_power <= 0:
        raise ValueError("Require 0 < alpha < 1 and a finite positive fade power")
    if not 0 <= minimum <= maximum < math.inf or not 0 <= count < math.inf:
        raise ValueError("Require finite ordered costs and a nonnegative finite count")
    if count <= 1 or minimum == maximum:
        return maximum
    gap = maximum - minimum
    df = count - 1
    log_gap = math.log(gap)
    z = -float(ndtri(alpha / 2))
    log_floor = 2 * math.log(z) - fade_power * math.log(min(1.0, df))
    if log_floor >= log_gap:
        return maximum
    floor = math.exp(log_floor)
    if minimum == 0:
        return floor
    log_u = 2 * math.log(alpha) / df
    rho = math.sqrt(-math.expm1(log_u))
    log_g = math.log(2.0) + math.log(rho) + math.log1p(rho) - log_u
    log_min = math.log(minimum)
    log_first = log_min + _log_student_odds(df, alpha)
    log_second = 2 * (log_g + log_min) - log_gap
    if max(log_first, log_second) >= log_gap:
        return maximum
    rise = max(floor, math.exp(log_first) + math.exp(log_second))
    return min(maximum, minimum + rise)


def matched_mass_set(rows, *, alpha=0.05, fade_power=1.0):
    """Invert on each monotone piece. A flat curve uses point 1 by convention."""
    rows = tuple((float(f), float(a)) for f, a in rows)
    count = math.fsum(-math.expm1(-0.5 * (f*f + a*a)) for f, a in rows)
    ff = math.fsum(f*f for f, a in rows)
    aa = math.fsum(a*a for f, a in rows)
    fa = math.fsum(f*a for f, a in rows)
    half_pi = 0.5 * math.pi

    def cost(m):
        if m > 1:
            inv = 1.0 / m
            return math.fsum((inv*f - a)**2 for f, a in rows) / (1 + inv*inv)
        return math.fsum((f - m*a)**2 for f, a in rows) / (1 + m*m)

    knots = [(0.0, ff)]
    if fa:
        x = (ff - aa) / (2 * fa)
        root = math.hypot(1, x)
        m = x + root if x >= 0 else 1.0 / (root - x)
        knots.append((m, cost(m)))
    knots.append((math.inf, aa))
    point, minimum = min(knots, key=lambda item: item[1])
    maximum = max(value for _, value in knots)
    if minimum == maximum:
        point = 1.0
        minimizers = ((0.0, math.inf),)
    else:
        minimizers = tuple((m, m) for m, k in knots if k == minimum)
    tied = minimum == maximum or len(minimizers) != 1
    cutoff = covered_cutoff(minimum, maximum, count, alpha, fade_power)
    if cutoff >= maximum:
        return MatchedSet(point, tied, minimizers, count, minimum, maximum,
                          cutoff, ((0.0, math.inf),))

    intervals = []
    for (left, k_left), (right, k_right) in zip(knots, knots[1:]):
        left_kept, right_kept = k_left <= cutoff, k_right <= cutoff
        if not (left_kept or right_kept):
            continue
        if left_kept != right_kept:
            lo, hi = math.atan(left), math.atan(right)
            for _ in range(60):
                mid = (lo + hi) / 2
                if mid == lo or mid == hi:
                    break
                if (cost(math.tan(mid)) <= cutoff) == left_kept:
                    lo = mid
                else:
                    hi = mid
            if left_kept:
                right = math.inf if hi == half_pi else math.tan(hi)
            else:
                left = math.tan(lo)
        if intervals and intervals[-1][1] == left:
            intervals[-1] = (intervals[-1][0], right)
        else:
            intervals.append((left, right))
    return MatchedSet(point, tied, minimizers, count, minimum, maximum, cutoff, tuple(intervals))
