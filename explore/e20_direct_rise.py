"""Exact reference for constrained profile-rise ordering in direct location."""
from dataclasses import dataclass
import math

from scipy.optimize import brentq
from scipy.special import betainc


def _ordered_tail(z, boundary, tail):
    """Rank the observed constrained rise under a symmetric coordinate law."""
    if z == 0 or (boundary == 0 and z < 0):
        return 1.0
    if z < -boundary:
        # Negative response mean. Its opposite-tail cutoff is the square
        # root of the rise; the negative cutoff is the observation itself.
        root = math.sqrt(boundary) * math.sqrt(2 * abs(z) - boundary)
        return tail(root) + tail(abs(z))
    root = abs(z)
    if root <= boundary:
        return 2 * tail(root)
    if boundary == 0:
        return tail(root)
    opposite = 0.5 * root * (root / boundary) + 0.5 * boundary
    return tail(root) + tail(opposite)


def _normal_upper(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


@dataclass(frozen=True)
class DirectLocation:
    """Weighted sufficient statistics for X_i=m+sigma_i*error_i, m>=0."""
    n: int
    mean: float
    precision: float  # norm of (1/sigma_i)
    scatter: float    # whitened length orthogonal to that vector

    @classmethod
    def from_readings(cls, values, sds):
        values, sds = tuple(values), tuple(sds)
        if len(values) < 2 or len(values) != len(sds):
            raise ValueError("Supply at least two values, each with a standard deviation")
        if not all(math.isfinite(x) for x in values):
            raise ValueError("Direct readings must be finite")
        if not all(math.isfinite(s) and s > 0 for s in sds):
            raise ValueError("Standard deviations must be positive and finite")
        precision = math.hypot(*(1 / s for s in sds))
        # The shift preserves an exactly constant sample, including nonzero ones.
        mean = values[0] + math.fsum(((1 / s) / precision)**2 * (x - values[0])
                                     for x, s in zip(values, sds))
        scatter = math.hypot(*((x - mean) / s for x, s in zip(values, sds)))
        if not all(math.isfinite(v) for v in (mean, precision, scatter)):
            raise ValueError("Weighted statistics exceed floating-point range")
        return cls(len(values), mean, precision, scatter)

    def pvalues(self, mass):
        """Inclusive upper tails (fixed spherical radius, declared Gaussian)."""
        if mass < 0 or not math.isfinite(mass):
            raise ValueError("The direct-location candidate must be finite and nonnegative")
        z = self.precision * (self.mean - mass)
        boundary = self.precision * mass
        gaussian = _ordered_tail(z, boundary, _normal_upper)
        radius = math.hypot(z, self.scatter)
        if radius == 0:
            return 1.0, gaussian

        def angular_upper(x):
            if x >= 1:
                return 0.0
            return 0.5 * float(betainc((self.n - 1) / 2, 0.5, (1 - x) * (1 + x)))

        spherical = _ordered_tail(z / radius, boundary / radius, angular_upper)
        return spherical, gaussian

    def interval(self, level=0.95, calibration="joined"):
        """Bounds of the closure of the set kept at p>1-level."""
        if not 0.5 < level < 1:
            raise ValueError("Use a level strictly between one half and one")
        if calibration not in ("spherical", "gaussian", "joined"):
            raise ValueError("Unknown calibration")
        alpha = 1 - level

        def margin(mass):
            spherical, gaussian = self.pvalues(mass)
            if calibration == "spherical":
                return spherical - alpha
            if calibration == "gaussian":
                return gaussian - alpha
            return max(spherical, gaussian) - alpha

        best = max(0.0, self.mean)
        if calibration == "spherical" and self.scatter == 0 and self.mean >= 0:
            return best, best
        lower = 0.0 if margin(0) >= 0 else brentq(margin, 0, best)
        step = max(max(1.0, self.scatter) / self.precision, math.ulp(best))
        upper = best + step
        while margin(upper) > 0:
            step *= 2
            upper = best + step
        return lower, brentq(margin, best, upper)
