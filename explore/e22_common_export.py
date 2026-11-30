"""Certified outer 95% quote for one fixed mass on a common rotating instrument."""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction
from itertools import chain
import math

import numpy as np

from explore.e22_calibration_export import CHI2_UPPER_95, coefficient_bounds_95
from explore.e22_common_arc import CommonArc, exact_rational


def _rational_array(values):
    return np.vectorize(exact_rational, otypes=[object])(np.asarray(values, dtype=object))


def _spd_solve(matrix, rhs):
    """Symmetric elimination on exact rationals with multiple right-hand sides."""
    if not np.array_equal(matrix, matrix.T):
        raise ValueError("the declared covariance must be exactly symmetric")
    matrix, rhs = matrix.copy(), rhs.copy()
    for j in range(len(matrix)):
        pivot = matrix[j, j]
        if pivot <= 0:
            raise ValueError("the declared metric must be positive definite")
        factors = matrix[j+1:, j:j+1] / pivot
        matrix[j+1:, j+1:] -= factors * matrix[j, j+1:]
        rhs[j+1:, :] -= factors * rhs[j]
    for j in reversed(range(len(matrix))):
        rhs[j] = (rhs[j] - matrix[j, j+1:] @ rhs[j+1:]) / matrix[j, j]
    return rhs


def _eye(n):
    return _rational_array(np.eye(n, dtype=int))


def _count_lower(energy, k):
    """Per-reading lower bound for k times the chi-square(2k) CDF."""
    if energy == 0:
        return Fraction(0)
    down = Context(prec=50, rounding=ROUND_FLOOR)
    up = Context(prec=50, rounding=ROUND_CEILING)
    nearest = Context(prec=50, rounding=ROUND_HALF_EVEN)
    x = energy / 2
    if x >= 256:
        # Gamma(k,1) exponential-moment bound 2**k * exp(-128) < 10**-50 for k<=3.
        return k * (1 - Fraction(1, 10**50))
    poly = sum(x**j / math.factorial(j) for j in range(k))
    neg_x = up.divide(Decimal(-x.numerator), Decimal(x.denominator))
    tail = up.multiply(up.next_plus(nearest.exp(neg_x)),
                       up.divide(Decimal(poly.numerator), Decimal(poly.denominator)))
    return k * max(Fraction(0), Fraction(down.subtract(Decimal(1), tail)))


@dataclass(frozen=True)
class CommonEvidence:
    """Three exact pooled cost coefficients and an additive lower count on a declared chart."""

    arc: CommonArc
    count_lower: Fraction

    @classmethod
    def from_reading(cls, reading):
        d = len(reading.force)
        if d not in (1, 2, 3) or len(reading.acceleration) != d:
            raise ValueError("expected paired scalar, 2D or 3D readings")
        basis = getattr(reading, "subspace", None)
        basis = _eye(d) if basis is None else _rational_array(basis)
        if basis.ndim != 2 or basis.shape[0] != d or not 1 <= basis.shape[1] <= d:
            raise ValueError("subspace needs independent columns in the physical dimension")
        k = basis.shape[1]
        zeros = np.zeros_like(basis)
        frame = np.block([[basis, zeros], [zeros, basis]])
        cov = _rational_array(reading.cov)
        if cov.shape != (2*d, 2*d):
            raise ValueError("covariance dimension disagrees with the reading")
        data = _rational_array([*reading.force, *reading.acceleration])
        pullback = frame.T @ _spd_solve(cov, np.column_stack((frame, data)))
        solved = _spd_solve(pullback[:, :-1], np.column_stack((_eye(2*k), pullback[:, -1])))
        effective_cov, coordinates = solved[:, :-1], solved[:, -1]
        spatial = effective_cov[:k, :k]
        r = effective_cov[0, k] / spatial[0, 0]
        h = effective_cov[k, k] / spatial[0, 0]
        if (not np.array_equal(effective_cov[:k, k:], r * spatial)
                or not np.array_equal(effective_cov[k:, k:], h * spatial)):
            raise ValueError("retained covariance is outside the supported common-rotation geometry")
        fit = np.column_stack((coordinates[:k], coordinates[k:]))
        gram = fit.T @ _spd_solve(spatial, fit)
        a, b, c = gram[0, 0], gram[0, 1], gram[1, 1]
        energy = (h*a - 2*r*b + c) / (h-r*r)
        return cls(CommonArc((1, -2*r, h), (a, -2*b, c)), _count_lower(energy, k))

    def __add__(self, other):
        if not isinstance(other, CommonEvidence):
            return NotImplemented
        return CommonEvidence(self.arc + other.arc, self.count_lower + other.count_lower)

    @classmethod
    def from_readings(cls, readings):
        states = (cls.from_reading(row) for row in readings)
        result = next(states, None)
        if result is None:
            raise ValueError("empty evidence has no declared geometry; quote the empty list directly")
        for state in states:
            result = result + state
        return result


@dataclass(frozen=True)
class CommonQuote:
    cutoff_upper: Fraction | float
    intervals: tuple
    minimizers: tuple
    reason: str


def _coarse_student_cutoff(count, k_hi, ell_hi, gap_lo):
    """Universal central-tail bound, with the large exponent evaluated only if useful."""
    n = math.ceil(9 / (count-1))
    ratio = ell_hi/k_hi
    if n >= ratio.numerator.bit_length() - ratio.denominator.bit_length() + 1:
        return ell_hi
    u = 4 << n
    return k_hi*(1+u) + u*u*k_hi**2/gap_lo


def common_quote_95(readings, *, continuous_floor=False, bits=96, cells=256):
    """One-sided numerical enclosure of the exact E21 set (optional E22 fading-count floor)."""
    whole = ((Fraction(0), math.inf),)
    if isinstance(readings, CommonEvidence):
        state = readings
    else:
        it = iter(readings)
        try:
            first = next(it)
        except StopIteration:
            return CommonQuote(math.inf, whole, whole, "empty series")
        state = CommonEvidence.from_readings(chain((first,), it))
    points = state.arc.minimizers(bits=bits)
    if state.count_lower <= 1:
        return CommonQuote(math.inf, whole, points, "count lower bound at or below one")
    (_, k_hi), (ell_lo, ell_hi) = state.arc.extrema(bits=bits)
    gap_lo = ell_lo-k_hi
    floor = CHI2_UPPER_95
    if continuous_floor:
        floor *= 1 + max(0, 1 / (state.count_lower-1) - 2)
    if gap_lo <= 0 or k_hi + floor >= ell_hi:
        return CommonQuote(ell_hi, whole, points, "unresolved spread or floor reaches maximum")
    cut = k_hi + floor
    reason = "outer cost sublevel"
    if k_hi > 0:
        try:
            bounds = coefficient_bounds_95(min(state.count_lower, 1025), cells=cells)
        except ArithmeticError:
            student = _coarse_student_cutoff(state.count_lower, k_hi, ell_hi, gap_lo)
            reason = "outer cost sublevel using the universal calibration bound"
        else:
            student = k_hi * (1+bounds.u_upper) + bounds.a_upper * k_hi**2/gap_lo
        cut = max(cut, student)
    cut = min(ell_hi, cut)
    return CommonQuote(cut, tuple(state.arc.intervals(cut, bits=bits)), points, reason)
