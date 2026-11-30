"""Conditional determinant tail on the residual circle of two scalar instruments."""
import math
from fractions import Fraction

import numpy as np

from explore.e20_heterogeneous_cost import _fraction, _interior_roots, _trim, _value


def _det(x, y):
    return x[0]*y[1] - x[1]*y[0]


def determinant_orbit(force, acceleration, covariances, mass):
    """Coefficients of A cos(t)+B sin(t)+C sin(2t), observed |det|, and K."""
    if math.isnan(mass) or mass < 0:
        raise ValueError("mass must be on the closed physical ray")
    if np.shape(force) != (2,) or np.shape(acceleration) != (2,):
        raise ValueError("two scalar force/acceleration readings are required")
    covs = np.asarray(covariances, dtype=float)
    rows = np.asarray(np.column_stack((force, acceleration)), dtype=float)
    if (covs.shape != (2, 2, 2) or not np.isfinite(covs).all() or
            not np.isfinite(rows).all() or not np.array_equal(covs, covs.transpose(0, 2, 1))):
        raise ValueError("expected finite readings and two symmetric 2x2 covariances")
    try:
        factors = np.linalg.cholesky(covs)
    except np.linalg.LinAlgError as exc:
        raise ValueError("covariances must be positive definite") from exc
    direction = np.array((mass, 1.) if mass <= 1 else (1., 1/mass))
    fits, normals, observed_residual = [], [], []
    for row, factor in zip(rows, factors):
        along = np.linalg.solve(factor, direction)
        along /= math.hypot(*along)
        normal = np.array([-along[1], along[0]])
        whitened = np.linalg.solve(factor, row)
        fits.append((along @ whitened) * (factor @ along))
        normals.append(factor @ normal)
        observed_residual.append(normal @ whitened)
    radius = math.hypot(*observed_residual)
    determinant = abs(_fraction(force[0])*_fraction(acceleration[1])
                      - _fraction(force[1])*_fraction(acceleration[0]))
    # The two fits have the same physical slope, so their determinant is zero.
    a = radius * _det(normals[0], fits[1])
    b = radius * _det(fits[0], normals[1])
    c = .5 * radius**2 * _det(normals[0], normals[1])
    return float(a), float(b), float(c), float(determinant), radius**2


def harmonic_tail_bracket(cosine, sine, second, threshold):
    """Enclose P(|A cos(phi)+B sin(phi)+C sin(2phi)| <= threshold).

    Coefficients are treated as their supplied finite numerical values. Quartic
    root isolation and gap classification are rational. Only atan and the final
    angular sum use floating point. No angular mesh or root-crossing assumption.
    """
    a, b, c, t = map(_fraction, (cosine, sine, second, threshold))
    if t < 0:
        raise ValueError("threshold must be nonnegative")
    if not (a or b or c):
        return 1., 1.
    if t == 0:
        return 0., 0.
    zero, one = Fraction(0), Fraction(1)
    lower_terms, uncertain_terms = [], []
    for _ in range(4):
        # x=tan(phi/2) in [0,1] on each rotated quadrant. Denominator (1+x²)².
        numerator = (a, 2*b+4*c, 0, 2*b-4*c, -a)
        denominator = (1, 0, 2, 0, 1)
        upper = _trim([n-t*d for n, d in zip(numerator, denominator)])
        lower = _trim([n+t*d for n, d in zip(numerator, denominator)])
        brackets = sorted(_interior_roots(upper) + _interior_roots(lower))
        merged = [(zero, zero)]
        for lo, hi in brackets:
            if lo <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
            else:
                merged.append((lo, hi))
        merged.append((one, one))
        for lo, hi in merged:
            uncertain_terms.append(float(hi-lo)/math.pi)  # atan is 1-Lipschitz
        for (_, start), (end, _) in zip(merged, merged[1:]):
            middle = (start+end)/2
            if _value(upper, middle) <= 0 <= _value(lower, middle):
                # atan(y)-atan(x) = atan((y-x)/(1+xy)) for 0 <= x <= y <= 1.
                lower_terms.append(math.atan(float((end-start)/(1+start*end)))/math.pi)
        a, b, c = b, -a, -c
    mass = math.fsum(lower_terms)
    rounding = 32*np.finfo(float).eps
    return max(0., mass-rounding), min(1., mass+math.fsum(uncertain_terms)+rounding)


def conditional_determinant_tail(force, acceleration, covariances, mass):
    """Numerical p-value bracket conditional on the observed along coordinates and K.

    The physical orbit coefficients are computed in floating point. At an all-zero
    orbit the inclusive probability is one.
    """
    a, b, c, threshold, _ = determinant_orbit(force, acceleration, covariances, mass)
    if threshold == 0:
        # At exact collinearity the event is either the whole circle or
        # a finite set of angles. Decide the structural atom in raw coordinates
        # so roundoff in the Cholesky projection cannot split a perfect fit.
        rows = [(_fraction(f), _fraction(x)) for f, x in zip(force, acceleration)]
        if _det(*rows) == 0:
            normal = (0, 1) if math.isinf(mass) else (-1, _fraction(mass))
            if all(sum(a*b for a, b in zip(normal, row)) == 0 for row in rows):
                return 1., 1.
            raw_normals = [tuple(sum(_fraction(x)*n for x, n in zip(axis, normal))
                                 for axis in matrix) for matrix in covariances]
            if _det(*raw_normals) == 0 and all(_det(row, v) == 0 for row, v in zip(rows, raw_normals)):
                return 1., 1.
            return 0., 0.
    return harmonic_tail_bracket(a, b, c, threshold)
