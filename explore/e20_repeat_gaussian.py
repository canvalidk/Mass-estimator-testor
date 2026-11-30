"""Mass information conditional on two independent Gaussian rows nearly repeating.

D = Y1 - Y2 and Z = Y2 + W D, W = C2 (C1+C2)^-1, are independent
Gaussians. Conditioning on a repeat band in D therefore leaves Z's law
unchanged. At a mass line v its mean is q2 v + (q1-q2) Wv. A nonzero
component of Wv perpendicular to v lets unrestricted pushes produce every
mean of Z. A predeclared bound on the push difference instead gives a
sharp symmetric conditional test of the perpendicular component.

All geometry below uses exact rational arithmetic on the inputs. Band
probabilities, Gaussian quantiles and total-variation bounds use floats.
"""
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import brentq
from scipy.special import log_ndtr, ndtri_exp
from scipy.stats import ncx2

from explore.e20_heterogeneous_cost import _fraction


def _covariance(values):
    matrix = np.array([[_fraction(x) for x in row] for row in values], dtype=object)
    if matrix.shape != (2, 2):
        raise ValueError("supply a two-channel covariance")
    ff, fa = matrix[0]
    af, aa = matrix[1]
    if fa != af or ff <= 0 or ff*aa <= fa*fa:
        raise ValueError("covariance must be symmetric positive definite")
    return matrix


def _vector(values):
    result = np.array([_fraction(x) for x in values], dtype=object)
    if result.shape != (2,):
        raise ValueError("supply a force and an acceleration")
    return result


def _mass_direction(mass):
    if mass == math.inf:
        # q denotes force amplitude on the projective boundary.
        return _vector((1, 0))
    mass = _fraction(mass)
    if mass < 0:
        raise ValueError("mass must be nonnegative")
    return _vector((mass, 1))


def central_normal_cut(bias_bound, alpha=.05):
    """Smallest c with P(|N(b,1)| <= c) >= 1-alpha for all |b| <= bias_bound."""
    if not 0 < alpha < 1 or not 0 <= bias_bound:
        raise ValueError("require 0 < alpha < 1 and a nonnegative bias bound")
    if math.isinf(bias_bound):
        return math.inf
    log_alpha = math.log(alpha)
    lower = -float(ndtri_exp(log_alpha))
    upper = -float(ndtri_exp(log_alpha - math.log(2)))
    if not bias_bound:
        return upper

    # The worst shift is either endpoint. Solving for u=c-b avoids
    # subtracting a large b inside a root search.
    def residual(u):
        return np.logaddexp(log_ndtr(-u), log_ndtr(-u-2*bias_bound)) - log_alpha

    if residual(lower) <= 0:
        return bias_bound + lower
    if residual(upper) >= 0:
        return bias_bound + upper
    return bias_bound + brentq(residual, lower, upper, xtol=1e-14)


class GaussianRepeatPair:
    """Exact common-mean and contrast coordinates for one pair of instruments."""

    def __init__(self, covariance1, covariance2):
        first, second = _covariance(covariance1), _covariance(covariance2)
        s = first + second
        ff, fa = s[0]
        _, aa = s[1]
        self.contrast_precision = np.array([[aa, -fa], [-fa, ff]], dtype=object) / (ff*aa-fa*fa)
        self.weight = second @ self.contrast_precision
        self.center_covariance = second - self.weight @ second

    def components(self, first, second):
        """Return (Z,D) for observations or for their two declared true means."""
        first, second = _vector(first), _vector(second)
        contrast = first - second
        return second + self.weight @ contrast, contrast

    def residual_geometry(self, mass):
        """Return (n, variance, n' W v); zero response characterizes an informative line."""
        v = _mass_direction(mass)
        n = np.array([v[1], -v[0]], dtype=object)
        return n, n @ self.center_covariance @ n, n @ self.weight @ v

    def central_cut(self, mass, max_push_difference=math.inf, *, alpha=.05):
        """Standardized conditional reference for a predeclared absolute bound.

        The two pushes are amplitudes in v=(m,1), or in v=(1,0) at infinity.
        The unrestricted case has infinite cut at every non-eigenline.
        """
        _, variance, response = self.residual_geometry(mass)
        if max_push_difference != math.inf:
            max_push_difference = _fraction(max_push_difference)
            if max_push_difference < 0:
                raise ValueError("the declared push difference bound must be nonnegative")
        if response == 0 or max_push_difference == 0:
            bias = 0.
        elif max_push_difference == math.inf:
            bias = math.inf
        else:
            bias = math.sqrt(float((response*max_push_difference)**2 / variance))
        return central_normal_cut(bias, alpha)

    def accepts(self, first, second, mass, max_push_difference=math.inf, *, alpha=.05):
        center, _ = self.components(first, second)
        n, variance, _ = self.residual_geometry(mass)
        cut = self.central_cut(mass, max_push_difference, alpha=alpha)
        return math.isinf(cut) or (n @ center)**2 <= variance * Fraction(cut)**2

    def band_probability(self, contrast_mean, radius):
        """Probability that D lies in the centered radius ball of its covariance norm."""
        if not 0 <= radius or not math.isfinite(radius):
            raise ValueError("band radius must be finite and nonnegative")
        mean = _vector(contrast_mean)
        noncentrality = float(mean @ self.contrast_precision @ mean)
        return float(ncx2.cdf(radius**2, 2, noncentrality))

    def band_tv_bound(self, contrast_mean1, contrast_mean2, radius):
        """TV bound for two conditional contrast laws in the same positive-radius band.

        The log likelihood ratio oscillates by at most 2 h times the
        covariance norm of the mean difference. If a likelihood ratio lies
        in [a,b], the TV is at most (b-1)(1-a)/(b-a), by convexity. Its
        maximum at fixed b/a occurs at b=1/a, giving this tanh bound.
        """
        if not 0 < radius or not math.isfinite(radius):
            raise ValueError("conditional band radius must be positive and finite")
        delta = _vector(contrast_mean1) - _vector(contrast_mean2)
        separation = math.sqrt(float(delta @ self.contrast_precision @ delta))
        return math.tanh(.5*radius*separation)


def ours36_with_gaussian_repeat_guard(base_p_value, rows, covariances, mass, *, signs, alpha=.05):
    """Keep the original pass or an exact signed-centroid Gaussian pass.

    Supply the ours36 p-value evaluated at this mass and alpha. For n>=2
    independent Gaussian rows with proportional known covariances, the
    signed GLS centroid is independent of every contrast between signed
    rows. Its normal score therefore covers the truth at level 1-alpha
    even conditional on those contrasts, for arbitrary fixed pushes.
    Signs are predeclared. Selecting them from the measured contrasts
    changes that conditional experiment. Exactly zero rows are omitted
    from the guard to preserve the original padding identity. Given all
    the contrasts, a zero observation specifies a single point of the
    continuously distributed centroid, so this measure-zero convention
    preserves Gaussian conditional coverage. The guard can jump beside
    a vanishing row.

    The union encloses the original pass pointwise, preserving its
    marginal shared-radius guarantee wherever the original exact score
    has that guarantee. Conditional shared-radius coverage needs its
    own argument. The Gaussian calculation evaluates the candidate line
    directly and adds no interpolation error.
    """
    if not 0 <= base_p_value <= 1:
        raise ValueError("the original p-value must lie in [0, 1]")
    cut = central_normal_cut(0., alpha)
    if len(rows) != len(covariances) or len(rows) != len(signs):
        raise ValueError("supply a covariance and predeclared sign for each row")
    v = _mass_direction(mass)
    n = np.array([v[1], -v[0]], dtype=object)
    reference = None
    total_weight = Fraction(0)
    signed_residual = Fraction(0)
    occupied = 0
    for row, covariance, sign in zip(rows, covariances, signs):
        if isinstance(sign, (bool, np.bool_)) or sign not in (-1, 1):
            raise ValueError("each predeclared sign must be -1 or +1")
        covariance = _covariance(covariance)
        row = _vector(row)
        if not any(row):
            continue
        if reference is None:
            reference = covariance
        weight = reference[1, 1]/covariance[1, 1]
        if not np.array_equal(weight*covariance, reference):
            raise ValueError("the conditional Gaussian guard requires proportional covariance shapes")
        occupied += 1
        signed_residual += int(sign)*weight*(n @ row)
        total_weight += weight
    if occupied < 2:
        return bool(base_p_value > alpha)
    variance = total_weight * (n @ reference @ n)
    return bool(base_p_value > alpha or signed_residual**2 <= variance*Fraction(cut)**2)
