"""T106–107. Conditional comparisons on one common right-angle instrument.

Inputs are whitened coordinates (F, a), in the order used by T89. These
scores test uniqueness. Neither coefficient is a new input to the VD.
Finite-precision reference quadrature for moderate examples, not an
interval search. The probability statement concerns the ideal integral.
"""
from math import atan, cos, hypot, inf, isfinite, pi, sin, sqrt, tan

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betainc, gammaincc, gammaln, gammainccinv


def window(tau):
    """A smooth change inside 1 < fitted energy < 2 (C^1 at the ends)."""
    return max(0., (tau - 1.) * (2. - tau))**2


def score(d, leftover, tau, n, *, saturation, perturbation):
    """Formula (1) of T106. The rise has both coefficients zero."""
    if not (0 <= saturation <= 1 and 0 <= perturbation <= 1):
        raise ValueError("coefficients must be in [0, 1]")
    b = d + leftover
    correction = perturbation * window(tau) * (leftover / (1 + leftover))
    penalty = saturation * (leftover / n)**2 / (1 + tau + b)
    return d * (1 - correction / (1 + d)) / (1 + penalty)


def _limit(d, gap, tangent):
    """Largest allowed signed U·V for a gain below d on one side."""
    if tangent == 0:
        return inf
    if gap > 0 and tangent >= sqrt(d / gap):
        return sqrt(d * gap)
    if tangent == inf:
        return -inf if gap < 0 else 0.
    return .5 * (d / tangent + gap * tangent)


def _angular_tail(d, tau, b, n, left, right):
    # Gain at turn t=tan(delta) is ((b-tau)t² + 2(U·V)t)/(1+t²).
    # Intersect the allowed intervals for both signs of t before
    # integrating the angle. At a boundary one interval is unbounded.
    length = sqrt(tau * b)
    gap = tau + (d - b)
    lo = max(-1., -_limit(d, gap, left) / length)
    hi = min(1., _limit(d, gap, right) / length)
    if lo >= hi:
        return 1.
    if n == 3:
        return 1 - (hi - lo) / 2

    def above(x):
        p = .5 * betainc((n - 1) / 2, .5, max(0., 1 - x*x))
        return p if x >= 0 else 1 - p

    return above(-lo) + above(hi)


def _edge_splits(observed, tau, theta, n, saturation, perturbation):
    """Mark narrow angular transitions before quadrature over b=r².

    A bound can cross the end of the cosine range when a parallel or
    antiparallel residual reaches the threshold at a physical endpoint.
    A second transition occurs when the two endpoint bounds meet.
    Solve the score equation on each quadratic gain. Extra roots outside
    the relevant piece are harmless subdivision points.
    """
    r = np.polynomial.Polynomial([0., 1.])
    b = r*r
    gains = [(b-tau)/2]
    for delta in (theta, pi/2-theta):
        if delta > 0:
            for sign in (-1, 1):
                gains.append((sin(delta)*r + sign*sqrt(tau)*cos(delta))**2 - tau)
    for d in gains:
        l = b-d
        poly = d-observed
        if perturbation and window(tau):
            poly = poly*(1+d)*(1+l) - perturbation*window(tau)*d*l
        if saturation:
            correction = observed*saturation*l*l/(n*n)
            if perturbation and window(tau):
                correction = correction*(1+d)*(1+l)
            poly = poly*(1+tau+b) - correction
        for root in poly.roots():
            if root.real > 0 and abs(root.imag) <= 1.e-7*(1+root.real):
                yield root.real**2


def conditional_tail(observed, tau, theta, n, *, saturation, perturbation):
    """Integrate the conditional score tail at a tested angle in [0, pi/2].

    For each fresh residual length, invert the score in the rise and
    integrate the residual direction exactly. Only the length needs quad.
    """
    if not (isfinite(tau) and tau >= 0 and isfinite(observed) and observed >= 0
            and 0 <= theta <= pi/2 and isinstance(n, int) and n >= 2):
        raise ValueError("expected finite nonnegative energies, physical angle and n >= 2")
    def value(d, b):
        return score(d, b-d, tau, n, saturation=saturation, perturbation=perturbation)

    value(0., 0.)  # validate the coefficients also on a tied minimum
    if observed == 0:
        return 1.
    shape = n / 2
    if tau == 0:
        # Here the score increases in b and can have a finite supremum.
        beta = max(sin(theta)**2, cos(theta)**2)
        if saturation and beta < 1 and observed >= beta*n*n/(saturation*(1-beta)**2):
            return 0.
        # beta*b*(1+b) = observed*(1+b+c*b²)
        a = beta - observed*saturation*((1-beta)/n)**2
        q = beta - observed
        disc = hypot(q, 2*sqrt(a*observed))
        b = 2*observed/(q+disc) if q >= 0 else (disc-q)/(2*a)
        return float(gammaincc(shape, b/2))
    left = inf if theta == pi/2 else tan(theta)
    right = inf if left == 0 else 1/left
    upper = 2*gammainccinv(shape, 1e-13)
    if observed >= upper:
        return 0.  # score <= b, omitted absolute probability at most 1e-13
    log_norm = gammaln(shape) + shape*np.log(2.)

    def integrand(b):
        if b <= observed:
            return 0.
        d = observed
        if saturation or perturbation:
            d = brentq(lambda x: value(x, b)-observed, 0., b, xtol=1e-14)
        tail = _angular_tail(d, tau, b, n, left, right)
        return tail*np.exp((shape-1)*np.log(b)-b/2-log_norm)

    # The active angular interval can change across a tiny fraction of
    # the radial scale even for ordinary 5% decisions.
    anchors = (tau, tau + observed, tau + 2*observed, n-2,
               *_edge_splits(observed, tau, theta, n, saturation, perturbation),
               *(n + j*sqrt(2*n) for j in (-6, -3, -1, 0, 1, 3, 6)))
    # Polynomial roots can reproduce an analytic split to within a few
    # ulps. QUADPACK cannot subdivide intervals narrower than that.
    points = []
    previous = observed
    for x in sorted(anchors):
        if min(x - previous, upper - x) > 1e-12 * max(1., x):
            points.append(x)
            previous = x
    val, _ = quad(integrand, observed, upper, epsabs=2e-10, epsrel=2e-9,
                  points=points, limit=240)
    return float(np.clip(val, 0., 1.))


def p_value(force, acceleration, mass, *, saturation, perturbation):
    """Test a standardized mass with one or more independent 3D pairs.

    Supply vectors or rows of vectors after division by the respective SDs.
    The mass is in units of the common ratio of force SD to acceleration SD.
    As in T89, remove only exact zero pairs before counting.
    """
    f, a = (np.atleast_2d(np.asarray(x, dtype=float)) for x in (force, acceleration))
    if (f.shape != a.shape or f.ndim != 2 or f.shape[1] != 3 or not mass >= 0
            or not np.all(np.isfinite(f)) or not np.all(np.isfinite(a))):
        raise ValueError("expected paired finite 3D vectors and nonnegative mass")
    used = ((f != 0) | (a != 0)).any(axis=1)
    f, a = f[used].ravel(), a[used].ravel()
    if not f.size:
        score(0., 0., 0., 3, saturation=saturation, perturbation=perturbation)
        return 1.
    theta = atan(mass)
    s, c = (1., 0.) if mass == inf else (mass/hypot(1., mass), 1/hypot(1., mass))
    u, v = s*f + c*a, c*f - s*a
    tau, b, w = float(u@u), float(v@v), float(u@v)
    if f@a > 0:  # unrestricted leading axis lies on the physical arc
        half = (tau-b)/2
        gap = hypot(half, w)
        d = w*w/(gap+half) if half > 0 else gap-half
    else:
        d = max(0., float(f@f)-tau, float(a@a)-tau)
    opts = dict(saturation=saturation, perturbation=perturbation)
    observed = score(min(d, b), max(0., b-d), tau, f.size, **opts)
    return conditional_tail(observed, tau, theta, f.size, **opts)
