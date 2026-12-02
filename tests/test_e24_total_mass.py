"""Analytic finite-total counterexample for the ideal fitted-split CLR, E24."""
from decimal import Decimal as D, localcontext
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr


def _sin_cos_small(x):
    sine, cosine = x, D(1)
    s, c = sine, cosine
    for j in range(1, 8):
        s *= -x*x / ((2*j)*(2*j+1))
        c *= -x*x / ((2*j-1)*(2*j))
        sine += s
        cosine += c
    return sine, cosine


def test_bracket_for_boundary_critical_value():
    # Independent polar integration. df=2 radial survival is exp(-r²/2).
    with localcontext() as ctx:
        ctx.prec = 40
        pi = D("3.141592653589793238462643383279502884197")
        n = 2048
        s, c = _sin_cos_small(pi/n)
        step_s, step_c = _sin_cos_small(2*pi/n)
        ds = [D("3.844"), D("3.850")]
        sums = [D(0), D(0)]
        for _ in range(n):
            f = s*s + min(c, 0)**2 - min(c+s, D(0))**2/2
            if f > D(".01"):
                for j, d in enumerate(ds):
                    sums[j] += (-d/(2*f)).exp()
            c, s = c*step_c - s*step_s, s*step_c + c*step_s
        error = 25*(2*pi/n)**2/24 + D("1e-20")
        assert sums[0]/n - error > D(".05") > sums[1]/n + error


def _accept_given_a(a, d):
    """Standard normal measure of the two pieces where D(a,B) <= d."""
    r = np.sqrt(np.maximum(0, d-np.minimum(a, 0)**2))
    v = np.sqrt(2*(d+np.maximum(a, 0)**2))
    right = np.where(d >= np.minimum(a, 0)**2,
                     np.maximum(0, ndtr(r) - ndtr(np.maximum(-a, -r))), 0)
    left = np.maximum(0, ndtr(np.minimum(-a, a+v)) - ndtr(a-v))
    return right + left


def test_limiting_size_by_deterministic_gaussian_quadrature():
    nodes, weights = np.polynomial.legendre.leggauss(64)
    norm = math.sqrt(2*math.pi)

    def acceptance(location, d):
        # Knots of the piecewise normal interval endpoints.
        breaks = [-12, -math.sqrt(d), -math.sqrt(d/2), 0, math.sqrt(d), 12+location]
        total = 0.
        for lo, hi in zip(breaks, breaks[1:]):
            half = (hi-lo)/2
            a = lo + half*(1+nodes)
            total += half * (weights @ (np.exp(-0.5*(a-location)**2)*_accept_given_a(a,d))) / norm
        return total

    def cutoff(location):
        return brentq(lambda d: acceptance(location,d)-.95, 2., 5.)

    d0 = cutoff(0)
    assert 3.844 < d0 < 3.850
    for true_a, expected in [(0., .05282936), (.1, .05066392), (1., .04666239)]:
        def rejection(a):
            threshold = d0 if a <= 0 else cutoff(a)
            return (1-_accept_given_a(a, threshold))*math.exp(-.5*(a-true_a)**2)/norm
        reject = quad(rejection, -12, 12, points=[-math.sqrt(d0), -math.sqrt(d0/2), 0, 2],
                      epsabs=5e-8)[0]
        assert abs(reject - expected) < 2e-6


def test_two_body_cost_reduces_to_cone_distances_locally():
    # Fix the same physical errors along a sequence of valid isotropic experiments.
    x, y = .42, -1.25
    e1a, e2a = -.73, .18
    e2f = math.sqrt(2)*y + e2a
    for scale, tolerance in [(1e3,.02), (1e5,.0002)]:
        for u, v in [(0.,-1.), (.1,-.1), (1.5,-1.5), (2.,-2.7)]:
            k1 = (x-(u/scale)*(scale+e1a))**2/(1+(u/scale)**2)
            m2 = 1+v/scale
            k2 = (e2f-m2*e2a-v*math.sqrt(2))**2/(1+m2*m2)
            assert abs(k1+k2 - ((x-u)**2 + (y-v)**2)) < tolerance
