"""Finite-total plug-in failure: analytic bounds and checks of the Gaussian limit."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr


def sf(x):
    return ndtr(-x)


def density(x):
    return math.exp(-x*x/2)/math.sqrt(2*math.pi)


def oracle_tail(radius):
    return sf(radius) + 0.25*math.exp(-radius*radius/2)


def plugin_tail(radius, fitted_y):
    # b=radius*sin(angle) smooths the square root at the upper end.
    def at(angle):
        cos, sin = math.cos(angle), math.sin(angle)
        return sf(radius*cos)*density(radius*sin-fitted_y)*radius*cos
    integral = quad(at, 0., math.pi/2, epsabs=1e-12)[0]
    return ndtr(-fitted_y)*sf(radius) + sf(radius-fitted_y) + integral


def test_extra_rejections_on_a_positive_area_rectangle():
    assert oracle_tail(2.02) > 0.05
    assert sf(1.8) + sf(2.4) < 0.05
    assert (sf(1.8) - sf(2.02))*sf(2.4) > 0.0001167


def test_full_limiting_coverage_by_independent_gaussian_integration():
    cutoff = brentq(lambda x: oracle_tail(x)-0.05, 1.63, 2.1)
    for c in (1.65, 2., 2.05):
        assert plugin_tail(c, 0) == pytest.approx(oracle_tail(c), abs=1e-13)

    def extra(y):
        cy = brentq(lambda x: plugin_tail(x, y)-0.05, 1.63, 2.10)
        return (sf(cy)-sf(cutoff))*density(y)
    # Omitted probability below -9 is < 1.2e-19.
    assert 0.95-quad(extra, -9., 0., epsabs=1e-11)[0] == pytest.approx(0.94140538, abs=1e-8)


def unit_cost(f, a, m):
    error = (f-m*a)/math.hypot(1,m)
    return error @ error


def best_cost(f, a):
    if f @ a <= 0:
        return min(f @ f, a @ a)
    return np.linalg.svd(np.column_stack((f,a)),compute_uv=False)[-1]**2


def profile(f1, a1, f2, a2, L):
    # At total 1 the endpoint split (0,1) bounds the optimal cost.
    # A competing m2 must satisfy |f2[0] - m2*a2[0]| <= sqrt(2 * bound).
    bound = unit_cost(f1,a1,0.) + unit_cost(f2,a2,1.)
    lo = max(-L*L, L*L*((f2[0]-a2[0])-math.sqrt(2*bound))/a2[0])
    def constrained(y):
        return unit_cost(f1,a1,-y/(L*L)) + unit_cost(f2,a2,1.+y/(L*L))
    fit = minimize_scalar(constrained, bounds=(lo,0.), method="bounded",
                          options={"xatol": 1e-10})
    cost, y = min((constrained(lo),lo), (fit.fun,fit.x), (constrained(0.),0.))
    return cost-best_cost(f1,a1)-best_cost(f2,a2), y


def redraw(f, a, m, residual):
    length = math.hypot(1.,m)
    sin, cos = m/length, 1./length
    along = sin*f + cos*a
    return sin*along + cos*residual, cos*along - sin*residual


@pytest.mark.parametrize("X,Y", [(1.9,-2.7), (2.1,0.7), (-0.8,1.7), (-1.,-0.4)])
def test_actual_three_dimensional_observation_and_conditional_redraw_have_the_cone_limit(X,Y):
    # Gaussian noises in a candidate's residual/along directions, held fixed
    # across L. Components transverse to the push exercise cancellation of the
    # 3D cost terms from the likelihood ratio.
    L = 10000.
    ez = np.array([1.,0.,0.])
    f1 = np.array([X,-0.7,0.3])
    a1 = L*ez + np.array([0.4,1.2,-0.3])
    residual2 = np.array([Y,0.5,-0.8])
    along2 = 2.*L*L*ez + np.array([0.1,-0.3,0.4])
    f2, a2 = (along2+residual2)/math.sqrt(2), (along2-residual2)/math.sqrt(2)
    D, yhat = profile(f1,a1,f2,a2,L)
    assert yhat == pytest.approx(min(Y,0.), abs=5e-4)
    assert D == pytest.approx(max(X,0.)**2 + max(Y,0.)**2, abs=0.002)
    # Apply the actual fitted-split null geometry to fresh residual coordinates.
    sx, sy = 1.2, 0.9
    draws1 = redraw(f1,a1,-yhat/(L*L), np.array([sx,0.8,-0.1]))
    draws2 = redraw(f2,a2,1.+yhat/(L*L), np.array([sy,-0.4,1.]))
    simulated, _ = profile(*draws1,*draws2,L)
    assert simulated == pytest.approx(sx**2 + max(sy+min(Y,0.),0.)**2, abs=0.002)
