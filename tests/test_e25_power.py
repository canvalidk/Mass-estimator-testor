"""T90. A deterministic check of E25's conditional power comparison.

Three residual components, zero mass, along length two. Average push
direction uniformly in 3D before conditioning, with push length three.
Use uniform angular weights *after* conditioning for the competing test.
"""
import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import roots_laguerre, roots_legendre
from scipy.stats import chi2, ncx2, norm

from met.ours37e import exact_clr_p_arc


def _sinhc(x):
    return np.divide(np.sinh(x), x, out=np.ones_like(x), where=x != 0)


def _lr(z, w, psi):
    """Conditional alternative to null density ratio integrated over directions."""
    s, c = np.sin(psi), np.cos(psi)
    length = np.hypot(2*c + z*s, np.sqrt(w)*s)
    return np.exp(-4.5*s*s) * _sinhc(3*length) / _sinhc(6*c)


def _powers(panels):
    nodes, weights = roots_legendre(12)
    width = 18/panels
    z = (-9 + width*(np.arange(panels)[:, None]+(nodes+1)/2)).ravel()
    dz = norm.pdf(z)*np.tile(weights*width/2, panels)
    x, dx = roots_laguerre(20)
    angles, da = roots_legendre(20)
    psi = (angles+1)*math.pi/4

    def mixture(w):
        return _lr(z[:, None], w[:, None], psi) @ (da/2)

    def crossing(c):
        # For fixed z every integrand increases with w. The region
        # rejected by the average LR test is an upper ray in w.
        lo, hi = np.zeros_like(z), np.full_like(z, 100.)
        assert np.min(mixture(hi)) > c
        for _ in range(36):
            mid = (lo+hi)/2
            lower = mixture(mid) < c
            lo, hi = np.where(lower, mid, lo), np.where(lower, hi, mid)
        return (lo+hi)/2

    def probabilities(w0):
        # W ~ chi-square(2). Given W>=w0 its excess is exponential.
        weight = dz*np.exp(-w0/2)
        return np.array([weight.sum()] + [
            weight @ (_lr(z[:, None], w0[:, None]+2*x, angle) @ dx)
            for angle in (math.pi/4, math.pi/2)
        ])

    c = brentq(lambda d: exact_clr_p_arc(d, 4., 0., math.pi/2, 3)-.05, 1., 10.)
    ray = probabilities(np.maximum(0., c+4-z*z-4*np.maximum(z, 0.)**2/c))
    k = brentq(lambda v: dz @ np.exp(-crossing(v)/2)-.05, .1, 10., xtol=1e-9)
    return np.stack([ray, probabilities(crossing(k))])


def test_equal_size_but_reversed_power_at_two_alternatives():
    result = _powers(128)
    np.testing.assert_allclose(result, _powers(64), atol=.0005)
    d, weighted = result
    np.testing.assert_allclose(result[:, 0], .05, atol=.0001)
    assert weighted[1] > d[1] + .02
    assert d[2] > weighted[2] + .05


def test_optimal_rejection_regions_for_the_individual_alternatives_differ():
    # Both are complements of balls. The 45 degree centre is -2 e1,
    # giving noncentrality 4 under the null. At 90 degrees it is zero.
    c45, c90 = ncx2.ppf(.95, 3, 4.), chi2.ppf(.95, 3)
    assert ncx2.sf(c45, 3, 4.) == pytest.approx(.05)
    assert chi2.sf(c90, 3) == pytest.approx(.05)
    assert 2.6**2 < c90 and (2.6+2.)**2 > c45
    assert (-3.)**2 > c90 and (-3.+2.)**2 < c45
