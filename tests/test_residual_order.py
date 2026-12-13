"""T112–113. Eliminate avoidable false inclusions at unchanged size."""
from math import atan, cos, exp, expm1, log, pi, sin, sqrt

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import chi2, norm

from met.full_record_power import conditional_tail, p_value
from met.residual_order import (cutoff, interior_score, interval_probability, ordered_tail,
                                paired_energy, shifted_interval)


def pair(tau, x, w, theta=pi/4):
    u = np.array([sqrt(tau), 0., 0.])
    v = np.array([x, sqrt(w), 0.])
    return sin(theta)*u+cos(theta)*v, cos(theta)*u-sin(theta)*v


def original(f, a, m):
    return p_value(f, a, m, saturation=1., perturbation=0.)


@pytest.mark.parametrize("p", [.00001, .0002, .000399])
def test_pairing_is_probability_preserving_involution(p):
    lo = -2*log(exp(-5/2)-p)
    hi = -2*log(exp(-13/2)-p)
    assert paired_energy(lo) == pytest.approx(hi)
    assert paired_energy(hi) == pytest.approx(lo)
    assert chi2.cdf(lo, 2)-chi2.cdf(5, 2) == pytest.approx(p)
    assert chi2.cdf(hi, 2)-chi2.cdf(13, 2) == pytest.approx(p)
    assert paired_energy(1.e4) == 1.e4


def test_strict_crossing_and_exchange_symmetry():
    w = -2*log(exp(-5/2)-.0002)
    small = pair(100., 1.96, w)
    large = pair(100., 1.96, paired_energy(w))
    a, b = [original(*y, 1.) for y in (small, large)]
    assert a == pytest.approx(.04843445, abs=1.e-7)
    assert b == pytest.approx(.05209088, abs=1.e-7)
    assert a < .05 < b
    for m in [.95, 1., 1.05]:
        for y, expected in [(small, b), (large, a)]:
            assert ordered_tail(*y, 1.) == pytest.approx(expected, abs=1.e-10)
            assert ordered_tail(*y, m) == pytest.approx(ordered_tail(*y[::-1], 1/m))
    for y in [pair(20., 1.96, w), pair(100., 0., w), pair(100., 1.96, 200.)]:
        assert ordered_tail(*y, 1.) == original(*y, 1.)


def test_interval_with_preserved_probability_and_first_moment():
    # A nonsymmetric kept part with a hole. Slide a fixed probability
    # window until its null first moment matches.
    old = [(-3., -.5), (1., 2.)]
    def prob(parts, shift=0.):
        return sum(norm.cdf(b-shift)-norm.cdf(a-shift) for a, b in parts)
    def moment(parts):
        return sum(norm.pdf(a)-norm.pdf(b) for a, b in parts)
    mass = prob(old)
    def window(p):
        return [(norm.ppf(p), norm.ppf(p+mass))]
    p = brentq(lambda u: moment(window(u))-moment(old), .0001, 1-mass-.0001)
    new = window(p)
    assert prob(new) == pytest.approx(mass)
    assert moment(new) == pytest.approx(moment(old))
    for shift in [-4., -1., -.1, .2, 1., 3.]:
        assert prob(new, shift) < prob(old, shift)


@pytest.mark.parametrize("b", [.336, .4, .49])
@pytest.mark.parametrize("delta", [.025, .1])
def test_two_conflicts_force_opposite_sides_of_a_rectangle(b, delta):
    theta, r = .6, 250.
    results = []
    for best in [theta-delta, theta+delta]:
        f, a = pair(r*r, 0., (b*r)**2, best)
        u = sin(theta)*f+cos(theta)*a
        v = cos(theta)*f-sin(theta)*a
        x = (u@v)/np.linalg.norm(u)
        w = v@v-x*x
        results.append((u@u, x, w))
    tau = r*r*(cos(delta)**2+b*b*sin(delta)**2)
    size = r*r*(1-b*b)*cos(delta)*sin(delta)/sqrt(tau)
    w = b*b*r**4/tau
    np.testing.assert_allclose(results, [(tau, -size, w), (tau, size, w)])
    assert size > 3 and w > 9
    assert (2*norm.cdf(3)-1)*chi2.cdf(9, 2) > .98


def test_chart_for_interior_fit():
    q = cutoff(100.)
    assert q == pytest.approx(3.88937525, abs=2e-8)
    for theta in [atan(sqrt(q/72)), .47, pi/4, 1.2]:
        for w in [1., 5., 12.]:
            a = q/1.018
            f, acc = pair(100., sqrt(a), w, theta)
            assert f@acc > 0
            mat = np.array([[f@f, f@acc], [f@acc, acc@acc]])
            l = np.linalg.eigvalsh(mat)[0]
            d = a+w-l
            assert d*(1-l/100) == pytest.approx(a)
            assert l*(1+d/100) == pytest.approx(w)
            assert interior_score(100., a, w) == pytest.approx(d/(1+l*l/(9*(101+a+w))))


@pytest.mark.parametrize("q", [1., 2., 3.889375, 5., 7., 8.])
def test_peak_is_between_lower_edges(q):
    s = [interior_score(100., q/1.018, w) for w in [1., 5., 12.]]
    assert s[0] < q < s[1] and s[2] < q


def test_endpoint_gap_and_midpoint_tail():
    assert (1+289/1188)/83 > 1/67
    assert 69*(1/sqrt(67)-1/sqrt(72))**2/(2/3) > .001
    assert .001/(20*sqrt(31))*(chi2.sf(30, 3)-chi2.sf(31, 3)) > 1e-12
    assert chi2.sf(100, 3) < 2e-21
    assert chi2.sf(8, 3) < .05 < 2*norm.sf(1.5)-chi2.sf(10, 3)
    q = cutoff(100.)
    for angle in [0., .1, atan(sqrt(q/72))]:
        for theta in [angle, pi/2-angle]:
            tail = conditional_tail(q, 100., theta, 3, saturation=1., perturbation=0.)
            assert tail < .05-1e-9


def test_moving_level_keeps_size_and_increases_power():
    q = cutoff(100.)
    args = (100., q/1.018, q)
    old = shifted_interval(*args, 0.)
    new = shifted_interval(*args, .00001)
    np.testing.assert_allclose(old, (2.397222, 9.515520), atol=1e-6)
    for w, wp in zip(old, new):
        assert expm1(-w/2)-expm1(-wp/2) == pytest.approx(.00001)
    assert interval_probability(old, 0.) == pytest.approx(interval_probability(new, 0.))
    for nu in [.01, 1., 10., 50., 100.]:
        assert interval_probability(new, nu) > interval_probability(old, nu)


def test_invalid_exchanges_do_not_produce_probabilities():
    with pytest.raises(ValueError):
        paired_energy(2., width=.1)
    with pytest.raises(ValueError):
        ordered_tail([0.], [1.], 1.)
    with pytest.raises(ValueError):
        interior_score(0., 1., 1.)
    with pytest.raises(ValueError):
        shifted_interval(100., 4., 1., 0.)
