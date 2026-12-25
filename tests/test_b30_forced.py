"""B30. Asking the level at each size of leftover does not by itself force T116's rule: rules that meet it and differ.

Given U and the leftover l the redraws lie on one curve, B = D(z) + l - z^2, with z the redraw's component along U and

    D(z) = max over T of 2 sqrt(tau) z T - (tau - l) T^2,   -tan(phi) <= T <= cot(phi),

the rise; the T that attains it is the tangent of the angle to the best mass, so z > z0 (the turning point of D) is the
side of larger masses. z has density proportional to exp(-D/2) B^((n-3)/2) (1 + T^2). Any score without atoms on this
curve, judged by its own tail there, is exact at each leftover (T116 (8)). None of the rules here is proposed for use.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from success_test import draw, read                                                               # noqa: E402

from met.cut_given_leftover import at_mass, least_cost, pooled, tail_given_leftover
from met.ours37e_clr import clr_keeps_arc_many

MID = math.pi / 4


def rise_on_curve(z, tau, ell, phi):
    ends, g, root = np.array([-math.tan(phi), 1 / math.tan(phi)]), tau - ell, math.sqrt(tau)
    if g > 0:
        T = np.clip(root * z / g, *ends)
    else:
        T = np.where(2 * root * z * (ends[1] - ends[0]) >= g * (ends[1] ** 2 - ends[0] ** 2), ends[1], ends[0])
    return 2 * root * z * T - g * T * T, T


def tail(score, tau, c, k, phi, n, m=100_001):
    """The share of redraws with this U and leftover whose score is at least the observed score."""
    ell = float(least_cost(tau, c, k, phi)[0])
    ends, root = np.array([-math.tan(phi), 1 / math.tan(phi)]), math.sqrt(tau)
    wide = np.sqrt(ell * (1 + ends ** 2))
    z = np.linspace(max((root * ends - wide).min(), -12), min((root * ends + wide).max(), 12), m)
    z = .5 * (z[1:] + z[:-1])
    D, T = rise_on_curve(z, tau, ell, phi)
    B = np.maximum(D + ell - z * z, 0.)
    w = np.exp(-.5 * (D - D.min())) * B ** ((n - 3) / 2) * (1 + T * T)
    z0 = 0. if ell <= tau else -(ell - tau) / math.tan(2 * phi) / root
    zo = c / root
    Do, To = rise_on_curve(np.array(zo), tau, ell, phi)
    seen, all_ = score(zo, Do, To, z0, tau, ell, phi), score(z, D, T, z0, tau, ell, phi)
    if isinstance(all_, tuple):                              # judged within a group of redraws
        same = all_[1] == seen[1]
        return float(w[same & (all_[0] >= seen[0])].sum() / w[same].sum())
    return float(w[all_ >= seen].sum() / w.sum())


def rise(z, D, T, z0, tau, ell, phi):
    return D


def one_sided(z, D, T, z0, tau, ell, phi):                   # reads which way the readings pull
    return z


def tilted(z, D, T, z0, tau, ell, phi):                      # respects the exchange of force and acceleration
    return D * (1 + .5 * math.cos(2 * phi) * np.sign(z))


def by_side(z, D, T, z0, tau, ell, phi):                     # compares with redraws whose best mass is on the same side
    return D, z > z0


def halved_at_an_end(z, D, T, z0, tau, ell, phi):            # reads no side; breaks the order within one
    ends = (-math.tan(phi), 1 / math.tan(phi))
    return D * np.where((T <= ends[0]) | (T >= ends[1]), .5, 1.)


def slope(z, D, T, z0, tau, ell, phi):
    return np.abs(z)


def weighted(lam, harmonic=2, wave=np.sin):
    """T90 section 3's score: the curve's slope reweighted by 1 + lam wave(harmonic u), summed from the best mass."""
    x, wx = np.polynomial.legendre.leggauss(16)

    def score(z, D, T, z0, tau, ell, phi):
        d = np.arctan(np.asarray(T, float))[..., None]
        s, h = .5 * d * (x + 1), .5 * d * wx
        c = math.sqrt(tau) * np.asarray(z, float)[..., None]
        k = np.asarray(D, float)[..., None] + ell
        fall = 2 * c * np.cos(2 * s) + (k - tau) * np.sin(2 * s)                 # minus the slope of the curve
        return ((1 + lam * wave(harmonic * (phi + s))) * fall * h).sum(axis=-1)
    return score


def of(f, a, mass, *scores):
    A, C, Bq, n = pooled([(f, a)])
    phi = math.atan(mass)
    seen = [float(v) for v in at_mass(A, C, Bq, phi)]
    assert tail(rise, *seen, phi, n) == pytest.approx(float(tail_given_leftover(*seen, phi, n)), abs=2e-4)
    return [tail(s, *seen, phi, n) for s in (rise, *scores)]


@pytest.mark.parametrize("f,a,mass,score,held,other", [
    ((3.5, 0, 0), (.5, 1, 0), 1, one_sided, .0699, .0349),
    ((.5, 0, 0), (-2, .5, 0), 1, one_sided, .0094, .9953),
    ((4, 0, 0), (3, 2, 0), 3, tilted, .0714, .0326),
    ((3, 2, 0), (4, 0, 0), 1 / 3, tilted, .0714, .0326),        # the same reading with force and acceleration exchanged
    ((2, 0, 0), (1, 3, 0), 3, by_side, .0341, .0748),
    ((.5, 0, 0), (.5, 3, 0), 1, halved_at_an_end, .0634, .0161),
    ((2, 0, 0), (-.5, 3.5, 0), 3, slope, .0095, .2534),
    ((2, 2.5, 0), (3.5, 0, 0), .2, weighted(.7), .0596, .0384),
    ((0, 1.5, 0), (5, 0, 0), .5, weighted(.7), .0434, .0532),
    ((4, 1, 0), (1, 1, 0), 1, weighted(.7, 6, np.cos), .0594, .0312),
])
def test_rules_exact_at_each_leftover_that_decide_differently(f, a, mass, score, held, other):
    # Each pair falls on both sides of .05.
    assert of(f, a, mass, score) == pytest.approx([held, other], abs=3e-4)
    assert (held > .05) != (other > .05)


def test_at_45_degrees_the_exchange_brings_these_back_to_the_rise():
    rng = np.random.default_rng(30)
    for _ in range(6):
        f, a = 1.5 + rng.standard_normal(3), 1 + rng.standard_normal(3)
        p = of(f, a, 1., tilted, by_side, slope, weighted(.7))
        assert p == pytest.approx([p[0]] * 5, abs=2e-3)


SCORES = {"rise": rise, "tilted": tilted, "by_side": by_side, "halved": halved_at_an_end}


def _series(mass, push, m, seed):
    phi, st = math.atan(mass), read(*draw(np.random.default_rng(seed), m, 1, 3, math.atan(mass), push))
    K = st.curve(phi)
    tau, c = st.A + st.B - K, math.sin(phi) * math.cos(phi) * (st.A - st.B) + math.cos(2 * phi) * st.C
    drop = {name: np.array([tail(s, *x, phi, 3, m=1501) for x in zip(tau, c, K)]) <= .05 for name, s in SCORES.items()}
    drop["ours37e"] = ~clr_keeps_arc_many(K - st.least, tau, phi, math.pi / 2, 3, .05)
    return phi, tau, c, st.least, drop


def test_they_hold_the_level_in_each_fifth_of_leftover():
    # Mass .5, pushes 0 and 1.5, 4,000 series each. A coarse check (the exactness is a proof), with ours37e as the
    # control: it is not at the level at each size of leftover, and fails the same tolerance.
    total = {}
    for push in (0., 1.5):
        *_, least, drop = _series(.5, push, 4000, 301)
        fifth = np.argsort(np.argsort(least)) * 5 // 4000
        for name, d in drop.items():
            total[name] = total.get(name, 0) + np.bincount(fifth, d, 5) / 1600
    off = {name: np.abs(d - .05).max() / math.sqrt(.05 * .95 / 1600) for name, d in total.items()}
    assert off.pop("ours37e") > 4.5
    assert max(off.values()) < 4, off


def test_which_side_is_dropped():
    # Mass .2, push 1.5: T116's rule drops the true mass mostly when the best mass is too large; `by_side` 5% each way.
    phi, tau, c, least, drop = _series(.2, 1.5, 4000, 301)
    above = c > np.where(least > tau, -(least - tau) / math.tan(2 * phi), 0.)
    share = {name: [d[above].mean(), d[~above].mean()] for name, d in drop.items()}
    assert share["rise"][0] > .07 and share["rise"][1] < .01
    assert share["by_side"] == pytest.approx([.05, .05], abs=.02)


@pytest.mark.parametrize("ell,below", [(46., False), (48., True)])
def test_at_zero_mass_the_level_cannot_be_exact_at_a_large_leftover(ell, below):
    # The probability of a positive rise given U and the leftover, n = 3: the closed form against the integral over the
    # redraws whose least is inside the arc, beside those whose least is zero mass itself (density f_3(l) / 2).
    g = ell / (ell - 2)
    tau = ell + g
    z = np.linspace(0, 12, 200_001)
    z = .5 * (z[1:] + z[:-1])
    inside = np.sum(np.exp(-z * z / 2) / math.sqrt(2 * math.pi) * chi2.pdf(ell * (1 + z * z / g), 2)
                    * (1 + tau * z * z / g ** 2)) * 12 / 200_000
    q = inside / (inside + chi2.pdf(ell, 3) / 2)
    h = math.sqrt(g / tau) * (1 + 1 / g)
    assert q == pytest.approx(h / (h + 2 * math.sqrt(ell / (2 * math.pi))), rel=1e-6)
    assert (q < .05) == below
    # T116's own tail there, just above rise zero, is this probability.
    assert float(tail_given_leftover(tau, math.sqrt(tau) * 1e-6, ell, 0., 3)) == pytest.approx(q, abs=1e-4)


def test_the_pushes_must_be_free():
    # Pushes known to lie in a plane, e perpendicular to it: the level 2 alpha on one side of the plane and nothing on the
    # other is exact at every push of the plane and every leftover, and not at a push off it.
    share = {}
    for off in (0., 1.):
        rng = np.random.default_rng(302)
        f = np.array([3 * math.sin(MID), 0, off * math.sin(MID)]) + rng.standard_normal((40_000, 3))
        a = np.array([3 * math.cos(MID), 0, off * math.cos(MID)]) + rng.standard_normal((40_000, 3))
        u, v = (f + a) / math.sqrt(2), (f - a) / math.sqrt(2)
        tau, c, k = (u * u).sum(1), (u * v).sum(1), (v * v).sum(1)
        p = np.concatenate([tail_given_leftover(*x, MID, 3) for x in zip(*(np.array_split(q, 40) for q in (tau, c, k)))])
        drop = (p <= .1) & (u[:, 2] > 0)
        least = least_cost(tau, c, k, MID)[0]
        low = least < np.median(least)
        share[off] = [drop[low].mean(), drop[~low].mean()]
    assert share[0.] == pytest.approx([.05, .05], abs=.007)
    assert np.mean(share[1.]) == pytest.approx(.0841, abs=.006)


def _two_leasts(mass, push, m, seed, n=3):
    """The least over every direction, the least on the arc, and whether the best direction is off the arc."""
    rng, phi = np.random.default_rng(seed), math.atan(mass)
    e = np.eye(n)[0] * push
    f, a = math.sin(phi) * e + rng.standard_normal((m, n)), math.cos(phi) * e + rng.standard_normal((m, n))
    A, C, B = (f * f).sum(1), (f * a).sum(1), (a * a).sum(1)
    free = .5 * (A + B) - np.hypot(.5 * (A - B), C)
    return free, np.where(C > 0, free, np.minimum(A, B)), C < 0


def _gap(x, y):
    both = np.sort(np.concatenate([x, y]))
    return np.abs(np.searchsorted(np.sort(x), both, "right") / x.size - np.searchsorted(np.sort(y), both, "right") / y.size).max()


def test_what_the_leftover_carries_about_the_mass():
    m = 200_000                                       # a gap of .0052 between two samples of one law is the 1% point
    for push in (0., 2.):
        (x, xa, xo), (y, ya, yo) = _two_leasts(.05, push, m, 1), _two_leasts(1., push, m, 2)
        assert _gap(x, y) < .0055                     # every direction: the push matters, the mass does not
        assert _gap(xa, ya) <= abs(xo.mean() - yo.mean()) + .006                 # the arc: at most the off-arc shares
        assert (_gap(xa, ya) > .03) == (push > 0)     # and the failure is real once there is a push
    none, strong = _two_leasts(1., 0., m, 3)[0], _two_leasts(1., 60., m, 4)[0]
    assert np.mean(none > 1) == pytest.approx(math.exp(-1), abs=.005)
    assert np.mean(strong > 1) == pytest.approx(chi2.sf(1, 2), abs=.005)


def test_two_geometries_the_leftover_does_carry_the_mass():
    # Noise ratios 100 and 1/100, push 40 each, least over masses of both signs: in the limit the mean is 5 at zero mass
    # and 5 - 2/pi at mass one. (Scan of the summed cost, 4,000 series.)
    rng = np.random.default_rng(303)
    t = np.concatenate([[0.], np.geomspace(1e-5, 1e5, 1201)])
    t = np.concatenate([-t[::-1], t])
    means = []
    for mass in (0., 1.):
        total = 0.
        for ratio in (100., .01):
            phi = math.atan(mass / ratio)
            f, a = (40 * g * np.eye(3)[0] + rng.standard_normal((4000, 3)) for g in (math.sin(phi), math.cos(phi)))
            x = t[None] / ratio
            total = total + ((f * f).sum(1)[:, None] - 2 * x * (f * a).sum(1)[:, None] + x * x * (a * a).sum(1)[:, None]) / (1 + x * x)
        means.append(total.min(axis=1).mean())
    assert means[0] - means[1] == pytest.approx(2 / math.pi, abs=.25)
