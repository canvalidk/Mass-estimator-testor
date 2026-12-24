"""B29. T116 checked by a route that shares no code with met/cut_given_leftover.py.

`held` below is that route. Write a redraw as (z, B): z its standard normal component along U, B the energy of the
rest, and a mass as t, the tangent of its angle from the candidate, t0 = -tan(phi) <= t <= t1 = cot(phi). The cost
of t is ((sqrt(tau) t - z)^2 + B) / (1 + t^2). So for each z exactly one B gives the leftover l,

    B(z) = max over t of  l (1 + t^2) - (sqrt(tau) t - z)^2,

the least sits at the t that attains it, and the leftover grows with B at the rate 1 / (1 + t^2). The integral runs
over z: no parameter is the rise, and nothing sorts the redraws by where their least sits. The strict xfails at the
end name what the check found wrong in the code; T116, "Checked (B29)", has the account.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from level_by_leftover import level_cell                                                          # noqa: E402

from met.cut_given_leftover import at_mass, least_cost, pooled, quote_given_leftover, tail_given_leftover
from met.ours37e import isotropic, ours37e

HALF_PI, MID = math.pi / 2, math.pi / 4
X, W = np.polynomial.legendre.leggauss(40)


def leftover(tau, c, k, phi):
    """The least of the cost over t, by its stationary points and its two ends."""
    t = [-math.tan(phi), 1 / math.tan(phi)]
    if c:                                   # (tau - k) t = c (1 - t^2)
        h = (tau - k) / (2 * c)
        t += [r for r in (-h + math.hypot(h, 1), -h - math.hypot(h, 1)) if t[0] < r < t[1]]
    elif tau > k:
        t.append(0.)
    return max(0., min((tau * x * x - 2 * c * x + k) / (1 + x * x) for x in t))


def held(tau, c, k, phi, n, ell=None):
    """p^L by integrating over z; for tau > 0 and a leftover above zero."""
    ell = leftover(tau, c, k, phi) if ell is None else ell
    rise, g, root = k - ell, tau - ell, math.sqrt(tau)
    ends = np.array([-math.tan(phi), 1 / math.tan(phi)])

    def reach(d, T):                        # the furthest z towards T at which the rise is still at most d
        t = np.full_like(d, T) if g <= 0 else np.minimum(T, np.sqrt(d / g))
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(t > 0, (d / t + g * t) / (2 * root), 0.)

    def rise_at(z):
        t = np.where(z > 0, ends[1], ends[0]) if g <= 0 else np.clip(root * z / g, *ends)
        d = 2 * root * t * z - g * t * t
        if g <= 0:                          # the greater of the two ends
            other = np.where(z > 0, ends[0], ends[1])
            e = 2 * root * other * z - g * other * other
            d, t = np.maximum(d, e), np.where(e > d, other, t)
        return d, t

    wide = np.sqrt(ell * (1 + ends ** 2))   # B >= 0 between these
    lo, hi = (root * ends - wide).min(), (root * ends + wide).max()
    turn = 0. if g > 0 else min(max((ell - tau) * -ends.sum() / (2 * root), lo), hi)      # the least rise
    base = float(rise_at(np.array(turn))[0])
    levels = base + np.arange(0, 60, .5) ** 2
    cuts = [lo, hi, turn, *(ends * g / root), *reach(levels, ends[1]), *-reach(levels, -ends[0])]
    if rise > base:
        cuts += [float(reach(np.array(rise), ends[1])), -float(reach(np.array(rise), -ends[0]))]
    cuts = np.unique(np.clip(cuts, lo, hi))
    a, b = cuts[:-1, None], cuts[1:, None]
    z = .5 * (a + b) + .5 * (b - a) * X
    d, t = rise_at(z)
    B = np.maximum(ell + d - z * z, 0.)
    w = .5 * (b - a) * W * np.exp(-.5 * (d - base)) * B ** ((n - 3) / 2) * (1 + t * t)
    middle = rise_at(.5 * (a + b))[0][:, 0] >= rise
    return w[middle].sum() / w.sum()


def cases(m, seed=20261229):
    """A quarter within 1e-3 of zero mass, a quarter within 1e-3 of infinite mass; tau from .05 to 300; a third drawn
    from the redraws' own law, a third with the rise pushed up, a third with the energy along the line kept low."""
    rng = np.random.default_rng(seed)
    for i in range(m):
        n, place, aim = (3, 6, 15, 30)[i % 4], (i // 4) % 4, (i // 16) % 3
        off = 10 ** rng.uniform(-5, -3)
        phi = off if place == 0 else HALF_PI - off if place == 1 else rng.uniform(.01, HALF_PI - .01)
        tau = math.exp(rng.uniform(math.log(.05), math.log(300)))
        z, B = rng.standard_normal(), rng.chisquare(n - 1)
        if aim == 1:
            z += np.sign(z) * rng.uniform(0, 2.5)
        if aim == 2:
            tau = math.exp(rng.uniform(math.log(.05), math.log(max(.06, .8 * B))))
        yield tau, math.sqrt(tau) * z, z * z + B, phi, n


def test_the_tail_against_the_other_route_on_1200_cases():
    cs = list(cases(1200))
    tau, c, k, phi, n = map(np.array, zip(*cs))
    ell = np.array([leftover(*x[:4]) for x in cs])
    assert (np.minimum(phi, HALF_PI - phi) <= 1e-3).sum() >= 600 and (ell > tau).sum() >= 300
    assert np.abs(ell - least_cost(tau, c, k, phi)[0]).max() < 1e-8
    other = np.array([held(*x) for x in cs])
    code = np.array([float(tail_given_leftover(*x)) for x in cs])
    assert np.abs(other - code).max() < 1e-6
    assert np.array_equal(other > .05, code > .05)


def test_the_other_route_against_redraws_counted():
    # Two redraw counts, one with its least inside the arc and one with the leftover above tau; error about .003.
    rng = np.random.default_rng(29)
    for tau, z, B, phi, n in [(5., .7, 2., .7, 3), (1., .5, 6., .8, 6)]:
        c, k = math.sqrt(tau) * z, z * z + B
        ell = leftover(tau, c, k, phi)
        zs, Bs = rng.standard_normal(4_000_000), rng.chisquare(n - 1, 4_000_000)
        t = np.array([-math.tan(phi), 1 / math.tan(phi)])[:, None]
        ks = zs * zs + Bs
        L = (((math.sqrt(tau) * t - zs) ** 2 + Bs) / (1 + t * t)).min(axis=0)
        h = (tau - ks) / (2 * math.sqrt(tau) * zs)
        for r in (-h + np.hypot(h, 1), -h - np.hypot(h, 1)):
            inside = (r > t[0]) & (r < t[1])
            L = np.where(inside, np.minimum(L, ((math.sqrt(tau) * r - zs) ** 2 + Bs) / (1 + r * r)), L)
        band = np.abs(L - ell) < .01 * ell
        assert band.sum() > 15_000
        assert held(tau, c, k, phi, n) == pytest.approx(np.mean((ks - L)[band] >= k - ell), abs=.015)


def test_the_level_at_four_levels_by_fifths():
    # Two cells of Table 4 at 20,000 series; the full table is `python tools/level_by_leftover.py --levels`.
    for job in [(0, 1, .05, 0., 20000), (13, 5, 1., 1.5, 20000)]:
        dropped, size = level_cell(job)[3:]
        a = np.array([.5, .1, .05, .01])[:, None]
        z = (dropped - a * size) / np.sqrt(a * (1 - a) * size)
        assert np.abs(z).max() < 4


def test_the_first_curve_is_two_arcs_that_meet_at_rise_zero():
    # T116 section 3 says the rise is monotone on each of three curves; on the first it falls to zero and rises again.
    points = [(z, 2 + z * z) for z in (-1., 0., 1.)]
    seen = [(leftover(4., 2 * z, z * z + B, MID), z * z + B - 2.) for z, B in points]
    assert np.allclose(seen, [(2, 2), (2, 0), (2, 2)])


def test_one_reading_on_the_arc_needs_the_leftover():
    # T116 (4) is for the least over every direction. On the arc the lifted curve alone (height 3, rise 1) does not
    # settle p^L for one 3D reading: the blend is .479 whatever the leftover is.
    p = [held(2. + l, math.sqrt(2.), 1. + l, MID, 3, l) for l in (.001, .1, 1., 5.)]
    assert p == pytest.approx([.277, .387, .464, .469], abs=1e-3)
    code = [float(tail_given_leftover(2. + l, math.sqrt(2.), 1. + l, MID, 3)) for l in (.001, .1, 1., 5.)]
    assert code == pytest.approx(p, abs=1e-6)
    assert 2 / 3 * chi2.sf(1, 1) + 1 / 3 * chi2.sf(1, 3) == pytest.approx(.479, abs=1e-3)


def test_a_strong_push_does_not_settle_the_set_when_the_leftover_is_as_large():
    # T116 (5) holds at a fixed leftover. With tau - l = 5 fixed the tail does not tend to chi-square on one.
    rise = chi2.isf(.05, 1)
    p = [held(tau, math.sqrt(5 * rise), rise + tau - 5, MID, 3, tau - 5) for tau in (1e3, 1e4, 1e5)]
    assert p[-1] == pytest.approx(.0873, abs=1e-3) and min(p) > .08
    assert held(1e5, math.sqrt((1e5 - 2) * rise), rise + 2, MID, 3, 2.) == pytest.approx(.05, abs=1e-4)


def test_near_an_end_the_two_rules_differ_at_any_push():
    # The other condition (5) needs: the ends many noise units away. One reading, push 1000, best mass .0018.
    # Zero mass is dropped by both; the lower edges stay apart by the same share of a noise unit as the push grows.
    for push in (1e2, 1e3):
        A, C, Bq, n = pooled([((1.8, 2, 1), (push, 0, 0))])

        def p(x):
            return held(*at_mass(A, C, Bq, x / push), x / push, n)
        assert p(.255) < .05 < p(.28)
        kept = ours37e([isotropic(np.array([1.8, 2, 1]), np.array([push, 0, 0]), 1., 1.)])["intervals"]
        assert push * kept[0][0] == pytest.approx(.155, abs=2e-3)


def test_at_an_end_the_leftover_itself_has_an_atom():
    # The candidate at zero mass: the far end then costs tau whatever the redraw is, so L = tau has positive
    # probability, and there p^L = Pr(chi2_n >= k) / Pr(chi2_n >= tau). Counted on 1,000,000 redraws, tau 1, k 4.
    rng = np.random.default_rng(290)
    z, B = rng.standard_normal(1_000_000), rng.chisquare(2, 1_000_000)
    at_far_end = (z <= 0) & (z * z + B >= 1.)
    assert at_far_end.mean() == pytest.approx(chi2.sf(1, 3) / 2, abs=.002)
    assert np.mean((z * z + B)[at_far_end] >= 4.) == pytest.approx(chi2.sf(4, 3) / chi2.sf(1, 3), abs=.003)


# What the check found wrong in met/cut_given_leftover.py. None touches the rule or T116's tables.

@pytest.mark.xfail(strict=True, reason="B29: the end curves are cut at B = (sqrt(n) + 10)^2, which a leftover of 144 passes; "
                                       "code .0351 (mass .7 dropped), right .0691 (kept)")
def test_a_very_large_leftover():
    phi = math.atan(.7)
    seen = at_mass(144., 0., 156.25, phi)
    right = held(*seen, phi, 3)
    assert right == pytest.approx(.0691, abs=1e-4)
    assert float(tail_given_leftover(*seen, phi, 3)) == pytest.approx(right, abs=1e-6)


@pytest.mark.xfail(strict=True, reason="B29: a kept set narrower than the scan's step is missed; code [], right about 1.0004 to 1.0041")
def test_a_very_strong_push_keeps_its_best_mass():
    q = quote_given_leftover([((1503.3, .5, 0), (1500, 0, .8))])
    assert q["best_mass"] == pytest.approx(1.0022, abs=1e-4)
    assert any(lo <= q["best_mass"] <= hi for lo, hi in q["intervals"])


@pytest.mark.xfail(strict=True, reason="B29: no energy along the line gives nan where every redraw ties; code nan, right 1")
def test_exactly_opposed_readings_at_the_mass_between():
    assert float(tail_given_leftover(0., 0., 18., MID, 3)) == 1.


@pytest.mark.xfail(strict=True, reason="B29: the floor on a zero leftover passes tau near the end; code adds 1.8e6 to infinity")
def test_no_force_at_all_adds_no_piece_at_infinite_mass():
    assert len(quote_given_leftover([((0, 0, 0), (4, 0, 1))])["intervals"]) == 1


@pytest.mark.xfail(strict=True, reason="B29: a gap of .001 radians falls between two scanned angles; code one piece, right two")
def test_a_narrow_gap_in_the_kept_set():
    A, C, Bq, n = pooled([((3, 0, 0), (0, 3.785793, 0))])
    phi = math.atan(4.49)
    assert held(*at_mass(A, C, Bq, phi), phi, n) < .05
    assert len(quote_given_leftover([((3, 0, 0), (0, 3.785793, 0))])["intervals"]) == 2


@pytest.mark.xfail(strict=True, reason="B29: an end is judged just inside it, past the atom L = tau; code .2231, by section 1 .3263")
def test_a_candidate_on_an_end_when_the_far_end_holds_the_least():
    # tau 1, k 4, z -.5: the least is at the far end. The level holds either way; only masses 0 and infinity are concerned.
    assert float(tail_given_leftover(1., -.5, 4., 0., 3)) == pytest.approx(chi2.sf(4, 3) / chi2.sf(1, 3), abs=1e-4)
