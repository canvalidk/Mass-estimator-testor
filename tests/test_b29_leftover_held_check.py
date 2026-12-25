"""B29. T116 checked by a route that shares no code with met/cut_given_leftover.py.

`held` below is that route. Write a redraw as (z, B): z its standard normal component along U, B the energy of the
rest, and a mass as t, the tangent of its angle from the candidate, t0 = -tan(phi) <= t <= t1 = cot(phi). The cost
of t is ((sqrt(tau) t - z)^2 + B) / (1 + t^2). So for each z exactly one B gives the leftover l,

    B(z) = max over t of  l (1 + t^2) - (sqrt(tau) t - z)^2,

the least sits at the t that attains it, and the leftover grows with B at the rate 1 / (1 + t^2). The integral runs
over z: no parameter is the rise, and nothing sorts the redraws by where their least sits. The tests at the end hold
what the check found wrong in the code, repaired since; T116, "Checked (B29)" and "The code repaired", has the account.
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


# What the check found wrong in met/cut_given_leftover.py, repaired since. None touches the rule or T116's tables.

def test_a_very_large_leftover():
    phi = math.atan(.7)
    seen = at_mass(144., 0., 156.25, phi)
    right = held(*seen, phi, 3)
    assert right == pytest.approx(.0691, abs=1e-4)
    assert float(tail_given_leftover(*seen, phi, 3)) == pytest.approx(right, abs=1e-6)


def test_a_very_strong_push_keeps_its_best_mass():
    q = quote_given_leftover([((1503.3, .5, 0), (1500, 0, .8))])
    assert q["best_mass"] == pytest.approx(1.0022, abs=1e-4)
    assert q["intervals"] == [pytest.approx((1.00037, 1.00405), abs=2e-5)]


@pytest.mark.parametrize("push", [1e4, 1e7, 1e10])
@pytest.mark.parametrize("mass", [.3, 1., 3.])
def test_at_a_strong_push_the_edges_are_1_96_noise_units_from_the_best_mass(push, mass):
    rng, phi = np.random.default_rng(int(math.log10(push))), math.atan(mass)
    e = push * np.eye(3)[0]
    pair = [(math.sin(phi) * e + rng.standard_normal(3), math.cos(phi) * e + rng.standard_normal(3)) for _ in range(3)]
    q = quote_given_leftover(pair)
    (lo, hi), best, size = *q["intervals"], q["best_mass"], math.sqrt(3) * push
    # The angle between two masses, from their difference. `size` leaves out the noise in the length, hence the last digits.
    turn = [size * abs(m - best) / (1 + m * best) for m in (lo, hi)]
    assert turn == pytest.approx([1.96, 1.96], abs=.002)


def test_exactly_opposed_readings_at_the_mass_between():
    assert float(tail_given_leftover(0., 0., 18., MID, 3)) == 1.


def test_no_force_at_all_adds_no_piece_at_infinite_mass():
    assert len(quote_given_leftover([((0, 0, 0), (4, 0, 1))])["intervals"]) == 1


def test_a_narrow_gap_in_the_kept_set():
    A, C, Bq, n = pooled([((3, 0, 0), (0, 3.785793, 0))])
    phi = math.atan(4.49)
    assert held(*at_mass(A, C, Bq, phi), phi, n) < .05
    assert len(quote_given_leftover([((3, 0, 0), (0, 3.785793, 0))])["intervals"]) == 2


def test_a_candidate_on_an_end_when_the_far_end_holds_the_least():
    # tau 1, k 4, z -.5: the least is at the far end. The level holds either way; only masses 0 and infinity are concerned.
    assert float(tail_given_leftover(1., -.5, 4., 0., 3)) == pytest.approx(chi2.sf(4, 3) / chi2.sf(1, 3), abs=1e-4)


# What two rounds of attack found, on drafts of the repair or on the code before it.

@pytest.mark.parametrize("f,a,level,right", [
    # A piece next to an end, narrower than the first scanned angle.
    ((12, 0, 0), (-.02, .002, 0), .95, [(0, .0012932), (7.15726, math.inf)]),
    ((16, 0, 0), (-.05, .007, 0), .95, [(0, .0005698), (9.78699, math.inf)]),
    # Exactly orthogonal readings: the last edge is infinite mass itself.
    ((1.5, 0, 0), (0, 2.9, 0), .95, [(0, 1.87259), (5.17453, math.inf)]),
    ((1, 0, 0), (0, 2.7, 0), .95, [(0, 1.50775), (3.47167, math.inf)]),
    # The best mass is an end of the arc: kept at every level.
    ((18680.1, 0, 0), (-3.9, .22, 0), .5, [(math.inf, math.inf)]),
    ((-2.3, .16, 0), (12619.3, 0, 0), .5, [(0, 0)]),
    # No force: infinite mass is judged among the redraws whose least is at the far end, as zero mass is.
    ((0, 0, 0), (.2, .5, .3), .95, [(0, .965215), (math.inf, math.inf)]),
    ((.2, .5, .3), (0, 0, 0), .95, [(0, 0), (1.036039, math.inf)]),
    # Strongly opposed readings, and readings far below the noise.
    ((2e5, .01, 0), (-2e5, 0, 0), .95, [(0, math.inf)]),
    ((1500, .5, 0), (-1503, 0, .8), .95, [(0, 0), (1.177039, math.inf)]),
    ((1e-90, 0, 0), (0, 2e-90, 0), .95, [(0, math.inf)]),
    # A thin piece just below the mass at which the energy along the line equals the leftover, where p_L has a cusp.
    ((8.1, 0, 0), (-7.7, 3.4, 0), .95, [(0, .0225565), (.0417430, .0419914), (.0670660, 2.40386), (6.93667, math.inf)]),
    ((5.6, 0, 0), (-5.5, 2.2, 0), .9,
     [(0, .01323558), (.05970747, .06051320), (.09193203, 1.743247), (2.593962, math.inf)]),
])
def test_sets_that_reach_an_end_of_the_arc(f, a, level, right):
    got = quote_given_leftover([(f, a)], level=level)["intervals"]
    assert len(got) == len(right)
    for x, y in zip(got, right):
        assert x == pytest.approx(y, rel=1e-5)


def test_those_edges_against_the_other_route():
    # `held` crosses .05 at each finite edge quoted above at 95%.
    for f, a, edges in (((12, 0, 0), (-.02, .002, 0), (.0012932, 7.15726)), ((16, 0, 0), (-.05, .007, 0), (.0005698, 9.78699)),
                        ((1.5, 0, 0), (0, 2.9, 0), (1.87259, 5.17453)), ((1, 0, 0), (0, 2.7, 0), (1.50775, 3.47167)),
                        ((0, 0, 0), (.2, .5, .3), (.965215,)), ((.2, .5, .3), (0, 0, 0), (1.036039,)),
                        ((1500, .5, 0), (-1503, 0, .8), (1.177039,)),
                        ((8.1, 0, 0), (-7.7, 3.4, 0), (.0225565, .0417430, .0419914, .0670660, 2.40386, 6.93667))):
        A, C, Bq, n = pooled([(f, a)])
        for m in edges:
            p = [held(*at_mass(A, C, Bq, math.atan(x)), math.atan(x), n) for x in (m * .999, m * 1.001)]
            assert min(p) < .05 < max(p), (f, a, m)


@pytest.mark.parametrize("scan", [2, 100, 720, 721])
def test_the_gap_beside_mass_one_is_found_whatever_the_scan(scan):
    # Nearly equal, opposed readings: at mass 1 the two ends cost the same, and p_L falls to 0 between there and 1.001.
    q = quote_given_leftover([((10, 0, 0), (-10.01, 0, 0))], scan=scan)
    assert [x for piece in q["intervals"] for x in piece] == pytest.approx([0, 0, .000677747, .9999444, 1.001, math.inf], rel=1e-6)


def test_a_flat_stretch_is_not_searched():
    # p_L is .1395 to rounding over a stretch of masses here; its ripples were once taken for turning points.
    q = quote_given_leftover([((6, 0, 0), (-.5, 6.3, 0))])
    assert q["intervals"] == [(0., math.inf)] and len(q["p"]) < 3000


def test_the_tail_next_to_an_end_and_at_strongly_opposed_readings():
    for phi in (1e-8, 1e-12, 1e-25):
        assert float(tail_given_leftover(9, -6, 5, phi, 3)) == pytest.approx(.3903, abs=1e-4)
    for push in (1., 1e8, 1e9):                              # infinite mass is the best allowed mass
        seen = at_mass(push ** 2, -.9 * push ** 2, .81 * push ** 2, math.pi / 2)
        assert float(tail_given_leftover(*seen, math.pi / 2, 3)) == 1.
    a = 1e4 - 5e-4                                           # not exactly opposed: mass 1 is dropped
    assert float(tail_given_leftover(*at_mass(1e8, -1e4 * a, a * a, MID), MID, 3)) < 1e-6
    assert float(least_cost(1e17, math.sqrt(1e17), 6., .7)[0]) == pytest.approx(5.)


@pytest.mark.parametrize("f,a", [((math.nan, 0, 0), (1, 0, 0)), ((1, 0, 0), (math.nan, 0, 0)), ((1e13, 0, 0), (1, 0, 0)),
                                 ((1e8, 0, 0), (-9e7, 1, 0))])
def test_readings_the_arithmetic_does_not_hold_are_refused(f, a):
    # The last misses every allowed mass by 9e7 noise units.
    with pytest.raises(ValueError):
        quote_given_leftover([(f, a)])


def test_ordinary_readings_give_no_warning():
    import warnings
    rng = np.random.default_rng(12)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for push in (0, 1, 5, 1e8):
            f, a = push * np.eye(3)[0] + rng.standard_normal((2, 3))
            q = quote_given_leftover([(f, a)], scan=61)
            assert any(lo <= q["best_mass"] <= hi for lo, hi in q["intervals"])
