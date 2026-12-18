"""T116. The cut with the leftover held: its reference law, its level at each size of leftover, and what it changes."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from success_test import draw, keeps, read                                                        # noqa: E402

from met.cut_given_leftover import at_mass, least_cost, pooled, quote_given_leftover, tail_given_leftover
from met.ours37e import isotropic, ours37e

MID = math.pi / 4


def _seen(tau, ell, rise):
    """A reading whose least is inside the arc, with this energy along the line, leftover and rise at the candidate."""
    return tau, np.sqrt((tau - ell) * rise), rise + ell


@pytest.mark.parametrize("tau,z,B", [(60., 1.3, 2.0), (80., .8, 3.5), (90., 2.0, .4)])
def test_one_reading_is_a_blend_of_two_chi_squared_tails(tau, z, B):
    # T116 (4): weight 1/(1 + tau - leftover) on three components, the rest on one. The energy along the line is
    # large enough here that no redraw worth counting has its least on an end of the arc.
    c, k = np.sqrt(tau) * z, z * z + B
    ell, _ = least_cost(tau, c, k, MID)
    w = 1 / (1 + tau - ell)
    blend = (1 - w) * chi2.sf(k - ell, 1) + w * chi2.sf(k - ell, 3)
    assert float(tail_given_leftover(tau, c, k, MID, 3)) == pytest.approx(float(blend), abs=1e-7)


@pytest.mark.parametrize("n,tau,ell,rise", [(9, 60., 7., 3.), (6, 70., 4., 5.), (9, 80., 12., 4.5)])
def test_reference_law_of_the_rise(n, tau, ell, rise):
    # T116 (3): density D^-1/2 e^-D/2 (D + tau)^((n-3)/2) (D + tau - leftover), written with D = t^2.
    def g(t):
        return 2 * np.exp(-t * t / 2) * (t * t + tau) ** ((n - 3) / 2) * (t * t + tau - ell)
    formula = quad(g, np.sqrt(rise), 12)[0] / quad(g, 0, 12)[0]
    assert float(tail_given_leftover(*_seen(tau, ell, rise), MID, n)) == pytest.approx(formula, abs=1e-7)


def test_a_strong_push_gives_the_flat_mark_whatever_the_leftover():
    # T116 (5): the mark tends to 3.84 at every leftover; what is left at tau = 4000 is the weight 1/(1 + tau - l).
    for ell in (.1, 2., 6.):
        p = float(tail_given_leftover(*_seen(4000., ell, chi2.isf(.05, 1)), MID, 3))
        assert p == pytest.approx(.05 + (chi2.sf(chi2.isf(.05, 1), 3) - .05) / (4001. - ell), abs=1e-9)
        assert abs(p - .05) < 1e-4


def test_best_mass_is_kept_and_the_rival_score_decides_alike():
    # T116 (2) and (7). The rival is T89 section 4's J = D (1 + K / (1 + |U|^2 + K)), K = D + leftover.
    def rival(D, L, tau):
        return D * (1 + (D + L) / (1 + tau + D + L))
    rng = np.random.default_rng(116)
    inside = 0
    for _ in range(6):
        f, a = rng.standard_normal((2, 3)), 1.5 + rng.standard_normal((2, 3))
        A, C, Bq, n = pooled(list(zip(f, a)))
        phis = np.linspace(.05, 1.5, 40)
        seen = at_mass(A, C, Bq, phis)
        by_rise = tail_given_leftover(*seen, phis, n)
        assert np.array_equal(by_rise, tail_given_leftover(*seen, phis, n, score=rival))
        q = quote_given_leftover(list(zip(f, a)), scan=31)
        if 0 < q["best_mass"] < np.inf:        # a best mass on an end of the arc: T116, "What is not shown"
            best = np.arctan(q["best_mass"])
            assert float(tail_given_leftover(*at_mass(A, C, Bq, best), best, n)) > .999
            assert any(lo <= q["best_mass"] <= hi for lo, hi in q["intervals"])
            inside += 1
    assert inside >= 3


def test_kept_sets_beside_ours37e():
    # T116, Table 3. A strongly pushed pair that disagrees: the same set. One aligned reading: zero mass is kept.
    pair = [((50., 0, 0), (10, 0, 0)), ((80., 0, 0), (10, 0, 0))]
    held = quote_given_leftover(pair, scan=181)["intervals"]
    code = ours37e([isotropic(np.array(F), np.array(a, float), 1., 1.) for F, a in pair])["intervals"]
    assert len(held) == len(code) == 1 and held[0] == pytest.approx(code[0], abs=5e-3)
    one = [((1.8, 0, 0), (10, 0, 0))]
    held = quote_given_leftover(one, scan=181)["intervals"]
    code = ours37e([isotropic(np.array(F), np.array(a, float), 1., 1.) for F, a in one])["intervals"]
    assert held[0][0] == 0. and held[0][1] == pytest.approx(.393, abs=2e-3)
    assert code[0][0] == pytest.approx(.014, abs=2e-3) and code[0][1] == pytest.approx(.393, abs=2e-3)


def test_the_level_in_each_third_of_series():
    # T116 (1) and (6), one reading, no push, 6,000 series (sampling error per third about 0.5 points).
    # By leftover: held, the stated share in each third; ours37e over it in the low third and under it in the high
    # third (the study, 10,000 series: Table 1's first row). By the whole fluke at the true mass, both fall (T82 (13)).
    st = read(*draw(np.random.default_rng(20261218), 6000, 1, 3, MID, 0.))
    held, plain = keeps("leftover_held", st, MID), keeps("ours37e", st, MID)
    assert abs(held.mean() - .95) < .009 and abs(plain.mean() - .95) < .009
    third = np.digitize(st.least, np.quantile(st.least, [1 / 3, 2 / 3]))
    for t in range(3):
        assert abs(held[third == t].mean() - .95) < .016
    assert plain[third == 0].mean() > .97 and plain[third == 2].mean() < .92
    whole = st.curve(MID)
    top = whole >= np.quantile(whole, 2 / 3)
    assert held[top].mean() < .92 and plain[top].mean() < .92


@pytest.mark.parametrize("phi,tau,z,B,n", [
    (MID, 6., .9, 2.5, 3),            # an ordinary reading
    (1.45, 3., -1.2, 1.0, 3),         # a candidate near infinite mass, the best mass at zero
    (.2, 1.5, .4, 6.0, 6),            # the leftover above the energy along the line: no redraw has its least inside
    (.05, 9., .3, 1.0, 3),            # a candidate near zero mass
    (1.2, 2., 2.2, .3, 9),
])
def test_against_redraws_counted_one_by_one(phi, tau, z, B, n):
    # T116 section 3, the three curves together: 6,000,000 redraws given U, kept when their leftover is within 1.5%
    # of the observed one, the share with at least the observed rise counted. Sampling error 0.005 or less.
    c, k = np.sqrt(tau) * z, z * z + B
    ell, _ = least_cost(tau, c, k, phi)
    rng = np.random.default_rng(1160)
    zs, Bs = rng.standard_normal(6_000_000), rng.chisquare(n - 1, 6_000_000)
    Ls, _ = least_cost(tau, np.sqrt(tau) * zs, zs * zs + Bs, phi)
    band = np.abs(Ls - ell) < .015 * ell
    assert band.sum() > 20_000
    counted = np.mean((zs * zs + Bs - Ls)[band] >= k - ell)
    assert float(tail_given_leftover(tau, c, k, phi, n)) == pytest.approx(counted, abs=.012)


def test_more_nodes_change_nothing():
    st = read(*draw(np.random.default_rng(7), 400, 2, 3, .3, 1.5))
    K = st.curve(.3)
    tau, cross = st.A + st.B - K, math.sin(.3) * math.cos(.3) * (st.A - st.B) + math.cos(.6) * st.C
    coarse, fine = (tail_given_leftover(tau, cross, K, .3, st.n, nodes=m) for m in (96, 600))
    assert np.abs(coarse - fine).max() < 1e-6
