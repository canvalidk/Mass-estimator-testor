"""Examples and identities in explore/e28-layer1-one-body.md.

The uniqueness and uniform limit arguments are analytic. These checks use the
tester's projection and split minimisations independently of the draft formulas.
"""
import math

import numpy as np
import pytest

from met.evidence import Curve, common_force, lump
from met.full import isotropic


def row(f, a, sf=1., sa=1.):
    return isotropic(np.atleast_1d(f), np.atleast_1d(a), sf, sa)


def test_changing_one_display_and_rejecting_a_different_proposal():
    assert Curve([row(4, 2)])(1.) == pytest.approx(2.)
    assert Curve([row(3, 2)])(1.) == pytest.approx(.5)
    m, vf, va = 2., 9., 4.
    f, a = np.array([4., -3.]), np.array([1., 2.])
    b = (m * va * f + vf * a) / (vf + m*m * va)

    def cost(force, accel):
        return Curve([row(force, accel, math.sqrt(vf), math.sqrt(va))])(m)

    old = cost(f, a)
    assert old == pytest.approx(np.sum((f - m*a)**2) / (vf + m*m * va))
    for step in (np.array([2., -1.]), np.array([-1., 4.])):
        assert cost(f + step, a) - old <= np.sum((f + step - m*b)**2 - (f - m*b)**2) / vf + 1e-12
        assert cost(f, a + step) - old <= np.sum((a + step - b)**2 - (a - b)**2) / va + 1e-12

    # The replacement acceleration in §1 exposes exactly the excess bill at u.
    u = b + np.array([-1., 2.])
    new_a = u + m * va / vf * (m*u - f)
    allowed = np.sum((new_a - u)**2 - (a - u)**2) / va
    excess = (m*m / vf + 1 / va) * np.sum((u - b)**2)
    assert cost(f, new_a) - old - allowed == pytest.approx(excess)
    assert excess > 0.


@pytest.mark.parametrize("rho", [1., 3.])
@pytest.mark.parametrize("data", [[(4., 2.)], [(2., -3.), (1., 1.)], [], [(1., 0.), (0., 1.)]])
def test_recover_two_sums_from_separate_continuations(data, rho):
    past = [row(rho*i*f, i*a, rho*i, i) for i, (f, a) in enumerate(data, 1)]
    r = 2.

    def winner(f, a):
        updated = Curve(past + [row(rho*f, a, rho, 1.)])
        _, angle = updated.least()
        return updated.mass_at(angle) / rho

    plus, minus = winner(2*r, r), winner(r, 2*r)
    assert 0 < minus < plus < math.inf
    wp, wm = plus - 1 / plus, minus - 1 / minus
    e = 6*r*r / (wp - wm)
    assert e - 2*r*r == pytest.approx(sum(f*a for f, a in data), abs=3e-6)
    assert e * (wp + wm) / 2 == pytest.approx(sum(f*f - a*a for f, a in data), abs=3e-6)


def test_an_insufficient_strength_can_leave_a_flat_curve():
    slopes = [0., .5, 1., 2., math.inf]
    flat = Curve([row(1., -2.), row(2., 1.)])
    assert flat(slopes) == pytest.approx(np.full(5, 5.))
    one, four = Curve([row(4., 2.)]), Curve([row(2., 1.)] * 4)
    assert one(slopes) == pytest.approx(four(slopes))
    assert one.count != four.count


def test_exact_bound_across_instruments_and_at_endpoints():
    repeated = Curve([row(4., 2.)] * 7)
    assert repeated(4.) == pytest.approx(7 * 16 / 17)
    mixed = Curve([row(4., 2., .1, 2.), row([-2., 6.], [-1., 3.], 5., .2)])
    t = np.array([0., .25, .9, 1., 1.1, 1.99, 2., 2.01, 5., math.inf])
    for curve in (repeated, mixed, Curve([row(0., 0.)])):
        assert curve(2.) == pytest.approx(0., abs=1e-12)
        assert np.all(curve(2*t) + 1e-12 >= np.minimum((t-1)**2, 1.) * curve(4.))


@pytest.mark.parametrize("profile, truth, wrong", [(lump, 5., 7.), (common_force, 6/5, 12/7)])
def test_exact_composite_bounds(profile, truth, wrong):
    first, second = Curve([row(4., 2.)] * 2), Curve([row(3., 1., .3, .7)])
    delta = .2
    masses = truth * np.array([.2, .8, 1.2, 3.])
    lower = delta**2 * min(first(4.), second(6.))
    assert np.all(profile(first, second, masses) >= lower - 1e-10)
    # The split (4,3) costs only the first body's twice-mass bill.
    assert profile(first, second, [wrong])[0] <= first(4.) + 1e-9
