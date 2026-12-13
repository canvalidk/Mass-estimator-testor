"""T111. Reconciliation under persistence and its finite-repeat limitation."""
from itertools import combinations
from math import atan, pi, sin, sqrt

import numpy as np
import pytest
from scipy.stats import chi2, norm

from met.evidence import Curve
from met.full import Reading
from met.full_record_power import p_value


def row(f, a):
    return Reading(np.asarray(f), np.asarray(a), np.eye(6))


def old_row():
    return row([3, 0, 1], [1, -2, 0])


def compromise(old, future):
    past, later, pooled = (Curve(block) for block in (old, future, old+future))
    ly = past.least()[0]
    lh, h = later.least()
    lp, p = pooled.least()
    b = lp-ly-lh
    assert past.at_angle(p)-ly <= b+1.e-9
    assert b <= past.at_angle(h)-ly+1.e-9
    return b


@pytest.mark.parametrize("theta", [0., atan(.5), pi/4, atan(4.), pi/2])
def test_sharp_supremum_and_noisy_row_bound(theta):
    old = [old_row()]
    y = Curve(old)
    rise = y.at_angle(theta)-y.least()[0]
    eps = np.array([.25, -.5, .1, -.75, .1, 1.])
    mu = np.array([np.sin(theta), 0., 0., np.cos(theta), 0., 0.])
    last = -1.
    for r in [1., 10., 100., 1000.]:
        exact = compromise(old, [row(*(r*mu).reshape(2, 3))])
        assert last-1.e-10 <= exact <= rise+1.e-10
        last = exact
        actual = compromise(old, [row(*(r*mu+eps).reshape(2, 3))])
        bound = 15*(2*np.linalg.norm(eps)+sqrt(y.at_angle(theta)))/r
        assert abs(actual-rise) <= bound+1.e-10
    assert abs(last-rise) < .0001
    assert abs(actual-rise) < .02


def test_true_mass_is_not_a_deterministic_bound_on_a_finite_repeat():
    e = np.array([1., 0., 0.])
    old = [row(e, e)]
    assert Curve(old)(1.) == pytest.approx(0.)
    assert compromise(old, [row(4*e, e)]) > .1


def test_each_threshold_and_strict_mean_for_equal_mass_exchanges():
    # Finite conditional analog, including ties well below the cut.
    d = np.array([0., 0., .2, .5, 1., 1.2, 2.1, 3.3, 6., 9.])
    for kept in combinations(range(10), 8):
        other = d[list(kept)]
        for t in d:
            assert (other > t).sum() >= max(0, (d > t).sum()-2)
            assert (d[:8] > t).sum() == max(0, (d > t).sum()-2)
        if kept != tuple(range(8)):
            assert other.mean() > d[:8].mean()


def test_single_weak_repeat_reverses_the_mean_order():
    u = np.array([32., 0., 0.])
    v1 = np.array([1., 0., 0.])
    v2 = np.array([sqrt(96)/32, sqrt(1020-96/1024), 0.])
    for v, gap, d, keep in [(v1, 1025, 1., True), (v2, 20, 8., False)]:
        reading = row((u+v)/sqrt(2), (u-v)/sqrt(2))
        y = Curve([reading])
        low, fitted = y.least()
        theta = pi/4+atan(sqrt(d/(gap-d)))
        assert fitted == pytest.approx(theta, abs=1.e-7)
        assert pi/4 < theta < pi/2
        assert y(1.)-low == pytest.approx(d)
        for angle in [0., .21, pi/4, 1.45, pi/2]:
            assert y.at_angle(angle)-low == pytest.approx(gap*sin(angle-theta)**2)
        p = p_value(reading.force, reading.acceleration, 1., saturation=0., perturbation=0.)
        assert (p > .05) == keep
    assert chi2.sf(8, 3) < .047
    assert 2*(norm.cdf(3)-norm.cdf(1.5)) > .13
    # E ||epsilon||^4 = 48 and E positive part of the chi-square
    # difference = E chi_3 * E |normal| = 4/pi.
    first_upper = chi2.moment(2, 6)/(4*1025)
    second_lower = 4/(32*pi)-20/1024
    r = 1.e-4
    change = 2*(4*r*sqrt(6)+2*r*r)
    assert first_upper < .012 < .020 < second_lower
    assert change < .002 < second_lower-first_upper
