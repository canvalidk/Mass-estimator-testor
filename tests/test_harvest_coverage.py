"""T95 and T96. Fixed-radius inequalities, selection and the E21 export."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betaincinv, ndtri
from scipy.stats import chi2, f

from met import ours36, ours37a, ours37b


def test_hill_disk_area_against_direct_angular_integration():
    # M=2, R=1. At a fixed fitted-noise length r invert the inequality
    # in the direction cosine, independently of the translated-ball proof.
    for t, mu in [(2., .1), (7., .6), (4., 1.2), (.7, 1.4)]:
        def fraction(r):
            x = ((1-r*r)/t - mu*mu - r*r)/(2*mu*r)
            return 2*r * math.acos(max(-1., min(1., -x))) / math.pi
        radius_sq = 1/(1+t)-t*mu*mu/(1+t)**2
        shift = t*mu/(1+t)
        radius = math.sqrt(max(radius_sq, 0.))
        bounds = [abs(shift-radius), shift+radius]
        result = quad(fraction, 0., 1., points=bounds, epsabs=1e-11)[0]
        assert result == pytest.approx(max(radius_sq, 0.), abs=1e-9)
        assert result <= f.sf(t, 2, 2) + 1e-10


def test_hill_threshold_decreases_through_the_change_of_split():
    c = np.unique(np.r_[np.geomspace(1.00001, 500., 200), math.sqrt(2), 2., 3.])
    h = np.minimum(.025, .05/(c*c))
    cutoff = f.isf(h, c, c)
    assert np.all(np.diff(cutoff) < 0)
    assert min((c*np.log(np.cosh(.5*np.log(cutoff))))[c >= math.sqrt(2)]) > 2.


def _near_repeat(n, energy):
    # energy is half the squared radius of the two-channel centroid.
    c = -n * math.expm1(-energy/n)
    if c <= 1:
        return 1.
    h = min(.025, .05/c**2)
    w = (.05-h)/(1-h)
    gaussian = -ndtri(.5*w) / math.sqrt(2*energy)
    hill = math.sqrt(betaincinv(.5*c, .5*c, 1-h))
    return (2/math.pi)*math.asin(min(1., gaussian, hill))


def test_selection_at_one_radius_matches_the_current_ours36_score():
    limit = _near_repeat(3, 50.)
    assert limit == pytest.approx(.128678, abs=1e-6)
    for multiplier, kept in [(.99, True), (1.01, False)]:
        angle = math.pi/4 + multiplier*limit*math.pi/2
        row = ours36.scalar(10*math.sin(angle)/math.sqrt(3), 10*math.cos(angle)/math.sqrt(3), 1., 1.)
        state = ours36.State.from_readings([row]*3)
        assert (state.p_at_mass(1.) > .05) == kept


@pytest.mark.parametrize("n,lo,hi", [(3, .95697, .95701), (6, .95050, .95054), (7, .94967, .94972)])
def test_selection_with_ordinary_noise(n, lo, hi):
    # Gaussian contrasts are independent of the centroid. Integrate the
    # centroid's Rayleigh radius, with omitted exponential tail below 5e-18.
    kink = -n*math.log1p(-1/n)
    val, err = quad(lambda e: math.exp(-e)*_near_repeat(n, e), 0., 40.,
                    points=[kink, 2., 2.5, 3., 5.], epsabs=1e-10, epsrel=1e-10, limit=300)
    assert lo < val-err <= val+err < hi


@pytest.mark.parametrize("index", [35, 180, 287])
def test_old_midpoint_miss_is_repaired_in_current_ours36(index):
    angle = (index+.5)*math.pi/720
    for ef, ea in [(0., 0.), (.3, -.4)]:
        row = ours36.isotropic([1e5*math.sin(angle)+ef, -.2, .6],
                               [1e5*math.cos(angle)+ea, .7, .1], 1., 1.)
        for grid in (361, 721):
            out = ours36.ours36([row], grid=grid)
            assert any(a < math.tan(angle) < b for a, b in out['intervals'])


def _tail(theta, q, a):
    z = np.sin(theta)**2
    # Reciprocal of the positive root avoids division at the angle zero.
    r = 4*z/(q + np.sqrt(q*q + 8*a*z))
    return 4*r*(1+r)/(1+2*r)**2


def test_e21_stored_cutoff_fails_even_with_exact_extrema():
    q, a = ours37b.exact_qF_and_A(3.)
    assert ours37a.exact_qF_and_A(3.) == (q, a)
    assert q == pytest.approx(18.512821)
    assert a == pytest.approx(3331.933104)
    def p(x):
        return 2*quad(lambda angle: _tail(angle, q, x), 0., math.pi/2)[0]/math.pi
    assert brentq(lambda x: p(x)-.05, 3000., 4000.) == pytest.approx(3384.27, abs=.01)
    # Monotone lower sum using more generous coefficients, then pay for
    # missing extrema and the Gaussian floor on a finite instrument.
    assert q*2/(2-1e-8) < 18.514 and a*2/(2-1e-8) < 3333
    lower = np.mean(_tail(np.arange(512)*math.pi/1024, 18.514, 3333.))
    omitted = 2*math.acos(1.-2.**-29)/math.pi
    assert chi2.isf(.05, 1) < 4
    assert lower > .050226
    assert lower - omitted - 4e-6 > .05014


def test_every_radius_equality_conflicts_with_a_bounded_cost_allowance():
    # Fitted energy H is small and K is large. The physical arc includes
    # the orthogonal slope. Even the largest permitted cutoff excludes K.
    for cosine in np.linspace(-1., 1., 41):
        h, k = .01, 9.
        low, high = np.linalg.eigvalsh([[h, cosine*math.sqrt(h*k)], [cosine*math.sqrt(h*k), k]])
        assert low <= h+1e-14 and high >= k-1e-14
        assert k > max(h+4., h*(1+100))


@pytest.mark.parametrize("push", [.4, 1., 1.4])
def test_translated_sphere_likelihood_ratio_in_dimension_two(push):
    # When M=2, X is uniform on the disk. For h=H/K the CDF at y is
    # [y/(1+y)-v²*y/(1+y)²]_+. Thus w=h/(1+h) is uniform at v=0.
    # Independently integrate the radial Jacobian over the fitted angle.
    def ratio(w):
        edge = math.pi / 2 if push <= 1 else math.acos(math.sqrt(push**2-1)/(push*math.sqrt(w)))
        def jacobian(angle):
            b = push*math.sqrt(w)*math.cos(angle)
            root = math.sqrt(1-push*push+b*b)
            return ((b+root)**3+abs(b-root)**3)/root
        return quad(jacobian, 0., edge)[0]/math.pi
    w = np.linspace(max(.02, 1-1/push**2+.02), .99, 8)
    values = [ratio(x) for x in w]
    np.testing.assert_allclose(values, 1-push**2+2*push**2*w, atol=1e-9)
    assert min(np.diff(values)) > 0.


def test_complementary_positive_sums_cannot_collapse_a_two_valued_quote():
    for a in (1., 2.):
        first = {a, a+1}
        second = {4.-a}
        assert len({s+t for s in first for t in second}) > 1
        assert len({1/s+1/t for s in first for t in second}) > 1
