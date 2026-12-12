"""T93. Numerical checks on fixed-split statistics, including an E26 counterexample."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2, norm

from met.two_body_screens import marginal_score, push_weight, screen_bound, screened_profile


@pytest.mark.parametrize("penalty,expected", [
    (0., 5.99146455), (16., 3.84191430), (20., 3.84151515), (math.inf, 3.84145882),
])
def test_regular_local_cutoffs(penalty, expected):
    # Rotate two independent local coordinates into total and split.
    for x, y in [(0., 0.), (1., 5.), (-2., -3.)]:
        assert screened_profile(x*x, x*x+y*y, penalty) == x*x+max(0., y*y-penalty)

    def tail(d):
        r = math.sqrt(d)
        def term(x):
            return norm.pdf(x)*norm.sf(math.sqrt(max(0., d-x*x) + penalty))
        return 2*norm.sf(r)+4*quad(term, 0, r, epsabs=1e-12)[0]
    assert brentq(lambda d: tail(d)-.05, 3., 7.) == pytest.approx(expected, abs=1e-8)


@pytest.mark.parametrize("n", [1, 3, 300, 1000000])
def test_screen_via_independent_eigenvalues_and_probability(n):
    z = norm.isf(.0001/4)
    w = chi2.isf(.0001/2, n-1) if n > 1 else 0.
    assert 2*norm.sf(z)+(chi2.sf(w, n-1) if n > 1 else 0.) <= .000100001
    for tau in (0., .1, n, 2*n):
        gram = np.array([[tau, z*math.sqrt(tau)], [z*math.sqrt(tau), z*z+w]])
        assert screen_bound(tau, n) == pytest.approx(gram[1, 1]-np.linalg.eigvalsh(gram)[0])
    assert screen_bound(1e20, n) == pytest.approx(z*z, rel=1e-12)
    assert screen_bound(1e308, n) == pytest.approx(z*z, rel=1e-12)
    # At zero push the gate is off on 99% of draws at ONE fixed split.
    for p, weight in ((.02, 0.), (10**-2.5, .5), (.0009, 1.)):
        assert push_weight(chi2.isf(p, n), n) == pytest.approx(weight, abs=2e-10)


def test_orthogonal_false_split_can_switch_off_a_strong_instrument():
    # Positive correlation permits two orthogonal positive slopes after whitening.
    rho, m = .8, .2
    precision = np.linalg.inv([[1., rho], [rho, 1.]])
    true = 200*np.array([m, 1.])
    other = np.array([(1-rho*m)/(rho-m), 1.])
    assert 0 < other[0] < 2
    energy = (true @ precision @ other)**2/(other @ precision @ other)
    assert push_weight(energy, 1) == 0
    assert push_weight(true @ precision @ true, 1) == 1
    assert screened_profile(4., true @ precision @ true, 16.) > 10000


def test_a_finite_boost_is_not_an_ordering_by_trigger_alone():
    # A redraw without a trigger can outrank one with a trigger.
    q = screen_bound(500., 1)
    cuts = (norm.isf(.025)**2,)*2
    bounds = (q, q)
    trigger = marginal_score(4., (4., 0.), (4., 0.), bounds, cuts)
    other = marginal_score(0., (100., 0.), (0., 0.), bounds, cuts)
    assert other > trigger == 54.
    assert marginal_score(0., (cuts[0], 0.), (cuts[0], 0.), bounds, cuts) == 0.
    assert 1-.975**2 + 2e-4 == pytest.approx(.049575)
    assert 1-math.sqrt(.95) == pytest.approx(.0253205655)


def test_unequal_precision_boundary_does_not_trigger_on_first_normal():
    # T93 section 5, true-split reference law at s=0. This checks a
    # deterministic finite-L lower bound, without a noisy p-value estimate.
    L = 1000.
    x, y = 2., -.1
    f2, a2 = (2*L**2+y)/math.sqrt(2), (2*L**2-y)/math.sqrt(2)
    assert x > norm.isf(.025)
    assert 0 < x/L < 1 and 0 < f2/a2 < 1
    energies = (L**2, 4*L**4)
    assert all(push_weight(t, 1) == 1 for t in energies)
    bounds = tuple(screen_bound(t, 1) for t in energies)
    assert min(bounds) > 4.01
    # Using s=0 in the profile gives an upper bound on the observed score.
    upper = marginal_score(x*x+y*y, (x*x, y*y), (0., 0.), bounds, (4., 4.))
    assert upper == pytest.approx(4.01)
    # On |X*|,|Y*| <= 5 a minimizer satisfies L²s <= sqrt(50)+5.
    smax = (math.sqrt(50)+5)/L**2
    assert 10*L*smax + 25*smax**2 < .14
    d = 4.15
    assert d-.14 >= upper
    lower = norm.sf(math.sqrt(d)) + .25*math.exp(-d/2) - 4*norm.sf(5.)
    assert lower > .052


def test_invalid_inputs_are_not_zero_push():
    with pytest.raises(ValueError):
        screen_bound(0., 0)
    with pytest.raises(ValueError):
        push_weight(-1., 3)
    with pytest.raises(ValueError):
        screened_profile(3., 2., 16.)
