"""T91. Information retained by ideal curve values, tested on measured rows.

The first four distinctions come from E26-4 at 3984969. The conditional
decision witnesses exercise the actual one-body rule from T89.
"""
import math

import numpy as np
import pytest
from scipy.stats import chi2, norm

from met.ours37e import (
    Reading, exact_clr_p_arc, isotropic, lump_evidence, p_value,
    prepare_evidence, prepare_p_value,
)


@pytest.mark.parametrize("rho", [-0.8, 0., 0.8])
def test_three_physical_curve_values_recover_the_along_energy(rho):
    # Compare a reconstruction from K alone to the original whitened data.
    # The curve must use the instrument angle, not the unwhitened mass.
    arc = math.acos(-rho)
    sf, sa = 3., 2.
    covariance = np.kron([[sf*sf, rho*sf*sa], [rho*sf*sa, sa*sa]], np.eye(3))
    f, a = np.array([7., -2., 3.]), np.array([4., 1.5, -1.])
    ev = prepare_evidence([Reading(f, a, covariance)])
    energy = np.r_[f, a] @ np.linalg.solve(covariance, np.r_[f, a])

    def at(theta):
        if theta == arc:
            return math.inf
        return sf/sa * math.sin(theta) / math.sin(arc - theta)

    def basis(theta):
        return [1., math.cos(2*theta), math.sin(2*theta)]

    angles = (0., arc/2, arc)
    values = [ev.k_at_mass(at(t)) for t in angles]
    mean, p, q = np.linalg.solve([basis(t) for t in angles], values)
    assert 2*mean == pytest.approx(energy, abs=2e-12)
    for t in (0., .23*arc, .5*arc, .82*arc, arc):
        m = at(t)
        k = ev.k_at_mass(m)
        curvature = -4*(p*math.cos(2*t) + q*math.sin(2*t))
        tau = k + curvature/2
        assert tau == pytest.approx(energy-k, abs=2e-12)
        rise = k - ev.extrema()[1]
        expected = exact_clr_p_arc(rise, tau, t, arc, 3)
        assert p_value([Reading(f, a, covariance)], m) == pytest.approx(expected, abs=2e-9)


def _row(scale, shift, excess, copies=1):
    # Whitened Gram diag(shift+excess, shift), split equally over copies.
    u, v = math.sqrt(shift/copies), math.sqrt(excess/copies)
    return isotropic((scale*u, scale*v, 0.), (0., 0., u), scale, 1.)


def test_same_curve_different_count_and_same_rise_different_floor_change_the_answer():
    cases = [(0, 1), (100, 1), (100, 100)]
    decisions = []
    for shift, copies in cases:
        rows = [_row(1, shift, 5, copies)] * copies
        ev = prepare_evidence(rows)
        assert ev.n == 3*copies
        for m in (0., .001, .5, 2., 10., math.inf):
            k = ev.k_at_mass(m)
            assert k == pytest.approx(shift + 5/(1 + m*m), abs=1e-11)
            assert k - ev.extrema()[1] == pytest.approx(5/(1 + m*m), abs=1e-11)
        probe = prepare_p_value(rows)
        decisions.append(probe(0.))
        assert (probe(.001) > .05) == (decisions[-1] > .05)
    assert decisions[0] == pytest.approx(chi2.sf(5, 3), abs=1e-12)
    assert decisions[1] == pytest.approx(.01341346246, abs=2e-8)
    assert decisions[2] > .999
    # Independent bounds from the two endpoint competitors and the full axis.
    assert norm.sf(math.sqrt(5*.80)) + chi2.sf(20, 3) < .05
    assert chi2.sf(105, 300) > .999


def test_mixed_instruments_same_unshifted_curve_counts_and_total_energy_opposite_decisions():
    # T91 gives bounds on the ideal tails. The seeded checks below are separate.
    designs = []
    for t1, t2 in ((400, 0), (0, 400)):
        rows = [_row(1, t1, 1), _row(10_000, t2, 4)]
        ev = prepare_evidence(rows, grid=61)
        parts = [prepare_evidence([r]) for r in rows]
        assert [part.n for part in parts] == [3, 3]
        for m in (0., .001, 1., 10., 100., 10000., math.inf):
            k = 400 + 1/(1 + m*m) + 4/(1 + (m/10000)**2)
            assert ev.k_at_mass(m) == pytest.approx(k, abs=2e-10)
            tau = [part.clr_geometry()["e_tot"] - part.k_at_mass(m) for part in parts]
            assert sum(tau) == pytest.approx(805-k, abs=2e-10)
            if m == 0:
                assert tau == pytest.approx([t1, t2], abs=2e-10)
        designs.append(prepare_p_value(rows, grid=61, draws=799, seed=1212))
    # In A exclude psi >= 1 on B1,B2 <= 36. In B try the single mass 10.
    assert -(400-36)/2 + 20*6 + 36 < 0
    upper_a = norm.sf(math.sqrt((5-36e-8)*364/400)) + 2*chi2.sf(36, 3)
    assert 5.5*100/101 - 400*1e-6 - 2*20*6*.001 > 5
    lower_b = chi2.sf(5.5, 3)*chi2.cdf(36, 3)
    assert upper_a < .017 < .05 < .138 < lower_b
    for m in (0., .001):
        assert designs[0](m) < .05 < designs[1](m)


def test_lumping_erases_the_individual_floors_before_any_choice_of_split():
    def body(force, offset):
        return prepare_evidence([isotropic((force, offset, 0.), (10., 0., offset), 1., 1.)])

    a = body(50., 0.), body(30., 5.)
    b = body(50., 3.), body(30., 4.)
    for first, second, change in zip(a, b, (9., -9.)):
        for m in (0., 1., 3., 5., 8., math.inf):
            assert second.k_at_mass(m) - first.k_at_mass(m) == pytest.approx(change, abs=2e-10)
            energy_change = second.clr_geometry()["e_tot"] - first.clr_geometry()["e_tot"]
            assert energy_change - change == pytest.approx(change, abs=2e-10)
    lump_a, lump_b = lump_evidence(*a), lump_evidence(*b)
    for total in (0., 2., 6., 8., 10., 20.):
        assert lump_a.k_at_mass(total) == pytest.approx(lump_b.k_at_mass(total), abs=1e-7)


@pytest.mark.parametrize(
    "t,d,other,expected",
    [(100., 4.03, [(13., 13.)], (True, False)),        # Absolute level
     (100., 4.10, [(.5, .5), (.5, .5)], (False, True)),  # Component count
     (1000., 3.80, [(1., 1.2)], (True, False))],         # Curve shape
)
def test_one_common_continuation_separates_two_initially_kept_candidates(t, d, other, expected):
    def row(a, b):
        return isotropic((math.sqrt(a), 0., 0.), (0., math.sqrt(b), 0.), 1., 1.)

    continuation = row(t-1-d, t-1+d)
    results = []
    for block in [[row(1., 1.)], [row(a, b) for a, b in other]]:
        assert p_value(block, 1.) > .05
        pooled = p_value(block + [continuation], 1.)
        joined = prepare_evidence(block).combine(prepare_evidence([continuation]))
        assert p_value(joined, 1.) == pytest.approx(pooled, abs=1e-10)
        results.append(pooled > .05)
    assert tuple(results) == expected


@pytest.mark.parametrize("arc", [1.1, math.pi/2, 2.1])
def test_large_along_energy_separates_count_then_floor(arc):
    # Check the two different orders of separation in T91 at fixed
    # interior angles. The numerical test is independent of the proof.
    d, t, n, shift = chi2.ppf(.95, 1), 1600., 6, 12.

    def tail(tau, count):
        return exact_clr_p_arc(d, tau, arc/2, arc, count)

    factor = d*chi2.pdf(d, 1)
    assert t*(tail(t, n+3)-tail(t, n)) == pytest.approx(3*factor, rel=.015)
    assert t**2*(tail(t, n)-tail(t+shift, n))/shift == pytest.approx((n-1)*factor, rel=.01)
