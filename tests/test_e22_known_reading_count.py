"""Checks for the full-vector padding proof and its known-count comparison."""

import math
from fractions import Fraction

import numpy as np
from scipy.stats import chi2, f


def allowed_rise(d, k, spread):
    u = f.ppf(.95, 1, d)/d
    rho = math.sqrt(1-.05**(2/d))
    bump = max(0., 4*rho/(1-rho)-spread)
    critical = 2*u+2*math.sqrt(u*u+u)
    if spread <= critical:
        base = critical/2
    else:
        base = 2*u*(1+spread)/(spread+math.sqrt(spread**2-4*u*(1+spread)))
    return max(chi2.ppf(.95, 1), k*(base+bump))


def reporting_count(energies):
    total = sum(energies)
    return max(1, len(energies)-sum(max(0, 1-total*energy) for energy in energies))


def test_raw_count_changes_decision_on_same_full_3d_curve():
    fitted = np.array([math.sqrt(40100), 0, 0])
    residual = np.array([0, 10, 0])
    force, acceleration = (fitted+residual)/math.sqrt(2), (fitted-residual)/math.sqrt(2)
    m = 6/5
    rise = np.sum((force-m*acceleration)**2)/(1+m*m)-100
    assert abs(rise-float(Fraction(20000, 61))) < 1e-9
    assert 950.54 < allowed_rise(2, 100, 400) < 950.55
    assert 132.92 < allowed_rise(5, 100, 400) < 132.94
    assert allowed_rise(5, 100, 400) < rise < allowed_rise(2, 100, 400)
    energy = 40200
    assert reporting_count([energy, 0]) == reporting_count([energy]) == 1
    assert 1 < reporting_count([energy, 1e-12]) < 1.000001
    assert reporting_count([energy, 1]) == 2


def test_fractional_comparison_dominates_the_known_count_in_every_branch():
    dims = [2, 2.1, 3.5, 5, 8, 33, 110]
    for spread in (.1, 1, 4, 12, 40, 100, 400, 100_000):
        rises = [allowed_rise(d, 100, spread) for d in dims]
        assert all(a >= b for a, b in zip(rises, rises[1:]))


def test_weak_3d_readings_force_occupancy_from_total_energy_and_count():
    def vector_count(energy):
        return 3*chi2.cdf(energy, 6)

    assert .17265 < 4*vector_count(1) < .17266
    assert .27190 < 3*vector_count(4/3) < .27192
    for n in (1, 2, 3):
        assert n*vector_count(4/n) > 4*vector_count(1)


def test_transition_in_continuous_count_preserves_zeros_and_known_count():
    for energies in ([0], [0, 0], [.01, .04], [.2, 5, .01], [1, 2, 3]):
        value = reporting_count(energies)
        assert 1 <= value <= len(energies)
        assert abs(reporting_count([0, *energies, 0])-value) < 1e-12
        if min(energies)*sum(energies) >= 1:
            assert value == len(energies)
