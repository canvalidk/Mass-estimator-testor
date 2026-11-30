import math

import pytest
from scipy.special import betainc

from explore.e22_matched_repair import covered_cutoff, matched_mass_set
from explore.e22_padding import aligned_diagonal_cap, resolution, strict_level, transfer_cutoff


def test_old_three_scalar_discontinuity_changes_strict_membership():
    q = resolution(.05)
    pair = [[(4., 1., 1.)], [(.8, 1., 1.)]]
    pair_cap = q / ((1 - math.exp(-16)) * (1 - math.exp(-.64)))
    assert aligned_diagonal_cap(pair) == pytest.approx(pair_cap)
    cost = (16 + .64) * (1-.35)**2 / (1 + .35**2)
    assert q < cost < pair_cap < 16.64
    padded = aligned_diagonal_cap(pair + [[(0., 1., 1.)]])
    assert padded == pytest.approx(pair_cap)
    for eps in (.001, .0001, .00001):
        cap = aligned_diagonal_cap(pair + [[(eps, 1., 1.)]])
        assert cap > cost
        assert abs(cap - padded) < 40*eps**2


def test_heterogeneous_vector_face_and_intersection():
    vector = [(4., 2., 1.), (.8, .7, 1.5)]
    scalar = [(1.2, 1.7, .8)]
    zero_scalar = [(0., .7, 1.5)]
    zero_vector = [(0., 1., 1.), (0., .8, 2.)]
    target = aligned_diagonal_cap([vector, scalar])
    assert target < max(16/2+.64/.7+1.44/1.7, 16+.64/1.5+1.44/.8)
    assert aligned_diagonal_cap([zero_scalar, vector, zero_vector, scalar]) == pytest.approx(target)
    for eps in (.001, .00001):
        a = [(eps, .7, 1.5)]
        b = [(eps**2, 1., 1.), (-eps, .8, 2.)]
        actual = aligned_diagonal_cap([a, vector, b, scalar])
        assert actual == pytest.approx(target, abs=1e-4)
        assert aligned_diagonal_cap([b, scalar, a, vector]) == pytest.approx(actual)


def test_tube_radii_and_strong_switch_match_their_shell_probabilities():
    alpha, tau = .05, .4
    energies = (5., 7., 9.)
    # Zero face inputs isolate the E_i/b_i^2 term in every upper bound.
    result = transfer_cutoff([1, 2, 3], energies, [0., 0., 0.], minimum=0.,
                             maximum=21., full_bulk=6., strict_bulk=9.,
                             alpha=alpha, tau=tau)
    b2 = [e / bound for e, bound in zip(energies, result.face_bounds)]
    for d, value in zip((1, 2, 3), b2):
        assert betainc(d, 6-d, value) == pytest.approx(tau/3)
    ratio = (2+math.sqrt(max(b2)))**2 / result.switch_ratio
    assert betainc(3., 3., ratio) == pytest.approx(strict_level(alpha, tau))


def test_noncollinear_strong_series_recovers_full_level_interior_cutoff():
    rows = [(1001., 999.), (699., 701.), (550., 550.)]
    fit = matched_mass_set(rows)
    full = covered_cutoff(fit.minimum, fit.maximum, 3, .05)
    strict = covered_cutoff(fit.minimum, fit.maximum, 3, strict_level(.05, .5))
    energies = [f*f+a*a for f, a in rows]
    face_bounds = [matched_mass_set(rows[:i]+rows[i+1:]).maximum for i in range(3)]
    result = transfer_cutoff([1]*3, energies, face_bounds, minimum=fit.minimum,
                             maximum=fit.maximum, full_bulk=full, strict_bulk=strict)
    assert strict > full
    assert result.full_level_weight == 1
    assert result.cutoff == pytest.approx(full)
