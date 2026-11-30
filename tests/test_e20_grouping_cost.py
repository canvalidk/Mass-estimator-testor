"""Exact cost pooling and recovery of a block's derivative from appended probes."""
from fractions import Fraction
import math

import numpy as np
import pytest

from explore.e20_grouping_cost import ScalarCostCurve
from explore.e20_transverse_rise import three_scalar_rise_set


def test_proportional_profiles_share_two_residues_and_one_global_baseline():
    rows = [(2, -3, ((4, 1), (1, 2))), (5, 1, ((8, 2), (2, 4))),
            (3, 2, ((1, 0), (0, 1))), (0, 0, ((32, 0), (0, 1)))]
    terms = [ScalarCostCurve.reading(*row) for row in rows]
    curve = (terms[0]+terms[2])+(terms[1]+terms[3])
    assert curve == sum(terms[::-1], ScalarCostCurve())
    assert len(curve.terms) == 2
    for m in (0, Fraction(1, 7), -2, 4, math.inf):
        if m == math.inf:
            wanted = sum(Fraction(a*a,c[1][1]) for f,a,c in rows)
        else:
            wanted = sum(Fraction((f-m*a)**2, c[0][0]-2*m*c[0][1]+m*m*c[1][1]) for f,a,c in rows)
        assert curve.cost(m) == wanted


def test_known_menu_cost_and_relative_cost_have_full_claimed_ranks():
    # Partial fractions for three distinct poles, evaluated at seven masses.
    nodes = np.array([0., .2, .5, 1., 1.7, 3., 9.])
    basis = [np.ones_like(nodes)]
    for v in (1, 2, 5):
        basis.extend([1/(v+nodes**2), nodes/(v+nodes**2)])
    matrix = np.array(basis).T
    assert np.linalg.matrix_rank(matrix) == 7
    assert np.linalg.matrix_rank(matrix[1:,1:]-matrix[0,1:]) == 6


@pytest.mark.parametrize("probe_mass", [.5, 1., 2.])
def test_interval_alone_recovers_the_previous_cost_derivative(probe_mass):
    # Original row has g(m)=9/(2+m²). The two new exact-ratio rows cost
    # Q_L(m)=2 L²(m-x)²/(1+m²). The unknown reported absolute cut cancels
    # when evaluating the two physical interval endpoints.
    x = probe_mass
    truth = -18*x/(2+x*x)**2
    errs = []
    for strength in (10., 200.):
        result = three_scalar_rise_set([3., strength*x, strength*x], [0., strength, strength],
                                       [np.diag([2.,1.]), np.eye(2), np.eye(2)])
        (lo, hi), = result.intervals
        assert 0 < lo < x < hi < math.inf
        divided_difference = -2*strength**2*((1-x*x)*(lo+hi)+2*x*(lo*hi-1)) / (
            (1+lo*lo)*(1+hi*hi))
        secant = (9/(2+hi*hi)-9/(2+lo*lo))/(hi-lo)
        assert divided_difference == pytest.approx(secant, abs=1e-9)
        errs.append(abs(divided_difference-truth))
    assert errs[1] < errs[0] and errs[1] < 1.1e-4
