"""T108. Symmetry at opposition and the limiting conditional decision."""
from math import sqrt

import numpy as np
import pytest
from scipy.stats import chi2

from met.full_record_power import p_value
from met.ours37e import p_value as rise_p
from met.full import isotropic


def test_swap_is_a_proper_rotation_of_an_opposed_pair():
    f = np.array([2., -3., 1.])
    a = -f
    axis = np.array([3., 2., 0.])/sqrt(13)
    rot = 2*np.outer(axis, axis)-np.eye(3)
    assert np.linalg.det(rot) == pytest.approx(1.)
    np.testing.assert_allclose(rot@f, a)
    np.testing.assert_allclose(rot@a, f)
    assert rise_p([isotropic(f, a, 1., 1.)], 1.) < .05


@pytest.mark.parametrize("lam,eps", [(0., 0.), (1., 0.), (.5, 1.)])
@pytest.mark.parametrize("factor", [.97, 1.03])
def test_opposition_threshold_and_nearby_observations(lam, eps, factor):
    threshold = sqrt(chi2.isf(.05, 3)/2)
    assert threshold == pytest.approx(1.97670532746)
    f = np.array([factor*threshold, 0., 0.])
    opts = dict(saturation=lam, perturbation=eps)
    p = p_value(f, -f, 1., **opts)
    assert p == pytest.approx(chi2.sf(2*f@f, 3))
    assert (p > .05) == (factor < 1.)
    for direction in np.eye(3):
        shift = 1.e-4*direction
        near = p_value(f+shift, -f+shift, 1., **opts)
        assert near == pytest.approx(p, abs=.0001)
        assert (near > .05) == (factor < 1.)
