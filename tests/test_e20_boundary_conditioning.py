"""Boundary consequences of conditioning on a candidate's fitted vector and residual norm."""
import math

import numpy as np
import pytest
from scipy.special import roots_jacobi
from scipy.stats import beta, f

from explore.e20_fractional_rise import fractional_cutoff
from explore.e20_gaussian_rise import gaussian_rise_cutoff
from explore.e20_projected_padding import projected_padding_set
from explore.e20_transverse_rise import transverse_rise_set


FULL = ((0., math.inf),)


@pytest.mark.parametrize("force", [(.125, .25), (-.25, .125)])
@pytest.mark.parametrize("strength", [16, 128, 1024])
def test_empty_projected_subset_at_maximum_cost_forces_the_entire_mass_ray(force, strength):
    acceleration = strength*np.array([.6, .8])+[.125, -.25]
    # Positive forces make infinity the worst. The other force vector
    # puts the worst strictly inside the physical arc instead.
    assert (np.dot(force, acceleration) > 0) == (force[0] > 0)
    assert np.linalg.norm(force) < 1
    assert projected_padding_set(zip(force, acceleration), threshold=1).intervals == FULL
    assert projected_padding_set(zip(acceleration, force), threshold=1).intervals == FULL


@pytest.mark.parametrize("strength", [16, 1024])
def test_projected_gate_on_strictly_positive_mass_and_on_one_growing_interior_push(strength):
    # Positive mass .5/L, arbitrary large acceleration Lq; ||F||=.5.
    rows = [(.3, .6*strength), (.4, .8*strength)]
    assert projected_padding_set(rows, threshold=1).intervals == FULL
    # The weak reading cannot be active at any candidate.
    assert projected_padding_set([(strength, strength), (.3, .3)], threshold=1).intervals == FULL


def test_conditional_transfer_on_two_annuli_for_a_nontrivial_angular_acceptance_rule():
    # M=2, conditional on a genuine nonzero force reading on a unit shell.
    # Parametrize Q and W0 by the first angle and their relative angle.
    # Independent uniform angles give precisely the fixed-push mixture.
    force = np.array([.2, -.4])
    residual_radius = math.sqrt(1-force@force)
    angular_grid = 2*math.pi*(np.arange(900)+.5)/900
    relative_grid = 2*math.pi*(np.arange(179)+.5)/179
    q = np.exp(1j*angular_grid)[:, None]
    along_force = complex(*force)/np.linalg.norm(force)
    for signal_length in (3., 50.):
        measured = q*(signal_length+residual_radius*np.exp(1j*relative_grid))
        radii = abs(measured[0])
        assert min(radii) > np.linalg.norm(force)
        signed_cosine = (measured*along_force.conjugate()).real/radii
        # The omitted upper cap has conditional probability .05 at infinity.
        accepts = signed_cosine <= math.cos(.05*math.pi)
        max_at_infinity = signed_cosine >= 0
        for region in (radii <= np.median(radii), radii > np.median(radii)):
            assert np.mean(accepts[:, region]) == pytest.approx(.95, abs=.0012)
            assert np.mean((accepts & max_at_infinity)[:, region]) == pytest.approx(.45, abs=.0012)


@pytest.mark.parametrize("force,upper", [
    ((.125, .25), (.165186733, .020273254, .002531622)),
    ((-.25, .125), (.484566224, .054345833, .006780098)),
])
def test_ordinary_shell_procedure_contracts_uniformly_for_these_same_boundary_readings(force, upper):
    q = np.array([.6, .8])
    error_a = np.array([.125, -.25])
    radius = math.sqrt(np.dot(force, force)+error_a@error_a)
    dimension = len(force)
    fraction = fractional_cutoff(dimension, .05)
    t = fraction/(1-fraction)
    g = gaussian_rise_cutoff(dimension, .05)
    bound = radius+math.sqrt(radius**2+max(g, t*radius**2))
    critical = f.isf(.05, dimension, dimension)
    for strength, expected in zip((16, 128, 1024), upper):
        a = strength*q+error_a
        assert strength > radius*(1+math.sqrt(critical))
        assert a@a > critical*np.dot(force, force)
        (lo, hi), = transverse_rise_set(force, a, np.eye(2)).intervals
        assert lo == 0 and hi == pytest.approx(expected, abs=5e-9)
        assert strength*math.sin(math.atan(hi)) <= bound

@pytest.mark.parametrize("dimension", [2, 3, 8])
def test_error_can_be_reserved_for_small_fitted_energy_without_a_permanent_angular_split(dimension):
    alpha = .05
    small = alpha/(4-3*alpha)
    # Marginalize the squared length of the fitted noise X on the unit shell.
    # Given its length, the projected coordinate of its direction has a
    # symmetric beta CDF after mapping [-1,1] to [0,1].
    nodes, weights = roots_jacobi(512, dimension/2-1, dimension/2-1)
    t = (nodes+1)/2
    weights /= np.sum(weights)
    def probability(cut, mu):
        if mu == 0:
            return beta.cdf(cut/(1+cut), dimension/2, dimension/2)
        if mu*mu >= 1+cut:
            return 0.
        cosine = (cut*(1-t)-mu*mu-t)/(2*mu*np.sqrt(t))
        conditional = beta.cdf(np.clip((1+cosine)/2, 0, 1),
                               (dimension-1)/2, (dimension-1)/2)
        return weights@conditional

    for mu in (0., .4, .9, .99, 1.02, 2., 5.):
        p_small, p_middle = probability(small, mu), probability(9., mu)
        assert p_small <= (alpha/(2-alpha))*p_middle+2e-5
        if mu**2 < 1+small:
            assert p_middle >= .5
        if dimension == 2:
            exact = max(0., small/(1+small)-small*mu**2/(1+small)**2)
            assert p_small == pytest.approx(exact, abs=6e-5)
        worst_miss = alpha*(1-p_middle)+(alpha/2)*(p_middle-p_small)+p_small
        assert worst_miss <= alpha+2e-5
