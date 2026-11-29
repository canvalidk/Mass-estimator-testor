"""Independent Gram-coordinate integration for the Gaussian rise quantile."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import gammaincc, roots_genlaguerre, roots_hermitenorm

from explore.e20_gaussian_rise import gaussian_rise_cutoff


@pytest.mark.parametrize("dimension", [2, 3, 8, 200, 256])
@pytest.mark.parametrize("alpha", [0.05, 0.01])
def test_cutoff_against_independent_gram_coordinates(dimension, alpha):
    # Split U along V: K=||V||²~chi²_M, g~normal, P~chi²_(M-1)
    # are independent, H=g²+P, B²=K*g². The positive root of
    # d²+(H-K)d-B²=0 exceeds q exactly when K>q+qP/(q+g²).
    q = gaussian_rise_cutoff(dimension, alpha)
    g, wg = roots_hermitenorm(64)
    p, wp = roots_genlaguerre(64, (dimension - 1) / 2 - 1)
    threshold = q + q * (2 * p[:, None]) / (q + g**2)
    tails = gammaincc(dimension / 2, threshold / 2)
    prob = (wp / wp.sum()) @ tails @ (wg / wg.sum())
    assert prob == pytest.approx(alpha, abs=1e-9)


@pytest.mark.parametrize("alpha", [0.0001, 0.8, 0.9999])
def test_two_coordinate_rank_with_exponential_K(alpha):
    # M=2 allows the P-integral above to be evaluated analytically.
    q = gaussian_rise_cutoff(2, alpha)

    def integrand(g):
        return math.sqrt(2 / math.pi * (q + g*g) / (2*q + g*g)) * math.exp(-g*g / 2)

    edge = math.sqrt(q)
    prob = math.exp(-q / 2) * (quad(integrand, 0, edge)[0] + quad(integrand, edge, np.inf)[0])
    assert prob == pytest.approx(alpha, abs=1e-11)


def test_very_small_lower_quantile_retains_relative_precision():
    # For M=3, the angular CDF at small d is asymptotic to sqrt(d/(2*pi)):
    # E[T^(-1/2)] follows from the independent chi_3 and chi_2 radii.
    alpha = np.nextafter(1.0, 0.0)
    expected = 2 * math.pi * (1 - alpha)**2
    assert gaussian_rise_cutoff(3, alpha) == pytest.approx(expected, rel=2e-8, abs=0)


@pytest.mark.parametrize("dimension,alpha", [(1, .05), (4, 0), (4, 1), (4, math.nan)])
def test_reject_undefined_cutoffs(dimension, alpha):
    with pytest.raises(ValueError):
        gaussian_rise_cutoff(dimension, alpha)
