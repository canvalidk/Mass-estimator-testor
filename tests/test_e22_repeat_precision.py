"""Check the finite moment identities and the matched repeat-precision experiments."""

from fractions import Fraction
from itertools import product
import math
from statistics import NormalDist

import pytest


@pytest.mark.parametrize("radius", [0, 2, 6])
def test_score_variance_and_contrast_share_on_a_spherical_fourth_moment_rule(radius):
    # Mixture integrates every polynomial through degree four on the 3-sphere.
    atoms = []
    for axis in range(4):
        for sign in (-1, 1):
            point = [0]*4
            point[axis] = sign*radius
            atoms.append((point, Fraction(1, 24)))
    for signs in product((-1, 1), repeat=4):
        atoms.append(([Fraction(radius*sign, 2) for sign in signs], Fraction(1, 24)))

    energy = 13  # squared norm of the fixed pushes (2,-3)
    variance = Fraction(radius**2, 4)
    score_variance = variance*energy + Fraction(4, 3)*variance**2
    mean_score = mean_squared_score = mean_det = mean_gap_squared = mean_curvature = 0
    for (x1, x2, v1, v2), weight in atoms:
        u1, u2 = 2+x1, -3+x2
        h, k = u1*u1+u2*u2, v1*v1+v2*v2
        score = u1*v1+u2*v2
        mean_score += weight*score
        mean_squared_score += weight*score**2
        mean_curvature += weight*(h-k)
        mean_det += weight*(h*k-score**2)
        mean_gap_squared += weight*((h-k)**2+4*score**2)
    assert sum(weight for _, weight in atoms) == 1
    assert mean_score == 0 and mean_curvature == energy
    assert mean_det == mean_squared_score == score_variance  # M-1 = 1
    assert mean_gap_squared-energy**2 == 8*score_variance


def expected_block(variance, pushes_squared):
    n = len(pushes_squared)
    count = sum(1-math.exp(-p/(2*(1+variance)))/(1+variance) for p in pushes_squared)
    return (n*variance+sum(pushes_squared), n*variance, 0), count


def test_block_means_match_but_the_required_repeat_width_does_not():
    gram_a, count_a = expected_block(1, [32, 0, 0, 0])
    variance_b = Fraction(4, 3)

    def block_b(mixture):
        share = 32*mixture/3
        return expected_block(variance_b, [32-2*share, share, share])

    assert block_b(0)[1] < count_a < block_b(1)[1]
    lo, hi = 0, 1
    for _ in range(50):
        mid = (lo+hi)/2
        if block_b(mid)[1] < count_a:
            lo = mid
        else:
            hi = mid
    gram_b, count_b = block_b(mid)
    assert gram_b == pytest.approx(gram_a)
    assert count_b == pytest.approx(count_a, abs=1e-13)
    assert gram_a == (36, 4, 0)
    s = 8
    scale_a, scale_b = (1+Fraction(1, s)), variance_b*(1+Fraction(1, s))
    normal = NormalDist()
    coverage_b = 2*normal.cdf(normal.inv_cdf(.975)*math.sqrt(scale_a/scale_b))-1
    assert scale_a == Fraction(9, 8) and scale_b == Fraction(3, 2)
    assert .91037 < coverage_b < .91038


def test_two_physical_spreads_match_but_the_curvature_factors_differ():
    # Interior true angles pi/4 and atan(1/2) on the unit quadrant.
    j1, j2 = Fraction(1, 2), Fraction(4, 5)
    s1, s2 = Fraction(2), Fraction(5, 4)
    assert j1*s1 == j2*s2 == 1
    assert (1+1/s1, 1+1/s2) == (Fraction(3, 2), Fraction(9, 5))


def test_energy_transform_distinguishes_old_state_and_ignores_exact_zeros():
    first = [.25, .25, .75]
    second = [.5, (3+math.sqrt(3))/8, (3-math.sqrt(3))/8]
    # a_i=exp(-e_i/2), hence L(t)=sum(1-a_i**(2*t)).
    def transform(rows, t):
        return sum(1-a**(2*t) for a in rows)

    assert math.prod(first) == pytest.approx(math.prod(second))
    assert transform(first, .5) == pytest.approx(transform(second, .5))
    assert abs(transform(first, 1)-transform(second, 1)) > .05
    assert transform(first+[1], 12) == transform(first, 12)


@pytest.mark.parametrize("s", [0.04, 1, 8, 100])
def test_lower_root_delivers_the_predicted_repeat_allowance(s):
    q = NormalDist().inv_cdf(.975)**2
    # The asymptotics of the quadratic at a fixed spread only need d*u -> q.
    relative_errors = []
    for d in [100_000, 1_000_000, 10_000_000]:
        u = q/d
        root = 2*u*(1+s)/(s+math.sqrt(s*s-4*u*(1+s)))
        target = q*(1+1/s)
        assert root*(s-root) == pytest.approx(u*(s+1))
        relative_errors.append(abs(d*root/target-1))
    assert relative_errors[2] < relative_errors[1] < relative_errors[0]
    assert relative_errors[2] < .001


def test_quartic_evidence_pools_and_separates_the_matched_blocks():
    # For any candidate normal, the binomial expansion is the same residual fourth moment.
    rows = [(2, -3), (-1, 4), (5, 2)]
    def coefficients(batch):
        return [sum(x**(4-i)*y**i for x, y in batch) for i in range(5)]

    pooled = coefficients(rows + [(0, 0)])
    assert pooled == [a+b for a, b in zip(coefficients(rows[:1]), coefficients(rows[1:]))]
    u, v = Fraction(3, 5), Fraction(4, 5)
    assert sum(math.comb(4, i)*coef*u**(4-i)*v**i for i, coef in enumerate(pooled)) == sum(
        (u*x+v*y)**4 for x, y in rows
    )
    # Expected fourth residual totals per block at the same true mass.
    assert 4*3*1**2 == 12
    assert 3*3*Fraction(4, 3)**2 == 16


@pytest.mark.parametrize("dimension", [1, 2, 3, 8, 100, 1_000_000])
def test_residual_direction_variance_from_its_dirichlet_moments(dimension):
    j = dimension
    mean = Fraction(3, j+2)
    # One-coordinate eighth and two-coordinate mixed fourth moments.
    denominator = j*(j+2)*(j+4)*(j+6)
    second = Fraction(105*j + 9*j*(j-1), denominator)
    variance = Fraction(24*(j-1), (j+2)**2*(j+4)*(j+6))
    assert second-mean*mean == variance
    assert 1 <= j*mean <= 3


def test_full_3d_vector_block_means_match_on_all_four_pooled_coordinates():
    from scipy.stats import f, ncf

    def block(variance, squared_pushes):
        counts = []
        d = 1+variance
        for p in squared_pushes:
            laplace = math.exp(-p/(2*d))/d**3
            first = 6*variance/d+p/d**2
            second = 12*variance**2/d**2+4*variance*p/d**3
            count = 3*(1-laplace*(1+first/2+(first**2+second)/8))
            # Independent central chi-square compared to the noncentral row energy.
            ratio = ncf.sf(1/variance, 6, 6, p/variance) if p else f.sf(1/variance, 6, 6)
            assert count == pytest.approx(3*ratio, abs=1e-12)
            counts.append(count)
        k = len(counts)*3*variance
        return (k+sum(squared_pushes), k, 0), sum(counts)

    gram, a = block(1, [96, 0, 0, 0])
    gram_lo, lo = block(4/3, [96, 0, 0])
    gram_hi, hi = block(4/3, [32, 32, 32])
    assert gram == gram_lo == gram_hi == (108, 12, 0)
    assert 6.79 < lo < 6.80 < 7.49 < a < 7.50 < 8.98 < hi < 8.99
