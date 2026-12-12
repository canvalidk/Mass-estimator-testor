"""E24 one-body equal size, endpoints and the geometry of heterogeneous readings."""
import itertools
import math

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.special import ndtr

from met.ours37e import Reading, exact_clr_p_arc, isotropic, ours37e, p_value, prepare_evidence, scalar


@pytest.mark.parametrize("endpoint", [0.0, math.inf])
@pytest.mark.parametrize("along,residual", [(0., 2.), (2., 0.7), (2., -1.), (2., -3.), (-2., 3.)])
def test_endpoint_tail_agrees_with_the_two_normal_half_lines(endpoint, along, residual):
    # At zero mass F is residual. At infinite mass a is residual.
    f, a = (residual, along) if endpoint == 0 else (along, residual)
    rise = residual**2 if residual * along >= 0 else max(0., residual**2 - along**2)
    expected = 1. if rise == 0 else ndtr(-math.sqrt(rise)) + ndtr(-math.sqrt(rise + along**2))
    assert p_value([scalar(f, a, 1., 1.)], endpoint) == pytest.approx(expected, abs=2e-13)


def test_atom_at_zero_limits_endpoint_rejection_and_sharpens_the_level_bound():
    # Given along=3, precisely the opposite-sign residuals with |S| <= 3 tie.
    q = 1.5 - ndtr(3.)
    assert 0.5 < q < 0.51
    assert min(0.05, q) == 0.05
    assert min(0.6, q) < 0.6
    # All those tied observations receive p=1 under the inclusive-tail rule.
    for residual in (-2.5, -1., 0.):
        assert p_value([scalar(residual, 3., 1., 1.)], 0.) == 1.


@pytest.mark.parametrize("angle,arc", [(0., 1.1), (0.3, 1.1), (1.9, 2.3), (2.3, 2.3)])
def test_radial_crossing_identity_on_a_correlated_scalar_instrument(angle, arc):
    # Given a sign, the scalar competitor reaches a fixed absolute projected
    # length. On either side of the candidate its crossing radius has at most
    # one local minimum (the derivative changes sign when cos(delta)=±u/target).
    u, observed = 2.3, 1.7
    target = math.sqrt(u*u + observed)
    tail = 0.
    for sign in (-1, 1):
        def crossing(delta):
            projection = sign * math.sin(delta)
            if projection == 0:
                return math.inf
            return (math.copysign(target, projection) - u * math.cos(delta)) / projection

        roots = []
        for outer in (-angle, arc-angle):
            if outer != 0:
                bounds = sorted([0., outer])
                res = minimize_scalar(crossing, bounds=bounds, method="bounded")
                roots.extend([res.fun, crossing(outer)])
        # Direction has probability 1/2 and the half-normal tail is 2 Phi(-r).
        tail += ndtr(-min(roots))
    assert exact_clr_p_arc(observed, u*u, angle, arc, 1) == pytest.approx(tail, abs=3e-11)


def test_mixed_subspace_projector_derivative_and_radial_gain_match_the_reported_curve():
    # Two different correlated instruments, with 1 and 2 allowed push components.
    rng = np.random.default_rng(27037)
    theta = 0.46
    designs = []
    for d, k in [(2, 1), (3, 2)]:
        matrix = rng.normal(size=(2*d, 2*d))
        covariance = matrix @ matrix.T + np.eye(2*d)
        L = np.linalg.cholesky(covariance)
        N = np.linalg.qr(rng.normal(size=(d, k)))[0]
        zeros = np.zeros_like(N)
        F = np.linalg.solve(L, np.vstack([N, zeros]))
        A = np.linalg.solve(L, np.vstack([zeros, N]))
        B = math.sin(theta)*F + math.cos(theta)*A
        derivative = math.cos(theta)*F - math.sin(theta)*A
        Q = np.linalg.qr(B)[0]
        velocity = derivative - Q @ (Q.T @ derivative)
        assert np.linalg.matrix_rank(velocity) == k
        coefficients = rng.normal(size=k)
        u = B @ coefficients
        v = velocity @ rng.normal(size=k)
        designs.append((L, covariance, N, F, A, u, v, velocity @ coefficients))

    def fitted(angle, design, z):
        _, _, _, F, A, *_ = design
        Q = np.linalg.qr(math.sin(angle)*F + math.cos(angle)*A)[0]
        return np.linalg.norm(Q.T @ z)**2

    angles = np.unique(np.r_[np.linspace(0, math.pi/2, 71), theta])

    def gains(r):
        values = []
        for angle in angles:
            values.append(sum(fitted(angle, ds, ds[5] + r*ds[6]) - ds[5] @ ds[5]
                              for ds in designs))
        return np.asarray(values)

    # The derivative is nonzero for these data. Its sign is the direction of improvement.
    z = [ds[5] + ds[6] for ds in designs]
    h = 1e-5
    slope = sum((fitted(theta + h, ds, zz) - fitted(theta - h, ds, zz))/(2*h)
                for ds, zz in zip(designs, z))
    analytic = 2 * sum(ds[6] @ ds[7] for ds in designs)
    assert abs(analytic) > 0.01
    assert slope == pytest.approx(analytic, rel=1e-8)

    # Successive convex radial envelopes dominate their chords from zero.
    previous = 0.
    for r in (0.5, 1., 2., 4.):
        rise = np.max(gains(r))
        assert rise / r >= previous - 1e-13
        previous = rise / r
    assert previous > 0

    readings = []
    for ds, zz in zip(designs, z):
        L, covariance, N = ds[:3]
        f, a = np.split(L @ zz, 2)
        readings.append(Reading(f, a, covariance, N))
    ev = prepare_evidence(readings, scale=1., grid=61)
    candidate = ev.eval_k(theta)
    computed = [candidate - ev.eval_k(angle) for angle in angles]
    np.testing.assert_allclose(computed, gains(1.), atol=2e-13, rtol=2e-12)


def test_finite_draw_inclusive_ranks_when_zero_statistics_tie():
    # Enumerate 4 exchangeable observations using a positive indicator per row.
    # For J positives the conditional chance of rejection is min(2,J)/4.
    q, k, n = 0.55, 2, 4
    size = 0.
    for positive in itertools.product((False, True), repeat=n):
        j = sum(positive)
        prob = q**j * (1-q)**(n-j)
        # Any assignment of distinct positive values gives the same count of
        # rejected indices, since the observation is a uniform row by exchangeability.
        data = [i+1 if pos else 0 for i, pos in enumerate(positive)]
        observed_ranks = [sum(value >= x for value in data) for x in data]
        size += prob * sum(rank <= k for rank in observed_ranks) / n
    expected = sum(math.comb(n,j) * q**j * (1-q)**(n-j) * min(j,k)/n for j in range(n+1))
    assert size == pytest.approx(expected)
    assert size < k/n < q


def _opposed():
    return ours37e([isotropic((10., 0., 0.), (-10., 0., 0.), 1., 1.)])


def test_t87_symmetry_obstruction_survives_the_new_cut():
    report = _opposed()
    assert report["point_is_convention"] and report["point"] == 1.
    assert report["minimizers"] == (0., math.inf)
    assert report["p_at"](0.) == report["p_at"](math.inf) == 1.
    assert report["p_at"](1.) < 0.05
    (lo, a), (b, hi) = report["intervals"]
    assert lo == 0. < a < 1. < b < hi == math.inf
    assert a*b == pytest.approx(1., rel=1e-8)


@pytest.mark.xfail(strict=True, reason="T87(4), O18: point 1 is outside [0, 0.014] U [72.401, inf]")
def test_conventional_point_belongs_to_the_reported_set():
    report = _opposed()
    assert any(lo <= report["point"] <= hi for lo, hi in report["intervals"])
