"""T109. Opening force and acceleration in either order."""
import numpy as np
import pytest

from met.evidence import Curve
from met.full import Reading


def sq(x, cov):
    return x @ np.linalg.solve(cov, x)


def fit(x, z, d, w):
    """Independent numerical normal equations for a common force."""
    a, b = np.linalg.inv(d), np.linalg.inv(w)
    u = np.linalg.solve(a+b, a@x+b@z)
    return sq(x-u, d)+sq(z-u, w), u


A = np.array([1., 2., -3.])
F = np.array([-2., .4, 1.])
V = np.array([[2., 1., 0.], [1., 3., .5], [0., .5, 1.]])
W = np.array([[1., 0., .5], [0., 2., 0.], [.5, 0., 2.]])


@pytest.mark.parametrize("m", [.2, 1., 3.])
@pytest.mark.parametrize("s,t", [(1., 1.), (3., .5), (.2, 7.)])
def test_two_reveal_orders_and_partial_evidence(m, s, t):
    d, w = m*m*V/s, W/t
    x = m*A
    assert not np.allclose(d@w, w@d)
    cost, u = fit(x, F, d, w)
    cov = np.zeros((6, 6))
    cov[:3, :3], cov[3:, 3:] = w, V/s
    old = Reading(F/2, -A, np.eye(6))
    pooled = Curve([old, Reading(F, A, cov)])
    assert pooled(m)-Curve([old])(m) == pytest.approx(cost)
    v = np.linalg.solve(d+w, F-x)
    np.testing.assert_allclose(u, F-w@v)
    np.testing.assert_allclose(u, x+d@v)
    assert cost - sq(F-u, w) == pytest.approx(sq(A-u/m, V/s))
    assert cost - sq(A-u/m, V/s) == pytest.approx(sq(F-u, w))
    # Any desired latent force is exposed by some finite last reading.
    target = np.array([2., -1., .3])
    z = x+(w+d)@np.linalg.solve(d, target-x)
    np.testing.assert_allclose(fit(x, z, d, w)[1], target)


@pytest.mark.parametrize("n", [5, 100, 10000])
def test_two_precision_steps_are_one(n):
    s, t = 2., 3.
    # Simultaneously optimize the two intermediate readings and common force.
    u, x, z = np.split(np.eye(9), 3)
    h = np.zeros((9, 9))
    rhs = np.zeros(9)
    for mat, cov, target in [(x-u, V/n, np.zeros(3)), (z-u, W/n, np.zeros(3)),
                             (x, V*(1/s-1/n), A), (z, W*(1/t-1/n), F)]:
        h += mat.T@np.linalg.solve(cov, mat)
        rhs += mat.T@np.linalg.solve(cov, target)
    force, mid_a, mid_f = np.split(np.linalg.solve(h, rhs), 3)
    via = (fit(mid_a, mid_f, V/n, W/n)[0]+sq(A-mid_a, V*(1/s-1/n))
           + sq(F-mid_f, W*(1/t-1/n)))
    value, expected = fit(A, F, V/s, W/t)
    assert via == pytest.approx(value)
    np.testing.assert_allclose(force, expected)


@pytest.mark.parametrize("n", [1, 100, 10000])
def test_extra_noise_and_disagreeing_reconstructions(n):
    eye = np.eye(3)
    d, w = V/n, W/n
    first = fit(A, F, d+eye, w)[0]
    second = fit(A, F, d, w+eye)[0]
    assert first == pytest.approx(second)
    assert first <= sq(A-F, eye)
    assert fit(A, F, d, w)[0] == pytest.approx(n*sq(F-A, V+W))
    c = .4
    left, u = fit(A, F, (d+w)/c-w, w)
    right, v = fit(A, F, d, (d+w)/c-d)
    assert left == pytest.approx(right)
    assert left == pytest.approx(c*fit(A, F, d, w)[0])
    np.testing.assert_allclose(u-v, (1-c)*(F-A))


@pytest.mark.parametrize("k", [1, 2, 3])
@pytest.mark.parametrize("m", [.25, 1., 2.])
def test_correlated_last_channel_and_subspace(k, m):
    # Full-rank precision with correlations both within and across sensors.
    factor = np.array([[2, 0, 0, 0, 0, 0], [1, 2, 0, 0, 0, 0],
                       [0, 1, 2, 0, 0, 0], [1, 0, 1, 2, 0, 0],
                       [1, 1, 0, 1, 2, 0], [0, 1, 0, 0, 1, 2]], dtype=float)
    cov = factor@factor.T
    prec = np.linalg.inv(cov)
    y = np.r_[F, A]
    basis = np.linalg.qr(V)[0][:, :k]
    graph = np.vstack([m*basis, basis])
    n = np.linalg.qr(graph, mode="complete")[0][:, k:].T
    r = cov@n.T@np.linalg.solve(n@cov@n.T, n@y)
    np.testing.assert_allclose(n@(y-r), 0., atol=1e-13)
    full = sq(n@y, n@cov@n.T)
    np.testing.assert_allclose(graph.T@prec@r, 0., atol=1e-13)
    for i, j in [(slice(3), slice(3, 6)), (slice(3, 6), slice(3))]:
        block = prec[i, i]
        innovation = r[i]+np.linalg.solve(block, prec[i, j]@r[j])
        assert innovation@block@innovation+sq(r[j], cov[j, j]) == pytest.approx(full)
        np.testing.assert_allclose(block@innovation, (prec@r)[i])
    span = np.kron(np.eye(2), basis)
    ancillary = y-span@np.linalg.solve(span.T@prec@span, span.T@prec@y)
    curve = Curve([Reading(F, A, cov, basis)])
    assert full-sq(ancillary, cov) == pytest.approx(curve(m))


def test_a_correlated_instrument_can_hide_part_of_a_schedule():
    cov = np.block([[W+V, V], [V, V]])
    graph = np.vstack([np.eye(3), np.eye(3)])
    prec = np.linalg.inv(cov)
    for f in [F, -F, 10*F]:
        a = np.linalg.solve(graph.T@prec@graph, graph.T@prec@np.r_[f, A])
        np.testing.assert_allclose(a, A)
        assert Curve([Reading(f, A, cov)])(1.) == pytest.approx(sq(f-A, W))
