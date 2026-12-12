"""One projected reading for each of E26's three coupled experiments (T94).

The caller declares the experiment. Pass the resulting Reading objects from
independent trials to met.ours37e.p_value or met.ours37e.ours37e. The slope
has a different physical meaning in each experiment. Never pool the three.
Each covariance is for the concatenated observed vectors in argument order.
"""
import numpy as np

from met.ours34 import Reading


def _project(vectors, covariance, coefficients):
    data = np.asarray(vectors, dtype=float)
    if data.ndim != 2 or data.shape[1] not in (1, 2, 3):
        raise ValueError("expected channel vectors of the same dimension (1, 2 or 3)")
    d = data.shape[1]
    cov = np.asarray(covariance, dtype=float)
    if cov.shape != (data.size, data.size) or not np.isfinite(cov).all():
        raise ValueError("expected a finite joint covariance over all channels")
    if not np.allclose(cov, cov.T, rtol=1e-12, atol=0):
        raise ValueError("joint covariance must be symmetric")
    try:
        np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as exc:
        raise ValueError("joint covariance must be positive definite") from exc
    h = coefficients(cov, d) if callable(coefficients) else np.kron(coefficients, np.eye(d))
    y = h @ data.ravel()
    projected = h @ cov @ h.T
    return Reading(y[:d], y[d:], (projected + projected.T) * 0.5)


def _total_map(cov, d):
    # Start with a2 and remove its linear prediction from the zero-mean
    # difference a2-a1. Only the declared covariance determines the weights.
    force, a2, delta = np.kron([[1, 0, 1, 0], [0, 0, 0, 1], [0, -1, 0, 1]],
                               np.eye(d)).reshape(3, d, 4*d)
    cross = delta @ cov
    weights = np.linalg.solve(cross @ delta.T, cross @ a2.T).T
    return np.vstack([force, a2 - weights @ delta])


def common_acceleration(f1, a1, f2, a2, covariance, *, weight=None):
    """Total mass given common acceleration and cancellation of internal forces.

    Use the minimum-variance linear unbiased acceleration average from the
    declared covariance. For independent isotropic errors the weight on a1
    is var(a2) / (var(a1) + var(a2)). A fixed scalar weight can override it.
    """
    if weight is None:
        return _project((f1, a1, f2, a2), covariance, _total_map)
    w = float(weight)
    if not 0.0 <= w <= 1.0:
        raise ValueError("weight must lie in [0, 1]")
    return _project((f1, a1, f2, a2), covariance, [[1, 0, 1, 0], [0, w, 0, 1-w]])


def action_reaction(force, a1, a2, covariance):
    """Reduced mass given opposite forces, with force measured on body 1."""
    return _project((force, a1, a2), covariance, [[1, 0, 0], [0, 1, -1]])


def collision_ratio(a1, a2, covariance):
    """Mass ratio m1/m2 in an isolated collision with no force reading."""
    return _project((a1, a2), covariance, [[0, -1], [1, 0]])
