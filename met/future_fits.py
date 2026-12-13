"""E27, T110. Realize a comparison with six ordinary noisy 3D readings.

For moderate finite target pairs. The proof and error bound use exact
arithmetic. Do not subtract two large, nearly equal profile costs to
certify a winner. Use the bound on the four regions instead.
"""
from math import hypot, isfinite, sqrt

import numpy as np

from met.full import Reading


def _z(t):
    return np.array([1-t*t, 2*t])/(1+t*t)


def _row(v):
    """Cost = constant + v dot z(t). Factor a positive 2 by 2 scatter."""
    a, b = v
    offset = 1.25*hypot(a, b)
    if offset == 0:
        return Reading(np.zeros(3), np.zeros(3), np.eye(6))
    g = np.array([[offset+a, -b], [-b, offset-a]])
    f, acc = np.pad(np.linalg.cholesky(g), ((0, 0), (0, 1)))
    return Reading(f, acc, np.eye(6))


def _well(pair):
    """Partial fractions of W, using z(x), z(x+1) as basis modulo constants."""
    # Ascending coefficients. Denominators 1+x^2 and 1+(x+1)^2.
    p, q = pair
    root = np.array([p*q, -p-q, 1.])
    numerator = np.convolve(root, root)/((1+p*p)*(1+q*q))
    a, b = [1, 0, 1], [2, 2, 1]
    basis = np.array([np.convolve(a, b),
                      np.convolve([1, 0, -1], b), np.convolve([0, 2, 0], b),
                      np.convolve([0, -2, -1], a), np.convolve([2, 2, 0], a)])
    weights = np.linalg.solve(basis.T, numerator)
    return weights[1:3], weights[3:5]


def _tilt(pair, difference):
    delta = _z(pair[1]) - _z(pair[0])
    return difference*delta/(delta@delta)


def _coefficients(p, q, scale, bias):
    """bias adds this much cost to the second X choice on the grid."""
    if (not all(isfinite(t) and t >= 0 for t in (*p, *q))
            or not isfinite(scale) or scale < 1 or not isfinite(bias)):
        raise ValueError("use finite nonnegative masses, finite bias and scale >= 1")
    x, y = (p[0], q[0]), (p[1], q[1])
    if x[0] == x[1] or y[0] == y[1]:
        raise ValueError("both coordinates must change")
    sums = np.array([[_z(a+b) for b in y] for a in x])
    cross = sums[0, 0]+sums[1, 1]-sums[0, 1]-sums[1, 0]
    join = -2*cross/(cross@cross)
    j = sums @ join
    vx = _tilt(x, 1+j[0, 0]-j[1, 0])
    vy = _tilt(y, 1+j[0, 0]-j[0, 1])
    return x, y, join, (scale*vx+_tilt(x, bias), scale*vy)


def comparison_rows(p, q, scale, bias=0.):
    """Return independent unit-covariance rows for X, Y, X+C, Y+C, X+Y, C.

    The targets p and q give the two desired (X,Y) assignments. C is
    a third unknown mass. Positive bias favors p over q.
    """
    r = float(scale)
    x, y, join, (tx, ty) = _coefficients(p, q, r, bias)
    ax, bx = _well(x)
    ay, by = _well(y)
    e = np.array([r**5/sqrt(2), 0., 0.])
    return (_row(r**4*ax+tx), _row(r**4*ay+ty), _row(r**4*bx),
            _row(r**4*by), _row(r*join), Reading(e, e, np.eye(6)))


def region_error(p, q, scale, bias=0., old_lipschitz=(0., 0.)):
    """T110 upper bound on the gain over any grid corner within its region.

    old_lipschitz bounds the two old cost changes per unit chord distance.
    The result is a floating point evaluation of the analytic bound.
    """
    r = float(scale)
    x, y, join, tilts = _coefficients(p, q, r, bias)
    if len(old_lipschitz) != 2 or not all(isfinite(l) and l >= 0 for l in old_lipschitz):
        raise ValueError("expected two finite nonnegative bounds")
    norm = np.linalg.norm
    loaded = 0.
    error = 0.
    for pair, tilt, lip in zip((x, y), tilts, old_lipschitz):
        sep = norm(_z(pair[0])-_z(pair[1]))/2
        kappa = sep**2/12
        slope = 2*(r*norm(join)+norm(tilt))+lip
        error += slope**2/(4*r**4*kappa)
        loaded += norm(_well(pair)[1])
    return float(error + (loaded/r)**2)
