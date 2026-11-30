"""A determinant bound using the three-row residual direction on the unit sphere."""
import math

import numpy as np

from explore.e20_heterogeneous_cost import _fraction, heterogeneous_cost
from explore.e20_heterogeneous_radius import _shape_distance


# Index each pair by its omitted row.
_PAIRS = ((1, 2), (0, 2), (0, 1))


def three_strip_shares(covs, max_budget):
    """Preassign three angular shares using the covariance shapes alone."""
    if not 0 <= max_budget < 1:
        raise ValueError("max_budget must lie in [0, 1)")
    cov = np.asarray(covs, dtype=float)
    if cov.shape != (3, 2, 2):
        raise ValueError("expected three 2x2 covariance matrices")
    threshold = math.log1p(2*max_budget)
    weights = []
    for i, j in _PAIRS:
        distance = _shape_distance(cov[[i, j]])
        if distance >= threshold:
            weights.append(0.)
        else:
            weights.append(1 - .5*math.expm1(distance)/max_budget)
    scale = max(1., math.fsum(weights))
    shares = tuple(max_budget * (weight/scale) for weight in weights)
    if math.fsum(shares) > max_budget:
        shares = tuple(math.nextafter(v, 0.) for v in shares)
    return shares


def _log_fraction(value):
    return math.log(value.numerator) - math.log(value.denominator)


def three_strip_cap(force, accel, covs, shares):
    """Upper bound on the absolute three-row cost at total error sum(shares).

    The shared whitened error has uniform direction at each fixed radius.
    Conditional on all three fitted coordinates and the total residual norm,
    the direction of the three residuals is uniform on S². Its projection on
    the first-harmonic axis of any pair is uniform on [-1, 1]. A pair with
    share v thus bounds sqrt(K) times v*sqrt(H_ij)-gamma*sqrt(K) by its
    observed normalized determinant on an event of probability at least 1-v.
    """
    f, a, cov = (np.asarray(x, dtype=object) for x in (force, accel, covs))
    if f.shape != (3,) or a.shape != (3,) or cov.shape != (3, 2, 2):
        raise ValueError("expected three scalar pairs and three 2x2 covariances")
    shares = tuple(shares)
    if len(shares) != 3 or any(not 0 <= v < 1 for v in shares) or math.fsum(shares) >= 1:
        raise ValueError("three nonnegative shares summing to less than one required")
    f = tuple(map(_fraction, f))
    a = tuple(map(_fraction, a))
    dets, energies, along_force, along_accel, along_cov = [], [], [], [], []
    for i in range(3):
        ff, fa, af, aa = map(_fraction, cov[i].flat)
        det = ff*aa - fa*fa
        if fa != af or ff <= 0 or det <= 0:
            raise ValueError("each covariance must be symmetric positive definite")
        dets.append(det)
        u, w = ff*a[i] - fa*f[i], fa*a[i] - aa*f[i]
        energies.append((a[i]*u - f[i]*w)/det)
        # These data express H_i(m) itself as a rational residual cost,
        # avoiding cancellation in E_ij minus max K_ij near a perpendicular fit.
        along_force.append(u)
        along_accel.append(w)
        along_cov.append(((det*ff, det*fa), (det*fa, det*aa)))
    energy = float(sum(energies))
    if energy == 0:
        return 0.
    cap = energy
    for (i, j), v in zip(_PAIRS, shares):
        if v == 0:
            continue
        distance = _shape_distance(cov[[i, j]])
        if distance >= math.log1p(2*v):
            continue  # gamma >= v implies Dplus=0 since H_ij <= E.
        gamma = .5*math.expm1(distance)
        profile = heterogeneous_cost((along_force[i], along_force[j]), (along_accel[i], along_accel[j]),
                                     (along_cov[i], along_cov[j]))
        # At most a few ulps of outward slack in the reported minimum.
        hmin = max(0., math.nextafter(profile.physical_minimum, 0.))
        scaled_d = math.sqrt(hmin) - gamma/v*math.sqrt(energy)
        if scaled_d <= 0:
            continue
        det = abs(f[i]*a[j] - f[j]*a[i])
        if det:
            log_p = _log_fraction(det) + .5*distance - .25*(_log_fraction(dets[i])+_log_fraction(dets[j]))
            log_cap = 2*(log_p-math.log(v)-math.log(scaled_d))
            if log_cap >= math.log(energy):
                continue
            strict = math.exp(log_cap)
        else:
            strict = 0.
        # Keep the bound continuous when both the normalizing coefficient
        # and the observed determinant vanish.
        blend = math.exp(-.5*scaled_d*scaled_d)
        cap = min(cap, strict + blend*(energy-strict))
    return cap
