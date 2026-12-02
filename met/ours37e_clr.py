"""Deterministic conditional LR quadrature for a common instrument geometry."""
import math

from met.ours34 import _gauss_legendre_01, chi2_sf, norm_cdf

try:
    import numpy as np
    from scipy.special import gammaincc
except ImportError:
    np = None

_GL_X, _GL_W = _gauss_legendre_01(24)
_INV_SQRT_2PI = 1.0 / math.sqrt(2.0 * math.pi)
if np is not None:
    _NODES = np.array(_GL_X)
    _WEIGHTS = np.array(_GL_W) * _INV_SQRT_2PI


def chi2_tail(x, df):
    if df > 512:
        if np is not None:
            return float(gammaincc(0.5 * df, 0.5 * max(0.0, x)))
        # Close to the mean the lower-gamma series needs O(sqrt(df)) terms.
        return chi2_sf(x, df, max_iter=max(300, math.ceil(14 * math.sqrt(df))))
    return chi2_sf(x, df)


def _panels(a, b, r_lo, r_hi, q_scale, df):
    """Split a Gaussian-weighted chi-square tail integral into quadrature panels."""
    aa = max(a, -12.0)
    bb = min(b, 12.0)
    if bb <= aa + 1e-15:
        return []

    # Above w_cut, chi2_sf(w, df) < 1e-15
    w_cut = df + 12.0 * math.sqrt(2.0 * df) + 80.0
    half_len = 0.5 * (r_hi - r_lo)
    ratio = w_cut / q_scale
    rem = half_len * half_len - ratio

    sub_intervals = []
    if rem <= 0.0:
        sub_intervals.append((aa, bb))
    else:
        delta = math.sqrt(rem)
        # Cancellation-free width of each active boundary layer from r_lo and r_hi
        h = ratio / (half_len + delta)
        left_hi = min(bb, r_lo + h)
        right_lo = max(aa, r_hi - h)
        if left_hi > aa + 1e-15:
            sub_intervals.append((aa, left_hi))
        if right_lo < bb - 1e-15:
            sub_intervals.append((right_lo, bb))

    # Split wide subintervals at Gaussian landmarks {-4, 0, 4} and near endpoint cusps
    # At large counts the chi-square tail becomes almost a step inside a panel.
    # Split where the parabola crosses the mean and either side of its transition.
    transition = []
    if df >= 64:
        sd = math.sqrt(2.0 * df)
        for height in (df - 10*sd, df, df + 10*sd):
            if height <= 0:
                continue
            distance = height / q_scale
            rem = half_len * half_len - distance
            if rem > 0:
                width = distance / (half_len + math.sqrt(rem))
                transition.extend((r_lo + width, r_hi - width))
    refined = []
    for lo, hi in sub_intervals:
        cuts = [x for x in (-4.0, 0.0, 4.0, *transition) if lo < x < hi]
        # Extra near-cusp split if interval touches r_lo or r_hi (handles w^(df/2) derivative for odd df)
        span = hi - lo
        if abs(lo - r_lo) <= 1e-12 * max(1.0, abs(r_lo)) and span > 1e-9:
            cuts.append(lo + 0.15 * span)
        if abs(hi - r_hi) <= 1e-12 * max(1.0, abs(r_hi)) and span > 1e-9:
            cuts.append(hi - 0.15 * span)
        pts = sorted({lo, hi, *cuts})
        for i in range(len(pts) - 1):
            if pts[i + 1] > pts[i] + 1e-15:
                refined.append((pts[i], pts[i + 1]))

    return [(lo, hi, r_lo, r_hi, q_scale) for lo, hi in refined]


def _clr_segments(obs, tau, theta0, theta_arc, n):
    """Return the outside Gaussian tail and the pieces requiring integration."""
    if obs <= 0.0 or n <= 0:
        return 1.0, ()
    if not math.isfinite(obs):
        return 0.0, ()

    c = float(obs)
    tau = max(0.0, float(tau))
    sqrt_tau = math.sqrt(tau)
    eps = 1e-14

    theta_arc = max(eps, min(math.pi, float(theta_arc)))
    alpha = max(0.0, min(theta_arc, float(theta0)))
    beta = math.pi - theta_arc + alpha  # in [pi - theta_arc, pi]

    at_alpha_zero = alpha <= eps
    at_beta_pi = (math.pi - beta) <= eps

    def bound_roots(ang):
        """Cancellation-free roots (r_lo, r_hi) of Q(cot(ang)) = -(z - r_lo)*(z - r_hi) = 0."""
        s = math.sin(ang)
        cs = math.cos(ang)
        rad = math.sqrt(c + tau)
        if cs >= 0.0:
            r_hi = (sqrt_tau * cs + rad) / s
            r_lo = -(c / s + tau * s) / (rad + sqrt_tau * cs)
        else:
            r_lo = (sqrt_tau * cs - rad) / s
            r_hi = (c / s + tau * s) / (rad - sqrt_tau * cs)
        return r_lo, r_hi

    q_vert = (c + tau) / c
    r_v = math.sqrt(c)

    # Each active piece is (a, b, r_lo, r_hi, q_scale) where w*(z) = q_scale*(r_hi - z)*(z - r_lo) > 0
    if at_alpha_zero and at_beta_pi:
        segs = [(-r_v, r_v, -r_v, r_v, q_vert)]
    elif at_alpha_zero:
        r_lo, r_hi = bound_roots(beta)
        if tau <= 1e-30:
            segs = [(r_lo, r_hi, r_lo, r_hi, 1.0)]
        else:
            u_lo = math.cos(beta) / math.sin(beta)
            z2 = -c * u_lo / sqrt_tau
            raw = [
                (r_lo, min(r_hi, z2), r_lo, r_hi, 1.0),
                (max(-r_v, z2), r_v, -r_v, r_v, q_vert),
            ]
            segs = [s for s in raw if s[1] > s[0] + 1e-15]
    elif at_beta_pi:
        r_lo, r_hi = bound_roots(alpha)
        if tau <= 1e-30:
            segs = [(r_lo, r_hi, r_lo, r_hi, 1.0)]
        else:
            u_hi = math.cos(alpha) / math.sin(alpha)
            z1 = -c * u_hi / sqrt_tau
            raw = [
                (-r_v, min(r_v, z1), -r_v, r_v, q_vert),
                (max(r_lo, z1), r_hi, r_lo, r_hi, 1.0),
            ]
            segs = [s for s in raw if s[1] > s[0] + 1e-15]
    else:
        r_hi_lo, r_hi_hi = bound_roots(alpha)
        r_lo_lo, r_lo_hi = bound_roots(beta)
        if tau <= 1e-30:
            if math.sin(alpha) >= math.sin(beta):
                segs = [(r_hi_lo, r_hi_hi, r_hi_lo, r_hi_hi, 1.0)]
            else:
                segs = [(r_lo_lo, r_lo_hi, r_lo_lo, r_lo_hi, 1.0)]
        else:
            u_hi = math.cos(alpha) / math.sin(alpha)
            u_lo = math.cos(beta) / math.sin(beta)
            z1 = -c * u_hi / sqrt_tau
            z2 = -c * u_lo / sqrt_tau
            zmid = 0.5 * (z1 + z2)
            raw = [
                (-r_v, min(r_v, z1), -r_v, r_v, q_vert),
                (max(r_hi_lo, z1), min(r_hi_hi, zmid), r_hi_lo, r_hi_hi, 1.0),
                (max(r_lo_lo, zmid), min(r_lo_hi, z2), r_lo_lo, r_lo_hi, 1.0),
                (max(-r_v, z2), r_v, -r_v, r_v, q_vert),
            ]
            segs = [s for s in raw if s[1] > s[0] + 1e-15]

    if not segs:
        return 1.0, ()

    z_lo = segs[0][0]
    z_hi = segs[-1][1]
    # Regions z <= z_lo and z >= z_hi have w*(z) <= 0, so P(chi2_{n-1} >= w*(z)) = 1
    p = norm_cdf(z_lo) + norm_cdf(-z_hi)
    return p, segs if n > 1 else ()


def _areas(panels, df):
    """Integrate all panels together. Each row uses the same 24 Gaussian nodes."""
    lo, hi, left, right, scale = np.asarray(panels).T
    span = hi - lo
    z = lo[:, None] + span[:, None] * _NODES
    half_w = np.maximum((0.5 * scale[:, None]) * (right[:, None] - z) * (z - left[:, None]), 0)
    sf = np.exp(-half_w) if df == 2 else gammaincc(0.5 * df, half_w)
    return span * np.sum(_WEIGHTS * np.exp(-0.5 * z * z) * sf, axis=1)


def _area_stdlib(panel, df):
    lo, hi, left, right, scale = panel
    span = hi - lo
    total = 0.0
    for x, weight in zip(_GL_X, _GL_W):
        z = lo + span * x
        w = scale * (right - z) * (z - left)
        total += weight * math.exp(-0.5 * z * z) * chi2_tail(w, df)
    return total * span * _INV_SQRT_2PI


def _integrated_probability(base, segments, n):
    panels = [p for seg in segments for p in _panels(*seg, n - 1)]
    if panels:
        if np is None:
            base += sum(_area_stdlib(p, n - 1) for p in panels)
        else:
            base += float(np.sum(_areas(panels, n - 1)))
    return min(1.0, max(0.0, base))


def exact_clr_p_arc(obs, tau, theta0, theta_arc, n):
    """Gaussian CLR upper-tail probability given the along-line energy on a physical arc.

    obs is the rise above the best fit, tau is the along-line energy, theta0 and
    theta_arc are the candidate angle and arc length, and n is the component count.
    """
    base, segments = _clr_segments(obs, tau, theta0, theta_arc, n)
    return _integrated_probability(base, segments, n)


def clr_keeps_arc(obs, tau, theta0, theta_arc, n, alpha):
    base, segments = _clr_segments(obs, tau, theta0, theta_arc, n)
    # The omitted integrals are nonnegative. This shortcut is especially common
    # on weak data, for which most masses are well inside the confidence set.
    return base > alpha or _integrated_probability(base, segments, n) > alpha


def exact_clr_p_arc_many(observed, tau, theta0, theta_arc, n):
    """Broadcast rises, energies and angles at a common arc length and count (NumPy/SciPy).

    Bounded blocks share quadrature calls across independent series or candidate
    angles. This computes the same p-values as the scalar implementation.
    """
    return _arc_many(observed, tau, theta0, theta_arc, n, alpha=None)


def clr_keeps_arc_many(observed, tau, theta0, theta_arc, n, alpha):
    """Batched keep decisions; skip quadrature when bounds already decide the test."""
    return _arc_many(observed, tau, theta0, theta_arc, n, alpha=alpha)


def _arc_many(observed, tau, theta0, theta_arc, n, alpha):
    if np is None:
        raise ImportError("exact_clr_p_arc_many requires NumPy and SciPy")
    obs, energy, angle = np.broadcast_arrays(observed, tau, theta0)
    result = np.empty(obs.shape, dtype=float if alpha is None else bool)
    for start in range(0, obs.size, 512):
        stop = min(obs.size, start + 512)
        base = np.empty(stop - start)
        owners, panels = [], []
        for i, (c, t, a) in enumerate(zip(obs.flat[start:stop], energy.flat[start:stop], angle.flat[start:stop])):
            base[i], segments = _clr_segments(float(c), float(t), float(a), theta_arc, n)
            if alpha is not None and base[i] > alpha:
                continue
            for seg in segments:
                rows = _panels(*seg, n - 1)
                panels.extend(rows)
                owners.extend([i] * len(rows))
        if panels:
            base += np.bincount(owners, weights=_areas(panels, n - 1), minlength=base.size)
        p = np.clip(base, 0.0, 1.0)
        result.flat[start:stop] = p if alpha is None else p > alpha
    return result
