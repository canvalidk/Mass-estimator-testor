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
    arc = min(math.pi, max(0.0, float(theta_arc)))
    left = min(arc, max(0.0, float(theta0)))
    right = arc - left
    if arc == 0.0:
        return 0.0, ()
    if tau == 0.0:
        # D = |S|^2 max sin(delta)^2. A right angle may lie inside the arc.
        reach = max(left, right)
        h = 1.0 if reach >= math.pi/2 else math.sin(reach)**2
        return (chi2_tail(c / h, n) if h else 0.0), ()

    # For c>0 the permitted cot(delta) lie on two rays. Project t*z/c
    # onto their union to find the minimum threshold on W (E24).
    r_v = math.sqrt(c)
    q_vert = (c + tau) / c
    vertex = (-r_v, r_v, q_vert)

    def boundary(distance, side):
        sn = math.sin(distance)
        cs = math.cos(distance)
        # Left ray ends at -cot(left), right ray begins at cot(right).
        cut = side * (c / sqrt_tau) * cs / sn
        mid_num = -side * sqrt_tau * cs
        rad = math.hypot(r_v, sqrt_tau)
        if mid_num >= 0.0:
            hi = (mid_num + rad) / sn
            lo = -(c / sn + tau * sn) / (rad + mid_num)
        else:
            lo = (mid_num - rad) / sn
            hi = (c / sn + tau * sn) / (rad - mid_num)
        return cut, (lo, hi, 1.0)

    if arc == math.pi:
        regions = [(-math.inf, math.inf, vertex)]
    elif left == 0.0:
        z2, right_piece = boundary(right, +1)
        regions = [(-math.inf, z2, right_piece), (z2, math.inf, vertex)]
    elif right == 0.0:
        z1, left_piece = boundary(left, -1)
        regions = [(-math.inf, z1, vertex), (z1, math.inf, left_piece)]
    else:
        z1, left_piece = boundary(left, -1)
        z2, right_piece = boundary(right, +1)
        middle = 0.5*z1 + 0.5*z2
        regions = [(-math.inf, z1, vertex), (z1, middle, left_piece),
                   (middle, z2, right_piece), (z2, math.inf, vertex)]

    segs = []
    for a, b, (lo, hi, scale) in regions:
        a, b = max(a, lo), min(b, hi)
        if b > a:
            segs.append((a, b, lo, hi, scale))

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
