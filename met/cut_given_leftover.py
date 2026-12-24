"""A probe on ours37e's cut: judge a mass with the leftover held as a fact (T116).

ours37e asks, at a candidate mass, how often a redraw of the noise off the candidate's line gives a rise above the
best mass at least as large as the one observed (T89). This module asks the same of the redraws whose leftover (the
least cost over the allowed masses) equals the leftover the readings had. No sigma is changed and the level is the
same; the result is that the level holds in the series of each size of leftover (T116 (1)).

Not the equation: the work is at ours37e (R-2026-12-14-1). Scope: one body, one instrument geometry with independent
isotropic errors, unrestricted 3D readings. ours37e's own tail is `met.ours37e_clr.exact_clr_p_arc_many`, with the
same rise, energy and angle.

Notation, at a candidate angle phi (mass = s tan phi, s = sigma_F / sigma_a), all in noise units:
    tau   the squared length of U, the part of the readings along the candidate's line
    k     the cost of the candidate, K(m)
    c     the cross term of the scatter between the candidate's direction and its normal
"""
import numpy as np
from scipy.stats import chi2, norm

HALF_PI = np.pi / 2


def pooled(readings, sigma_f=1.0, sigma_a=1.0):
    """What is carried on one geometry: three sums in noise units, and the count (T91)."""
    A = C = Bq = 0.0
    n = 0
    for F, a in readings:
        f = np.asarray(F, float) / sigma_f
        w = np.asarray(a, float) / sigma_a
        if not (f.any() or w.any()):
            continue                      # an exact-zero reading changes nothing (L20)
        A += float(f @ f); C += float(f @ w); Bq += float(w @ w); n += f.size
    return A, C, Bq, n


def at_mass(A, C, Bq, phi):
    """tau, c and k at the candidate angle phi."""
    s, co = np.sin(phi), np.cos(phi)
    tau = A * s * s + 2 * C * s * co + Bq * co * co
    k = A + Bq - tau
    c = (A - Bq) * s * co + C * (co * co - s * s)
    return tau, c, k


def least_cost(tau, c, k, phi):
    """The leftover: the least cost over the arc of allowed masses, and the angle from the candidate where it sits."""
    M = 0.5 * (tau + k)
    h = 0.5 * (tau - k)
    R = np.hypot(h, c)
    dhat = 0.5 * np.arctan2(c, h)
    lo, hi = -phi, HALF_PI - phi
    inside = (dhat >= lo) & (dhat <= hi)
    c2, s2 = np.cos(2 * phi), np.sin(2 * phi)
    k_lo = M - (h * c2 - c * s2)          # cost at zero mass
    k_hi = M + (h * c2 - c * s2)          # cost at infinite mass
    L = np.where(inside, M - R, np.minimum(k_lo, k_hi))
    dstar = np.where(inside, dhat, np.where(k_lo <= k_hi, lo, hi))
    return L, dstar


END = 1e-9          # a candidate on an end of the arc is judged this far inside it (T116, "What is not shown")


def tail_given_leftover(tau, c, k, phi, n, nodes=96, score=None):
    """p_L(m) of T116: among redraws with the observed leftover, the share whose rise is at least the observed rise.

    A redraw is (z, B): z the standard normal component of the redrawn noise along U, B the chi-square energy of
    the rest, so its cross term is sqrt(tau) z and its cost z^2 + B. The redraws with leftover l lie on at most three
    curves: the least inside the arc (the smaller root of the 2 x 2 scatter is l), and the least on either end. Each
    is integrated by Gauss-Legendre nodes on its exact range, in a variable in which the rise is monotone and the
    integrand smooth, split at the observed rise (T116 section 3). score(rise, leftover, tau), if given, replaces the
    rise as the quantity ranked (T116 (7))."""
    tau, c, k, phi = (np.asarray(x, float)[..., None] for x in np.broadcast_arrays(tau, c, k, phi))
    phi = np.clip(phi, END, HALF_PI - END)
    ell, _ = least_cost(tau, c, k, phi)
    seen = np.maximum(k - ell, 0.0)
    ell = np.maximum(ell, 1e-12 * (tau + k) + 1e-300)        # an exactly zero leftover is taken as a limit
    g = tau - ell
    u, share = np.polynomial.legendre.leggauss(nodes)
    u, share = 0.5 * (u + 1.0), 0.5 * share
    reach = np.sqrt(n) + 10.0                                # no weight beyond this in sqrt(rise) or sqrt(B)
    pieces = []                                              # (log weight, rise, whether the piece is the upper tail)

    def put(lo, hi, upper, curve):
        width = np.maximum(hi - lo, 0.0)
        z, B, rise, jacobian = curve(lo + width * u)
        with np.errstate(divide="ignore", invalid="ignore"):
            logw = norm.logpdf(z) + chi2.logpdf(B, n - 1) + jacobian + np.log(width * share)
        pieces.append((np.where(np.isfinite(logw), logw, -np.inf), np.broadcast_to(rise, logw.shape), upper))

    # The least inside the arc. t = sqrt(rise); the least's angle from the candidate has tangent +-t / sqrt(tau - l).
    t_seen, root_g = np.sqrt(seen), np.sqrt(np.maximum(g, 0.0))
    for sign, slope in ((1.0, 1.0 / np.tan(phi)), (-1.0, np.tan(phi))):
        top = np.where(g > 0, np.minimum(root_g * slope, np.maximum(reach, t_seen + 10.0)), 0.0)
        cut = np.minimum(t_seen, top)

        def inside(t, sign=sign):
            with np.errstate(divide="ignore", invalid="ignore"):
                return (sign * t * root_g / np.sqrt(tau), ell * (tau + t * t) / tau, t * t,
                        np.log(g + t * t) - 0.5 * np.log(tau * g))
        put(0.0, cut, False, inside)
        put(cut, top, True, inside)

    # The least on an end of the arc, at angle delta from the candidate: z = sqrt(tau) T + r cos w, B = (r sin w)^2,
    # with T = tan delta and r = sqrt(l) / |cos delta|. The rise falls from d_hi (w = 0) to d_lo (w = pi), and the
    # end holds the least where the rise is at least `floor`. The two halves are written from their own ends so that
    # a candidate next to an end of the arc loses no digits.
    for delta in (-phi, HALF_PI - phi):
        T = np.tan(delta)
        side, cos2 = np.sign(T), np.cos(delta) ** 2
        r, zc = np.sqrt(ell / cos2), np.sqrt(tau) * np.abs(T)
        d_hi = T * T * (tau + ell) + 2.0 * zc * r
        d_lo = T * T * (g * g * T * T - 4.0 * tau * ell) / d_hi
        zd = (g * T * T - ell) / (zc + r)                                  # sqrt(tau) |T| - r
        floor = np.maximum(0.0, np.maximum(g * T * T, -g))
        w_max = np.arcsin(np.minimum(1.0, reach / r))

        def angle(d, zc=zc, r=r):
            return 2.0 * np.arcsin(np.sqrt(np.clip(d / (4.0 * zc * r), 0.0, 1.0)))

        def far(w, side=side, zc=zc, r=r, d_hi=d_hi, cos2=cos2):
            h = 2.0 * np.sin(0.5 * w) ** 2
            with np.errstate(divide="ignore"):
                return (side * (zc + r - r * h), (r * np.sin(w)) ** 2, d_hi - 2.0 * zc * r * h,
                        np.log(r * np.sin(w) / cos2))

        def near(w, side=side, zc=zc, r=r, zd=zd, d_lo=d_lo, cos2=cos2):
            h = 2.0 * np.sin(0.5 * w) ** 2
            with np.errstate(divide="ignore"):
                return (side * (zd + r * h), (r * np.sin(w)) ** 2, d_lo + 2.0 * zc * r * h,
                        np.log(r * np.sin(w) / cos2))

        stop = np.minimum(w_max, angle(d_hi - floor))
        cut = np.minimum(angle(d_hi - seen), stop)
        put(0.0, cut, True, far)
        put(cut, stop, False, far)
        start = np.minimum(angle(floor - d_lo), w_max)
        cut = np.clip(angle(seen - d_lo), start, w_max)
        put(start, cut, False, near)
        put(cut, w_max, True, near)

    logw = np.stack([piece[0] for piece in pieces], axis=-2)
    w = np.exp(logw - logw.max(axis=(-1, -2), keepdims=True))
    if score is None:
        upper = w * np.array([piece[2] for piece in pieces], float)[:, None]
    else:
        rise = np.maximum(np.stack([piece[1] for piece in pieces], axis=-2), 0.0)
        upper = w * (score(rise, ell[..., None], tau[..., None]) >= score(seen, ell, tau)[..., None] * (1 - 1e-12))
    with np.errstate(invalid="ignore"):
        p = upper.sum(axis=(-1, -2)) / w.sum(axis=(-1, -2))
    return np.where(seen[..., 0] <= 0.0, 1.0, p)


def quote_given_leftover(readings, level=0.95, sigma_f=1.0, sigma_a=1.0, scan=721, nodes=96):
    """The kept set with the leftover held, the leftover, the count and the best mass."""
    A, C, Bq, n = pooled(readings, sigma_f, sigma_a)
    s = sigma_f / sigma_a
    alpha = 1.0 - level
    eps = 1e-7
    phis = np.concatenate([[eps], np.linspace(0, HALF_PI, scan)[1:-1], [HALF_PI - eps]])

    def p(phi):
        return tail_given_leftover(*at_mass(A, C, Bq, phi), phi, n, nodes=nodes)

    ps = np.concatenate([p(phis[i:i + 60]) for i in range(0, len(phis), 60)])
    keep = ps > alpha

    def edge(a, b):                       # keep flips between a and b
        ka = float(p(np.array(a))) > alpha
        for _ in range(45):
            m = 0.5 * (a + b)
            if (float(p(np.array(m))) > alpha) == ka:
                a = m
            else:
                b = m
        return 0.5 * (a + b)

    intervals, i = [], 0
    while i < len(keep):
        if keep[i]:
            j = i
            while j + 1 < len(keep) and keep[j + 1]:
                j += 1
            lo = 0.0 if i == 0 else s * np.tan(edge(phis[i - 1], phis[i]))
            hi = np.inf if j == len(keep) - 1 else s * np.tan(edge(phis[j], phis[j + 1]))
            intervals.append((lo, hi))
            i = j + 1
        else:
            i += 1
    tau, c, k = at_mass(A, C, Bq, phis)
    L, _ = least_cost(tau, c, k, phis)
    ang = 0.5 * np.arctan2(2 * C, Bq - A)              # the direction the readings fit best, before the arc is applied
    if 0 <= ang <= HALF_PI:
        best = s * np.tan(ang) if ang < HALF_PI else np.inf
    else:
        best = 0.0 if A <= Bq else np.inf             # the best allowed mass is at an end of the arc
    if best == 0.0 and not keep[0]:                   # a least on an end of the arc is kept (T116 (2)), alone if need be
        intervals.insert(0, (0.0, 0.0))
    if best == np.inf and not keep[-1]:
        intervals.append((np.inf, np.inf))
    return {"intervals": intervals, "leftover": float(L[len(L) // 2]), "count": n,
            "best_mass": float(best), "phis": phis, "p": ps, "cost": k}
