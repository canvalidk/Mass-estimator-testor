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
from scipy.special import gammaincc
from scipy.stats import chi2, norm

HALF_PI = np.pi / 2


# The next three are T116's formulas in the three sums. The tests use them; the quoting code below does not.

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
    s, co = np.sin(phi), np.where(np.asarray(phi) >= HALF_PI, 0.0, np.cos(phi))
    tau = A * s * s + 2 * C * s * co + Bq * co * co
    k = A * co * co - 2 * C * s * co + Bq * s * s
    c = (A - Bq) * s * co + C * (co * co - s * s)
    # Opposed readings cancel in tau. Where only rounding is left it is read from c, whose square is at most tau k.
    small = 8 * np.finfo(float).eps * (A * s * s + 2 * abs(C) * s * co + Bq * co * co)
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.where(tau > small, tau, np.where(np.abs(c) > small, c * c / k, 0.0))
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
    with np.errstate(divide="ignore", invalid="ignore"):
        free = np.where(M > 0, np.maximum(tau * k - c * c, 0.0) / (M + R), 0.0)      # M - R, without its rounding
    L = np.where(inside, free, np.minimum(k_lo, k_hi))
    dstar = np.where(inside, dhat, np.where(k_lo <= k_hi, lo, hi))
    return L, dstar


END = 1e-9          # noise units: an edge nearer than this to an end of the arc is quoted as the end
MOST = 1e11         # the largest leftover quoted: past it doubles do not hold a rise of a few units beside it


def tail_given_leftover(tau, c, k, phi, n, nodes=96, score=None):
    """p_L(m) of T116: among redraws with the observed leftover, the share whose rise is at least the observed rise.

    score(rise, leftover, tau), if given, replaces the rise as the quantity ranked; it must increase strictly with the
    rise (T116 (7)). The rise is resolved to about 1e-16 of the leftover, and a redraw's place on an end curve to about
    1e-16 of the leftover over sqrt(tau): neither is enough for a leftover past 1e11 or a tau below about 1e-20 (tau = 0
    itself is handled)."""
    tau, c, k, phi = (np.array(x, float) for x in np.broadcast_arrays(tau, c, k, phi))
    # Three places the least can sit. At each: the leftover, the energy along the line less it, and the rise, the last
    # written so that no two nearly equal numbers are subtracted.
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        t = np.where(phi >= HALF_PI, np.inf, np.tan(phi))
        h = 0.5 * (tau - k)
        R = np.hypot(h, c)
        big, small = R + np.abs(h), np.where(c == 0, 0.0, c * c / (R + np.abs(h)))
        free = (np.where(tau + k > 0, np.maximum(tau * k - c * c, 0.0) / (0.5 * (tau + k) + R), 0.0),
                np.where(h >= 0, big, small), np.where(h >= 0, small, big))
        dhat = 0.5 * np.arctan2(c, h)
        inside = (dhat >= -phi) & (dhat <= HALF_PI - phi)
        sn, cs = np.sin(phi), np.where(phi >= HALF_PI, 0.0, np.cos(phi))
        sn2, cs2, sc = sn * sn, cs * cs, sn * cs
        zero = (tau * sn2 + 2 * c * sc + k * cs2, (tau - k) * cs2 - 2 * c * sc, (k - tau) * sn2 - 2 * c * sc)
        endless = (tau * cs2 - 2 * c * sc + k * sn2, (tau - k) * sn2 + 2 * c * sc, (k - tau) * cs2 + 2 * c * sc)
    ell, g, seen = (np.where(inside, x, np.where(zero[0] <= endless[0], y, z)) for x, y, z in zip(free, zero, endless))
    return _tail(tau, c, ell, g, np.maximum(seen, 0.0), t, n, nodes, score)


def _far_end_tail(tau, rise, n):
    """Pr(chi2_n >= tau + rise) / Pr(chi2_n >= tau), also where both underflow."""
    u, share = np.polynomial.legendre.leggauss(200)
    u, share = 100.0 * (u + 1.0), 100.0 * share

    def rest(x):
        return (share * np.exp((0.5 * n - 1.0) * np.log1p(u / x) - 0.5 * u)).sum(axis=-1)
    whole = gammaincc(0.5 * n, 0.5 * tau)
    if whole > 1e-200:
        return gammaincc(0.5 * n, 0.5 * (tau + rise)) / whole
    return np.exp(-0.5 * rise + (0.5 * n - 1.0) * np.log1p(rise / tau)) * rest(tau + rise) / rest(tau)


def _tail(tau, c, ell, g, seen, t, n, nodes=96, score=None):
    """p_L from the energy along the line, the cross term, the leftover, g = tau - leftover, the rise and t = tan(phi).

    A redraw is (z, B): z the standard normal component of the redrawn noise along U, B the chi-square energy of
    the rest, so its cross term is sqrt(tau) z and its cost z^2 + B. The redraws with leftover l lie on at most three
    curves: the least inside the arc (the smaller root of the 2 x 2 scatter is l), and the least on either end. Each
    is integrated by Gauss-Legendre nodes on its range, stopped where the rise is 100 above the observed one, in a
    variable in which the rise is monotone and the integrand smooth, split at the observed rise (T116 section 3)."""
    tau, c, ell, g, seen, t = (np.asarray(x, float) for x in np.broadcast_arrays(tau, c, ell, g, seen, t))
    # Settled without integrating. No rise: 1. An end whose far end holds the least: the leftover of a redraw is then
    # tau with positive probability, and p_L is read among those (T116, "Checked (B29)"). No energy along the line,
    # inside the arc: every redraw with this leftover has this rise.
    done = np.where((seen <= 0) | ((tau <= 0) & (t > 0) & np.isfinite(t)), 1.0, np.nan)
    far = (seen > 0) & (((t <= 0) & (c <= 0)) | (np.isinf(t) & (c >= 0)))
    for i in np.argwhere(far):
        i = tuple(i)
        done[i] = _far_end_tail(tau[i], seen[i], n)
    left = np.isnan(done)
    if not left.any():
        return done
    tau, ell, g, seen, t = (x[left][:, None] for x in (tau, ell, g, seen, t))
    t = np.clip(t, 1e-30, 1e30)                              # an end that does not hold a least is a limit too
    ell = np.maximum(ell, 1e-60 * tau)                       # an exactly zero leftover is taken as a limit
    u, share = np.polynomial.legendre.leggauss(nodes)
    u, share = 0.5 * (u + 1.0), 0.5 * share
    reach = np.sqrt(n) + 10.0                                # no weight beyond this in sqrt(rise), past the observed rise
    pieces = []                                              # (log weight, rise, whether the piece is the upper tail)

    def put(lo, hi, upper, curve):
        width = np.maximum(hi - lo, 0.0)
        z, B, rise, jacobian = curve(lo + width * u)
        with np.errstate(divide="ignore", invalid="ignore"):
            logw = norm.logpdf(z) + chi2.logpdf(B, n - 1) + jacobian + np.log(width * share)
        pieces.append((np.where(np.isfinite(logw), logw, -np.inf), np.broadcast_to(rise, logw.shape), upper))

    # The least inside the arc. r = sqrt(rise); the least's angle from the candidate has tangent +-r / sqrt(tau - l).
    t_seen, root_g = np.sqrt(seen), np.sqrt(np.maximum(g, 0.0))
    for sign, slope in ((1.0, 1.0 / t), (-1.0, t)):
        top = np.where(g > 0, np.minimum(root_g * slope, np.maximum(reach, t_seen + 10.0)), 0.0)
        cut = np.minimum(t_seen, top)

        def inside(r, sign=sign):
            with np.errstate(divide="ignore", invalid="ignore"):
                return (sign * r * root_g / np.sqrt(tau), ell * (tau + r * r) / tau, r * r,
                        np.log(g + r * r) - 0.5 * np.log(tau) - 0.5 * np.log(g))
        put(0.0, cut, False, inside)
        put(cut, top, True, inside)

    # The least on an end of the arc, at angle delta from the candidate: z = sqrt(tau) T + r cos w, B = (r sin w)^2,
    # with T = tan delta and r = sqrt(l) / |cos delta|. The rise falls from d_hi (w = 0) to d_lo (w = pi), and the
    # end holds the least where the rise is at least `floor`. The two halves are written from their own ends so that
    # a candidate next to an end of the arc loses no digits. The weight falls as exp(-rise / 2) whatever B is, and the
    # observed rise is never below the least one, so the ranges stop at `cap`.
    cap = seen + reach ** 2
    for side, T, cos2 in ((-1.0, t, 1.0 / (1.0 + t * t)), (1.0, 1.0 / t, t * t / (1.0 + t * t))):
        r, zc = np.sqrt(ell / cos2), np.sqrt(tau) * T
        d_hi = T * T * (tau + ell) + 2.0 * zc * r
        d_lo = T * T * (g * g * T * T - 4.0 * tau * ell) / d_hi
        zd = (g * T * T - ell) / (zc + r)                                  # sqrt(tau) |T| - r
        floor = np.maximum(0.0, np.maximum(g * T * T, -g))

        def angle(d, zc=zc, r=r):
            with np.errstate(over="ignore"):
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

        stop = np.minimum(HALF_PI, angle(d_hi - floor))
        cut = np.minimum(angle(d_hi - seen), stop)
        put(np.minimum(angle(d_hi - cap), cut), cut, True, far)
        put(cut, stop, False, far)
        start = np.minimum(angle(floor - d_lo), HALF_PI)
        w_max = np.maximum(start, np.minimum(HALF_PI, angle(cap - d_lo)))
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
    done[left] = p
    return done


def _axis(f, a):
    """The angle from zero mass of the direction the readings fit best over a half turn, its cost and the other's."""
    ang = 0.5 * np.arctan2(2 * (f @ a) + 0.0, a @ a - f @ f)
    for _ in range(2):                                 # the second look works on what the first left: no digits lost
        along, across = np.sin(ang) * f + np.cos(ang) * a, np.cos(ang) * f - np.sin(ang) * a
        ang += 0.5 * np.arctan2(2 * (along @ across), along @ along - across @ across)
    along, across = np.sin(ang) * f + np.cos(ang) * a, np.cos(ang) * f - np.sin(ang) * a
    return ang, across @ across, along @ along


def quote_given_leftover(readings, level=0.95, sigma_f=1.0, sigma_a=1.0, scan=721, nodes=96):
    """The kept set with the leftover held, the leftover, the count and the best mass.

    A candidate is carried as t = tan(phi), 0 and infinity being the ends, and read from the best mass and its cost,
    not from the three sums, which lose the rise at a strong push. The scan is `scan` even angles, the ends, angles
    closing in on each end, and the angles at which the rise is the square of 0, 0.1, 0.2, ... noise units: the piece
    around a best mass inside the arc is narrow in angle at a strong push and not in the root of the rise. Readings
    that oppose each other (F.a below zero, summed) can have thin pieces and gaps elsewhere, and get more angles:
    even steps in the root of the energy along the line, and angles closing in on the one where that energy equals
    the leftover, where p_L has a cusp. A dip or a peak of p_L near the cut is then searched for between scanned angles.

    An interval's 0 or inf is a limit: whether zero or infinite mass itself is kept is p[0] or p[-1] against 1 - level.
    Refused with a ValueError: a reading that is not a number or is beyond 1e12 noise units, and a leftover beyond
    MOST, where doubles do not hold the answer."""
    rows = [(np.asarray(F, float) / sigma_f, np.asarray(a, float) / sigma_a) for F, a in readings]
    rows = [(f, a) for f, a in rows if f.any() or a.any()]
    s = sigma_f / sigma_a
    alpha = 1.0 - level
    even = np.linspace(0, HALF_PI, scan)
    if not rows:                                       # nothing but exact zeros: every mass
        return {"intervals": [(0.0, np.inf)], "leftover": 0.0, "count": 0, "best_mass": 0.0, "phis": even,
                "p": np.ones(scan), "cost": np.zeros(scan)}
    f, a = (np.concatenate([r[i] for r in rows]) for i in (0, 1))
    n = f.size
    unit = np.abs(np.concatenate([f, a])).max()
    if not unit < 1e12:
        raise ValueError("a reading is not a number, or is beyond 1e12 noise units")
    scale = 1e-12 / unit if unit < 1e-12 else 1.0      # below this the exponentials are 1 and the rule has no scale
    f, a = f * scale, a * scale
    A, C, Bq = f @ f, f @ a + 0.0, a @ a
    apart = (a - f) @ (a + f)                          # Bq - A
    ang, low, high = _axis(f, a)
    gna = _axis(a, f)[0]                               # the same direction, measured from infinite mass
    G = max(high - low, 0.0)
    inside = C >= 0
    if inside:
        ang, gna = min(max(ang, 0.0), HALF_PI), min(max(gna, 0.0), HALF_PI)
        best = np.tan(ang) if ang < 1 else 1.0 / np.tan(gna) if gna > 0 else np.inf
        ell = low
    else:
        best, ell = (0.0, A) if apart >= 0 else (np.inf, Bq)    # the best allowed mass is at an end of the arc
    if ell > MOST:
        raise ValueError(f"the readings miss every allowed mass by {np.sqrt(ell):.3g} noise units; past "
                         f"{np.sqrt(MOST):.3g} the kept set is not computed")

    def inverse(t):
        with np.errstate(divide="ignore"):
            return 1.0 / t

    def curve(t):
        """tau, c, the leftover, tau less the leftover, and the rise."""
        phi, ihp = np.arctan(t), np.arctan(inverse(t))
        x = np.where(t <= 1, phi - ang, gna - ihp)               # from the best direction, up to half turns
        sx, cx = np.sin(x), np.cos(x)
        tau = low + G * cx * cx
        if inside:
            g, rise = G * cx * cx, G * sx * sx
        else:                                                    # both terms of the rise are positive
            here, there = (np.sin(phi), np.sin(ihp)) if best == 0 else (np.sin(ihp), np.sin(phi))
            g = there * (abs(apart) * there + 2 * C * here)
            rise = here * (abs(apart) * here - 2 * C * there)
            tau = np.where(tau <= 1e-28 * high, 0.0, tau)        # opposed readings cancel here, to rounding
        c = np.where(t == 0, C, np.where(np.isinf(t), -C, -G * sx * cx))
        return tau, c, np.full_like(tau, ell), g, np.where(t == best, 0.0, rise)

    def p(t):
        out = np.concatenate([_tail(*curve(x), x, n, nodes) for x in np.array_split(t, len(t) // 60 + 1)])
        if np.isnan(out).any():
            raise FloatingPointError(f"p_L is not a number at tan(phi) = {t[np.isnan(out)]}")
        return out

    # The scan. `up` holds angles from zero mass and `down` angles from infinite mass.
    hair = END / (1.0 + np.sqrt(A + Bq))               # nearer an end than this is the end
    closing = np.geomspace(hair, even[1] if scan > 1 else 1.0, 60)
    steps = np.arange(0.0, np.sqrt(n) + 20.0, 0.1)
    turn = np.arcsin(steps[steps ** 2 < G] / np.sqrt(G)) if G > 0 else steps[:0]
    up, down = [even[1:-1], closing], [closing]
    if inside:
        up += [ang + turn, ang - turn]
        down += [gna + turn, gna - turn]
    else:                                              # the rise is r where (|apart| - r) t^2 - 2 C t = r
        r = steps ** 2
        root = np.sqrt(np.maximum(C * C + (abs(apart) - r) * r, 0.0))
        (up if best == 0 else down).append(np.arctan(np.concatenate([r / (root - C), r[1:] * inverse(-C - root)[1:]])))
        for angles, middle in ((up, ang), (down, gna)):
            angles += [middle + HALF_PI + turn, middle + HALF_PI - turn]
        cusp = abs(apart) / (-2 * C)                             # tan of the angle, from the best mass, where g = 0
        shift = np.geomspace(1e-8, 0.5, 60)
        (up if best == 0 else down).append(np.arctan(cusp * np.concatenate([1 - shift, [1.0], 1 + shift])))
    up, down = (np.concatenate(x) for x in (up, down))
    up, down = (np.tan(x[(x > 0) & (x <= HALF_PI / 2)]) for x in (up, down))
    top = np.tan(even[(even > HALF_PI / 2) & (even < HALF_PI)])
    # Between 1, where the two ends cost the same, and the mass at which opposed readings cancel, p_L can fall to 0.
    middle = np.geomspace(1.0, np.sqrt(Bq / A), 14) if C < 0 else [1.0]
    ts = np.concatenate([up, top, inverse(down), middle])
    ts = np.unique(np.concatenate([[0.0, best, np.inf], ts[(ts >= hair) & (ts <= 1 / hair)]]))

    def between(lo, hi, share):
        if hi <= 1:
            return lo + (hi - lo) * share
        if lo >= 1:
            return inverse(inverse(lo) + (inverse(hi) - inverse(lo)) * share)
        return np.tan(np.arctan(lo) + (np.arctan(hi) - np.arctan(lo)) * share)

    ps = p(ts)
    for _ in range(3):                                 # each turning point near the cut, closer each time
        x, y, z = ps[:-2], ps[1:-1], ps[2:]
        clear = 1e-9 * y                               # a flat stretch turns only by rounding
        turns = 1 + np.flatnonzero(((y > alpha) & (y < 4 * alpha) & (y <= x) & (y <= z) & (np.maximum(x, z) - y > clear))
                                   | ((y <= alpha) & (y > alpha / 4) & (y >= x) & (y >= z) & (y - np.minimum(x, z) > clear)))
        if not turns.size:
            break
        share = np.linspace(0, 1, 12)[1:-1]
        more = np.setdiff1d(np.concatenate([between(ts[i + d], ts[i + d + 1], share) for i in turns for d in (-1, 0)]), ts)
        ts, ps = np.concatenate([ts, more]), np.concatenate([ps, p(more)])
        order = np.argsort(ts)
        ts, ps = ts[order], ps[order]
    keep = ps > alpha

    # Every place where keep flips, closed in on together.
    flips = np.flatnonzero(keep[1:] != keep[:-1])
    lo, hi = ts[flips], ts[flips + 1]
    for _ in range(64):
        if not flips.size:
            break
        mid = np.array([between(x, y, 0.5) for x, y in zip(lo, hi)])
        same = (p(mid) > alpha) == keep[flips]
        lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
    edges = [0.0 if x < hair else np.inf if x > 1 / hair else float(s * x) for x in lo]
    if keep[0]:
        edges.insert(0, 0.0)
    if keep[-1]:
        edges.append(np.inf)
    return {"intervals": list(zip(edges[::2], edges[1::2])), "leftover": float(ell / scale ** 2), "count": n,
            "best_mass": float(s * best), "phis": np.arctan(ts), "p": ps,
            "cost": (ell + curve(ts)[4]) / scale ** 2}
