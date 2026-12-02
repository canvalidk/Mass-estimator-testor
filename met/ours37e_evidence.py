"""Closed-form residual curves for series with separable, common channel noise."""
import math
from functools import cached_property, lru_cache

from met.ours34 import _SpanPre, _cholesky, _dot, _orthonormal_basis, _solve_lower, adapt_reading
from met.ours37 import Evidence, declared_scale


_HALF_PI = math.pi / 2
if hasattr(math, "fma"):
    _fma = math.fma
elif hasattr(math, "sumprod"):
    def _fma(a, b, c):
        return math.sumprod((a, c), (b, 1.0))
else:
    def _fma(a, b, c):
        # Python <3.12. Keep product roundoff when cancellation exposes it.
        z = a*b + c
        if abs(z) > 1e-6*abs(c) or c == 0.0:
            return z
        x, dx = a.as_integer_ratio()
        y, dy = b.as_integer_ratio()
        h, dh = c.as_integer_ratio()
        return (x*y*dh + h*dx*dy) / (dx*dy*dh)


@lru_cache(maxsize=128)
def _instrument(cov, subspace):
    """Recognize Sigma = channel covariance (x) spatial shape, in chart units."""
    d = len(subspace)
    sf, sa = math.sqrt(cov[0][0]), math.sqrt(cov[d][d])
    rho = cov[0][d] / sf / sa
    # Leave ill-conditioned and merely approximately separable instruments on
    # the full reading-space path. Only allow roundoff in proportional blocks.
    if abs(rho) >= 1 - 1e-8:
        return None
    for i in range(d):
        for j in range(d):
            reference = cov[i][j] / sf / sf
            if not math.isclose(cov[d+i][d+j] / sa / sa, reference, rel_tol=2e-15):
                return None
            if not math.isclose(cov[i][d+j] / sf / sa, rho * reference, rel_tol=2e-15):
                return None
    shape = [[cov[i][j] / sf / sf for j in range(d)] for i in range(d)]
    eye = all(shape[i][j] == float(i == j) for i in range(d) for j in range(d))
    L = None if eye else _cholesky(shape)
    basis = None
    if len(subspace[0]) < d:
        columns = list(zip(*subspace))
        basis = _orthonormal_basis([_solve_lower(L, v) for v in columns]) if L else columns
    return sf, sa, rho, L, basis


def _components(values, sd, L, basis):
    v = tuple(x / sd for x in values)
    if L is not None:
        v = _solve_lower(L, v)
    return [_dot(q, v) for q in basis] if basis is not None else v


class _Scatter:
    """Thin two-column QR sufficient statistic, accumulated before interval inversion.

    Subtracting fitted energy from total energy erases the leftover at high
    signal. Keep the residual norm directly and reorthogonalize the columns.
    """
    def __init__(self, u, v):
        self.A = math.fsum(x*x for x in u)
        self.B = math.fsum(x*y for x, y in zip(u, v))
        self.C = math.fsum(y*y for y in v)
        self.pivot_v = self.C > self.A
        x, y = (v, u) if self.pivot_v else (u, v)
        self.norm2 = max(self.A, self.C)
        self.beta = self.B / self.norm2 if self.norm2 else 0.0
        residual = [_fma(-self.beta, xi, yi) for xi, yi in zip(x, y)]
        self.correction = _dot(x, residual) / self.norm2 if self.norm2 else 0.0
        self.remainder2 = math.fsum(_fma(-self.correction, xi, ei)**2
                                    for xi, ei in zip(x, residual))

    def norm(self, a, b):
        """Square length of the linear combination a*u + b*v."""
        if self.pivot_v:
            a, b = b, a
        c = _fma(self.beta, b, a) + self.correction * b
        return c*c * self.norm2 + b*b * self.remainder2

    def least_eigenvalue(self, rho):
        # det(scatter) comes directly from QR, even for almost parallel
        # channels. Recover the smaller generalized eigenvalue by dividing
        # the product of the eigenvalues by the larger one.
        s2 = (1-rho)*(1+rho)
        trace = self.C + self.norm(1.0, -rho) / s2
        if not trace:
            return 0.0
        det_over_trace = (self.norm2 / trace) * (self.remainder2 / s2)
        large = trace * (0.5 + 0.5*math.sqrt(max(0.0, 1.0 - 4*(det_over_trace / trace))))
        return (self.norm2 / large) * (self.remainder2 / s2)


class _CommonEvidence(Evidence):
    """Evidence with the original exact terms and a constant-time K evaluation."""
    def __init__(self, ev, scatter, ratio, rho, n, *, swapped=False):
        super().__init__(ev.phi_grid, ev.K, ev.M_eff, ev._exact_terms, scale=ev.scale)
        self.scatter = scatter
        self.ratio = ratio
        self.rho = rho
        self.reverse = swapped
        self.n = n

    def clr_geometry(self):
        s2 = (1-self.rho)*(1+self.rho)
        total = self.scatter.C + self.scatter.norm(1.0, -self.rho) / s2
        return dict(is_common=True, is_composite=False, n=self.n, e_tot=total,
                    r_f=self.ratio, theta_arc=math.acos(-self.rho))

    def along_energy(self, phi):
        """The projection onto the candidate, without total-minus-residual cancellation."""
        if phi == _HALF_PI:
            p, q = 1.0, 0.0
        else:
            p, q = math.sin(phi), math.cos(phi)
        t = self.ratio * p
        s2 = (1-self.rho)*(1+self.rho)
        den = (q-self.rho*t)**2 + s2*t*t
        a, b = t-self.rho*q, q-self.rho*t
        if self.reverse:
            a, b = b, a
        return self.scatter.norm(a, b) / (s2 * den)

    def curvature(self, phi):
        """Sum of squared normal velocities of the fitted projections (the bracketing scale)."""
        p, q = (1.0, 0.0) if phi == _HALF_PI else (math.sin(phi), math.cos(phi))
        t = self.ratio*p
        s2 = (1-self.rho)*(1+self.rho)
        den = (q-self.rho*t)**2 + s2*t*t
        rate = self.ratio*math.sqrt(s2) / den  # change of whitened angle per chart angle
        return max(1e-30, self.along_energy(phi)*rate*rate)

    def _cost(self, p, q):
        t = self.ratio * p
        # The two fitted directions have inner product -rho after whitening.
        den = (q - self.rho * t)**2 + (1-self.rho)*(1+self.rho)*t*t
        a, b = (q, -t) if not self.reverse else (-t, q)
        return self.scatter.norm(a, b) / den

    def eval_k(self, phi):
        if phi == 0.0:
            return self._cost(0.0, 1.0)
        if phi == _HALF_PI:
            return self._cost(1.0, 0.0)
        return self._cost(math.sin(phi), math.cos(phi))

    def _mass_coefficients(self, m):
        if m <= 0:
            return 0.0, 1.0
        ratio = m / self.scale
        if not math.isfinite(ratio):
            return 1.0, self.scale / m
        if ratio > 1:
            # Scaling by a power of two preserves an exact physical ratio.
            p, exponent = math.frexp(ratio)
            return p, math.ldexp(1.0, -exponent)
        return ratio, 1.0

    def k_at_mass(self, m):
        return self._cost(*self._mass_coefficients(m))

    @cached_property
    def _interior_min_ratio(self):
        return self._stationary_ratio(True)

    def _rise(self, p, q, k, least):
        # A substantial absolute rise can disappear on subtracting two large
        # residuals. Cancel the common offset algebraically in that regime.
        raw = k - least
        if least <= 1.0 or raw > 0.01 * least:
            return max(0.0, raw)
        A, B, C = self.scatter.A, self.scatter.B, self.scatter.C
        if self.reverse:
            A, C = C, A
        t = self.ratio * p
        rho = self.rho
        den = (q-rho*t)**2 + (1-rho)*(1+rho)*t*t
        fit = self._interior_min_ratio
        if fit is None:
            if A <= C:  # subtract K(0)
                numerator = t * (2*_fma(rho, A, -B)*q + (C-A)*t)
            else:       # subtract K(infinity)
                numerator = q * ((A-C)*q + 2*_fma(rho, C, -B)*t)
        elif fit <= 1:
            # At an interior minimizing slope the numerator of K-k has a double root.
            coef = ((C-A) + 2*_fma(-rho, C, B)*fit) / ((1-rho*fit)**2 + (1-rho*rho)*fit*fit)
            numerator = coef * _fma(-fit, q, t)**2
        else:
            inverse = 1.0 / fit
            coef = ((A-C) + 2*_fma(-rho, A, B)*inverse) / ((1-rho*inverse)**2 + (1-rho*rho)*inverse*inverse)
            numerator = coef * _fma(-inverse, t, q)**2
        return max(0.0, numerator/den)

    def rise_at_mass(self, m, k, least):
        return self._rise(*self._mass_coefficients(m), k, least)

    def rise_at_angle(self, phi, k, least):
        if phi == _HALF_PI:
            return self._rise(1.0, 0.0, k, least)
        return self._rise(math.sin(phi), math.cos(phi), k, least)

    def flat_curve(self):
        return self.scatter.A == self.scatter.C and self.scatter.B == self.rho*self.scatter.A

    def swapped(self):
        return _CommonEvidence(super().swapped(), self.scatter, 1.0 / self.ratio,
                               self.rho, self.n, swapped=not self.reverse)

    def _stationary_ratio(self, minimum):
        # K=(A-2Bt+Ct²)/(1-2rho*t+t²), t=ratio*tan(phi). Its derivative
        # has the sign of a quadratic, with at most one interior minimum.
        A, B, C = self.scatter.A, self.scatter.B, self.scatter.C
        if self.reverse:
            A, C = C, A
        mag = max(A, C)
        if not mag:
            return None
        A, B, C = A / mag, B / mag, C / mag
        a, b, c = B-self.rho*C, C-A, self.rho*A-B
        if a == 0:
            if b and (b > 0) == minimum:
                t = -c/b
                return t if t > 0 else None
            return None
        disc = b*b - 4*a*c
        if disc > 0:
            root = math.sqrt(disc) if minimum else -math.sqrt(disc)
            # Rationalize the root's numerator whenever its terms cancel.
            t = -2*c / (b + root) if b*root > 0 else (-b + root) / (2*a)
            if t > 0:
                if minimum:
                    k = self.scatter.least_eigenvalue(self.rho) / mag
                    if k < 0.25:
                        # In an almost rank-one series roundoff in A,B,C
                        # can move the best mass several ulps. Use the
                        # reorthogonalized regression coefficient B/mag.
                        cross = (self.scatter.beta + self.scatter.correction) - self.rho*k
                        if cross > 0:
                            return (1-k)/cross if A >= C else cross/(1-k)
                return t
        return None

    def _local_minima_phis(self):
        phis = [0.0, _HALF_PI]
        t = self._stationary_ratio(True)
        if t is not None:
            phis.append(math.atan2(t, self.ratio))
        return phis

    def extrema(self, *, scale=None):
        if self._extrema_cache is None:
            endpoints = [(0.0, self.eval_k(0.0)), (math.inf, self.eval_k(_HALF_PI))]
            candidates = endpoints.copy()
            max_k = max(k for m, k in endpoints)
            for minimum in (True, False):
                t = self._stationary_ratio(minimum)
                if t is None:
                    continue
                if t <= self.ratio:
                    ratio = t / self.ratio
                    k = self._cost(ratio, 1.0)
                    m = self.scale * ratio
                else:
                    inv_ratio = self.ratio / t
                    k = self._cost(1.0, inv_ratio)
                    m = self.scale / inv_ratio if inv_ratio else math.inf
                if minimum:
                    candidates.append((m, self.scatter.least_eigenvalue(self.rho)))
                else:
                    max_k = max(max_k, k)
            least = min(k for m, k in candidates)
            if self.flat_curve():
                masses = (0.0, math.inf)
            elif len(candidates) > len(endpoints):
                # A strictly interior minimum of this two-column Rayleigh
                # quotient is the unique best physical line.
                masses = (candidates[-1][0],)
            else:
                masses = tuple(m for m, k in endpoints if k == least)
            tied = len(masses) != 1
            point = self.scale if tied else masses[0]
            self._extrema_cache = (point, least, max_k, tied, masses)
        point, least, greatest, tied, masses = self._extrema_cache
        if tied and scale is not None:
            point = float(scale)
        return point, least, greatest, tied, masses


def _summarize(rows):
    first_ratio = first_rho = None
    u, v = [], []
    for r, chart, sw in rows:
        inst = _instrument(r.cov, r.subspace)
        if inst is None:
            return None
        sf, sa, rho, L, basis = inst
        ratio = (chart / sf) * sa
        if sw:
            ratio = 1.0 / ratio
        if first_ratio is None:
            first_ratio, first_rho = ratio, rho
        elif (not math.isclose(first_ratio, ratio, rel_tol=2e-15) or
              not math.isclose(first_rho, rho, rel_tol=2e-15)):
            return None
        f = _components(r.force, sf, L, basis)
        a = _components(r.acceleration, sa, L, basis)
        u.extend(a if sw else f)
        v.extend(f if sw else a)
    if not u:
        return None
    return _Scatter(u, v), first_ratio, first_rho, len(u)


def accelerate_evidence(ev):
    """Equip existing reading-backed evidence with its sufficient statistic if applicable."""
    if isinstance(ev, _CommonEvidence) or ev._exact_k_fn is not None or not ev._exact_terms:
        return ev
    summary = _summarize((pre.reading, 1.0, sw) for pre, sw in ev._exact_terms)
    return _CommonEvidence(ev, *summary) if summary else ev


class _DeferredSpan:
    """Retain full user readings for downstream mixed-instrument pooling.

    Ordinary common-instrument evaluation only needs their two-column QR.
    Build the full upstream representation on first access by another consumer.
    """
    def __init__(self, reading, scale):
        self._raw = reading
        self._scale = scale
        self.k = reading.k
        self._span = None

    @cached_property
    def reading(self):
        return self._raw if self._scale == 1.0 else self._raw.scaled(1.0 / self._scale)

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        if self._span is None:
            self._span = _SpanPre(self.reading)
        return getattr(self._span, name)


def prepare_evidence(readings, *, grid=361, scale=None, point_only=False):
    """Construct the requested grid after reducing common-instrument readings."""
    readings = [adapt_reading(r) for r in readings]
    chart = declared_scale(readings) if scale is None else float(scale)
    if not (chart > 0.0 and math.isfinite(chart)):
        raise ValueError("scale must be finite and positive")
    active = [r for r in readings if not r.is_exact_zero]
    count = float(sum(r.k for r in readings))
    if not active:
        phis = ((0.0, _HALF_PI) if point_only
                else tuple(_HALF_PI*i / (grid-1) for i in range(grid)))
        empty = Evidence(phis, (0.0,)*len(phis), count, scale=chart)
        return _CommonEvidence(empty, _Scatter((), ()), 1.0, 0.0, 0)
    summary = _summarize((r, chart, False) for r in active)
    if summary is None:
        return Evidence.from_readings(readings, grid=grid, count_mode="exact", scale=chart)
    phis = ((0.0, _HALF_PI) if point_only
            else tuple(_HALF_PI*i / (grid-1) for i in range(grid)))
    terms = tuple((_DeferredSpan(r, chart), False) for r in active)
    ev = _CommonEvidence(Evidence(phis, (), count, terms, scale=chart), *summary)
    ev.K = tuple(ev.eval_k(phi) for phi in phis)
    return ev
