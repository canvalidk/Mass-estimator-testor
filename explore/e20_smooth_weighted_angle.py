"""Continuous scalar angular comparison from fitted-signal-weighted residuals.

The mathematical cutoff is a maximum over the compact positive angle arc.
bracket_cutoff returns a lower and upper enclosure using monotone angular
quadrature and a spectral variation bound, up to floating point roundoff.
"""
from dataclasses import dataclass
import heapq
import math

import numpy as np
from scipy.special import ndtri_exp


def _craig_bounds(scale, positive, cosines):
    """Enclose P(sum p_j chi²_1 <= scale chi²_1) with monotone Riemann sums."""
    positive = np.asarray(positive)
    positive = positive[positive > 0.]
    if positive.size == 0:
        return 1., 1.
    if scale <= 0.:
        return 0., 0.
    # cosines contains the squared cosine at the left edges of equal bins.
    den = scale*cosines
    values = np.sqrt(np.prod(den[:, None]/(den[:, None]+positive), axis=1))
    upper = float(np.mean(values))
    return max(0., upper-values[0]/len(values)), min(1., upper)


@dataclass(frozen=True)
class CutoffBracket:
    lower: float
    upper: float
    cells: int


class SmoothWeightedAngle:
    """One body, unit scalar instruments and measured pairs (force, acceleration)."""

    def __init__(self, rows, *, alpha=.05, jitter=1., bins=256):
        if not 0 < alpha < 1 or not math.isfinite(jitter) or jitter <= 0:
            raise ValueError("require 0 < alpha < 1 and positive finite jitter")
        if isinstance(bins, bool) or not isinstance(bins, (int, np.integer)) or bins < 2:
            raise ValueError("use at least two integer quadrature bins")
        rows = np.asarray(list(rows), dtype=float)
        if rows.shape == (0,):
            rows = np.empty((0, 2))
        if rows.ndim != 2 or rows.shape[1] != 2 or not np.isfinite(rows).all():
            raise ValueError("supply finite force and acceleration pairs")
        self.rows = rows[np.any(rows != 0., axis=1)]
        self.alpha, self.jitter = alpha, jitter
        self.cosines = np.cos(np.arange(bins)*(math.pi/(2*bins)))**2
        self.force, self.acceleration = self.rows.T
        self.lengths = np.hypot(self.force, self.acceleration)
        self.energy = float(self.lengths @ self.lengths)
        if self.energy == 0:
            self.best, self.worst = 0., 0.
        else:
            ff, aa = self.force @ self.force, self.acceleration @ self.acceleration
            cross = self.force @ self.acceleration
            singular = np.linalg.svd(self.rows, compute_uv=False)
            small = singular[1]**2 if len(singular) > 1 else 0.
            self.best = float(small if cross > 0 else min(ff, aa))
            self.worst = float(singular[0]**2 if cross < 0 else max(ff, aa))
        self.floor = min(self.worst-self.best, float(ndtri_exp(math.log(alpha)-math.log(2))**2))
        self.eta = alpha/(1+math.sqrt(self.energy))

    def _coordinates(self, theta):
        return (self.force*math.sin(theta)+self.acceleration*math.cos(theta),
                self.force*math.cos(theta)-self.acceleration*math.sin(theta))

    def _spectrum(self, u, v):
        w = u**2/(1+u**2)
        a = w*u
        observed = a @ v
        residual = w @ (v**2)
        matrix = observed**2*np.diag(w)-residual*np.outer(a, a)
        spectrum = np.linalg.eigvalsh(matrix)
        return spectrum, (w, a, observed, residual)

    def _tails(self, spectrum, error=0.):
        if len(spectrum) < 2:
            return (1., 1.), (1., 1.)
        lower = np.maximum(spectrum-error, 0.)
        upper = np.maximum(spectrum+error, 0.)
        # A diagonal nonnegative matrix minus a rank-one matrix has at most
        # one negative eigenvalue. Bounds follow from Weyl's inequality.
        c_lo = max(0., -spectrum[0]-error)
        c_hi = max(0., -spectrum[0]+error)
        up_lo, _ = _craig_bounds(c_lo+self.jitter, upper, self.cosines)
        _, up_hi = _craig_bounds(c_hi+self.jitter, lower, self.cosines)
        low_complement, _ = _craig_bounds(c_lo, np.r_[upper, self.jitter], self.cosines)
        _, high_complement = _craig_bounds(c_hi, np.r_[lower, self.jitter], self.cosines)
        return (up_lo, up_hi), (1-high_complement, 1-low_complement)

    def tail_bounds(self, theta):
        """Finite quadrature enclosures for the two conservative p-values."""
        if not 0 <= theta <= math.pi/2:
            raise ValueError("angle must be on the closed positive mass arc")
        if len(self.rows) <= 1:
            return (1., 1.), (1., 1.)
        spectrum, _ = self._spectrum(*self._coordinates(theta))
        return self._tails(spectrum)

    def _weight(self, p_up, p_low, low_share_min, low_share_max):
        margin = min(p_up-(self.alpha-low_share_max), p_low-low_share_min)
        return min(1., max(0., 1+margin/self.eta))

    def _low_share(self, cost):
        return .5*self.alpha*max(0., 2*cost-self.energy)/(1+self.energy)

    def _cell(self, left, right):
        """One attainable lower bound and a bound throughout this angle cell."""
        half = (right-left)/2
        u, v = self._coordinates((left+right)/2)
        spectrum, (w, a, observed, residual) = self._spectrum(u, v)
        k = float(v@v)
        (up_lo, _), (low_lo, _) = self._tails(spectrum)
        share = self._low_share(k)
        value = max(0., k-self.best)*self._weight(up_lo, low_lo, share, share)

        # Over half a cell, each coordinate changes by at most its vector
        # length times the angle change. Both w(u) and a(u) are Lipschitz
        # with constants 1 and 9/8 respectively.
        delta = self.lengths*half
        vmax = np.minimum(self.lengths, np.abs(v)+delta)
        umax = np.minimum(self.lengths, np.abs(u)+delta)
        wmax = umax**2/(1+umax**2)
        dw = np.minimum(delta, 1.)
        da = 1.125*delta
        a_norm, da_norm = np.linalg.norm(a), np.linalg.norm(da)
        d_observed = da@vmax + np.abs(a)@delta
        d_residual = dw@(vmax**2) + w@((2*np.abs(v)+delta)*delta)
        err = ((2*abs(observed)+d_observed)*d_observed*max(wmax)
               + observed**2*max(dw) + d_residual*(a_norm+da_norm)**2
               + residual*(2*a_norm+da_norm)*da_norm)
        (_, up_hi), (_, low_hi) = self._tails(spectrum, err)
        dk = min(self.energy*half, (2*np.abs(v)+delta)@delta)
        k_low, k_high = max(self.best, k-dk), min(self.worst, k+dk)
        weight = self._weight(up_hi, low_hi, self._low_share(k_low), self._low_share(k_high))
        return value, max(value, (k_high-self.best)*weight)

    def bracket_cutoff(self, *, max_cells=512, tolerance=.01):
        """Conservatively enclose the ordered rise, including unseen extrema.

        A cell budget may yield a broad upper bound. Inspect the returned gap.
        Exact padding and the proven continuity concern the mathematical cutoff.
        """
        if (isinstance(max_cells, bool) or not isinstance(max_cells, (int, np.integer))
                or max_cells < 1 or not math.isfinite(tolerance) or tolerance < 0):
            raise ValueError("use a positive integer cell budget and nonnegative finite tolerance")
        if len(self.rows) <= 1 or self.floor >= self.worst-self.best:
            whole = self.worst-self.best
            return CutoffBracket(whole, whole, 1)
        left, right = 0., math.pi/2
        lower, upper = self._cell(left, right)
        lower = max(self.floor, lower)
        pending = [(-upper, left, right)]
        cells = 1
        while cells < max_cells and -pending[0][0] > lower+tolerance:
            _, left, right = heapq.heappop(pending)
            midpoint = (left+right)/2
            for a, b in ((left, midpoint), (midpoint, right)):
                point, bound = self._cell(a, b)
                lower = max(lower, point)
                heapq.heappush(pending, (-bound, a, b))
            cells += 1
        return CutoffBracket(lower, max(lower, -pending[0][0]), cells)
