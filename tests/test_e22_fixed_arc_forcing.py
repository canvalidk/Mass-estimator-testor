"""Directed finite certificates for the three-dimensional orthogonal physical arc."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

import numpy as np

from explore.e22_calibration_export import _angle_nodes
from explore.e22_common_arc import _sqrt_bounds


def test_central_endpoint_critical_shoulder_between_299_05_and_299_16():
    # This one-dimensional sum uses Python integers throughout, avoiding
    # repeated Fraction normalization at the finer angular resolution.
    scale, cells = 2**36, 32768
    nodes = _angle_nodes(cells)
    edges = [(floor(l*scale), ceil(r*scale)) for l, r in nodes]
    for hundredths, upper in [(29905, False), (29916, True)]:
        ticks = 0
        for left, right in zip(edges, edges[1:]):
            low, high = left[0], right[1]
            z = high if upper else low
            max_z = max(high, scale-low) if upper else max(scale//2, low, scale-high)
            min_z = min(low, scale-high) if upper else min(scale//2, high, scale-low)
            for lo, hi in [(0, max_z), (min_z, scale)]:
                gain = max(0, z-lo)
                top, bot = 4*hundredths*gain*scale**2, 100*(hi-lo)
                if upper:
                    u = 361*scale//39
                    root = isqrt(u*u + top//bot)
                    w = max(0, div_up(2*gain*scale, u+root)-lo)
                    rho = scale**2//(scale+2*w)
                    ticks += scale-rho**2//scale
                else:
                    u = div_up(361*scale, 39)
                    root = isqrt(u*u + div_up(top, bot)) + 1
                    w = max(0, 2*gain*scale//(u+root)-lo)
                    rho = div_up(scale**2, scale+2*w)
                    ticks += scale-div_up(rho**2, scale)
        bound = F(ticks, 2*cells*scale)
        assert bound < F(1, 20) if upper else bound > F(1, 20)


# Fixed-point interval arithmetic below uses nonnegative magnitudes on
# a 2**20 lattice. The largest intermediate square is below 2**53
# (the radical at a=310 is less than 2700 before scaling by SCALE**2).
SCALE = 2**20


def div_up(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def root_floor(values):
    # The floating proposal has no bearing on the validated integer result.
    root = np.sqrt(values).astype(np.int64)
    root -= (root*root > values)
    assert np.all(root*root <= values) and np.all((root+1)**2 > values)
    return root


def _rectangle_upper(shoulder, skip_corner=False):
    scale, cells, slices = SCALE, 512, 256
    # An orientation step is pi/cells. Supply both ends of every trigonometric
    # cell from the rational half-angle certificate and symmetry.
    nodes = _angle_nodes(cells//2)
    nodes = list(nodes) + list(reversed(nodes[1:-1]))
    lower = np.array([floor(a*scale) for a, b in nodes], dtype=np.int64)
    upper = np.array([ceil(b*scale) for a, b in nodes], dtype=np.int64)
    i = np.arange(cells)[None, :]
    t = np.arange(cells//4)[:, None]
    # Critical directions of sin^2 are grid vertices, including for the
    # width-two-cell difference theta - truth.
    diff = (i-t) % cells
    z_lo = np.minimum.reduce([lower[(diff+j) % cells] for j in (-1, 0, 1)])
    z_hi = np.maximum.reduce([upper[(diff+j) % cells] for j in (-1, 0, 1)])
    left = np.minimum(lower[i], lower[(i+1) % cells])
    right = np.maximum(upper[i], upper[(i+1) % cells])
    arc_lo = np.where(i < cells//2, 0, np.minimum(left, scale-right))
    arc_hi = np.where(i < cells//2, np.maximum(right, scale-left), scale)
    gain = np.maximum(0, z_hi-arc_lo)
    # w = 1/G at the rejection boundary. The positive root is increasing
    # in gain and range. Use upper gain, upper range and a lower Student u.
    u_lo = 361*scale//39
    radicand_lo = u_lo**2 + (4*shoulder*gain*scale//(arc_hi-arc_lo))*scale
    w_hi = np.maximum(0, div_up(2*gain*scale, u_lo+root_floor(radicand_lo))-arc_lo)
    rho_lo = scale**2//(scale+2*w_hi)
    prob_hi = scale-rho_lo**2//scale
    # X=H/(H+K) on the central angular rejection sector.
    cross = scale-2*z_lo
    x_hi = div_up(scale**2 + np.where(cross >= 0, scale, rho_lo)*cross, 2*scale)

    largest = 0
    for j in range(578):  # [0,578/256] contains [0,1.501^2]
        y_lo, y_hi = j*scale//slices, (j+1)*scale//slices
        if y_hi <= scale:
            s_hi = div_up(y_hi*x_hi, scale)
            c_hi = scale-y_lo
            den_hi = div_up(5*c_hi**2+20*c_hi*s_hi+16*s_hi**2, 5*scale)
        else:
            # delta=1-y*(1-X), and delta/(y*X)=1-(1-1/y)/X.
            f_hi = np.maximum(0, scale-y_lo*(scale-x_hi)//scale)
            a_hi = y_hi-scale
            rat_hi = np.maximum(0, scale-(y_lo-scale)*scale**2//(y_lo*np.maximum(1, x_hi)))
            root_hi = root_floor(rat_hi*scale)+1
            poly_hi = div_up(5*a_hi**2+20*a_hi*f_hi+16*f_hi**2, 5*scale)
            den_hi = div_up(root_hi*poly_hi, scale)
        totals = (prob_hi*den_hi).sum(axis=1)
        if skip_corner and j < slices//4:
            totals = totals[cells//32:]
        largest = max(largest, int(totals.max()))
    return F(largest, cells*scale**2)


def test_all_physical_truths_and_all_pushes_at_shoulder_310():
    assert _rectangle_upper(310) < F(4995, 100000)
    # Beyond the compact rectangle the full-line single-crossing bound
    # covers already at a=298, hence also at 310.
    d, q = 2, F(722, 39)
    x_lo = F(isqrt(floor(d*(d*298-q)*10**12)), 10**6)
    x_hi = x_lo+F(1, 10**6)
    h_hi = x_hi*(d+q)/((d+x_lo)*(x_lo-q))
    assert h_hi < F(1501, 1000)**2-1


def test_complement_of_endpoint_zero_push_corner_at_shoulder_298():
    assert _rectangle_upper(298, skip_corner=True) < F(4754, 100000)


def test_density_and_endpoint_derivative_signs_throughout_corner():
    """Uniformly for 298<=a<=300, t<=pi/32, y<=1/4."""
    u, n = F(361, 39), 256
    first = list(_angle_nodes(n//2))
    nodes = first + list(reversed(first[1:-1]))
    ticks = 10**12

    def sine_sq_bounds(indices):
        pairs = [nodes[k % n] for k in indices]
        return min(pair[0] for pair in pairs), max(pair[1] for pair in pairs)

    for j in range(n//32):
        dy_ticks = dt_ticks = 0
        for i in range(n):
            diff = range(i-j-1, i-j+2)
            z_lo, z_hi = sine_sq_bounds(diff)
            sin_lo, _ = sine_sq_bounds(k+n//4 for k in diff)
            zt_hi = 1-2*sin_lo   # -sin(2(theta-t))
            v_lo, v_hi = sine_sq_bounds((i, i+1))
            if i < n//2:
                lo_lo = lo_hi = 0
                hi_lo, hi_hi = max(F(1, 2), v_lo, 1-v_hi), max(v_hi, 1-v_lo)
            else:
                lo_lo, lo_hi = min(v_lo, 1-v_hi), min(F(1, 2), v_hi, 1-v_lo)
                hi_lo = hi_hi = 1
            d_lo, d_hi = max(0, z_lo-lo_hi), max(0, z_hi-lo_lo)
            root_lo = _sqrt_bounds(u*u+4*298*d_lo/(hi_hi-lo_lo), 64)[0]
            root_hi = _sqrt_bounds(u*u+4*300*d_hi/(hi_lo-lo_hi), 64)[1]
            w_lo = max(F(0), 2*d_lo/(u+root_hi)-lo_hi)
            w_hi = max(F(0), 2*d_hi/(u+root_lo)-lo_lo)
            r_lo, r_hi = 1/(1+2*w_hi), 1/(1+2*w_lo)
            p_lo, p_hi = 1-r_hi*r_hi, 1-r_lo*r_lo
            x_hi = (1+(1-2*z_lo)*(1 if z_lo < F(1, 2) else r_lo))/2
            # dB/dy is increasing in X and affine in y on this rectangle.
            dy = max(4*x_hi-2, -F(3, 2)+2*x_hi+F(8, 5)*x_hi*x_hi)
            dy_ticks += ceil(ticks*dy*(p_hi if dy >= 0 else p_lo))
            # At y=0 the derivative is z_t' times the nonnegative factor.
            upper = 4*r_hi**3/root_lo if w_hi else 0
            lower = 4*r_lo**3/root_hi if w_lo else 0
            dt_ticks += ceil(ticks*zt_hi*(upper if zt_hi >= 0 else lower))
        assert F(dy_ticks, n*ticks) < -F(2, 100)
        assert F(dt_ticks, n*ticks) < -F(3, 100)
