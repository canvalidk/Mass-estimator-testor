"""Continuous physical-rise envelope of a conditional determinant test, two scalar rows."""
import math

import numpy as np


def angular_rise_cap(force, acceleration, covariances, profile, share, *,
                     mass_cells=512, redraw_cells=2048):
    """Upper enclosure of the angular envelope using every cell on the closed ray.

    The bound includes variation inside each cell of both angular integrals.
    Increasing the resolutions improves the approximation to the same continuum
    supremum. All internal energies are divided by the total whitened energy.
    """
    if not 0 < share < 1 or mass_cells < 1 or redraw_cells < 2:
        raise ValueError("positive mass resolution, at least two redraws and 0<share<1 required")
    covariances = np.asarray(covariances, dtype=float)
    chol = np.linalg.cholesky(covariances)
    raw = np.asarray(np.column_stack((force, acceleration)), dtype=float)
    white = np.linalg.solve(chol, raw[..., None])[..., 0]
    length = float(np.linalg.norm(white))
    if length == 0:
        return 0.
    white /= length
    energy = length**2
    best = profile.physical_minimum / energy
    highest = profile.physical_maximum / energy

    # det(L1*z1,L2*z2) is proportional to z1' A z2. Unit operator norm
    # makes the redraw discrepancy Lipschitz on the whitened unit ball.
    # The adjugate of L1 is a positive multiple of its inverse. Rescale
    # the factors before multiplying to avoid overflowing a noise-unit ratio.
    first = chol[0]
    adjugate = np.array([[first[1, 1], 0.], [-first[1, 0], first[0, 0]]])
    relative = (adjugate / np.max(abs(adjugate))) @ (chol[1] / np.max(abs(chol[1])))
    bilinear = np.array([[0., 1.], [-1., 0.]]) @ relative
    scale = np.linalg.norm(bilinear, ord=2)
    if scale == 0:
        return max(0., profile.physical_maximum-profile.physical_minimum)
    bilinear /= scale
    observed = abs(white[0] @ bilinear @ white[1])

    # Symmetric mass unit. Interlaced endpoint and midpoint directions make
    # the maximum rotation inside every mass cell available without derivatives.
    diag = np.diagonal(covariances, axis1=1, axis2=2)
    log_unit = .25 * np.sum(np.log(diag[:, 0])-np.log(diag[:, 1]))
    chart = np.linspace(0., math.pi/2, 2*mass_cells+1)
    directions = np.stack((math.exp(min(log_unit, 0.))*np.sin(chart),
                           math.exp(min(-log_unit, 0.))*np.cos(chart)))
    directions[1, -1] = 0.
    fitted = np.linalg.solve(chol, np.broadcast_to(directions, (2, *directions.shape)))
    fitted /= np.hypot(fitted[:, 0], fitted[:, 1])[:, None, :]
    mids = fitted[:, :, 1::2]
    def angle_to(ends):
        cross = ends[:, 0]*mids[:, 1]-ends[:, 1]*mids[:, 0]
        return np.arctan2(abs(cross), np.sum(ends*mids, axis=1))
    rotation = np.maximum(angle_to(fitted[:, :, :-2:2]), angle_to(fitted[:, :, 2::2])).max(axis=0)
    normal = np.stack((-mids[:, 1], mids[:, 0]), axis=1)
    along = np.einsum("ik,ikn->in", white, mids)
    residual = np.einsum("ik,ikn->in", white, normal)
    cost = np.sum(residual**2, axis=0)
    def det_at(left, right):
        return np.einsum("kn,kl,ln->n", left, bilinear, right)
    # Conditional redraw replaces the two residuals by sqrt(K)*(cos,sin).
    # Remove sqrt(K) algebraically, including at K=0. The remaining
    # quantile can certify a small absolute cost even in a wide mass cell.
    root_cost = np.sqrt(cost)
    cos_coef = along[1]*det_at(normal[0], mids[1])
    sin_coef = along[0]*det_at(mids[0], normal[1])
    double_coef = .5*root_cost*det_at(normal[0], normal[1])
    angles = (np.arange(redraw_cells)+.5)*(2*math.pi/redraw_cells)
    cosine, sine, double = np.cos(angles), np.sin(angles), np.sin(2*angles)
    index = math.ceil(share*redraw_cells)-1
    lower = np.empty(mass_cells)
    for start in range(0, mass_cells, 64):
        block = slice(start, start+64)
        values = np.abs(cos_coef[block,None]*cosine + sin_coef[block,None]*sine
                        + double_coef[block,None]*double)
        lower[block] = np.partition(values, index, axis=1)[:, index]
    lower -= (np.hypot(cos_coef, sin_coef)+2*abs(double_coef))*math.pi/redraw_cells
    # The conditional redraw is a contraction in the moving U,V frame,
    # with at most one frame rotation at each end of the transformation.
    roundoff = 128*np.finfo(float).eps
    quantile_low = root_cost*lower - 2*rotation
    cost_high = np.minimum(highest, cost+rotation+roundoff)
    upper = cost_high - np.maximum(0., quantile_low-observed-roundoff)

    # In unit energy the fitted coordinates and the residual norm vary by
    # at most the frame rotation. A bilinear coefficient varies by twice
    # that rotation. The three normalized harmonic coefficients thus vary
    # by at most 3, 3 and 1.5 times the largest rotation on the cell.
    factored_low = lower - 7.5*rotation - roundoff
    restrict = factored_low*np.sqrt(cost_high) > observed+roundoff
    upper[restrict] = np.minimum(upper[restrict], ((observed+roundoff)/factored_low[restrict])**2)
    upper -= best
    return max(0., float(np.max(upper))+roundoff)*energy
