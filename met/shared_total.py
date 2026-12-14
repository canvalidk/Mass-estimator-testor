"""T94 scalar check. Independent Gaussian (a,F,G), SDs (1,s,1).

All optimizations here are exact in real arithmetic. No grid over the split.
The conservative cuts are research comparisons, not a change to ours37e.
"""
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfc
from scipy.stats import chi2

from .ours37e_clr import exact_clr_p_arc_many


def shared_rise(a, f, g, s, m):
    """Profile rise at a finite total m, over nonnegative labelled masses."""
    if not (math.isfinite(s) and s > 0 and math.isfinite(m) and m >= 0):
        raise ValueError("expected finite s > 0 and m >= 0")
    # In whitened space the unrestricted mean set closes to two octants.
    z = np.stack(np.broadcast_arrays(a, f/s, g))
    free = np.minimum(np.square(z.clip(min=0)).sum(axis=0),
                      np.square(z.clip(max=0)).sum(axis=0))
    # Intersect with the plane F+G=m*a. The orthogonal foot fits the
    # signed wedges iff its two forces have the same sign (m > 0).
    residual = f + g - m*a
    scale = s*s + 1 + m*m
    foot = (f - s*s*residual/scale) * (g - residual/scale) >= 0
    edges = np.minimum((f/s)**2 + (g-m*a)**2/(1+m*m),
                       g*g + (f-m*a)**2/(s*s+m*m))
    profile = np.where(foot & (m > 0), residual**2/scale, edges)
    return np.maximum(0., profile-free)


def scalar_cut(s, m):
    """95% upper bound from the opening angle of the signed wedges."""
    if not (math.isfinite(s) and s > 0 and math.isfinite(m) and m >= 0):
        raise ValueError("expected finite s > 0 and m >= 0")
    fraction = math.acos(1/math.hypot(1, m/s)/math.hypot(1, m))/math.pi

    def excess(c):
        return fraction*erfc(math.sqrt(c/2)) + (1-fraction)*math.exp(-c/2) - .05

    return brentq(excess, 0., 10.)


def projected_p(a, f, g, s, m):
    """T89 on the T94 sum. Scalar pair, physical quarter-circle."""
    sigma = math.hypot(s, 1)
    theta = math.atan(m/sigma)
    w = (f+g)/sigma
    along = a*math.cos(theta) + w*math.sin(theta)
    across = w*math.cos(theta) - a*math.sin(theta)
    least = np.where(w*a >= 0, 0., np.minimum(w*w, a*a))
    return exact_clr_p_arc_many(np.maximum(0., across**2-least),
                                along**2, theta, math.pi/2, 1)


def compare(count, seed):
    """Paired tests at true total 1 and fixed false totals on either side."""
    ea, ef, eg = np.random.default_rng(seed).standard_normal((3, count))
    naive, joint = (chi2.ppf(.95, k) for k in (1, 2))
    rows = []
    lines = ["True total 1. Same noise draws throughout. Entries are kept fractions.",
             "", "| SD(F) | Push | x | Tested total | T94 | Naive | Joint | Angle |",
             "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for s, push, x, queries in [
        (1., 0., .5, (1.,)),
        (1., 2., .5, (1.,)),
        (1., 20., .5, (.8, 1., 1.2)),
        (math.sqrt(2), 100., 0., (1.,)),
        (math.sqrt(2), 100., .0001, (1.,)),
        (10., 100., 0., (1.,)),
        (10., 100., .0001, (.8, 1., 1.2)),
        (10., 100., .01, (.8, 1., 1.2)),
        (10., 100., .5, (.8, 1., 1.2)),
    ]:
        a, f, g = push+ea, x*push+s*ef, (1-x)*push+eg
        for m in queries:
            d = shared_rise(a, f, g, s, m)
            cut = scalar_cut(s, m)
            decisions = dict(t94=projected_p(a, f, g, s, m) > .05, naive=d <= naive,
                             joint=d <= joint, angle=d <= cut)
            kept = {k: int(mask.sum()) for k, mask in decisions.items()}
            rows.append(dict(sd_f=s, push=push, x=x, total=m, series=count, kept=kept,
                             angle_cut=cut))
            rates = " | ".join(f"{v/count:.5f}" for v in kept.values())
            lines.append(f"| {s:.5g} | {push:g} | {x:g} | {m:g} | {rates} |")
    return {"cells": rows}, "\n".join(lines)
