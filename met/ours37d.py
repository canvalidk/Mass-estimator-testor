"""ours37d: ours37c without the switch. A probe; NOT the definition.

Written by Claude on 2 Dec 2026 at Can's word (R-2026-12-02-4: "it shouldn't be over 95% either. so we definitely
remove the switch."). Everything that is carried, added and composed is `met/ours37.py`'s (ours37c), imported
unchanged. One thing differs, in the quoted cut:

    ours37c   keep m when K(m) - k <= max( q / w,  u k + b k^2 / (l - k) )
    ours37d   keep m when K(m) - k <=              u k + b k^2 / (l - k)

k and l are the curve's least and greatest over the masses from 0 to infinity, u and b are ours37c's closed forms
at the count c (`closed_form_u_b_w`), q is the 95% point of chi-square on one component and w = min(1, c - 1).
With the larger of two cuts gone, q and w are gone with it. Every mass is kept when the count is at most one or
the curve is flat, as in c.

What follows from the rule as written (`tests/test_ours37d.py`; T88; `tools/success_test.py`):
  - where every reading is strong the cut is Student's and the true mass is kept at the stated level, where c
    keeps it more often;
  - the allowance b k^2 / (l - k) is c's, so at weak and middling pushes the true mass is still kept more often
    than stated (R-2026-12-02-4 is not met there);
  - the kept set shrinks to the best mass alone as the readings come to agree exactly (k -> 0), whatever the
    declared sigmas are; c kept the declared-sigma width there.

A letter is a rule (`tests/test_ours37_versions.py`): d differs from c on every series where q / w is the larger
cut.
"""
import math

from met.ours37 import (  # noqa: F401  (re-exported so a caller of d has c's constructors and state)
    Evidence,
    Reading,
    _extract_evidence,
    _extract_sublevel_intervals,
    _invert_mass,
    classify_shape,
    closed_form_u_b_w,
    common_force_evidence,
    isotropic,
    lump_evidence,
    scalar,
)


def quote(evidence, *, level=0.95, scale=None):
    """The quoted cut of ours37c's carried object, without the larger-of-two-cuts step."""
    alpha = 1.0 - level
    point, k_min, k_max, is_conv, minimizers = evidence.extrema(scale=scale)
    d = evidence.M_eff - 1.0
    is_flat = (k_max - k_min) <= 1e-12 * max(1.0, k_max)

    if d <= 1e-9 or is_flat or alpha <= 0.0:
        k_cut = math.inf
    else:
        u, b, _ = closed_form_u_b_w(evidence.M_eff, alpha)
        if not math.isfinite(u) or not math.isfinite(b):
            k_cut = math.inf
        else:
            allowance = u * k_min + b * (k_min * k_min) / max(1e-30, k_max - k_min)
            k_cut = min(k_max, k_min + allowance)
            if k_cut >= k_max - 1e-12 * max(1.0, k_max):
                k_cut = math.inf

    intervals = _extract_sublevel_intervals(evidence, k_cut)
    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "evidence": evidence,
        "state": evidence,
        "point": point,
        "point_is_convention": is_conv,
        "minimizers": minimizers,
        "k_min": k_min,
        "k_max": k_max,
        "k_cut": k_cut,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "level": level,
        "m_eff": evidence.M_eff,
        "df_res": evidence.df_res,
    }


def ours37d(readings, *, level=0.95, scale=None, count_mode="chi2", grid=361):
    """One body: ours37c's carried object from the readings, then this file's cut."""
    ev = readings if isinstance(readings, Evidence) else Evidence.from_readings(
        readings, grid=grid, count_mode=count_mode
    )
    return quote(ev, level=level, scale=scale)


def lump(first, second, *, level=0.95, count_mode="chi2", grid=361):
    """Two bodies moved together: ours37c's composition before the cut, then this file's cut."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    return quote(lump_evidence(e1, e2, grid=grid, count_mode=count_mode), level=level)


def common_force(first, second, *, level=0.95, count_mode="chi2", grid=361):
    """Two bodies under one force: ours37c's composition before the cut, then this file's cut."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    return quote(common_force_evidence(e1, e2, grid=grid, count_mode=count_mode), level=level)
