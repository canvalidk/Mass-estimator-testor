"""An all-count transverse multiplier for arbitrary scalar instrument profiles.

Fix n >= 2, a true mass and fixed pushes. On any positive shared whitened
error sphere, let K be the true-mass residual cost and s the least cost over
the whole projective line. Each pair has corresponding K_ij and s_ij.
Suppose uniformly for each pair and pair radius its probability of
s_ij < e^2 K_ij is at most q. Call this event bad. It can depend on the
signal, the pair radius and the two declared covariances.

Put W = sum(K_ij * 1_bad) / ((n-1) K), taking W=0 when K=0.
Each row occurs n-1 times. Evaluating each pair at the global minimizing
mass shows (n-1)s >= sum(s_ij) >= e^2 (n-1) K (1-W).
Thus s < c e^2 K requires W > 1-c.

Condition on all noise outside a pair and its squared noise radius D. Its
remaining direction is uniform on the pair sphere. Its residual K_ij is
at most D. So its conditional contribution before the 1/(n-1) factor has
expectation at most q D/(D+K_out), where K_out is the residual of the
other n-2 scalar rows. These are disjoint projections of dimensions 4 and
n-2. Their expected ratio is 4/(n+2) by spherical symmetry, also at n=2
when K_out=0. Summing n(n-1)/2 pairs gives E[W] <= 2n q/(n+2).
Markov bounds the failure probability by 2q/(1-c), uniformly in n.
At radius zero the true cost vanishes.

The two-row proof gives q <= A0 sqrt(e); its A0 is imported below.
Setting q=(1-c)alpha/2 maximizes c e^2 at c=1/5. This yields the
count_free_multiplier. It bounds the stronger event K>(1+t)s, hence also
K - min_physical K > t s. The multiplier depends on no observed counts or
declared profiles, so it also applies to series enlarged with zero rows.
The bound promises coverage under the one shared spherical error model.
"""

import math

from explore.e20_heterogeneous_radius import _TAIL_CONSTANT, _odds_from_log


def count_free_multiplier(alpha=0.05):
    """Return t = 5 (A0/(0.4 alpha))^4 - 1 for all scalar counts n >= 2."""
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must lie strictly between zero and one")
    # Summing logarithms also permits positive subnormal alpha.
    log_ratio = math.log(_TAIL_CONSTANT) - math.log(0.4) - math.log(alpha)
    return _odds_from_log(math.log(5) + 4 * log_ratio, minus_one=True)


def lift_declared_pair_bound(pair_multiplier):
    """Lift a *uniformly valid* declared pair bound at share 0.4 alpha.

    The supplied multiplier t_pair must bound P(K_ij > (1+t_pair)s_ij)
    for every pair in the whole declared class and every pair radius.
    The common-profile whole-line radial quantile is one example. A bound
    only on the physical rise K_ij-min_physical(K_ij) does not suffice.
    """
    if math.isnan(pair_multiplier) or pair_multiplier < 0:
        raise ValueError("pair_multiplier must be nonnegative")
    return 5 * (1 + pair_multiplier) - 1
