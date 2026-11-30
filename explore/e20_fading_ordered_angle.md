# A continuously fading reading with sharp strong-signal width

For matched unit scalar instruments on one body, a finite-sample comparison now has all of the following properties together. Its 95% set covers at each fixed stacked error radius; it contains a neighborhood of every best mass; it orders all masses by the physical correction cost; its cutoff is continuous in the observations, including zero padding; and it attains the sharp interior strong-signal scatter coefficient of T82 (48). It also contracts to a strongly measured zero or infinite mass. It is a repaired comparison. The finite-sample formula of ours36 has not been identified as unique. [Earlier local theorem](e20_repeat_selection.md#what-sets-the-width-near-a-strongly-measured-mass), [implementation](e20_fading_ordered_angle.py), [checks](../tests/test_e20_fading_ordered_angle.py).

## The fourth reading

For the observed triple $(11,10),(10,9),(12,8)$, the previous repair accepted mass 1.75 and rejected it as soon as any nonzero $(\epsilon,\epsilon)$ was appended. On the new rule the interval changes continuously. All entries below use 95%, equal channel errors of one, and half the available adverse angular error for each of its two tails.

| Fourth reading | New mass interval |
| --- | --- |
| absent or exactly $(0,0)$ | $[0.78254,1.99819]$ |
| $(10^{-5},10^{-5})$ | $[0.78254,1.99819]$ |
| $(0.1,0.1)$ | $[0.78802,1.98135]$ |
| $(0.5,0.5)$ | $[0.88280,1.73284]$ |

Three $(10,10)$ rows give $[0.85138,1.17456]$. The argument uses the ordinary coverage requirement across each entire error sphere. It does not require selecting repeats. [Interval and perturbation tests](../tests/test_e20_fading_ordered_angle.py).

## Keeping the two angular tails valid as a row disappears

Let $M$ be the number of declared scalar rows. At candidate angle $\phi=\arctan m$, rotate the data into $U_i=F_i\sin\phi+a_i\cos\phi$ and $V_i=F_i\cos\phi-a_i\sin\phi$. Write $H=\|U\|^2$, $K=\|V\|^2$, $S=U^\top V$ and $\Delta=HK-S^2=\det G$, where $G$ is the two-channel Gram matrix. $K$ is physical cost and $\Delta$ is independent of the candidate. Assume $M\ge2$ and stacked spherical errors at a fixed radius. At truth the residual direction is uniform conditional on $U$ and $K$.

**Upper tail.** The squared cosine $S^2/(HK)$ has beta shapes $1/2,(M-1)/2$. Its upper tail decreases with $M$ at a fixed squared cosine, by the monotone density ratio. For a continuous comparison count choose $p_i=\min(1,F_i^2+a_i^2)$ and $c=\max(2,\sum p_i)\le M$. With $o_\gamma=t^2_{c-1,1-\gamma/2}/(c-1)$, an upper rejection $S^2>o_\gamma\Delta$ is therefore contained pointwise in the true $M$-dimensional rejection at size $\gamma$. This works even though $c$ depends on the data. The comparison odds are obtained by inverting the regularized incomplete beta function. [Beta definitions and symmetry](https://dlmf.nist.gov/8.17), [previous adaptive ordering](e20_adaptive_coverage.md).

**Lower tail.** Using the same smaller dimension in this tail could overspend the entire error budget. Instead, fix $e=U/\sqrt H$, let $Z=e^\top V$ and put $B_w=\sum e_i^2(V_i-e_i Z)^2$. The event $|Z|<t\sqrt{B_w}$ is homogeneous in $V$, so replace its conditional direction by that of an independent standard Gaussian vector. The projection $Z$ is now standard normal independent of the remaining vector and $\mathbb E B_w=1-\sum e_i^4\le1$. The function $x\mapsto2\Phi(t\sqrt x)-1$ is increasing and concave for $t\ge0$. Jensen's inequality gives
$$
 \Pr\{|Z|<t\sqrt{B_w}\mid U,K,R\}\le 2\Phi(t)-1.
$$
Thus for a lower-tail share $\ell$ use $t=\Phi^{-1}((1+\ell)/2)$. The observable comparison is $S^2<t^2 W$ with $W=H B_w=\sum U_i^2(V_i-U_i S/H)^2$. Set $W=0$ at $H=0$. Since $0\le W\le HK$, this is a continuous extension. A padded zero adds zero to this statistic. This estimate is conservative, and the calculation gives its direction of conservatism explicitly.

## Using the sizes of both projections

A purely conditional angular comparison can keep all masses even under an arbitrarily strong true boundary signal. At infinity, for example, conditioning on the entire force vector and the length of the acceleration throws away evidence that the acceleration is enormous relative to the force. A mixture of true mass-zero pushes proves a lower bound of 45% on the probability of a whole-ray report in some fixed-push experiment, for physically ordered rules obeying that stronger conditional requirement. [Boundary impossibility and proof of the transfer between experiments](e20_boundary_conditioning.md).

Here is a quantitative way of using that evidence while keeping the full angular budget near a good fit. Set $\delta=\alpha/2$ and $s=\min(\delta/9,1/36)$. At true mass let $A_v=\{H<vK\}$. Then for any fixed pushes, any $M\ge2$ and positive stacked radius,
$$
 \Pr(A_s\mid R)\ \le\ \delta\,\Pr(A_1\mid R).
$$
At unit radius write $U=\mu+X$, $K=1-\|X\|^2$. The density of $X$ is proportional to $(1-\|X\|^2)^{M/2-1}$ on the unit ball. Completing the square makes $A_v$ a ball centered at $-\mu/(1+v)$ with squared radius $v/(1+v)-v\|\mu\|^2/(1+v)^2$. If $A_s$ is nonempty then $\|\mu\|\le\sqrt{1+s}$. The $A_s$ ball has radius at most $\sqrt{s}$. The $A_1$ ball contains the radius-$1/3$ ball at $-\mu/2$, throughout which $\|X\|\le\sqrt3/2$. Bound the first probability by its volume times the peak density, and the second below by the subball volume times $4^{1-M/2}$ times the peak density. The ratio is at most $(36s)^{M/2}/4\le9s\le\delta$. Scaling recovers every positive radius. [Independent shifted-ball integration](../tests/test_e20_fading_ordered_angle.py).

On $H\ge K$, use the upper angular check at size $\alpha$. On $H<K$, reserve $\delta$ for $H<sK$ and use the other $\alpha-\delta$ for the two angular tails. With predeclared $0<b<1$, spend $\ell=(\alpha-\delta)b$ on the lower tail and $\gamma=(\alpha-\delta)(1-b)$ on the upper. The angular failure on the unfavorable half is at most $(\alpha-\delta)\Pr(A_1)$ and the radial failure costs at most $\delta\Pr(A_1)$. On its complement the angular failure is at most $\alpha\Pr(A_1^c)$. These sum to $\alpha$ on each shell. At zero radius the true cost is zero. At $HK=0$ angular degeneracies concern null events at positive radius; the continuous formulas below also define the report at these observations.

## Turning the comparisons into a continuous physical-cost cutoff

An abrupt switch between two angular tests can cause a discontinuous maximum cost even when each input statistic is continuous. Define instead two continuous scores, each bounded by $K$ and equaling $K$ whenever its own half's checks pass:
$$
 \begin{aligned}
 D_g &= (S^2-o_\alpha\Delta)_+,\\
 D_b &= \max(0,S^2-o_\gamma\Delta,\;t^2W-S^2),\\
 A_g &= \min(K,2H-K)-D_g,\\
 A_b &= \min\big(\min(K,2K-H)-D_b,\;2H/s-K\big).
 \end{aligned}
$$
The factors of two ensure that a sufficiently large violation makes its contribution negative. Without this provision a far-away rejected mass could still inflate the allowed cost near a boundary. All quantities use declared noise units. Choosing these particular continuous penalties is part of this construction.

Let $r$ be the probability of at least two successes in auxiliary independent Bernoulli draws with the $p_i$ above. It is a symmetric continuous formula in the observed row energies. It supplies a positive resolution allowance $g=z_{1-\alpha/2}^2/r$. For $r=0$ keep the entire physical ray. Otherwise let $k_0,k_1$ be the minimum and maximum physical costs. Report all $m$ with $K(m)\le C$, where
$$
 C=\min\{k_1,\ \max[k_0+g,\ \max_{\phi\in[0,\pi/2]}\max(A_g,A_b)]\}.
$$
Every pass of the preceding valid test contributes its full physical cost to this maximum. Thus the finite-sample coverage proof carries over. The floor guarantees a relative neighborhood of every best mass. All inputs to the maximization are continuous, the domain is compact, and the floor tends to infinity at $r=0$. Hence the clipped cutoff is continuous at every finite dataset. The argument includes simultaneous fading in arbitrary directions and rank-one data. An exact zero changes none of the sums or auxiliary probabilities. Endpoint convergence follows at transverse level crossings. An isolated tangency can change the number of interval components.

Only eleven numbers are needed to pool a block: the three second moments, five fourth moments, $\sum p_i$, and the probabilities of zero and one confirmations. The first nine add. For disjoint blocks the last two combine as the constant and linear coefficients in the product of their probability-generating polynomials. This gives exact associative pooling for one body's readings. It does not perform two-body mass composition. The fourth moments enter through expanding $W$. On each compact mass chart the score is a maximum of minima of rational functions with a common denominator. The implementation uses Bernstein coefficient bounds, subdivides the charts to enclose the maximum, then inverts the quadratic physical cost outward. The returned cost bracket has the requested absolute width with the numerically evaluated calibration constants held fixed. [State and certified inversion](e20_fading_ordered_angle.py).

## Sharp interior width and what happens at zero and infinity

Use unit true line $v_0$ and let the true signal be $Lqv_0^\top$, with at least two nonzero push amplitudes. Write $E=H+K$. On a fixed radius-$R$ shell, the least unrestricted-line cost is at most $R^2$, hence $\Delta\le ER^2$. Assume both branches' larger upper odds $o_\gamma$ are bounded, as they are at fixed count and confidence. A positive score on either branch requires
$$
 H\ge sK/2,\qquad K(H-1)\le (1+o_\gamma)\Delta,
$$
since $S^2=HK-\Delta$. For $H\ge E/2$ and large $E$ this forces $K\le4(1+o_\gamma)R^2$. For $K\ge E/2$, it gives $H\le1+2(1+o_\gamma)R^2$, incompatible with $H\ge sK/2$ as $E\to\infty$. Thus every positive contribution to the cutoff comes from bounded $K$, uniformly over the noise direction. The floor is bounded once two nonzero push signals grow. The residual inequality $\sqrt K\ge L\|q\|\,|\sin(\phi-\phi_0)|-R$ confines the entire set and all maximizing candidates to an angular neighborhood of order $1/L$. The proof includes both endpoints. It also yields contraction with one growing push beside a fixed nonzero measured row when $r$ stays bounded away from zero.

For the sharp width assume all declared push amplitudes are nonzero, so $c=M$, $r=1$ eventually. Use the normalized local angle $x=L\|q\|(\phi-\phi_0)$ and the displacement $Z$ and transverse scatter $B$ of [T82 (48)](e20_repeat_selection.md#what-sets-the-width-near-a-strongly-measured-mass). At an endpoint use the inward angle so $x\ge0$. Locally $K\to B+(x-Z)^2$, $H$ is of order $L^2$, and the adverse score is negative. The favorable penalty is zero strictly inside $(x-Z)^2<k^2B$ and diverges strictly outside, where $k=t_{M-1,1-\alpha/2}/\sqrt{M-1}$. Combining this with localization and the floor gives the limiting interior interval $|x-Z|\le\max(z_{1-\alpha/2},k\sqrt B)$. This attains the sharp coefficient previously proved necessary within the normal-floor and linear-scatter family.

At a true endpoint the limiting physical minimum is $B+\min(Z,0)^2$. The resulting set is
$$
 x\ge0,\qquad (x-Z)^2\le\max\{z_{1-\alpha/2}^2+\min(Z,0)^2,\ k^2B\}.
$$
If the angular test cannot reach the physical half-line, the floor determines the answer. When the angular bound is strictly larger than the floor, its upper edge is approachable inside the half-line. At equality both give the same cutoff. This establishes the actual boundary limit; no separate uniqueness argument for an optimal one-sided interval is assumed. For $B=0$ the positive floor controls the edge. [Both endpoint limits, interior edges and mixed-strength tests](../tests/test_e20_fading_ordered_angle.py).

## What remains a choice

On the opposed measurements $(10,-3),(10,-3.1)$ with the default equal adverse tail split, the new comparison excludes every mass between about 0.24852 and 0.36333, including the nearby stationary worst fit. A series $(100,100),(.3,.3)$ gives $[.93670,1.06758]$. At strength 1000 in the first reading it gives $[.99349,1.00655]$. The fixed instrument resolution remains visible in these finite answers.

The freedom in ordinary finite readings is substantial. With the same data $(12,7),(8,7),(9,7)$, $b=.1$ gives $[.82359,2.71833]$, while $b=.9$ gives the whole ray. At mass zero the cost is the maximum 289 and the fitted energy is 147. Its true-dimension angular upper tail is $1-203/\sqrt{289\cdot147}\simeq .0151$. The two adverse upper allowances are .0225 and .0025. At the smaller allowance the maximum passes; cost ordering then includes every cheaper mass. The two rules have the same strong limits, padding continuity and finite-sample coverage. These properties leave the finite allocation unresolved.

These allocations also reverse *on the same candidate mass*. On the three positive pairs, mass 0.77 is excluded at $b=.1$ and included at $b=.9$. On the three opposed pairs $(8,-2),(2,-7),(1,-1)$, mass 0.77 is included at $b=.1$ and excluded at $b=.9$. Both experiments use three identical instruments and have the same effective count of three. Neither rule's set is uniformly smaller. [Opposite mass decisions](../tests/test_e20_fading_ordered_angle.py).

Other constructions isolate the effect of particular assumptions. Selecting rows by their candidate-fitted projections gives exact padding for sufficiently small readings but can return the full ray on every small shell around a strong boundary signal. A raw-energy selection corrected for the conditional truncation avoids that example but can jump when a row crosses the positive threshold. Three $(10,10)$ rows plus $(.999,0)$ give a finite interval and plus $(1.001,0)$ give the whole ray on that branch. A smoothly weighted conditional angular test also solves the fourth-reading example while keeping the stronger conditional promise; the boundary obstruction applies to that promise. [Threshold implementations and tests](e20_projected_padding.py), [comparison checks](../tests/test_e20_projected_padding.py), [weighted construction](e20_smooth_weighted_angle.md), [boundary lower bound](e20_boundary_conditioning.md).

The implemented construction assumes matched unit scalar channels. A common diagonal channel shape with proportional scales reduces to these units by dividing each observation by its declared channel standard deviations and mapping mass back by their common force-to-acceleration deviation ratio. Arbitrary instrument shapes, vector readings and two-body composition still require proofs for this repair.
