# E20. What the two checks can guarantee at a fixed fluke size

This is an exploration on the closed ray of candidate masses $[0,\infty]$. It extends the argument in [T82 (14)](../definition/theorems/T82.md) from Gaussian scale mixtures to **each fixed radius** of the shared, jointly spherical error. It also distinguishes coverage, a best mass surviving, and finite masses next to a surviving boundary point. The checks are in [test_e20_shared_radius.py](../tests/test_e20_shared_radius.py). The [companion proof](e20_adaptive_coverage.md) uses the shell result to establish the coverage bound for the default adaptive split in the continuous rule.

## The hill test on one sphere

Fix a candidate mass at its true value. Inside the whitened span of T36, split the stack into its along and residual parts. Both spaces have dimension $M=\sum_i k_i$, and the signal $\mu$ lies entirely in the along space. Fix the radius $R$ of the stacked error in this span. Under joint spherical symmetry its two components $(X,V)$ are uniform on the sphere of radius $R$ in $\mathbb R^{2M}$. The observations are $(\mu+X,V)$. Conditioning on an ambient fluke radius when some instrument directions lie outside this span gives the same bounds by averaging over the projected radius.

**Claim.** For every $M\ge2$, every $\mu$, every $R>0$ and every $t>0$,

$$
 \Pr\!\left\{\|V\|^2\ge t\|\mu+X\|^2\mid R\right\}
 \ \le\ \Pr\{F_{M,M}\ge t\}.
$$

Equality holds at zero signal. At nonzero signal this is a bound, including when the shared radial error law has all its probability on one sphere.

**Proof.** Since $\|V\|^2=R^2-\|X\|^2$, the event is the ball

$$
 \left\|X+\frac{t}{1+t}\mu\right\|^2
 \le \frac{R^2}{1+t}-\frac{t\|\mu\|^2}{(1+t)^2}.
$$

A negative right-hand side makes the event empty. The marginal density of $X$ is proportional to $(R^2-\|X\|^2)^{M/2-1}$ on the radius-$R$ ball. For example, normalizing $2M$ independent standard normals to radius $R$ gives $\|X\|^2/R^2\sim\mathrm{Beta}(M/2,M/2)$, with independent uniform direction. The resulting density is radial and nonincreasing for $M\ge2$. A ball of given radius has largest probability when centered at zero. Indeed, express the density as the integral of indicators of its superlevel balls. The intersection of two balls has volume at most that of the smaller one, attained when concentric. The event ball is also smaller than the zero-signal ball. At zero signal the ratio of squared lengths has the stated $F$ law, by the same normalized-normal representation.

The centered-ball inequality used here is a special case of Anderson’s translation inequality. [Anderson (1955)](https://doi.org/10.1090/S0002-9939-1955-0069229-1).

For **$M=2$** the density is uniform on the disk. The event disk lies inside the support, since the original inequality implies $\|X\|\le R$. Its area gives the exact tail

$$
 \Pr\{\|V\|^2\ge t\|\mu+X\|^2\mid R\}
 =\left[\frac{1}{1+t}-\frac{t\|\mu\|^2}{R^2(1+t)^2}\right]_+.
$$

The test checks this expression by an independent radius-and-angle integral. For $M=1$, the marginal density increases near the edge and this proof does not apply. The comparison below keeps the full ray in that case. At $R=0$ the true mass has $K=0$ and is kept; if the entire observation is zero, every mass is kept.

## What a fixed split buys

Choose $0<\alpha_t,\alpha_h<1$ before seeing the data, with $(1-\alpha_t)(1-\alpha_h)\ge1-\alpha$. At candidate $m$, define $E$ as total observed whitened energy, $K=K(m)$ as residual energy, $Z^2=S(m)^2/C(m)$ as the squared score, and

$$
 B(m)=\Pr\{F_{M,M}\ge K/(E-K)\}.
$$

Use $B=0$ at $K=E>0$. Given $X$ and the true radius, the direction of $V$ is uniform. For a nonzero score direction it follows that $Z^2/K$ has the $\mathrm{Beta}(1/2,(M-1)/2)$ law of a squared directional cosine (T82 (9)). The hill ratio depends only on $X$ given $R$. Thus, even after conditioning on a pass of the hill test, the true mass passes the ordinary two-sided Student test with probability at least $1-\alpha_t$. If $C=0$ or $K=0$, assign the Student p-value $1$; this preserves the bound without requiring independence on the degenerate event. The shell result gives an overall pass probability of at least $(1-\alpha_t)(1-\alpha_h)$ given $R$. This argument allows arbitrary signal values and full declared within-reading covariance. For $R>0$, an exactly zero random block has probability zero in this continuous-direction model. Deterministic zero padding can be omitted from the count. Continuity at a nearly zero block is a separate issue.

## A family that keeps finite masses near every best fit

The following construction exhibits what the coverage and nonemptiness demands alone allow. Use the integer count above and fixed split throughout. Write $K_*=\min_{m\in[0,\infty]}K(m)$, $B_*=\max_m B(m)$, and take any fixed $b>0$. Use the relative hill p-value $B(m)/B_*$. For $E>0$, $K_*<E$: otherwise the nonzero data would be orthogonal to every candidate's mean space, whose span is the full retained space. In particular $B_*>0$. Relative hill p-values are at least their original values and are one at all minimizers.

For the score, use the squared discrepancy

$$
 Q_b(m)=\min\!\left\{Z^2(m),\,b[K(m)-K_*]\right\}.
$$

Put $Z^2=0$ when $C=0$. Keep $m$ if its relative hill p-value exceeds $\alpha_h$ and either the two-sided normal tail at $\sqrt{Q_b}$ or the Student angular tail at $Q_b/K$ exceeds $\alpha_t$. At $K=0$ assign an angular tail of one. With zero total energy or $M\le1$, keep the whole ray.

Three consequences follow.

1. **Coverage at each fluke size.** The score discrepancy only decreases, the angular tail only increases, the relative hill p-value only increases, and the normal floor admits additional masses. The constructed set contains every mass passing the fixed-split, two-sided reference above, including when a mass is an endpoint. The conditional lower coverage bound therefore carries over.
2. **Every best mass has a neighborhood in the set.** At each minimizer the relative hill p-value and the normal p-value are one. The hill ratio is continuous there, and $0\le Q_b\le b(K-K_*)\to0$ from either available side. Thus the set contains a relative open neighborhood of every minimizer for every acceptance level strictly below one. This includes finite positive masses adjacent to zero or infinity. A flat curve keeps every mass. Normalizing the hill p-value alone guarantees passage of that check at a best mass but leaves ours36's discontinuous endpoint score in place.
3. **These guarantees leave a choice.** For two scalar readings $(10,-3),(10,-3.1)$ with independent unit channel errors, $b=1$ and $b=100$ give opposite verdicts at the finite mass 50 for the same fixed 95% product split in the test. Both satisfy the first two conclusions. Neither conclusion selects $b$, the relative normalization, or the split.

## The same nonemptiness demand on the actual adaptive split

There is also a direct enlargement of the continuous ours36 set. Take its original $c=M_{\rm eff}$, split $h(c),w(c)$ and boundary-safe combined score p-value $p_s(m)$. For $c>1$ and $E>0$, write $B_c(m)$ for its hill p-value and use

$$
 B_c'(m)= B_c(m)/\max_{t}B_c(t),\qquad
 p_s'(m)=\max\left\{p_s(m),\;2\bar\Phi\!\left(\sqrt{b[K(m)-K_*]}\right)\right\},
 \quad b>0 .
$$

Keep a mass when $B_c'(m)>h(c)$ and $p_s'(m)>w(c)$. As in the probe, keep the whole ray if $c\le1$. The denominator is positive by the span argument above. Both p-values are at least their original values at every mass and the cutoffs are identical, so this construction preserves the continuous rule's coverage bound for the levels established in the [companion proof](e20_adaptive_coverage.md), including 95%. As $K\to K_*$ both displayed p-values tend to one, including at the endpoints. Every minimizer therefore has a neighborhood in the set for each $b$, even where the original score changes discontinuously at an endpoint.

Again the sets differ. On the same opposed pair at mass 50, $K-K_*\simeq2.512$ and the original score p-value is about 0.00986. With $b=1$ the added normal tail is about 0.113 and the mass passes. With $b=100$ it falls below the original score p-value and the mass fails. Both versions keep mass $10^6$. These two adaptive comparisons retain the continuous coverage and the neighborhoods with different outputs on the same measurement. They are benchmarks. The obligations leave the choice of $b$ open.
