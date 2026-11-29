# Which part of the unavoidable fluke should price the extra one?

The project's two opposed readings, $(F,a)=(10,-3),(10,-3.1)$ with unit errors, almost lie on one line. They are far from **every positive-mass line**. Those are different measurements of their disagreement. Using both yields a comparison with a finite-sample coverage proof. Incorporating the informative-reading count from ours36 makes the comparison indifferent to inserted zero readings. Its width on repeated readings gives a way to judge the remaining choice.

## What the physical residual alone loses

Write $K=K(m)$ for the squared correction required at the candidate, $K_+=\min_{s\in[0,\infty]}K(s)$ and $D=(K-K_+)/K$. At $m=.305$ on the opposed pair these are $218.60543$, $18.61$ and $.91486945$. Even a 95% large-$D$ cutoff specific to this candidate and instrument must keep this mass. At zero signal the rival at infinity alone beats that fraction on 7.3167% of directions on *every* shared fluke sphere. Across this example a single-endpoint bound exceeds 5% at every candidate. The exact conditional rise test also keeps the worst mass with p-value $1/2$. [Fractional-rise proof](e20_fractional_rise.md) and [conditional calculation](e20_conditional_rise.md).

There is a stronger obstruction if the rule may read the two raw costs. Fix an interior candidate, one common instrument, $M\ge2$ spatial coordinates in total, and the shared spherical error model. Suppose rejecting at $(K_0,D_0)$ entails rejecting whenever both $K>K_0$ and $D>D_0$. This extra monotonicity is an assumption to test. Any rule having this property and coverage $1-\alpha$ at every push and every shared fluke radius must have

$$\Pr\{\mathrm{Beta}(1/2,(M-1)/2)>D_0\}\le\alpha.$$

**Proof.** In the candidate's whitened coordinates write $U=L e_1+X$, with residual $V$, and fix the error radius $R>0$. Couple all signal strengths $L$ using the same $(X,V)$. As $L\to\infty$ the best line approaches this interior candidate and eventually lies on the admissible arc. Its residual tends to $\|V\|^2-V_1^2$ by the two-dimensional Gram eigenvalue formula (equivalently use determinant divided by the large eigenvalue). Thus $D\to V_1^2/\|V\|^2$. This squared cosine has the stated beta law and is independent of $K=\|V\|^2$, whose ratio to $R^2$ is $\mathrm{Beta}(M/2,M/2)$. Consequently the probability of the rejection rectangle approaches $\Pr(K>K_0)\Pr(\mathrm{Beta}>D_0)$. Letting $R$ grow makes the first factor tend to one. At the opposed candidate the second factor is **0.18849**. A rule using only the costs can escape this conclusion by violating the stated monotonicity. The proof puts no such restriction on a rule that reads other geometry.

## A comparison using transverse scatter

Whiten force and acceleration into the $M\times2$ data matrix $Y$ on the common channel profile. Let $s$ be its **smaller squared singular value**, and $s_{\rm hi}$ the larger. Then $s$ is the smallest squared correction that makes the observed two-channel data rank at most one. This prices the scatter perpendicular to a fitted line. The scalar $K_+-s\ge0$ measures the further cost imposed by requiring the line to have admissible mass. A negatively sloped line may enter the scatter calculation. Only nonnegative masses are candidates for the comparison $K(m)-K_+$. The rank-one variational identity is the ordinary least-squares approximation theorem. [Eckart and Young (1936)](https://doi.org/10.1007/BF02288367).

With declared dimension $M\ge2$, the benchmark keeps the closed set

$$ K(m)-K_+\ \le\ \max\{q_{M,\alpha},\ t_{M,\alpha}s\}. $$

Here $t=d/(1-d)$, where $d$ is the zero-signal whole-line cutoff for the fractional rise, and $q$ is the zero-signal whole-line cutoff for the **absolute** rise under the declared standard Gaussian. Each cutoff uses the requested level, with no split between checks. Taking the larger allowance is the smallest set that includes both reference sets with this same ordering. The choice to use these references and this diagnostic still requires a physical argument. With $M=1$ the scale-free benchmark keeps the full ray.

**Fixed-radius coverage.** At a true candidate $K(m)-K_+\le K(m)-s$. The event $K(m)-s\le t s$ is equivalent to the whole-line fractional cutoff, with the zero-residual case included. It holds with probability at least $1-\alpha$ at every shared error radius and signal. Thus the physical set with the larger allowance also covers. At $s=0$ the Gaussian allowance is strictly positive, so exact agreement still leaves a finite neighborhood of the best mass. Continuity on the closed physical arc guarantees a relative neighborhood of every minimizer, including the ends. [Fixed-radius bound](e20_fractional_rise.md).

**Why the declared-Gaussian cutoff is calibrated.** At a true candidate let $U$ and $V$ be its fitted and residual coordinates. Under whitened Gaussian noise $H=\|U\|^2$ is a noncentral chi-square, with smallest stochastic size at zero signal. Given $U$, write $g$ for the component of $V$ along $U$ and $P$ for the squared length perpendicular to it. Their law is a standard normal and an independent $\chi^2_{M-1}$, independent of $H$. Set $K=g^2+P$. The whole-line rise $J=K-s$ solves

$$ J^2+(H-K)J-Hg^2=0.$$

The nonnegative largest root is at least $g^2$ and decreases with $H$ at fixed $g,P$ (implicit differentiation gives $(g^2-J)/(2J+H-K)$, with ties by continuity). Hence the zero-signal law gives an upper quantile for any signal. Under zero signal, the Gram anisotropy coordinates $((H-K)/2,U^\top V)$ are isotropic. Each one-dimensional projection has characteristic function $(1+t^2)^{-M/2}$, by multiplying the Gaussian square-difference characteristic functions. They therefore have the law of $\sqrt X (Z_1,Z_2)$ with independent $X\sim\chi^2_M$ and standard Gaussian $Z$. The rise $J$ has the law of $\sqrt X(\|Z\|-Z_1)$. The reference uses positive integrals of this law. At 95%, $q=5.36881$ for $M=2$ and $6.50991$ for $M=3$. [Quantile implementation](e20_gaussian_rise.py) and [independent checks](../tests/test_e20_gaussian_rise.py).

**The set can be calculated without an angle grid.** If $\theta_0$ is the leading right singular direction, then $K(\theta)=s+(s_{\rm hi}-s)\sin^2(\theta-\theta_0)$. Intersect the angular intervals for this squared sine with the physical arc and map their endpoints back to mass. When the best line falls outside the arc, the implementation cancels the best endpoint cost analytically and solves a quadratic in mass. This preserves the finite tail even when the allowance is smaller than one unit of floating-point precision in the raw cost. At fixed noise dimension, strong signal along a fixed interior true mass makes $s$ bounded in probability while the eigenvalue gap grows quadratically in signal amplitude. The angular width then tends to zero, and is of inverse-amplitude order. [Reference implementation](e20_transverse_rise.py).

## Pressure cases at 95%

| Measured inputs | $K_+$ | $s$ | Kept masses |
| --- | ---: | ---: | --- |
| Two opposed readings $(10,-3),(10,-3.1)$, unit errors | 18.61 | 0.004574 | $[24.08510,\infty]$ |
| E20 correlated 3D counterexample, amplitude 10 | 100 | 0 | $[0,\infty]$ |
| $5.5,5.6$ at acceleration 1, SDs $0.1,10^{-6}$ | 0.5 | 0.5 | $[4.27873,6.82127]$ |
| $5,6$ with those same instruments | 50 | 50 | $[0,18.21275]$ |
| Nearly aligned 3D reading $(10,0,0),(2,.01,-.01)$, independent SD $0.1$ | 0.01923 | 0.01923 | $[4.42166,5.74376]$ |

The opposed pair's 18.61 units of unavoidable residual consist almost entirely of the cost of the **sign** of the relationship. Calling all 18.61 units random scatter obscures the near-perfect alignment along the wrong line. At the other extreme, in the correlated 3D counterexample the difference between *any* two physical fits is only about one squared noise unit despite a minimum cost of 100. The comparison therefore retains all masses there. [Reproducible controls](../tests/test_e20_transverse_rise.py).

## Limits of this branch

**The zero-padding problem rules out an entire interpretation of the Gaussian floor.** Suppose a procedure on arbitrary lists of scalar readings has both properties below on the same instrument.

1. Inserting a measured pair $(0,0)$ leaves its set unchanged (Z).
2. At every head count $M$, it includes every candidate satisfying $K(m)-K_+\le q_{M,\alpha}$ under the dimension-only Gaussian reference above.

Then it must keep **every mass on every input**. Adding $n$ zero readings leaves the entire cost curve unchanged. Its maximum rise is finite. Meanwhile $q_{M+n,\alpha}$ grows without bound because the reference rise divided by $\sqrt{M+n}$ converges in distribution to $\|Z\|-Z_1$, a continuous, strictly positive random variable. With enough zeros, property 2 requires the full ray, and property 1 transfers it back to the original data. Using the active head count only at *exactly* zero sidesteps the literal implication but fails continuity when approaching the padded data through tiny nonzero readings. The same contradiction follows if property 2 is required only for nonzero readings and retention is closed in the readings at the padded limit.

For two readings $(2,2),(2,2)$ with unit errors the largest physical rise is 8. The 95% Gaussian cutoff is 5.369 at $M=2$ and 8.309 at $M=5$. Three appended zeros already turn the benchmark's bounded set into the full ray. This obstruction concerns **pointwise inclusion** of a particular Gaussian reference. Ordinary Gaussian coverage by itself requires no such inclusion. Thus the next reference for declared precision needs to respect which information an added reading carries, or give a different interpretation of the floor.

- The proofs apply to a common whitened channel geometry and to the single-body shared spherical model. Different instruments that rotate the candidate spaces by different angles need their own argument. The code accepts paired coordinates and one positive definite two-channel covariance.
- The agreeing pair gives a much wider set than the direct-location conditional benchmark. That latter benchmark has a different measurement type, with acceleration known exactly. [Direct-location benchmark](e20_direct_rise.md).
- The fixed declared dimension enters both cuts. Appending an exactly zero **scalar reading** to the agreeing pair changes its set from $[4.279,6.821]$ to $[5.243,5.857]$. Dropping an all-zero reading by declaration fixes equality at zero and leaves a jump for arbitrarily small readings. The reference therefore fails the project's zero-padding requirement when used across lists of readings. Zero coordinates *inside* a 3D reading are still measured directions.
- The examples distinguish a repeatable discrepancy caused by the sign restriction from scatter across readings. Which one should widen the physical mass report requires a premise about how the readings bear on mass.

## A repair that respects zero readings

The obstruction above points to keeping one piece of information about **each reading**. To see why, consider any rule on identical scalar instruments that uses only the pooled two-channel Gram matrix and the declared number of readings. Every matrix of rank $r\in\{1,2\}$ factors as $C^\top C$ for an $r$-row matrix $C$. Padded with zeros, $C$ has the same Gram matrix and the same row count as the original data. Exact zero neutrality then gives the same answer on $C$ alone. In particular, if a single scalar reading keeps every mass, so does every exactly collinear series, however long or strong. This statement assumes that single-reading behavior as in T82 (18). A declared vector reading has its own spatial dimension and is a different experiment.

Use the count already carried by ours36. For a physical reading $i$ of spatial dimension $k_i$, let $E_i$ be its squared whitened energy and let $c=\sum_i k_i F_{\chi^2_{2k_i}}(E_i)$. A zero block contributes zero, strong blocks contribute nearly their full declared dimensions, and $c\le M=\sum_i k_i$ on every input. For $c\le1$ retain every mass. For $c>1$ keep

$$ K(m)-K_+\ \le\ \max\{t_{c,\alpha}\,s,\ F^{-1}_{1,c-1}(1-\alpha)\}. $$

Here $t_{c,\alpha}$ extends the radial odds above to real dimension by the central-disk integral. The absolute allowance is a squared Student quantile in declared noise units. It expresses one choice for how the precision of a small set of readings enters the report. It diverges as $c$ decreases to one and approaches the usual squared normal cutoff as $c$ grows. [Count in ours36](../met/ours36.py) and [real-dimension integral](e20_fractional_rise.py).

**Coverage proof.** At a fixed fractional rise the integrand in the central-disk tail has the form $b^{(c-1)/2}$ with $0\le b\le1$. Its tail and hence its upper quantile decrease with $c$. Thus $t_{c,\alpha}\ge t_{M,\alpha}$ on each data set. The rule contains the fixed-$M$ radial reference that covers at every true shared fluke radius and every fixed signal. This argument permits $c$ to depend on the same readings and supplies Gaussian coverage by averaging over radii. The Student quantile provides positive width on perfect alignment. Its use here does not assume a Student sampling law at the observed $c$.

**Zero and near-zero blocks.** Appending a zero block preserves the cost curve, $s$ and $c$ exactly. As a block tends to zero with $c>1$ in the limit, those quantities and the allowance converge, so every strict inclusion or exclusion persists. Where $c=1$ the Student allowance tends to infinity from the right, while the maximal physical rise stays bounded locally. The entire ray therefore survives in a neighborhood of each such input. Equality at a nonoptimal endpoint can still create a single-point component at other counts.

| 95% comparison | Count using informative readings | Fixed-dimension Gaussian floor |
| --- | --- | --- |
| Opposed scalars $(10,-3),(10,-3.1)$ | $[0.89385,\infty]$ | $[24.08510,\infty]$ |
| Correlated 3D counterexample | $[0,\infty]$ | $[0,\infty]$ |
| Two nearly agreeing $5.5,5.6$ | $[4.27873,6.82127]$ | $[4.27873,6.82127]$ |
| Two disagreeing $5,6$ | $[0,18.21275]$ | $[0,18.21275]$ |
| Two identical $5.5$ | $[4.60154,6.39846]$ | $[5.33616,5.66384]$ |
| Six identical $5.5$ | $[5.39506,5.60494]$ | $[5.37705,5.62295]$ |

The final four rows use measured acceleration $1$ with SD $10^{-6}$ and force SD $0.1$. On the opposed pair $c$ rounds to 2, the transverse contribution is 2.9572, and the Student allowance is 161.4476 squared noise units. That large value explains the extra range of finite masses. For identical informative readings repeated $n$ times, $s=0$, $c$ grows linearly in $n$ and the gap between the two Gram eigenvalues grows linearly in $n$. Around an interior mass the angular width therefore decays as $1/\sqrt n$ with the usual large-sample normal cutoff. [Pressure tests](../tests/test_e20_transverse_rise.py).

The repaired rule proves compatibility of exact zero neutrality, a neighborhood of each best mass, rejection of the opposed hilltop and coverage at every shared radius on the common instrument. The choice between widths remains a physical question. To exhibit the freedom, replace $c-1$ in the Student degrees of freedom by $a(c-1)$ for any fixed $a>0$. All such allowances have the same divergence at one in the sense of tending to infinity, the same normal limit at large counts, and the same radial coverage proof. With $a=1$ the opposed pair keeps mass 1, whose extra cost is 151.695. With $a=2$ the Student allowance is 18.513 and the radial allowance is 2.957, so it excludes mass 1. Both exclude the worst mass near 0.305. An informative discriminator is the width warranted by two exactly agreeing, individually precise readings, for which the transverse scatter vanishes.
