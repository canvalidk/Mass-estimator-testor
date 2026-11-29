# What conditioning on the fluke size does to the profile rise

E19-3 already tried the positive-arc profile rise with a conditional spherical null. It estimated the p-value by resampling directions and minimizing on a grid. On one common instrument the calculation reduces to two beta tails. This gives exact answers on the opposed readings and identifies an obstruction that persists under every monotone recalibration of the same statistic. [E19-3](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e19-door-b-shared-fluke/explore/e19-door-b-shared-fluke.md) · [Conditional reference](e20_conditional_rise.py) · [Deterministic checks](../tests/test_e20_conditional_rise.py).

## A candidate compared with the best admissible mass

Assume all the whitened coordinates use the same noise angle $\theta\in[0,\pi/2]$ and that the stack rotates through an angle $\delta$ as $M$ identical two-dimensional planes. This holds, for example, with independent isotropic channels and a common ratio of force and acceleration noise, including unequal overall noise across readings. At $\theta$ write $U,V\in\mathbb R^M$ for the along and residual coordinates, $H=\|U\|^2$, $K=\|V\|^2$, $B=U^\top V$, and $A=K-H$. At another allowed mass the residual is $V\cos\delta-U\sin\delta$. Thus the observed rise above the best mass is

$$T(B)=K-K_*=\max_{-\theta\le\delta\le\pi/2-\theta}
\left(A\sin^2\delta+2B\sin\delta\cos\delta\right).$$

Under the candidate, condition on the along observation and the residual length. At any fixed true shared spherical fluke radius the residual direction is uniform. For $M>1$ and $HK>0$, $(1+B/\sqrt{HK})/2$ therefore has the symmetric beta law with both shapes $(M-1)/2$. For $M=1$ the two signs have equal probability. Assigning the inclusive upper probability $p=P\{T(B')\ge T(B)\mid U,K\}$ gives a level test at every signal and fluke radius, conservative at atoms. The same conditional validity holds beyond the common-instrument restriction by redrawing the stacked residual direction and recomputing the constrained minimum. Only the two-tail reduction below requires a common rotation. [T75](../definition/theorems/T75.md) · [T82](../definition/theorems/T82.md).

**Closed form.** For an observed $t=T(B)>0$, a positive rotation can achieve at least $t$ exactly when $B$ exceeds or equals

$$b(t,\ell)=\inf_{0<x\le\tan\ell}
\tfrac12\big[t/x+(t-A)x\big],\qquad \ell=\pi/2-\theta.$$

Here $x=\tan\delta$. If $t>A$ and $\sqrt{t/(t-A)}$ is in range, the infimum is $\sqrt{t(t-A)}$. Otherwise evaluate at the outer limit. At $\ell=0$ this side is absent. At $\ell=\pi/2$ the orthogonal endpoint alone succeeds whenever $t\le A$. Negative rotations give the other tail $B\le-b(t,\theta)$. Take their union, counting an overlap once. For $t=0$ or $HK=0$ the inclusive p-value is one. The code uses the endpoints and the unconstrained eigenvalue when the maximizing angle is allowed to compute $T$ directly.

## What this calibration retains

1. **A worst-fitting stationary mass has p-value at least one half.** At such an interior mass $B=0$ and $A>0$. Its observed $t$ is achieved at the more distant endpoint. Half of the redraws have the sign of $B'$ which raises the gain at that same endpoint. They all equal or exceed $t$. At the midpoint of the arc both endpoints achieve $t$, one for each sign, so $p=1$. The half bound holds at every $M$, with inclusive ties also in dimension one.
2. **At an endpoint best fit, both endpoints receive p-value one.** The best has $T=0$. At the other endpoint the alternative orthogonal endpoint always has residual $H$, fixed on every redraw. The observed $T=K-H$ is therefore equaled or exceeded on every redraw. This holds even if the two observed endpoint residuals differ greatly.
3. **Finite neighbors survive next to a best endpoint with $H,K>0$.** As an interior candidate approaches it, its observed $T$ tends to zero. Couple the conditional cosines by the same sphere draw. At the endpoint, each draw for which the derivative into the arc increases the gain achieves some strictly positive gain inside the arc. This happens with probability one half because $HK>0$. By continuity those draws eventually exceed the observed rise. Fatou's lemma gives $\liminf p\ge1/2$. At an interior minimizer either sign can move into the arc, giving limit one for $M>1$. These bounds concern fixed observed data.
4. **A perfect fit can give a singleton.** With one nonzero exactly aligned 3D pair and identity covariance, $K_*=0$. For any other interior candidate $T=K$. On a redraw, achieving $T=K$ requires an exactly compatible alternative. Because $U\ne0$ and $K>0$, this requires a residual direction parallel or antiparallel to $U$, an event of probability zero. Thus $p=0$ away from the fit, including arbitrarily close candidates. The Gaussian reference considered in T75 supplies information that this conditional calibration discarded.

For the two scalar readings $(10,-3)$ and $(10,-3.1)$ with independent unit errors, the resulting p-values are

| Candidate mass | 0 | 0.305 | stationary worst $\simeq0.3050069762$ | 1 | 50 | $10^6$ | $\infty$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Conditional positive-arc rise | 1 | 0.500444 | 0.5 | 0.007019 | 0.398492 | 0.504442 | 1 |

The test keeps the worst mass and rejects mass 1, which is a better fit on the observed curve. The relative weighting of additional discrepancy cannot correct this within the stated conditioning simply by replacing $T$ with a strictly increasing transform. Both $K$ and $H$ are fixed on this null orbit and $K_*=K-T$. Consequently rankings by $K/K_*$, by $T/K$, and by $T$ give the same p-value, with the usual limiting convention at zero. A nondecreasing transform with ties can only make the inclusive test more conservative.

## An unconditional obstruction on the same positive arc

There is also a lower bound that uses **no conditioning on the along observation**. Suppose a test orders data by the single relative rise $W=(K-K_*)/K$, with a threshold that may depend on the candidate, dimension, instrument and total observed energy. At zero signal and an arbitrary fixed true fluke radius, total energy is fixed. For any one allowed alternative at angular separation $\delta$, the null probability of $W\ge u$ is at least the probability that this alternative's residual is at most $(1-u)K$. Write

$$ d=\sqrt{u^2+4(1-u)\sin^2\delta}.$$

On each coordinate plane the difference of the alternative residual projector and $(1-u)$ times the candidate residual projector has trace $u$, determinant $-(1-u)\sin^2\delta$ and eigenvalues $(u\pm d)/2$. Normalize a standard Gaussian vector to the fluke radius. The radius cancels in this quadratic inequality, so the endpoint comparison has probability $P\{F_{M,M}\le(d-u)/(d+u)\}$.

At $m=.305$ on the same opposed pair, $K=218.60542554$, $K_*=18.61$ and $u=.9148694505$. Using $\infty$ alone, $\delta=\pi/2-\arctan(.305)$, the probability is **0.07316651**, also for strict exceedance because this quadratic comparison has a continuous distribution. Thus **any** 95% valid test that rejects for sufficiently large $W$ with just this information has to retain this candidate: excluding it would already discard the true mass over 7.3% of the time on a spherical null of the same observed energy. This result applies to the positive arc itself, so a better estimate of its reference quantile cannot fix this case. A rule that also reads how much energy a mass explains, or another feature of the residual curve, is outside this one-statistic obstruction.
