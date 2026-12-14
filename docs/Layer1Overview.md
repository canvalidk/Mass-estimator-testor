# What must a measurement of mass preserve?

*Layer 1 overview · Working draft · 14 December 2026*

Two carts accelerate together at a measured $1$ m/s². Their measured net forces are $1$ N on cart A and $2$ N on cart B. Now exchange the force readings. The inferred total is still $3$ kg. With identical force sensors and independent errors, even the cost of fitting **every other total** stays the same.

Does it matter which cart felt which force? That depends on what we measure next.

The [mass estimator project](../START_HERE.md) asks what two observers who accept the same mechanics and instrument specifications must agree on when given the same readings. Layer 1 addresses the part of that question that comes before anyone quotes a mass or an uncertainty interval.

## From Newton's law to a cost curve

Assume Newton's second law holds for the true net force and acceleration in an inertial frame. The same body keeps its mass from trial to trial, although the push can change. Both force and acceleration are measured with error.

Suppose the instruments report $F=(2,1)$ N and $a=(1,0)$ m/s². No scalar satisfies $F=ma$ for those readings. Holding the acceleration fixed and projecting the force gives $2$ kg. Holding the force fixed and projecting the acceleration gives $2.5$ kg. Both procedures agree on perfect nonzero data. The law alone leaves the disagreement unresolved.

**How much correction would make the readings compatible with a proposed mass $m$?** A possible true acceleration $u$ gives a compatible pair $(mu,u)$. We measure corrections using the instrument's declared uncertainties and a positive-definite quadratic cost.

Imagine covering one display. For independent sensors we impose three requirements.

1. Compatible readings cost zero.
2. Given the past, instrument and candidate mass, the initial cost may depend only on the visible reading and proposed true pair. It must be nonnegative. Uncovering the second display adds its squared correction in noise units.
3. For every possible observation, either order must give the same minimum cost and there must be a **common fitted pair** attaining both minima.

These requirements go beyond Newton's law. They leave the initial cost function unspecified, yet [determine the completed cost uniquely](Layer1Claims.md). For unrestricted motion and independent isotropic sensors with variances $v_F,v_a$ per component, the result is

$$
K(m)=\min_u\left(\frac{\lVert F-mu\rVert^2}{v_F}+
                  \frac{\lVert a-u\rVert^2}{v_a}\right)
    =\frac{\lVert F-ma\rVert^2}{v_F+m^2v_a}.
$$

Each candidate mass has its own best correction. The curve retains the cost of each one. With correlated errors the last charge is conditional on the earlier residual, and the fit uses the full joint metric.

Give the empty history zero cost and apply the requirements to each new trial's contribution. The costs must then add at the **same** mass, even if the earlier rule was allowed to depend on the past. A measured pair $(0,0)$ adds zero everywhere and leaves other evidence intact.

## Four experiments, one rule for combining evidence

In each experiment, first fit what can change between trials. Add the costs with the same masses throughout. Only then minimise over any remaining freedom in the split.

| Experiment | What persists | What we can ask for |
|---|---|---|
| Two bodies measured independently | Their masses $x,y$. The joint cost is $A(x)+B(y)$. | Total $x+y$ or reduced mass $(1/x+1/y)^{-1}$. |
| One shared acceleration, two measured net forces | The same labelled masses $x,y$. Each trial has one true acceleration $u$, giving $(u,xu,yu)$. | Total mass. |
| Equal and opposite net forces, one force sensor | The inverse masses $p=1/x,q=1/y$. Each trial has one true force $\phi$, giving $(\phi,p\phi,-q\phi)$. | Reduced mass $1/(p+q)$. |
| Isolated collision, no force sensor | The ratio $r=x/y$. The true accelerations obey $-a_2=r a_1$. | Mass ratio. Scaling both masses together leaves every prediction unchanged. |

For the carts, write $S(x,y)$ for the joint cost summed over trials. The cost of a proposed finite total $M$ is

$$
Q(M)=\min_{0\le x\le M} S(x,M-x).
$$

The first trial fits the labelled masses $(1,2)$ exactly. Repeating it gives zero cost at $M=3$. Pairing it with the reversed readings gives positive cost there, because the second trial requires $(2,1)$. **The identical single-trial curves cannot tell us whether the two trials agree on the split.**

Even the separate curves for A and B can miss how the two forces vary together. With fixed independent isotropic sensors the missing quantity is $\sum_i F_i\cdot G_i$, the sum of the inner products of the two force readings in each trial. The [shared-acceleration proof](TwoBodyClaims.md) identifies precisely when that term matters.

The [other two experiments](CoupledBodyClaims.md) clarify the role of the apparatus. Reversing the second acceleration's sign in the force experiment reproduces the shared fit in inverse masses. Differencing the accelerations can hide disagreement, just as summing the forces can. In the collision, the change $(a_1,a_2)\mapsto(-a_2,a_1)$ is invertible. It gives a one-body fit for the ratio and retains both readings.

## How much does future use determine?

A direct measurement of the total adds the same cost $R(M)$ to every split of $M$. For this purpose $Q$ is enough. We can minimise $Q+R$ without returning to the split.

Can a different curve do the same job? Let $P$ be a candidate summary whose sets $\{M:P(M)\le b\}$ are closed for every budget $b$. Require $P+R$ to share **at least one best total** with the full calculation after every possible additional scalar measurement of the total, however strong. Then $P(M)=Q(M)+C$ for a single constant $C$. Requiring $P$ to have the same minimum cost as the original joint fit gives $C=0$.

Allow one more shared trial before the total measurement, and the same test can distinguish any two joint surfaces that differ by more than a constant. The scope of future use determines how much evidence must survive.

## Where Layer 2 begins

The evidence curve can be unique even when several masses tie for best fit. Choosing a single value or quoting a set with 95% coverage asks a further question. [Calibration](../definition/theorems/T91.md) can require the number of active measurements and which instruments produced them, even when the curve alone suffices for later fits.

The Lean proofs establish conditional results about costs and reuse. The [reporting question](../problems/O20.md) remains open. For the carts we can already give a precise answer. Keep the total curve to fit later measurements of the pair as a whole. Keep the joint surface to fit another push on the labelled carts.

## What still needs to be established

The Lean proofs show what follows from the assumptions. The examples below examine those assumptions on paper.

**What physically justifies the reveal requirements?** Keep the force observations and calibration fixed and change only the trajectory measurements. The [measured force](motivation/why_the_mass_entry_must_be_long_joint_measurement_d3.md#force-side-counterfactual) should stay fixed. The jointly fitted force may move. This motivates restricting what the first step can use. We still need a physical reason to charge the last sensor in squared noise units and to require a common fitted pair.

**Can agreement on cost replace agreement on the fit?** For a fixed instrument, agreement on cost alone is too weak. Take scalar readings, unit variances and $m=1$. Give the first squared correction weight $1/3$ and the last weight $1$. Then

$$
\min_u\left[\tfrac13(F-u)^2+(a-u)^2\right]
=\min_u\left[\tfrac13(a-u)^2+(F-u)^2\right]
=\tfrac14(F-a)^2.
$$

Both orders give half the usual cost. At $(F,a)=(1,0)$ they fit $u=1/4$ and $u=3/4$ respectively.

[T109 §§1–2](https://github.com/canvalidk/Mass-estimator-testor/blob/84416932381c5cf4bc010d3670f9a552ef829bf5/definition/theorems/T109.md) gives a different argument for independent, unrestricted channels. Allow both precisions to vary, keep the unopened sensor's precision hidden from the first step and require the cost of a fixed disagreement to diverge as both noise scales tend to zero. Under those assumptions the usual cost follows without assuming a common fit.

**How much depends on squared error?** The cost proof takes quadratic geometry as an input. The algebra works without a Gaussian sampling assumption. With absolute errors at $m=1$, every $u$ between $F$ and $a$ minimises $|F-u|+|a-u|$. Uniqueness of the fitted pair already fails. Whether a different loss still forces a unique cost rule is a separate question.

**How strong can a future measurement be?** Suppose every allowed $R$ varies by at most $B$ across totals. A total with $Q(M)>\min Q+B$ cannot win after one such reading. Doubling just the excess above that threshold preserves every winner and the original minimum. The two curves then agree on every best fit but can disagree about whether a particular total fits within a given correction budget.

**What would count as a scientific contribution?** [Total least squares](../definition/theorems/T73.md) and [profiling over a split](../definition/theorems/T74.md) are established methods. The originality check should compare the precise assumptions and conclusions of the reveal and reuse theorems with prior work. For a practical test, predict each cart's force at a known acceleration in a later trial, once from the joint surface and once from the two individual curves. Fix the prediction rule and error measure in advance. Does keeping the joint surface reduce the prediction error at realistic sensor precisions?
