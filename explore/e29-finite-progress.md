# What remains after settling one prediction?

**E29 · Layer 1 · 15 December 2026 · Argument for review**

Suppose a force meter reads $19$ and an accelerometer reads $2$. Their errors are independent centred Gaussians with unit standard deviations. At mass $2$, try a true acceleration of $7$. Newton predicts $(14,7)$, so the errors are $(5,-5)$. Increasing the proposed acceleration to $8$ gives errors $(3,-6)$.

One display is now **further** from its prediction. Why should we prefer the second explanation? Because we have settled a question about the motion exactly, while leaving the independent discrepancy with Newton untouched. The important word is *settled*. We need to say what entitles us to regard that question as finished.

**Conditional result.** For one scalar force and acceleration pair, the progress principle below selects the usual fitted acceleration at each mass. Applied in both directions for every positive mass, it also orders unequal standardised error lengths. With continuity it gives exactly the mass ranking of

$$
K(m)=\frac{(F-ma)^2}{\sigma_F^2+m^2\sigma_a^2}.
$$

The ranking still allows every strictly increasing recoding of $K$. This takes a weaker starting point than the [argument from numerical differences](e29-measurement.md#8-why-square-the-corrections). The standard mathematics is orthogonal monotonicity, as in [Gudder and Strawther (1975), Theorem 3.1](https://msp.org/pjm/1975/58-2/pjm-v58-n2-p14-s.pdf#page=6). The question for VD is which comparisons the theory entitles us to make.

## 1. From finite prediction to a claim about what remains

Can's starting point is that we must be able to make a prediction at least once before testing it against observation. We have finite information and must be able to finish the calculation to the accuracy the test requires. If we claim to have dealt with part of the question, what have we removed from the work still to be done?

There are two claims here. A finite procedure may temporarily create more work. Even on a pair of rational readings, both the sum of squares and the sum of fourth powers take only finitely many operations. Termination alone cannot choose between them.

The stronger suggestion is to look at **completed parts of a prediction**. Fix the proposed history, including the push, before asking how much correction the observations require. Suppose the instrument gives two independent questions $A,B$ with discrepancies $s,t$. Compare two possible records in the same apparatus.

| Record | What has to be settled at the start? | What remains once $A$ agrees? |
| --- | --- | --- |
| $(0,t)$ | $B$ alone | $B$ with discrepancy $t$ |
| $(s,t)$ with $s\ne0$ | $A$ and $B$ | $B$ with discrepancy $t$ |

The claim that the two entries in the last column mean the same thing is the step to examine. Here is the reasoning behind it.

1. **Independence.** At this fixed proposal, learning the error on $A$ leaves the prediction and error law for $B$ unchanged.
2. **What counts as finished.** Assume that settling $A$ leaves precisely the correction question about $B$ that we would have faced had $A$ agreed from the start. An already agreeing $A$ requires no further work. This is a measurement premise.
3. **Declarative substitution.** Once those remaining questions have the same declared inputs and meaning, they must have the same answer. The order of calculation supplies no further observation.
4. **Progress.** Assume the quantity $C$ we use to rank corrections measures what remains in this sense. Settling a nonzero independent discrepancy strictly reduces it.

Together these give

$$
C(s,t)>C(0,t)\qquad(s\ne0).
$$

Here $C(s,t)$ is shorthand for the cost on the original apparatus of the record with those two discrepancies. The meter labels stay fixed. The original readings stay on the witness sheet. We are comparing what would remain to correct, and we can test the comparison on two hypothetical records.

The [replay argument](../docs/motivation/witness_sheets_and_declarative_programs_2026-11-21.md#43-the-legality-invariant--and-what-its-failures-diagnose) supports step 3. The entries [define what follows from the sheet](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Theory/witness_sheets/witness_sheets.md#L145-L171), and a [meaningful substitution](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Theory/nobody_made_a_mistake/nobody_made_a_mistake_meaningful_substitutions.md#L140-L189) makes a claim of equivalence that still needs justification. Replay alone permits an entry to consult both original meter errors in every calculation. It cannot establish step 2 or tell us that the evidential cost must measure progress as in step 4.

Crucially, we never asked **how much** settling $A$ saves. The saving may depend on $t$.

## 2. Which parts can Newton separate?

Keep one body, one interval and one inertial frame. At mass $m>0$ and any proposed true acceleration $u\in\mathbb R$, the predicted readings are $(mu,u)$. Take independent centred Gaussian errors with known positive standard deviations, the diagonal case of [L13](../definition/premises.md). Write the errors in their own standard deviations and set

$$
e=(x,y)=\left(\frac{F-mu}{\sigma_F},\frac{a-u}{\sigma_a}\right),
\qquad k=\frac{m\sigma_a}{\sigma_F}.
$$

For this apparatus assume the same cost $C(e)$ for the same error at every proposal, with $C(0)=0$. This lets us compare errors across choices of $m,u$. At this point the cost may distinguish the force and acceleration axes.

Newton gives two particular scalar questions.

$$
U=\frac{kx+y}{\sqrt{1+k^2}},\qquad
V=\frac{x-ky}{\sqrt{1+k^2}}
  =\frac{F-ma}{\sqrt{\sigma_F^2+m^2\sigma_a^2}}.
$$

- **Motion.** Changing $u$ moves the predicted pair along $(k,1)$ in these units. The discrepancy along that line is $U$.
- **Balance.** Newton predicts zero for $F^*-ma^*$ at every $u$. Its standardised miss $V$ is unchanged by any adjustment of $u$.

The directions $(k,1)$ and $(1,-k)$ are perpendicular. The two errors have unit variance and zero covariance, so the Gaussian model makes them independent at a fixed proposal. Either pair of coordinates determines the other. These are two questions about the same reading, with no extra observation or change of count.

**The key extension of step 2** is to allow these calculated questions to be settled separately, just as the two original independent displays can be. Their statistical independence is a consequence of the model. Their standing as separately completable parts of the correction is the issue for the theory.

## 3. Settling motion already fixes the fit

At fixed $m$ the unique $u$ giving $U=0$ is

$$
u_*=\frac{m\sigma_a^2 F+\sigma_F^2 a}{\sigma_F^2+m^2\sigma_a^2}.
$$

For every other $u$, the discrepancy $V$ is exactly the same and $U$ is nonzero. Settling $U$ at that proposal leaves the error vector obtained by deleting its component along $(k,1)$. The same vector occurs on the **original observations** at proposal $u_*$. Because the cost depends only on the error and calibration, strict progress makes $u_*$ the unique minimum. This step needs only the right to settle motion first.

Return to the opening example. The motion display $2F+a$ reads $40$. Newton predicts $5u$, so changing $u$ from $7$ to $8$ settles it. The balance display $F-2a$ reads $15$ and Newton predicts zero throughout. The errors decompose as

$$
(5,-5)=(2,1)+(3,-6),\qquad (2,1)\cdot(3,-6)=0.
$$

| Cost on the original meters | Before | After settling motion |
| --- | ---: | ---: |
| $x^2+y^2$ | $50$ | $45$ |
| $x^4+y^4$ | $1250$ | $1377$ |
| $(x^2+y^2)^2$ | $2500$ | $2025$ |

The sum of fourth powers says that settling motion made matters worse. It is finite, deterministic and replayable. What rules it out here is the requirement that settling this particular independent Newtonian question counts as progress. The last row passes.

## 4. Settling either part orders the masses

Now allow either $U$ or $V$ to be settled first at a **fully specified** proposal. Settling $V$ is a hypothetical correction to the record. Changing $u$ cannot accomplish it.

As $m$ ranges over the positive masses, $k$ ranges over all positive numbers. The motion lines have every positive slope and the balance lines every negative slope. The two raw gauges supply the axes. Thus every perpendicular splitting of the error plane occurs. Using the same $C$ across proposals is essential here. It gives

$$
C(v+w)>C(v)\qquad\text{whenever }v\perp w,\quad w\ne0.
$$

This is strict orthogonal monotonicity. It compares a vector with its projection onto any line. No rotational symmetry of the cost was assumed.

**Why finite comparisons suffice for unequal lengths.** Here is the plane geometry behind [Theorem 3.1](https://msp.org/pjm/1975/58-2/pjm-v58-n2-p14-s.pdf#page=6). Start with a vector of length $r$ and aim at a shorter vector of length $s>0$ at angle $\theta$ from it. Project successively onto lines that turn through $\theta/n$ at each step. For sufficiently large $n$ the resulting vector points in the desired direction and has length

$$
r_n=r\cos^n(\theta/n)\longrightarrow r.
$$

Choose a finite $n$ with $r_n>s$. Project once onto a line making angle $\alpha$ with the target and once back, choosing $\cos^2\alpha=s/r_n$. This lands exactly on the shorter vector. Each projection can only reduce the cost, strictly whenever it removes a nonzero component. At least one must do so. A projection onto the perpendicular line handles $s=0$.

Each step compares two possible records. The chain uses transitivity of the same ranking across those comparisons. It never asks an observer to extract fresh information from a reading already processed.

**Equal lengths.** Assume $C$ is continuous in the calibrated errors. Approach either vector by slightly shorter vectors in its own direction and use the preceding comparison in both directions. Equal lengths must tie. Continuity is used here, separately from the claim that an individual calculation finishes.

Consequently there is a strictly increasing function $\phi$ with $\phi(0)=0$ such that

$$
C(e)=\phi(x^2+y^2),\qquad
\min_u C(e)=\phi(V^2)=\phi\!\left(\frac{(F-ma)^2}{\sigma_F^2+m^2\sigma_a^2}\right).
$$

This gives the same ordering, including ties, as the [one-body calculation](e29-measurement.md#what-has-just-been-selected). It compares every pair of positive candidate masses whether or not the best value is attained in the open domain.

## 5. What would force the numerical square?

Consider the last row of the table. It strictly rewards every nontrivial projection. Yet settling a component $s$ beside a perpendicular component $t$ saves

$$
(s^2+t^2)^2-t^4=s^4+2s^2t^2.
$$

The question left to answer can be independent of $s$ even when the numerical saving depends on $t$. **Knowing what remains and assigning a separate numerical amount to what was finished are different commitments.**

If we also require that the saving for settling $s$ be independent of $t$, evaluate it at $t=0$. On writing $p=s^2$ and $q=t^2$ we obtain

$$
\phi(p+q)-\phi(q)=\phi(p),\qquad p,q\ge0.
$$

An increasing additive function is linear. Its value at one fixes its values on nonnegative rationals, and rational bounds fix every real value in between. A unit charge for a one-standard-deviation miss gives $\phi(p)=p$. The [earlier argument from evidence](e29-measurement.md#a-conditional-argument-for-the-square) considers a reason to require that stronger equality.

**Scope.** This is one scalar pair with independent errors and unrestricted acceleration. The coverage of all lines in §4 needs a fresh argument for correlated gauges, vectors or coupled histories. Applying a recoding separately to each trial and then adding can change the mass ranking. Nothing here licenses that pooling rule, selects a reported set or turns a discrepancy into rejection of Newton's law.

**The open question for VD.** Once the proposed motion accounts exactly for $2F+a$, what further correction can that display demand while we deal with $F-2a$? If the theory says it is finished for this purpose, and finishing a genuine part must reduce the correction still owed, the fit follows. To get the numerical scale as well, we still owe a reason why the amount saved by finishing it can be stated before we know the other discrepancy.
