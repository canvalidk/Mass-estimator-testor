# Why does the discrepancy get squared?

**E29 · Gaussian measurements · 16 December 2026** · [Overview](../../SUMMARY.md) · [Lean proofs](https://github.com/canvalidk/VD-mass-estimator-lean/tree/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian) · [Verification](#verification)

A force meter reads $1$ and an accelerometer reads $1$. Take independent Gaussian errors with unit standard deviations. Consider three accounts of the same observation.

| Account | True force | True acceleration | Mass |
| --- | ---: | ---: | ---: |
| A | 1 | 1 | 1 |
| B | 4 | 1 | 4 |
| C | 4 | 5 | 4/5 |

Every account satisfies Newton's law. Only the force prediction changes from A to B. Only the acceleration prediction changes from B to C. From A to C both change. **Can these three comparisons tell us how to score an error?**

For each pair there is one display that retains all the Gaussian information distinguishing those accounts. Suppose the difference between their scores must survive that replacement. With zero cost for a match, nonnegative costs and a unit charge for a one-standard-deviation miss, the square follows. If we ask only which account wins, a fourth-power scale can pass the same ranking tests.

| Start here | What the argument determines | What it asks of measurement |
| --- | --- | --- |
| [Three proposals](#1-three-proposals) | The scalar square and [cost differences between masses with correlated sensors](#3-from-two-predictions-to-the-mass-curve) | A sufficient scalar comparison preserves the score difference between the two proposals. |
| [Repeated gauges](#4-what-averaging-preserves) | First the ranking, then the [absolute cost of any finite history](#6-one-mass-and-many-pushes) | Independent scores combine using their two values alone. To fix the unit, numerical differences must survive averaging even when the gauges disagree. |
| [A counterexample](#7-what-a-fourth-power-can-still-do) | The same ranking can hide different strengths of evidence. | On the same observations a gap of $12$ becomes $4$. |

The standard mathematics is Gaussian sufficiency and least squares. The [Particle Data Group, §40.2.3, equations 40.19–20](https://pdg.lbl.gov/2023/reviews/rpp2023-rev-statistics.pdf#page=6) gives the familiar calculation from a likelihood to a cost. Here the unknown is how we score a discrepancy. The [earlier measurement argument, §8](../e29-measurement.md#8-why-square-the-corrections) gives the historical motivation and the question about irrelevant observations.

## 1. Three proposals

Keep one object, one common interval, one frame and a closed net force account. A proposed mass $m>0$ and signed acceleration $u$ predict $(mu,u)$. Each row of the table specifies **both**. Comparing A, B and C is a step before finding the best acceleration at each mass.

Let $S(H)$ be the score of proposal $H$ on this record. Lower is better. Write $f(r)$ for the score of an absolute scalar miss of $r$ standard deviations. Use the same $f$ across calibrated displays. Assume $f(0)=0$, $f(1)=1$ and nonnegativity. We have specified no formula for $f$ and no operation for combining the two meters.

| Comparison | Display | Observed | Two predictions | Standard deviation | Required score difference |
| --- | --- | ---: | ---: | ---: | --- |
| A to B | $F$ | 1 | 1, 4 | 1 | $S(B)-S(A)=f(3)$ |
| B to C | $a$ | 1 | 1, 5 | 1 | $S(C)-S(B)=f(4)$ |
| A to C | $3F+4a$ | 7 | 7, 32 | 5 | $S(C)-S(A)=f(5)$ |

The second line is revealing. The force meter misses **both** predictions by three. That miss remains on the record. May it alter how strongly the acceleration distinguishes B from C?

In the last line the display $4F-3a$ has the same prediction, $1$, under A and C. Its noise has zero covariance with that of $3F+4a$. Gaussianity makes the two noises independent. The transformation is invertible and the common display cancels from the likelihood ratio. This is what makes $3F+4a$ sufficient for **this pair**. It need not suffice for a different pair.

**The measurement premise** is that the difference of the two original scores equals the difference of the two scalar scores after this reduction. Gaussian algebra gives equality of the likelihood ratios. Interpreting the score difference as a quantity that must survive that replacement is an additional commitment.

Subtracting three numbers on one record now gives

$$
f(5)=S(C)-S(A)=[S(C)-S(B)]+[S(B)-S(A)]=f(4)+f(3).
$$

This addition comes from the use of one score for each fully specified account. There was no assumption that independent sensor costs add.

## 2. From one triangle to all errors

Replace the steps $3,4$ by arbitrary $x,y\ge0$. The predictions become $(1,1)$, $(1+x,1)$ and $(1+x,1+y)$. Their masses are $1$, $1+x$ and $(1+x)/(1+y)$, all positive. When $x=y$ the first and last accounts even have the same mass and different motions if $x>0$.

For a nonzero displacement the last display is $xF+ya$. Its predictions differ by $x^2+y^2$ and its standard deviation is $\sqrt{x^2+y^2}$. The reported value agrees with A. The all-zero case follows from $f(0)=0$. Hence

$$
f\!\left(\sqrt{x^2+y^2}\right)=f(x)+f(y).
$$

Set $g(p)=f(\sqrt p)$ on $p\ge0$. Then $g(p+q)=g(p)+g(q)$. Nonnegativity implies monotonicity, since increasing the input by $q$ contributes $g(q)\ge0$. Also $g(1)=1$.

Here finite repetition does real work. For each positive integer $n$, put $k=\lfloor np\rfloor$. Repeated addition gives $g(np)=n g(p)$ and $g(k)=k$. Thus

$$
k\le np<k+1,\qquad k\le n g(p)\le k+1.
$$

The absolute difference between $g(p)$ and $p$, if nonzero, would exceed $1/n$ for some finite $n$. Therefore $g(p)=p$ and **$f(r)=r^2$** for nonnegative $r$. This uses neither differentiability nor a continuity assumption.

Lean checks the [positive-mass proposals and the telescoping argument](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Compare.lean#L23-L56), [the calibrated scale](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Scale.lean#L40-L79) and [the derivation of the triangle from scalar comparisons](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Calibration.lean#L38-L70).

## 3. From two predictions to the mass curve

Let $z$ contain the observed coordinates, $h,k$ be distinct proposed means, $d=k-h$, and $\Sigma$ be the same known positive-definite covariance under both proposals. Define $B(v,w)=v^\top\Sigma^{-1}w$. The scalar display

$$
T(z)=B(d,z)
$$

has variance $B(d,d)$. Expand the two Gaussian log likelihoods. Their difference depends on $z$ only through $T(z)$, since

$$
\log\frac{L(k)}{L(h)}
  =B(d,z-h)-\tfrac12 B(d,d).
$$

The proposed pair and its calibration fix the display before we inspect the measurement. A display chosen for giving a large discrepancy on this record would require a different sampling argument.

For each proposal $j$ in the pair write $r_j=|B(d,z-j)|/\sqrt{B(d,d)}$. The [binary comparison premise](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Compare.lean#L68-L80) is

$$
S(k)-S(h)=f(r_k)-f(r_h).
$$

Use the same scalar scale as in the unit-gauge experiment. Section 2 fixes the right side, and expansion gives

$$
S(k)-S(h)=B(z-k,z-k)-B(z-h,z-h).
$$

So $S(h)=B(z-h,z-h)+c$ on the whole family of allowed proposals. The offset $c$ may depend on the record and calibration. It is the same for **every** proposal, including proposals at different masses. We needed comparisons only between physically allowed proposals. An exactly fitting prediction outside the Newtonian family was never needed.

To assign a cost to a mass we ask for the least score among its permitted motions. For unrestricted acceleration let $N_m=[I,-mI]$. Its kernel is the set of true pairs at mass $m$. The [general projection calculation](../e29-measurement.md#2-ask-the-questions-newton-can-answer-without-the-push) now gives

$$
\min_u S(mu,u)
=(F-ma)^\top(N_m\Sigma N_m^\top)^{-1}(F-ma)+c.
$$

The offset cancels from every comparison of masses. For a single independent force and acceleration pair the first term simplifies to $(F-ma)^2/(v_F+m^2v_a)$, with $v_F,v_a$ the two error variances. A claim about the absolute level would need a further convention. This calculation holds the covariance of the **original record** fixed. Fitting a new probability density separately to the mass-dependent residual would be a different calculation.

Lean checks the [display, its variance and the log ratio identity](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Covariance.lean#L17-L37), the [common offset and minimisation](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Compare.lean#L97-L128), and the [full result for correlated sensors](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Calibration.lean#L72-L92).

## 4. What averaging preserves

Here is a different route, starting from the suggestion to process a finite record one reading at a time. Begin with two gauges measuring the **same true quantity** $u$. Do not average different pushes merely because the mass persists.

Write $x,y$ for the reports and $p,q>0$ for their precisions, the reciprocals of their variances. The [update argument](../e29-update/README.md) uses the reciprocal standard deviation instead. Here the combined precision is $p+q$ and the weighted mean is $\bar z=(px+qy)/(p+q)$. The Gaussian identity is

$$
p(x-u)^2+q(y-u)^2
=(p+q)(\bar z-u)^2+\frac{pq}{p+q}(x-y)^2.
$$

The last term records the disagreement between the gauges. It has no $u$ in it. Consequently the log likelihood **difference** between any two proposed values survives averaging, even though the absolute discrepancy can change. The squares in this identity come from the declared [Gaussian model, L13](../../definition/premises.md). We still have to determine the estimator's scoring rule.

For example, four independent gauges of standard deviation one all read $1$. Against a prediction of zero these are four unit misses. Their mean reads $1$ with standard deviation $1/2$, a two-unit miss. This example compares four genuine observations with a summary of them. Copying a single observation four times would change nothing about its noise.

### Agreeing gauges determine an order

As before $f(r)$ scores the magnitude $r$ in standard deviations. Suppose we can combine two independent parts of a fully specified prediction using just their scores and one common operation $J$. An exact match has score zero and combining it with an attainable score leaves the latter unchanged. Both $f$ and $J$ are unknown.

Let the two gauges agree at $1$, with proposed true value zero. Require the combined score to agree with the score of their weighted mean. Thus

$$
J(f(\sqrt p),f(\sqrt q))=f(\sqrt{p+q}).
$$

This **single experimental design**, with arbitrary positive precisions, tests every pair of positive standardised magnitudes. The neutral cases cover zero. Write $g(p)=f(\sqrt p)$ again. Then $J(g(p),g(q))=g(p+q)$.

Suppose a completed calculation for $n-1$ errors has score $g(t)$ for $t$ the sum of their squares. A further standardised miss $r$ gives $J(g(r^2),g(t))=g(r^2+t)$. Starting with zero, every finite list of signed standardised errors therefore has score

$$
g\!\left(\sum_i r_i^2\right).
$$

If $f$ strictly increases, this fixes every comparison, including ties. We supplied no separate formula for $J$ and no associativity axiom. What does the work is the permission to combine independent parts **using only their two scores**. A procedure carrying additional information could behave differently. Being able to run the estimator on one fewer reading by itself supplies no such restriction.

See the [finite induction and ranking](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Rank.lean#L49-L76) and the [Gaussian factorisation](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Law.lean#L13-L32).

## 5. What disagreement adds

Now ask for the score difference between any two predictions to survive averaging. For agreeing gauges this includes §4 by taking the second prediction equal to the common report. For disagreeing gauges consider just two unit-variance reports $d,-d$ with $d\ge0$. Compare predictions $-t$ and $0$ with $t\ge0$.

| Record | Score at $-t$ | Score at $0$ |
| --- | ---: | ---: |
| Both reports | $g(2t^2+2d^2)$ | $g(2d^2)$ |
| Their mean, of variance $1/2$ | $g(2t^2)$ | $g(0)$ |

Taking a difference along each row and requiring equality gives

$$
g(2t^2+2d^2)-g(2d^2)=g(2t^2)-g(0).
$$

Both arguments range independently over the nonnegative reals. Since $g(0)=0$, this is exactly the additive equation of §2. Nonnegativity and $f(1)=1$ now give $f(r)=r^2$ and $J(s,t)=s+t$ on nonnegative scores. Strict monotonicity is no longer an input. The score of one specified scalar prediction equals minus twice its log likelihood relative to a perfect fit.

In Lean, [Meter](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Law.lean#L40-L80) states the premises, [the scale proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Scale.lean#L13-L38) uses just the symmetric experiment above, and [the converse](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Law.lean#L83-L101) shows that the requirements have a model.

## 6. One mass and many pushes

For a single force and acceleration pair with independent isotropic errors, use the same scalar rule on each error's calibrated norm. This is an explicit assumption for vectors. One proposal $u$ must account for both meters. By §5 its cost is now forced to be

$$
\frac{\lVert F-mu\rVert^2}{v_F}+\frac{\lVert a-u\rVert^2}{v_a}.
$$

Completing the square gives the unique fitted acceleration at fixed $m$,

$$
u_*=\frac{m v_a F+v_F a}{v_F+m^2 v_a}.
$$

For a finite history $Y$, suppose the errors from separate trials are independent and the true accelerations are unrestricted across trials. Each trial can attain its own minimum at the same mass. Conversely any one proposed history pays at least each such minimum in its respective trial. This proves that the least attainable score is

$$
K_Y(m)=\sum_{i\in Y}\frac{\lVert F_i-ma_i\rVert^2}{v_{F,i}+m^2v_{a,i}}.
$$

Here a least attainable score is the measurement question we asked. We never asked that two orders of revealing the sensors have a common optimiser. The [original proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/189d6e3b54e612e13a8f29911fb0b403f0d6ea8c/VDMass/Reveal.lean#L23-L31) starts with that condition and a squared last charge. The [Lean equivalence](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Newton.lean#L123-L148) is about the **curve selected** by the two descriptions. It does not identify their physical motivations.

If we stop at §4 with an increasing scale, the [finite-history comparison](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Newton.lean#L93-L110) still gives precisely the same mass ordering. Relabelling the score of the complete history differs from relabelling each trial separately and then adding.

## 7. What a fourth power can still do

Try $f(r)=r^4$ and let $J(s,t)=(\sqrt s+\sqrt t)^2$. This scores a whole record by the square of its sum of squared errors. It passes every agreeing-gauge test in §4 and preserves every ranking. Try unit-variance gauges reading $1,-1$.

| Information used | Score at $-1$ | Score at $0$ | Difference |
| --- | ---: | ---: | ---: |
| Both readings | 16 | 4 | 12 |
| Mean of zero, variance $1/2$ | 4 | 0 | 4 |

Both versions favour zero. The strength of that preference changes. This is the [Lean counterexample](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Example.lean#L11-L55). The [earlier sum of fourth powers](../e29-measurement.md#6-what-survives-if-we-decline-the-proposal) was a different rival that could even change the winner.

## 8. Which premise needs a defence?

The [finite progress argument](https://github.com/canvalidk/VD-docs/blob/74034fca7ded397e03772944a4966674bf3c58d5/inbox/e29-finite-progress.md#5-what-would-force-the-numerical-square) asked whether finishing one independent correction saves an amount we can state before seeing the other one. These two derivations replace that question with a concrete comparison.

> When B and C predict exactly the same force, should changing the force reading affect how strongly the acceleration distinguishes them?

Under the declared independent Gaussian model, their likelihood ratio cannot change. The remaining choice is whether the **difference of the scores assigned to fully specified proposals** is to carry that strength. A [meaningful substitution](https://github.com/canvalidk/VD-docs/blob/74034fca7ded397e03772944a4966674bf3c58d5/Theory/nobody_made_a_mistake/nobody_made_a_mistake_meaningful_substitutions.md#L140-L189) requires a reason why the two expressions answer the same question. Section 7 shows why preserving the winner leaves that choice open.

The [scalar update method](../e29-update/README.md) asks instead whether the fitted value and calibration suffice to price the *next* reading. Neither argument replaces the other. These are alternative measurement premises for review alongside [Stage A](../e29-path2-math.md). The instrument model, the decision to minimise over true motions, and the use of a common scale remain visible inputs. The proof does not select a reporting threshold, merge coupled trials as independent, change a reading count, or test Newton's law against rejection.

## Verification

The [proof modules](https://github.com/canvalidk/VD-mass-estimator-lean/tree/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian), [contract and axiom audit](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Audit.lean) and [verification script](https://github.com/canvalidk/VD-mass-estimator-lean/blob/91f1f22462b8cca864fb3d4ced0dfadd5173e924/E29/Gaussian/Verify.ps1) live in the Lean repository at [91f1f22](https://github.com/canvalidk/VD-mass-estimator-lean/commit/91f1f22462b8cca864fb3d4ced0dfadd5173e924). The [guide to the declarations](https://github.com/canvalidk/VD-mass-estimator-lean/blob/main/E29/Gaussian/README.md) maps them back to the sections here.

Lean verifies the real-number identities for the Gaussian log likelihood, the implications of the stated score conditions, the existence examples, the fourth-power counterexample and both mass results. The interpretation of a Gaussian instrument and the choice of what evidence must survive a substitution are mathematical and physical arguments for review. The general Layer 1 refactor is a separate project.
