# What must an estimator remember?

**E29 · Layer 1 · 15 December 2026** · [E29 overview](../../SUMMARY.md) · [Lean proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean) · [Verification](#verification)

Two equally precise force meters read $0$ and $2$. In a second experiment they both read $1$. In both cases the fitted force is $1$ by symmetry. The same third meter now reads $4$ in both experiments. All three have unit standard deviation.

Does the disagreement already recorded in the first experiment change either the new fit or how much **extra** correction the third reading costs?

That question distinguishes two versions of updating. Both allow the next calculation to proceed without rereading the raw observations. The observations remain available for audit.

1. **Update from the whole answer.** The next step may use the old fit, old cost and calibrations. Many rules work. Some even choose different masses.
2. **Use the fit to price the next reading.** Given the same calibrations, histories with the same fit must give the same next fit and cost increment. We retain the old cost in the total. Its value has no other role in the next step.

Under version 2 and the assumptions in §1, **four displays suffice to force the squared discrepancy and both precision weights**. We can start with an unknown cost for a pair. We need no formula for a single sensor's charge, no differentiability, no assumption that averaging preserves evidence, and no probability law. The extra requirement about increments is the premise to scrutinise. Section 6 shows why order independence alone leaves the answer open.

## 1. What the update is allowed to read

Fix one signed scalar physical quantity. There can be several independent gauges of it in the same interval. A gauge carries a positive calibration $p=1/\sigma$ and a reading $x$. For a list $H$, let $d(H)$ be its list of calibrations, $u(H)$ its fitted value, and $C(H)$ its total discrepancy. Write $Hz$ for appending one calibrated reading.

We want the next reading to enter through two functions $U$ and $V$ such that

$$
u(Hz)=U(d(H),u(H),z),\qquad
C(Hz)=C(H)+V(d(H),u(H),z).
$$

The functions may use the count, order and every previous calibration. The increment $V$ may depend on the old fit. Crucially, it cannot consult the old numerical cost. In Lean we express this by comparing any two histories with the same calibrations and fit. They must yield identical updated fits and identical changes in cost when given the same new reading. Only the steps from two to three and from three to four displays enter the proof.

The [formal hypotheses](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L28-L52) impose the following additional conditions.

- Reordering the displays preserves the final fit and discrepancy.
- Translating both readings translates the pair fit by the same amount and leaves its cost alone. Reversing signs reverses the fit and preserves the cost.
- Agreeing pairs cost zero. Four zeros of calibrations $p,p,q,q$ cost zero.
- Two equally calibrated gauges cost $f(p(x-y))$ for one continuous function $f$. This says that the cost is the same on changing units. The conventional choice $f(1)=1/2$ fixes one numerical unit. The shape of $f$ is open.

The fit of any agreeing pair is its common value. For equal calibrations, reflection about the midpoint exchanges the two gauges. Hence the fit must be the midpoint. We have yet to determine what happens with unequal calibrations.

## 2. Four readings force the square

**What the update buys us.** Consider a pair $A$ and another pair $B$. Replace both readings of $A$ by its fitted value, retaining the same two calibrations. Call the result $A_0$. Its fit is unchanged and its bill is zero. Applying the update twice to append $B$ gives

$$
C(AB)-C(A)=C(A_0B)-C(A_0).
$$

Process $B$ first and use the same argument on it. We obtain

$$
C(AB)=C(A)+C(B)+C(A_0B_0).
$$

Both replacements preserve the number of gauges and their calibrations. No variance has been assigned to an average. Each replacement is a comparison of hypothetical records. The original readings remain available.

**An example with four unit gauges.** Try $-1,1,0,0$. The order changes which two readings we settle first.

| Pairing | Cost inside the pairs | Cost left after fitting both pairs |
| --- | --- | --- |
| $(-1,1)$ and $(0,0)$ | $f(2)$ | Both fits are zero, so nothing remains. |
| $(-1,0)$ and $(1,0)$ | $2f(1)$ | The fits are $-1/2$ and $1/2$. Pairing each negative half with a positive half costs another $2f(1)$. |

The total must be the same. Hence $f(2)=4f(1)$. A fourth-power rule already fails this test.

**Two orders.** Take four unit gauges reading $x,-x,y,-y$.

- Group $(x,-x)$ and $(y,-y)$. Both fits are zero, so the last term is zero. Total cost is $f(2x)+f(2y)$.
- Group $(x,y)$ and $(-x,-y)$. The two pair costs sum to $2f(x-y)$. The fits are $s=(x+y)/2$ and $-s$. The remaining four readings $s,s,-s,-s$ can be grouped into two opposite pairs, costing $2f(x+y)$.

They are the same four readings. Thus

$$
f(2x)+f(2y)=2f(x-y)+2f(x+y).
$$

Setting $y=0$ gives $f(2x)=4f(x)$. Substitution gives the parallelogram identity

$$
f(x+y)+f(x-y)=2f(x)+2f(y).
$$

Take $x=nt$ and $y=t$. Induction gives $f(nt)=n^2f(t)$ for integral $n$. This fixes the function on rationals, and continuity fixes it on the reals. Hence $f(t)=t^2/2$ in the chosen units. See [the four readings and the extension to real errors](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L72-L178).

## 3. The weights follow from the same comparison

Use calibrations $p,q$ and write $M=M_{p,q}(x,y)$ and $D=D_{p,q}(x,y)$ for the unknown mixed pair fit and cost. The four readings are now $x,-x$ with calibration $p$ and $y,-y$ with calibration $q$. Grouping by calibration gives $f(2px)+f(2qy)$. Grouping into the two mixed pairs gives $2D+f(2pM)+f(2qM)$. Therefore

$$
p^2x^2+q^2y^2 = D+(p^2+q^2)M^2.
$$

Run this identity again with $x+1,y+1$ and their negatives. The mixed fit becomes $M+1$ and $D$ stays fixed. [Subtraction determines $M$ and substitution determines $D$](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L180-L205).

$$
M=\frac{p^2x+q^2y}{p^2+q^2},\qquad
D=\frac{p^2q^2}{p^2+q^2}(x-y)^2.
$$

The [constructed example](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L235-L339) checks consistency. For any nonempty list use the weighted mean $M=\sum p_i^2x_i/\sum p_i^2$ and cost $\sum p_i^2(x_i-M)^2$. Lean proves that it satisfies the hypotheses. The uniqueness claim so far concerns the **pair**. We used longer lists to constrain the pair.

## 4. Where Newton enters

Fix a positive candidate $m$ for one body on one interval. Newton says $F^*=mu$ and $a^*=u$. Consequently the force meter expressed as $F/m$ and the accelerometer $a$ address the same unknown $u$. Take their calibrations to be $m/\sigma_F$ and $1/\sigma_a$. Apply the **same scalar rule** to those gauges. Then

$$
u_*=\frac{m\sigma_a^2F+\sigma_F^2a}{\sigma_F^2+m^2\sigma_a^2},
\qquad
K(m)=\frac{(F-ma)^2}{\sigma_F^2+m^2\sigma_a^2}.
$$

[Model.newton](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L208-L233) equates these to the original Lean definitions. Those definitions enter when identifying the result. The proof of the scalar pair formula uses none of their optimisation theorems.

This transfer assumes the apparatus can be extended by independent gauges for the same push, and that a force reading converted to acceleration has the same standing as a direct gauge of that calibration. The paired measurements have to belong to this larger family even if we actually open only two. The earlier [test using a co-timed third display](https://github.com/canvalidk/Mass-estimator-testor/blob/924e5549f880e71a2f619fba9ac1a10c21d3917c/explore/e29-measurement.md#5-can-we-test-agreement-on-a-fit-without-seeing-it) motivates this question.

As an additional mathematical limit, holding one reading at $u$ and taking its uncertainty to zero gives $(x-u)^2/\sigma_x^2$ for the other. Interpreting this as the standalone correction to a prescribed value requires accepting the ideal-reference limit. The pair theorem itself uses only positive uncertainties.

## 5. One mass across different pushes

A new trial can have a new acceleration. The previous argument about a common value applies **within** a trial. For the raw cost at fixed $m$ we test a separate extension of the same idea.

Assume zero empty cost, the pair answer on one trial, order independence, and zero extra cost for a completely compatible new trial. Allow the next increment to see the whole list of old calibrations and fitted pushes. Two histories agreeing on that list must have the same increment. This is an additional requirement on how evidence from separate trials combines.

Replace each old trial by the compatible readings $(mu_i^*,u_i^*)$ at its own fitted push. The replacement preserves everything available to the next increment. All replacements cost zero. By processing the new trial first, then all those compatible trials, the increment is just the new trial's standalone cost. Induction forces

$$
K_H(m)=\sum_{i\in H}\frac{(F_i-ma_i)^2}{\sigma_{F,i}^2+m^2\sigma_{a,i}^2}.
$$

[History.unique](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L341-L426) includes existence and uniqueness. The implemented rule can simply add the new row to the previous curve. The premise used to prove this allows access to a growing list of fits. The separate reading count is still available. Everything here precedes subtracting a minimum over masses, making a quotation, or deciding how much a disagreement matters to confidence.

## 6. Why ordinary updating falls short

**Same push.** Start with the constructed weighted fit and cost $C$. Keep that fit and display $B=2C^2$. This alternative has the same calibration at unit separation, the same symmetries and the same zero agreements. It updates perfectly from the whole previous answer. Recover $C=\sqrt{B/2}$, perform the usual update and recode.

For the opening example the old costs $C$ are $2$ and $0$. After adding $4$ they are $8$ and $6$. Each increment is $6$. On the alternative scale the increments are $120$ and $72$. The prior fit and calibrations are identical. The update condition is therefore a real restriction on how a numerical contribution is measured.

**Different pushes.** There is a stronger objection than recoding. Start with the very same singleton $K_i(m)$ and update from zero by

$$
B_{\mathrm{new}}(m)=\sqrt{B_{\mathrm{old}}(m)^2+K_i(m)^2}.
$$

It works in any order, can discard the old observations, and gives a compatible trial zero increment. Take unit scales and two trials $(5,1),(5,7)$.

| Candidate mass | Ordinary sum | Alternative |
| --- | ---: | ---: |
| $1$ | $10$ | $\sqrt{68}\approx 8.246$ |
| $6/5$ | $650/61\approx 10.656$ | $\sqrt{213842}/61\approx 7.581$ |

The ordinary sum is $10+40(m-1)^2/(1+m^2)$, uniquely minimised at $1$. The alternative prefers $6/5$ to $1$. [Rival](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean#L428-L466) checks the online recurrence, singleton agreement, identity for the ordinary sum and strict reversal. The example adapts the [E29 history alternative](https://github.com/canvalidk/Mass-estimator-testor/blob/924e5549f880e71a2f619fba9ac1a10c21d3917c/explore/e29-measurement.md#6-what-survives-if-we-decline-the-proposal).

## 7. What remains to justify

The [VD motivation, §§15–16](https://github.com/canvalidk/VD-docs/blob/74034fca7ded397e03772944a4966674bf3c58d5/Newton-analysis/_note_why_mass_estimation/why_inertial_mass_must_be_estimated.md#L821-L855) establishes why empirical mass requires estimation. The [finite progress argument](https://github.com/canvalidk/VD-docs/blob/74034fca7ded397e03772944a4966674bf3c58d5/inbox/e29-finite-progress.md#5-what-would-force-the-numerical-square) left the numerical saving open. The update condition here specifies one way to close that gap.

With a fixed common prediction and independent Gaussian errors of known size, the difference of two equally precise readings has mean zero and is independent of their midpoint. That gives a physical reason to put the difference aside when predicting the next display. The further question is whether that difference can change the **price** assigned to learning the next display. Declarative replay requires equal results from equal admissible inputs. It still takes a measurement argument to decide which inputs are admissible.

The original [two-order proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/189d6e3b54e612e13a8f29911fb0b403f0d6ea8c/VDMass/Reveal.lean#L23-L31) starts with a squared last charge. Here that formula is absent from the hypotheses. The replacement is a restriction on which parts of a completed result the next calculation may consult. Neither a universal consequence of Newton nor an equivalence between these two sets of hypotheses has been established.

**Limits.** The proof covers scalar, independent, positively calibrated gauges, an unrestricted signed acceleration, and free trials sharing one positive mass. It makes no claim for correlated errors, restricted directions, jointly constrained pushes, or vector readings split across axes. The standard forward calculation is related to [pairwise variance updates](https://researchportal.hkust.edu.hk/en/publications/updating-formulae-and-a-pairwise-algorithm-for-computing-sample-v/). The question here runs in reverse, asking when consistent updating determines that calculation.

## Verification

The links to the Lean statements are pinned to [`f83dc7d`](https://github.com/canvalidk/VD-mass-estimator-lean/commit/f83dc7d563436a298b81d7ea814d3196a916237a). The [E29 Lean module](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Update.lean) and its [audit](https://github.com/canvalidk/VD-mass-estimator-lean/blob/f83dc7d563436a298b81d7ea814d3196a916237a/E29/Audit.lean) are isolated from the default library. The audit expands the history formula and checks its equivalence to the assumptions for a given scalar model. It checks the permitted axioms for the contract and every named theorem in the module. [Build and replay instructions](https://github.com/canvalidk/VD-mass-estimator-lean/blob/main/E29/README.md) are in the Lean repo.

The Lean results include existence of a model, the pair fit and cost, identification with `VDMass.Instrument.fitted` and `VDMass.Instrument.K`, the free-history theorem and the reversal in §6. The ideal-reference limit, the same-push recoding example and the physical motivation are mathematical commentary. The general Stage B rewrite remains separate.
