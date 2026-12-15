# What the two-body proof teaches us about the one-body proof

*E28 · Clarifications for the Layer 1 rewrite · 15 December 2026*

Two carts accelerate together at 1 m/s² on Monday and again on Tuesday.
On Monday the net force readings are 1 N on cart A and 2 N on cart B.
On Tuesday they are reversed. Each day fits a total of 3 kg perfectly.
But the first fit gives cart A a mass of 1 kg and the second gives it
2 kg. If each cart kept its mass, **the two perfect fits cannot coexist**.

That is also the reason to keep a whole cost curve for one body. Each push
can have its own true acceleration. The body must have the same mass on both
days. If we keep only the cost of each day's best fit, we have thrown away
the information needed to tell whether the days agree.

The [existing overview](../docs/Layer1Overview.md) makes this point when it
reaches the carts. Move it to the first one-body calculation. Whenever we
minimise a cost, tell the reader **what may change, what must agree, and
which question we will still need to answer afterwards**.

The claim numbers below refer to the [original proof](../docs/Layer1Claims.md).
They identify where the explanation or proof should change. The
[three earlier E28 arguments](e28-layer1-one-body.md) supply details for
claims 3, 8 and 14. The Gaussian instruments stay in place.

## What to bring back into the one-body argument

### 1. Say what the apparatus can determine before fitting anything

**Opening and claim 1.** Keep the three exact possibilities for $F=ma$.
A compatible nonzero pair determines one positive mass. The pair of zero vectors permits
every positive mass. All other pairs permit none.

The [collision in claims 13–15](../docs/CoupledBodyClaims.md) makes the point
especially clear. With only two accelerations and opposite net forces,
$-a_2=(m_1/m_2)a_1$. The same exact calculation determines a ratio for compatible
nonzero data. Doubling both masses changes no prediction. What the slope means comes
from the experiment.

Then introduce the measured case. Keep the independently obtained readings
visible alongside any fitted pair. If the trajectory measurement changes,
the measured force can stay fixed while the jointly fitted force moves.
This [distinction in the original motivation][motivation] gives a physical
reason to consider changing one display. It leaves open how much to charge
for the change.

### 2. Separate finding the best correction from proving that the rule must use it

**Claims 2 and 3.** Borrow the order of the [shared-acceleration calculation,
claims 1–3](../docs/TwoBodyClaims.md). Fix the mass first. One proposed true
acceleration $u$ supplies both true readings $(mu,u)$. Complete the square
to show that the cost of any proposal is the least cost plus a positive
multiple of its squared distance from the best proposal.

This answers *which corrected pair is cheapest at this mass?* The next
question is *why must our measurement procedure charge that minimum?*
Leave the choice of mass until later. A unique corrected pair at every
mass can still leave several masses tied.

**At the start of the uniqueness proof**, keep the argument about
covering one display. Open the changed display last. Reuse
the old proposal. Its earlier charge is unchanged and cancels when we
compare the two costs. The new minimum can only improve on keeping that
proposal. The [one-body proof][oldcomparison] already does this inside
a calculation. The [three-sensor proof][route] gives the comparison a
step of its own. Bring that step out into the open before doing the algebra.

Now the two comparisons in [E28 §1](e28-layer1-one-body.md#1-change-just-one-display)
have a reason to be there. The **same proposal** must work for either
change. With different proposals even a rule charging zero everywhere
would pass the comparisons. Keep this example next to the assumption. The [existing example with weight one third](../docs/Layer1Overview.md#what-still-needs-to-be-established)
shows the related failure in the original opening orders, where the two
costs agree but the fits differ.

For a fixed proposal, the squared step cancels when comparing two bills.
The remaining linear terms for the two displays are equal and opposite
because the cheapest correction balances them. This explains why averaging
the two possible changes helps.
After the cost is known, E28's single replacement of the acceleration
identifies the proposal itself. Return to the opening orders at the end
to show that the ordinary charges work and to recover the earlier charge
where the fit reaches it. With correlated errors the last charge is
conditional. The common fit and the charge remain instrument assumptions.

### 3. Show why we add the costs before choosing a mass

**Claim 5, immediately before the sum over trials.** With unit sensor deviations, the
readings $(F,a)=(4,2)$ and $(2,4)$ fit perfectly at $2$ and $1/2$ kg
respectively. Adding their separate minimum costs gives zero. At a single
mass the combined cost is

$$
\frac{(4-2m)^2+(2-4m)^2}{1+m^2}
=4+\frac{16(m-1)^2}{1+m^2}.
$$

The least cost is **4 at 1 kg**. Those four units are the price of
requiring the body to keep its mass. In the cart example the same
requirement applies to the labelled split of a given total.

State the equality case here. Fitting two histories separately gives
the same minimum as fitting them together exactly when they share a best
mass. A tie is harmless if there is a common choice. This is the
[one-body persistence argument][persistence] and the
[two-cart result about a common split][split] in the same words.

Explain the history proof once. An empty history costs zero. For each
fixed past the sensor argument forces the next increment at every
candidate. Adding those increments gives the curve, even if the earlier
charges were allowed to depend on the past. The same reasoning later
applies to a mass pair or ratio. Order independence and the zero reading
follow immediately.

### 4. Give the two subtractions different jobs

**Claim 4. Return to the example after claim 5 and at claim 12.** First impose
the sensor conditions on the full correction. If the apparatus restricts
motion to a line, the reporting convention removes the cost of getting
both readings into the allowed space. Use the instrument metric for this
projection. When applying the sensor proof to a reported increment, put
the discarded term back first. Keep the discrepancy visible in the account
of what the instruments measured.

For example, take the preceding two trials on a horizontal track. Give
the first force one additional vertical component of 1, with independent
unit errors. At $m=1$ the three questions have different answers.

| Question | Cost | Reason |
| --- | ---: | --- |
| What must change to fit the raw readings? | 5 | Four horizontal units and one vertical unit. |
| What is the reported absolute cost for mass? | 4 | The vertical unit is required at every mass and is removed by the declared direction convention. |
| What extra cost does insisting on 1 kg incur? | 0 | One kilogram already gives the best joint fit. |

So the absolute cost can expose disagreement between trials even when the
rise above the minimum is zero. A budget of 3 fails for the reported
cost. Keeping only the rise would lose that answer. This connects
[the direction convention][floor] to the later proof about reuse.

### 5. Test a change of variables by asking whether we can undo it

**Claim 6.** Start with exchanging the two channels. We can recover both
readings, and we must exchange their uncertainties too. The slope becomes
reciprocal. The same argument covers the signed exchange in a collision
and the reversal of one acceleration for opposite net forces. Transform
the allowed pairs and the entire error metric, including its correlations.

Put one counterexample alongside this argument. If the acceleration is zero
and the two measured forces are $1$ and $-1$, summing them gives the
perfectly compatible pair $(0,0)$. The labelled readings still cost
something at every finite total. The [force sum][sum] loses information.
This explains why changes of units and coordinates preserve the fit while
replacing two displays by their sum can weaken it.

### 6. Explain what an endpoint remembers

**Claim 7.** In the independent isotropic example, at zero mass we can fit
the acceleration freely and pay for the force. In the limit of infinite
mass we can fit the force and pay for the acceleration. Start with these
two bills. Then prove continuity, attainment of a minimum and the
possibility of tied or endpoint winners.

The two-body lesson is to check whether the limiting description still
specifies the fit. With shared acceleration, the fraction of the total
belonging to the first cart can still matter as the total goes to infinity.
For example, with unit errors and $(a,F,G)=(0,1,0)$, fractions
$1/2$ and $1/3$ give [limiting costs of $1/2$ and $4/5$][corner].
Retain the fraction until the last minimisation. The analogous
problem occurs at zero reduced mass for opposite forces. Keep the fraction
calculation in those proofs.

### 7. Ask what the next measurement needs before counting numbers

**Claim 8.** Start with the distinction uncovered in the
[shared trials, claims 8–15](../docs/TwoBodyClaims.md). At fixed sensor
precisions six quantities determine the absolute joint cost and five
determine agreement of future winners. The one-body calculation has
the same distinction.

With a common known ratio of sensor deviations, put the readings in
noise units. Keep the two sums of squares and the sum of force–acceleration
inner products for absolute costs. For future winners only the **difference**
of the sums of squares and the inner product sum matter. Adding the same
amount to both sums of squares shifts every cost by one constant.

There is a quick way to see how a constant can arise. Pair the reading
$(4,2)$ with $(2,-4)$ in noise units. Their costs add to 20 at every
mass because the cross terms cancel. The pair changes every absolute
cost by 20 and leaves every future winner unchanged.

Use [E28 §2](e28-layer1-one-body.md#2-what-must-we-remember-for-the-next-push)
to show the converse. Two sufficiently strong swapped readings, tried
separately on the original history, recover those two numbers from the
winners. Keep the active count separate. The result concerns actual
histories with that common ratio. Claim 11 still needs its own argument
for an arbitrary proposed summary.

## What changes when we return to two bodies

### 8. Decide which readings are shared before combining the curves

**Claims 9 and 10.** At a specified split, ask whether each body can be
fitted separately. Adding two costs is justified when the compatible
choices are independent and the error metric has no cross terms between
bodies. Correlations within one body are allowed.

One accelerometer on two carts supplies **one** acceleration reading
and one correction to it. Two separate one-body fits could choose
different true accelerations and charge for the same display twice.
For equal and opposite net forces, the common quantity in a trial is the
true force. For each apparatus, write down its joint cost first.

Then ask the same budget question in each case. Is there **one allowed
split** and a set of trial fits that together cost at most the budget?
The least achievable cost at the proposed total answers this exactly.
Show that the minimum is attained, so a budget equal to that minimum
really permits a fit.

### 9. Make the next observation explicit in the reuse proof

**Claims 11 and 12.** Return to the carts. A new measurement of their
total charges every split of 3 kg the same amount. We may first keep
only the minimum cost at each total. A new trial with both carts
labelled may favour a different split. We then need the old cost of
that split too. This is why the two future-use tests ask different
questions.

Use the following order for the [winner argument][winners].

1. Pick a target mass. A nonzero reading that fits it exactly can be made
   stronger by scaling both displays together. The increase in the best
   cost cannot exceed the extra cost of insisting on the target, since
   the target remains available. As the reading strengthens, the increase
   approaches that extra cost. This is the same reasoning used to
   [recover the cost of a specified split][recover].
2. Explain why observing winners suffices. At each strength, reuse a
   common winner at a neighbouring strength to bound the change in both
   best costs. Reversing the comparison gives the other bound. Subdivision
   makes the bounds agree. The two best costs have increased equally.
3. Therefore the rises agree at every target. A constant is still
   invisible. Fix the level with the **minimum of the joint cost**.
   For independent fits this is the sum of the individual minima.

Keep the hypotheses beside the argument. For each budget, the set of masses
that the proposed summary admits must be closed. The test allows every scalar
reading, however strong, and requires only one common winner each time.
To compare whole joint costs up to a constant, the stronger test first
allows every further labelled trial and then every scalar reading of the
composite.

### 10. Put each consequence beside the step that explains it

| Original location | Change to the explanation |
| --- | --- |
| **Claim 13 · Winners and composition** | Every winning split gives a winning total, and every winning total has a winning split. Only in the independent case can we take all combinations of individual winners. Explain regrouping by minimising over the same allowed triples. Use channel exchange for reciprocal addition. Keep the flat companion example, which still restricts the first mass to be at most the total. |
| **Claim 14 · Exact data** | Use [E28 §3](e28-layer1-one-body.md#3-when-do-exact-readings-exclude-every-wrong-mass) after pooling. For exactly compatible isotropic histories, divergence of the cost of twice the truth is necessary and sufficient for uniform exclusion outside every fixed tolerance. The old improving-sensor condition follows as an example. Repeated exact readings at fixed precision give another. For independent total and reduced mass, both bodies must pass. No noisy-data consistency claim follows. |
| **Claim 15 · Boundary** | Return to completing the square, now over a constrained split. With quadratic mass costs centred at 1 and 3, unit variances and total 1, the free split assigns a negative mass. The allowed split $(0,1)$ costs 5. This [boundary example][boundary] needs quadratic costs in the masses. Gaussian sensor errors alone do not give that shape. |

## Which arguments the later chapters can reuse

| Experiment and existing claims | Use the earlier argument | What the reader still needs to see |
| --- | --- | --- |
| [Shared acceleration](../docs/TwoBodyClaims.md) 1–6, 11–12 | Fit one common proposal, apply the sensor comparison, add trials, then minimise over one split. | Three choices of last sensor give three terms whose sum vanishes. Show that step. Keep the mass fraction at infinite total. |
| [Shared acceleration](../docs/TwoBodyClaims.md) 7–10, 13–15 | Ask what can be recovered after a specified kind of future observation. | Two individual curves can lose the inner product of the two forces. Explain the difference between losing the labels and losing the way the forces vary together. |
| [Opposite net forces](../docs/CoupledBodyClaims.md) 1–12 | Reverse the second acceleration and work in inverse masses. Carry across the shared fit and the pooling and reuse proofs. | Justify opposite **net** forces. Transform the noise and the future measurement too. Explain the positive acceleration cross term, what differencing loses and the fraction at zero reduced mass. |
| [Isolated collision](../docs/CoupledBodyClaims.md) 13–15 | Apply the original one-body proof to the ordered pair $(-a_2,a_1)$. | Explain why only the ratio is identifiable and why both covariance cross terms survive the sign change. |

The budget proof constructs a split and fitted readings for each feasible
budget at finite total in the shared experiment, and at finite sum of inverse
masses in the opposite-force experiment. Continuity supplies the remaining
endpoint in each case.

## Sources and status

This inventory draws on the [VD joint-measurement argument][motivation],
the [tester overview][overview], [T109 on sensor order][t109], [T111 §1
on persistence][persistence], the [Lean proof map][lean] and the
[original E28 draft][e28]. The existing proofs establish the starting
results. E28's restatement, two-reading recovery and stronger limit
criterion are English arguments awaiting formalisation. This inventory
makes no change to the instrument assumptions, the estimator or Lean.

[motivation]: https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_why_mass_estimation/why_the_mass_entry_must_be_long_joint_measurement_d3.md#L277-L305
[overview]: https://github.com/canvalidk/Mass-estimator-testor/blob/b25d3fffd38c64072a981d3fca93e1a316fc162c/docs/Layer1Overview.md
[t109]: https://github.com/canvalidk/Mass-estimator-testor/blob/84416932381c5cf4bc010d3670f9a552ef829bf5/definition/theorems/T109.md
[persistence]: https://github.com/canvalidk/Mass-estimator-testor/blob/84416932381c5cf4bc010d3670f9a552ef829bf5/definition/theorems/T111.md#1-a-measurable-cost-of-persistence
[e28]: https://github.com/canvalidk/Mass-estimator-testor/blob/9767adcbfb898de1166907577e9d498092763f4a/explore/e28-layer1-one-body.md
[lean]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/README.md#proof-map
[route]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/ThreeSensors.lean#L62-L69
[oldcomparison]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Conditional.lean#L92-L112
[split]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/SharedTotal.lean#L116-L136
[floor]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Restricted.lean#L42-L77
[sum]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/SharedSum.lean#L154
[corner]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/SharedArc.lean#L187-L196
[winners]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Winners.lean#L20-L63
[recover]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/SharedRises.lean#L27-L50
[boundary]: https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Boundary.lean#L98-L118
