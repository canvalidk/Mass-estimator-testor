# Stage 1 · Why does Newtonian mechanics need a mass estimator?

Start with [TASK.md, opening and sections 1–4](TASK.md) for the uniqueness question and the logarithm analogy. Then follow the five **Read** selections below in order, stopping where indicated. The [full source collection](docs/motivation/README.md) is available for deeper study.

**Reading historical examples.** You will encounter a starting distribution $\pi$, a point and a law of mass. These describe one proposed output. [The output question remains open](problems/O20.md#the-item). The motivation below applies before choosing how to represent uncertainty.

Keep one question in view. **If two people agree on Newton's second law and have exactly the same measurements, what entitles them to give the same answer for mass?**

## 1. Try to recover a mass

For one body over a single interval in one inertial frame, suppose the reported net force is $(2,1)$ N and the reported acceleration is $(1,0)$ m/s². Work out the mass before continuing.

**Read 1** · [The problem, from the three rearrangements through the dot products](docs/motivation/mass_estimation_introduction_candidate_2026-09-06.md#1-the-problem), sections 1–4. Stop at section 5.

Three answers have the right units. Look at what each does to the measurements.

| Rule | Mass in kg | What the calculation does |
|---|---:|---|
| Project force onto acceleration | $2$ | Holding acceleration fixed, the compatible force becomes $(2,0)$. |
| Divide the lengths | $\sqrt{5}$ | Retains the measured lengths and discards the angle between the vectors. |
| Project acceleration onto force and invert the coefficient | $2.5$ | Holding force fixed, the compatible acceleration becomes $(0.8,0.4)$. |

All three rules recover the same mass on an exact nonzero pair pointing in the same direction. Their agreement there gives no reason to trust one channel more when both carry error. That is a decision a method has to justify.

The exact inverse has a clean mathematical description. List the positive scalars satisfying $\mathbf F=m\mathbf a$.

- If $\mathbf a\ne0$ and $\mathbf F$ is a positive multiple of it, the list has one member.
- If both vectors vanish, every positive mass works. The law holds and the pair identifies nothing about mass.
- Otherwise the list is empty. The exact values are incompatible with the relation.

Multiplying by a positive mass and dividing by it always work on their respective vector inputs. Recovering a unique mass requires a relation **between** the two inputs. For a nonzero acceleration in three dimensions, one component along the acceleration fixes the coefficient and two transverse components must vanish. Even in one dimension the sign and zero cases remain. Defining a symbol for vector division cannot supply those conditions.

## 2. Could the lab align the vectors first?

**Read 2** · [The two counterfactuals and why the residual must survive](docs/motivation/why_the_mass_entry_must_be_long_joint_measurement_d3.md#force-side-counterfactual), from the force-side counterfactual through section 4. Stop at section 5.

Imagine the lab changes only the tracked trajectory. The measured acceleration may change. A force measurement obtained from the same force sensors, calibration and force account as before should stay fixed. A joint estimate of force using both channels may move. Those last two quantities answer different questions.

Now cover the force display. With mass supplied, the trajectory must still let us predict force. A rule that requires the force direction before accepting the acceleration would have used part of the answer. Cover the trajectory instead and the same problem arises for predicting acceleration. This argument needs the predictive uses of the law. It allows correlated measurement errors.

A joint fit can use both measurements once both are available. Keep the observations, the separately obtained measurements with their uncertainties, and the jointly fitted values distinct. Since the fitted pair satisfies the law by construction, retain how much adjustment was required. The source discusses using discrepancies to diagnose a model. Here [Newton II is held true](rulings.md#r-2026-09-07-1--newton-ii-is-a-premise-of-the-investigation-no-rejection-gate-f-and-a-are-equal-information). The discrepancy tells us how much error the fit requires. An improbable trial still counts.

## 3. Why put the estimator in the definition?

**Read 3** · [The argument from practice and the possession argument](docs/motivation/theories_and_belief.md#5-the-argument-assembled), sections 5–6, then [the objections in section 8](docs/motivation/theories_and_belief.md#8-standing-objections-pressure-list). Pay particular attention to objections 1–3.

A physicist can supply missing judgement about noisy measurements. A reader handed only the equation cannot reproduce that judgement. The Valid Dictionary (VD) project asks what would have to be written down for another reader to carry out the same determination with the same evidence.

**F1 is a project commitment.** The procedure by which mass is obtained from evidence belongs to the meaning of inertial mass. If two procedures turn the same evidence into different mass determinations, later predictions can diverge even though both procedures print the same Newtonian equation. The operational result carries uncertainty. An exact $m$ still has a role inside the mathematics. For example, a simulation can fix $m$ and ask how often a reported range contains it. The observer receives the noisy readings. Giving the observer the simulated truth would change the problem.

The geometric argument in section 1 stands even for someone who regards inference as a separate statistical service. F1 takes the further step of making that service part of the account of mass. The [September ruling](rulings.md#r-2026-09-27-1--f1-the-estimator-is-the-definition-no-meta-mass-behind-the-readout) states that step.

## 4. Put a resting object on the bench

**Read 4** · [Can's spring and density argument in his own words](docs/motivation/why_mass_cannot_be_undefined_2026-09-29.md#7-his-words-29-sept-verbatim), section 7 only.

Suppose the instruments report zero net force and zero acceleration with positive uncertainties. A separate density and volume determination gives $5\pm0.5$ kg for the same object. What should happen when the two determinations meet?

The force and acceleration pair gives no reason to rule out the density result. If the first route returns an error that propagates through every later calculation, combining the two destroys usable evidence. So the first route has to return an answer. Where its readings exclude no mass, the answer is every mass.

This is why the project requires a defined response even to measured zeros. It does **not** follow that those readings identify a particular positive mass. Nor does the example select a starting distribution, a point convention or a confidence rule. The exact all-zero pair in section 1 describes a mathematical relation. The measured pair comes with positive error bounds and must be usable alongside other evidence.

**It also does not follow that the resting readings must leave the density result exactly as it was.** That was ruled in September, provisionally, and was [later replaced](rulings.md). A body at rest is a push of zero. Its readings are noise, they count like any other readings, and a rule is judged there by the [success condition](GOAL.md#0-short-form) and by nothing else. Older texts, the readings below among them, state the replaced condition under many names: a null or zero reading, 0/0, the identity of combination, Z, L20. [A body at rest](definition/body_at_rest.md) lists them and gives the history.

## 5. How far does that get us?

**Read 5** · [The existence audit, section 1](docs/motivation/existence_argument_audit_2026-10-29.md#1-three-claims-under-one-name), then [section 3, P1 and P2](docs/motivation/existence_argument_audit_2026-10-29.md#3-audit). Stop before P3. The October table discusses an earlier candidate, `ours30`. Some later summaries group existence and uniqueness under X3. Here the labels follow the audit.

| Claim | Standing |
|---|---|
| **X1 · Practice fills a gap.** Physicists have ways to proceed when the quotient fails. | Motivation. They may abstain or measure another way. A finite history of successes admits many extensions to unseen inputs. |
| **X2 · Uniqueness.** Once the commitments and legitimate inputs are fixed, can two admissible procedures give different results? | Open for the full problem. [F2](rulings.md#r-2026-09-xx-1--f2-uniqueness-is-the-stake-september-day-not-recorded) makes excluding such differences the research target. |
| **X3 · Existence.** Can any one procedure satisfy all the intended commitments together? | Working conjecture. A construction satisfying a subset settles existence only for that subset. |

A complete dictionary must tell its reader what to do. Two different dictionaries could each do that perfectly clearly. **Writing down one procedure settles what that text says. Proving uniqueness requires ruling out the alternatives.** This is why a method performing well in simulations cannot on its own close the project.

Why work under X3? Practice gives us a reason to look for a complete account. Assuming there is one makes a failed derivation useful. If two requirements conflict, exhibit the conflict and trace which premise introduced each requirement. A proof that they cannot coexist still stands. The task is to learn whether we have misstated what Newtonian measurement requires. For a concrete warning, [T78](definition/theorems/T78.md) gives a whole family of solutions to a restricted scalar problem. Existence there leaves uniqueness wide open.

When a choice appears, identify what forces it, what genuine information the experiment supplies, or which premise needs re-examination. For example, the number of vector pairs at each declared error bound is already computable from the measurement record. A preference for one of the projections in section 1 needs its own justification. Calling that preference an input would leave the original question unanswered.

**Where to go next.** [Stage 3 · How we reached the frontier](HOW_WE_GOT_HERE.md) follows the two arrows from section 1 through the successive fits, failures and exact one-body test. For the current commitments consult [the input definition](definition/type.md#input), [F1 and F2 in the premises](definition/premises.md#frame) and [the success condition in GOAL.md](GOAL.md#0-short-form). For the distinction between evidence and the range quoted from it, see [the December analysis of ranking and pooling](problems/O20.md#12-dec-2026-later-which-ranking-and-what-has-to-survive-pooling-codex-pressure). Historical examples in the readings explain how the question arose. Dated [rulings](rulings.md) govern the project's decisions.
