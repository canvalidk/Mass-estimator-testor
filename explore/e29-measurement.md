# What would Newton have to predict wrongly?

**E29 · First pass on the measurement premises · 15 December 2026**

A force meter reads $4$. An accelerometer reads $2$. Both have unit standard deviation, with independent errors. Try mass $1$. Newton says that the true force and acceleration must have equal numerical values in these units. He does not say what their common value is. Yet he makes one prediction that needs no knowledge of the push at all.

$$
F^*-a^*=0.
$$

The measured difference is $2$, with standard deviation $\sqrt{2}$. The measured difference departs from the prediction by $\sqrt{2}$ standard deviations. **Could we explain that miss by correcting both displays so that no scalar linear reading computed from them needs a larger correction in units of its own standard deviation?**

Yes. Try $(3,3)$. Any scalar linear reading with coefficients $s,t$ changes by $s-t$ and has standard deviation $\sqrt{s^2+t^2}$. Cauchy–Schwarz gives $|s-t|\le\sqrt{2}\sqrt{s^2+t^2}$. The original prediction already required the entire allowance. Equality in Cauchy–Schwarz leaves just this corrected pair at that allowance.

The striking fact is that the same argument works for an entire history. **The largest standardised miss among the predictions that eliminate the unknown pushes is exactly the smallest allowance that permits one Newtonian account of every display.** Squaring that number gives the full Layer 1 correction. We can get there without an opening order, an assumed common minimiser, a rule for adding trial costs, or a distribution of pushes.

What remains to justify is *why this particular question should govern measurement*. Section 2 reduces that question to whether a part of the record that agrees exactly may be put aside. Section 3 draws out the consequences. Sections 4–6 test the premises against experiments that distinguish them. This is a proposed argument for review. No ruling, estimator or reporting rule changes here.

## 1. What the original argument buys us

**Keep the address.** One material object, one interval, one inertial frame and one closed account of net force. Write $u$ for the true average acceleration in that interval. At candidate mass $m>0$, one account supplies $(mu,u)$. Three claims need separating.

1. The body had one acceleration on that interval.
2. Every proposed explanation must use that same acceleration in all occurrences within the explanation.
3. Two procedures applied to noisy observations must select the same explanation.

The first two follow from the physical address and ordinary substitution of a variable. The third requires an argument. There are many assignments to the variable. The fact that only one history happened does not identify it from noisy testimony.

**Keep the predictive uses.** With the force display unavailable, $mu$ can predict force from the acceleration side. With the trajectory unavailable, the force side can predict acceleration. Requiring both readings to be pre-aligned would make a predictor depend on the answer it is supposed to supply. For example, fixing the force observations while changing the tracked trajectory must leave the independently obtained force unchanged. The force in a joint fit can move. This is the [two-horn argument](../docs/motivation/why_reconciliation_cannot_be_upstream_of_E10.md) with the predictive qualification of the [chain audit, S4–S8](../docs/motivation/what_forces_the_chain_to_the_estimator.md#2-the-spine-classified).

This explains **blindness** precisely. If an earlier bill for a *fixed proposal* is already a result computed from the visible testimony, fixed design and past, then two sheets agreeing there give the same bill. This follows by substitution. A cached descendant of the hidden reading would violate that input boundary. The instrument's covariance can already be known. Predictive independence neither implies independent errors nor requires a solver to issue an earlier bill at all.

**Keep the evidence.** The [joint measurement argument, §§2–4](../docs/motivation/why_the_mass_entry_must_be_long_joint_measurement_d3.md#23-joint-newton-ii-constrained-estimate) asks for the original measurements, fitted values, corrections and provenance. A fitted pair satisfies Newton by construction. Checking only that pair would hide the very discrepancy we needed to assess. A stored fit is a [derived result](../docs/motivation/witness_sheets_and_declarative_programs_2026-11-21.md#61-the-e10-hazard-scene-append-vs-derived-cache-write-back). Reading it twice supplies no new evidence.

The [witness-sheet argument on replay](../docs/motivation/witness_sheets_and_declarative_programs_2026-11-21.md#43-the-legality-invariant--and-what-its-failures-diagnose) requires the same public answer on the same completed testimony when only evaluation order changes. If a fitted pair is a public answer at **each candidate** and must actually attain that procedure's reported threshold, replay requires a common attaining pair. A common number or a separately computed public pair could conceal disagreement between the optimisers. If the output is a number alone, replay of the number does not constrain private witnesses. Even a public fit at the winning mass leaves the other candidates open. Section 5 gives a single yes/no question that can expose private disagreement.

These are reasons to keep and interrogate the discrepancy. As the [foundational discussion of factorisation](../docs/motivation/theories_and_belief.md#8-standing-objections-pressure-list) and [existence audit](../docs/motivation/existence_argument_audit_2026-10-29.md#1-three-claims-under-one-name) warn, specifying one deterministic implementation and proving that all admissible implementations agree are separate tasks.

## 2. Ask the questions Newton can answer without the push

Consider a candidate $m$ and unrestricted motion. For any direction $b$, the two predictive uses of Newton II say that the difference

$$
b^\top F^*-m b^\top a^*
$$

must be zero. Conversely if $s^\top F^*+t^\top a^*=0$ for every push $u$, then $(ms+t)^\top u=0$ for every $u$, hence $t=-ms$. This exhausts the linear predictions of zero at this candidate. The reverse prediction $a^*-F^*/m=0$ gives exactly the same checks in different units. Counting both as independent evidence would double count.

Let $z=(F,a)$ with a declared positive-definite error covariance $\Sigma$. Put $N=[I,-mI]$, $r=Nz$ and $V=N\Sigma N^\top$. The signed error of the check in direction $b$ has variance $b^\top V b$. This follows by bilinearity of covariance, the linear case of [uncertainty propagation](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty). No loss function enters. The coefficients must carry the units that make the sum meaningful.

Now ask, for every radius $R\ge0$,

> Does any linear prediction of zero made by this candidate miss by more than $R$ of its own declared standard deviations?

This is a question about **the observed testimony**. A mass used to formulate a prediction is a hypothetical input. The derived differences are never fed back as fresh observations. The checks are generally highly correlated. We take their largest miss and never count how many fail.

### A theorem about the order of the quantifiers

The following works for any fixed Newtonian configuration whose allowed true readings form a linear space $S=\ker N$. Use independent equations for the rows of $N$ and write $r=Nz$, $V=N\Sigma N^\top$ as above. Separate two ways of answering the question.

- For **each** scalar linear reading $l^\top z$, can we find **some** compatible assignment $h_l\in S$ with $|l^\top(z-h_l)|\le R\sqrt{l^\top\Sigma l}$?
- Is there **one** compatible assignment $h\in S$ for which that inequality holds for **every** $l$?

The second implies the first by using the same assignment. **Here the first implies the second too.** This is special to the geometry. Logic alone does not allow an exchange of these quantifiers.

**Proof.** If $l$ does not annihilate $S$, its restriction to $S$ is onto the real line. We can match that one reading exactly. The only constraints in the first question therefore come from $l=N^\top b$. They require

$$
|b^\top r|\le R\sqrt{b^\top Vb}\qquad\text{for all } b.
\tag{1}
$$

Since $N$ has full row rank, $V$ is positive definite. Cauchy–Schwarz applied to $V^{1/2}b$ and $V^{-1/2}r$ shows that the smallest $R$ is

$$
R_*=\sup_{b\ne0}\frac{|b^\top r|}{\sqrt{b^\top Vb}}
=\sqrt{r^\top V^{-1}r}.
\tag{2}
$$

For $r\ne0$, the check $b_*=V^{-1}r$ attains the bound. For $r=0$ the answer is zero. If there are no constraints take $R_*=0$.

Construct **one** correction and one compatible account,

$$
e_*=\Sigma N^\top V^{-1}r,\qquad h_*=z-e_* .
$$

Indeed $Ne_*=r$, so $h_*\in S$. For every $l$, Cauchy–Schwarz gives

$$
|l^\top e_*|\le\sqrt{l^\top\Sigma l}\sqrt{e_*^\top\Sigma^{-1}e_*}
=R_*\sqrt{l^\top\Sigma l}.
$$

This supplies the same witness for all scalar questions. Any other compatible correction $e$ has $N(e-e_*)=0$, so $e_*^\top\Sigma^{-1}(e-e_*)=0$. Its worst scalar correction squared is

$$
\sup_{l\ne0}\frac{(l^\top e)^2}{l^\top\Sigma l}
=e^\top\Sigma^{-1}e
=R_*^2+(e-e_*)^\top\Sigma^{-1}(e-e_*).
\tag{3}
$$

The first equality follows by choosing $l=\Sigma^{-1}e$ when $e\ne0$. The last proves uniqueness at the threshold. At larger allowances several explanations may work. This proves the equivalence and identifies the least witness. $\square$

This is the familiar dual norm calculation and geometry of [linear contrasts](https://online.stat.psu.edu/stat505/Lesson05), applied to the consequences of Newton's law. The direction $b_*$ can be identified after observing the data because the question quantified over **all** directions. Assigning it the false-alarm probability of one prespecified scalar test would be invalid. Nothing here is a confidence cutoff.

### Can we get there without assuming that the scalar questions are complete?

Return to $4,2$ with the project's centred Gaussian errors. Let the apparatus show $(F-a)/\sqrt2$ and $(F+a)/\sqrt2$. Both displays now have unit deviation and their errors are independent. We can reconstruct the originals exactly. At mass $1$, Newton predicts zero on the first display and allows any value on the second. The first reads $\sqrt2$. The second reads $3\sqrt2$ and needs no correction at all.

Here is the narrower question I would put to the motivating arguments.

> When an invertible calculation separates one scalar Newton prediction from an independent remainder which already agrees exactly, can that remainder change how much correction the scalar miss requires?

Suppose the answer is **no** in every such calculation. More precisely, require the answer to equal that for the scalar display on its own, with the same prediction, value and standard deviation, regardless of how that display was computed. On a lone display the radius is the absolute error divided by its declared standard deviation. Give exactly compatible records zero. This suffices. We do not need to say how to combine even two nonzero misses.

**Proof from one disagreeing display.** Seek a scalar $t=l^\top z$ that Newton predicts to be zero. Thus $l=N^\top b$. Normalise to $l^\top\Sigma l=1$. Put

$$
y=z-\Sigma l t .
$$

The pair $(t,y)$ retains every observation since $z=y+\Sigma l t$. The remainder lives in the hyperplane $l^\top y=0$. For any allowed signal $h$ the true pair is $(0,h)$. The error cross covariance is $\Sigma l-\Sigma l(l^\top\Sigma l)=0$, so for each fixed choice of $l$ the Gaussian errors in these two blocks are independent.

Can we make the remainder agree exactly? We need $Ny=r-Vb t=0$. When $r\ne0$, solve $Vc=r$, set $d=\sqrt{c^\top Vc}$ and take $b=c/d$. This gives unit variance and $t=b^\top r=d$. Hence $y$ already belongs to $S$. Our single-display answer must therefore be

$$
d=\sqrt{r^\top V^{-1}r}.
$$

Keeping the agreeing remainder and setting $t$ to zero recovers exactly $h_*$ above. For $r=0$ the unaltered record works. To obtain the charge for a fully specified proposal, subtract that proposal and repeat the argument with $S=\{0\}$. If the reported fit must attain the least such charge, (3) fixes it uniquely.

There is no assumption that a direction *selected after observation* has independent Gaussian errors. The proposed equality of answers is pointwise for **each fixed** wiring and every record on which its remainder agrees. We may use whichever of those equalities applies to this record. The wires can also be fixed first and tested by substituting hypothetical readings.

**Where declarativity helps and where it stops.** Replacing the original variables by these two expressions and their inverse preserves every Newtonian assignment, observation, label and covariance. An evaluator can still reconstruct the original channels and price them separately. The extra step is to say the agreeing remainder may be put aside for this one correction question, leaving the ordinary scalar rule.

Mere independence of the answer from the *value* of the sum is weaker. At $m=1$ the fourth-power rule of §6 also ignores the sum's value, but it assigns the difference radius $|F-a|/8^{1/4}$ instead of $|F-a|/\sqrt2$. It remembers which two gauges made the difference.

The agreeing remainder may still identify the push, affect another candidate, or matter to a future question. Even the [stationary book argument](../docs/motivation/why_mass_cannot_be_undefined_2026-09-29.md) only motivates this step. [L20](../definition/premises.md) concerns the reported law. Extending neutrality to this calculation at a fixed candidate, including calculations across windows, needs its own defence.

There is a reason to favour the step when the question is specifically about **required correction**. Any explanation of the scalar miss extends to an explanation of the full record by leaving the remainder exactly as observed. Every full explanation must still correct that scalar miss, and no value of the remainder improves its calibration. Thus a reader looking for a further obligation to correct something must say which observation still needs changing. A reader concerned with the burden on each original gauge can reasonably insist on retaining its identity. These are different questions even on the same sheet.

This narrows what must be defended. If this limited neutrality is granted, the whole family of scalar budget answers follows from the formula just proved. Conversely (1) gives exactly this neutrality, since an independent compatible remainder adds zero to the squared miss. Within the declared Gaussian linear model the two proposals select the same amount of correction.

### What has just been selected?

If Layer 1 owes every answer to (1), the threshold in standard deviations is unique. If it also owes the corrections at that threshold, the fit is unique. For unrestricted independent isotropic instruments, $V=(v_F+m^2v_a)I$, hence

$$
R_*^2(m)=\frac{\|F-ma\|^2}{v_F+m^2v_a},\qquad
u_*=\frac{m v_a F+v_Fa}{v_F+m^2v_a}.
$$

The second formula is the acceleration component of $h_*$. The first follows directly from a prediction with no unknown push left in it. In particular there is no candidate-dependent density normalisation to choose. We compare the same measured record at each candidate and use the candidate to state its prediction.

A compatible measured pair requires zero correction. A measured $(0,0)$ is compatible at every mass and therefore contributes zero everywhere. A [density measurement of the same book](../docs/motivation/why_mass_cannot_be_undefined_2026-09-29.md) is left intact. Exact input $(0,0)$ separately admits every positive mass. Neither question singles out a preferred positive mass in that case.

**Scope of the numerical unit.** Every budget comparison determines $R_*$ on the scalar standard-deviation scale. We use $K=R_*^2$ in squared units. Any fixed strictly increasing recoding accompanied by its threshold conversion keeps the comparisons intact. If the code must add on independent blocks, §3 shows why only a constant times the square works. A one-standard-deviation reference fixes that constant to one.

## 3. Charges, common proposals and histories

### What the last sensor adds

Fix a **fully specified** true pair $h$ while opening the displays. For its error $e=z-h$ the dual norm identity in (3) gives the worst squared miss $e^\top\Sigma^{-1}e$. Before display 2 is open, only linear readings of display 1 are available, so the same question gives $e_1^\top\Sigma_{11}^{-1}e_1$. In squared units the increase is

$$
\begin{aligned}
d&=e_2-\Sigma_{21}\Sigma_{11}^{-1}e_1,\\
C&=\Sigma_{22}-\Sigma_{21}\Sigma_{11}^{-1}\Sigma_{12},\\
J_{2\mid 1}&=d^\top C^{-1}d .
\end{aligned}
$$

To see it, replace $(e_1,e_2)$ by $(e_1,d)$. This invertible transformation preserves every linear question by changing its coefficients and makes the covariance block diagonal with blocks $\Sigma_{11},C$. The two squared terms now separate. When the displays are independent this charges exactly the last sensor's squared error in its own noise units. For Gaussian errors $C$ is its conditional covariance. For general finite second moments the linear residual calculation still holds.

The derivation concerns a **fixed proposal**. It licenses no freezing of yesterday's best estimate. For each proposal the visible cost is blind to the missing value, the last increase restores the identical full charge in either order, and the least complete allowance is attained at the unique $h_*$ from §2. Trying that same proposal after changing one display gives the [single-display comparison](e29-path2-math.md#22-the-entire-comparison-used-below). The earlier charge cancels. Thus one interpretation of a correction delivers all the reveal requirements. If a solver exports only a completed cost, the existence of these schedules does not prescribe its implementation.

**Restrictions.** With allowed acceleration $D$, take $S=\{(mu,u):u\in D\}$. Use equations spanning the entire annihilator, including direction restrictions. This gives the full correction. If the query is about mass *within* $W=D\times D$, write $w$ for the closest point of $W$ in the precision metric. For $h\in S$ the cross term between $z-w$ and $w-h$ vanishes. Subtracting the squared correction to $W$ therefore leaves the correction from $w$ to $S$. The choice to report this difference needs the directional reporting convention. The raw discrepancy remains auditable. Subtracting the best cost across masses would discard a different quantity.

### Why a past need not appear as an axiom

One body must retain one mass. It need not retain one push. This distinction can be proved for a useful physical design. Let the reading windows $I_i$ be disjoint intervals of positive length. Assume unrestricted forcing within each allowed direction space, no additional position, velocity or actuator constraints, and a common window for both displays of a row. For arbitrary desired average accelerations $u_i\in D_i$, take smooth pulses $b_i$ supported inside $I_i$ with integrals $|I_i|$. Put

$$
a(t)=\sum_i b_i(t)u_i,\qquad F_{\rm net}(t)=m a(t).
$$

Integrating twice from any initial position and velocity gives one trajectory. Every window has exactly its designated averages. Thus even continuity of motion introduces no relation between those pushes. If other facts constrain the trajectory, or the apparatus shares a signal, redo the compatibility calculation. The pulse construction is an idealised existence argument under free forcing. It cannot supply missing physical members of a force account.

On this design the candidate's true readings range over a product $\prod_i S_i(m)$. Independent instrument errors across windows give block-diagonal $\Sigma$ by the [declared model, L13](../definition/premises.md). These are **two different facts**. Under the same question (1) for the complete sheet, the equations $N$ can be stacked block diagonally, so $V$ is block diagonal too. Equation (2) gives

$$
R_Y(m)^2=\sum_i R_i(m)^2.
\tag{4}
$$

There is also a direct predictive reading. Combine scalar discrepancies from several windows using any fixed coefficients, carrying units and frames with them. The resulting signed sum is predicted to be zero. Its variance is the sum of the weighted variances. The worst combination aligns its weights with the standardised misses, giving the Euclidean length of those misses. Each original observation is still used once. We neither infer one push from another nor replace a vector measurement by several separate experiments.

The empty sheet costs zero. Equation (4) forces the increment for every past, even if the computation is performed in one batch. It also explains the price of asking *all* linear questions across the record. Allow only questions concerning one window at a time and the required common radius is $\max_i R_i$. Two one-standard-deviation misses would cost just one standard deviation. Their normalised sum can miss by $\sqrt2$. Arithmetic alone cannot decide which questions the record must answer.

If a numerical code $f(R)$ for these radii must itself add on independent blocks, arbitrary nonnegative radii $s,t$ can be realised by scaling two nonzero discrepancies at a fixed candidate. Then $f(\sqrt{s^2+t^2})=f(s)+f(t)$. The increasing function $x\mapsto f(\sqrt x)$ is additive on nonnegative reals, hence linear by first evaluating on rationals and then squeezing by rational bounds. This gives $f(R)=f(1)R^2$. Order and grouping alone are much weaker, as [T83](../definition/theorems/T83.md) explains.

For a single shared accelerometer there is one $u$ and the constraints are $F-xa=0,G-ya=0$ at the labelled split. The two prediction errors share the accelerometer noise. With independent raw sensors their cross covariance is $xy\Sigma_{aa}$. Formula (2) retains it. For opposite net forces the predictions are $a_1-pF=0,a_2+qF=0$ with $p=1/m_1,q=1/m_2$. With independent displays the cross covariance is $-pq\Sigma_{FF}$. Without a force sensor, isolation leaves $a_2+(m_1/m_2)a_1=0$, insensitive to a common rescaling of masses. These changes in the questions come directly from the physics.

## 4. Can the instrument itself justify the scalar test?

There is a concrete place to press the argument **before** asking for mass. Two identified collinear forces contribute to the same net force. Only their sum is constrained in this experiment. The two signed components are free over the real line subject only to their sum. Give their independent gauges standard deviations $3$ and $4$. The measured net has standard deviation $5$. Can the detailed record require a different correction to that net from the very same record read through its sum?

Let $C_R$ be the nested sets of allowed signed corrections $(x_1,x_2)$ in individual standard deviations at scalar allowance $R$. No shape, convexity, joint score or continuity is assumed. A proposed **measurement requirement** is that each scalar net obtainable with an unrestricted split give exactly the same budget answers whether computed directly from its declared scalar uncertainty or by finding admissible component corrections. For these gauges this means

$$
\{3x_1+4x_2:x\in C_R\}=[-5R,5R].
$$

Why might one require this? A prediction of the net can be made before its component readings are opened. If no other constraint or future question concerns the split, the two accounts purport to answer exactly the same question about the same measured sum. The lab can implement both and exhibit a disagreement. In a declarative theory one can insist that replacing a call by its defining calculation preserve the answer.

**The extra assumption.** Eliminating the unused split is an existential query on the original record. Treating the resulting net as a scalar instrument *fully specified for that query by its value and propagated uncertainty* is the additional step. A program could retain information about how the sum was formed. Purity makes substitution safe once the two operations are equivalent. It does not itself establish that equivalence.

### How much the force sum would force

Suppose the same $C_R$ applies in standardised units for every positive pair of sensor deviations, and for either sign convention on each gauge independently. Reversing the entire laboratory axis alone would miss half the directions. Include the original single-channel projections too. Varying the ratio and signs now gives

$$
\{w^\top x:x\in C_R\}=[-R,R]\qquad\text{for every unit } w.
\tag{5}
$$

This forces $C_R$ to be the closed disk of radius $R$.

- For $x\ne0$ in $C_R$, take $w=x/\|x\|$. The upper bound forces $\|x\|\le R$.
- For each unit $w$ the endpoint $R$ must be attained. Inside that disk only $Rw$ can attain it. Nesting fills the disk by applying the endpoint argument at every smaller radius, including zero.

The proof works in any finite dimension. To extend from the two-force experiment to a full correlated record one must license the corresponding projection statement for **all** its linear readouts with their declared covariance. Whitening reduces it to (5). The existence of two scalar force meters alone does not prove that extension. With $R$ in standard deviations, one half of (5) says no admissible correction can produce an excessive scalar miss. The converse says no attainable scalar endpoint is vetoed by the unresolved split. Both matter.

For a second physical realisation, a candidate mass converts the acceleration display to a second force prediction $ma$ with noise scale $m\sigma_a$. In independent scalar channels a correction of the discrepancy requires $\sigma_F x_1-m\sigma_a x_2=F-ma$. If the same free-split rule applies to these errors, the least allowed radius is $|F-ma|/\sqrt{\sigma_F^2+m^2\sigma_a^2}$. For the $3,4$ scales and a discrepancy of $5$, the unit-radius witness is $(3/5,-4/5)$. Here $ma$ is a derived prediction. It is neither new testimony nor an additional physical force.

**A boundary the proposal must respect.** Retain the force labels when they are separately constrained. With shared acceleration and readings $(a,F,G)=(0,1,-1)$, the summed display is compatible at every finite total. No labelled split makes the raw triple compatible. The split is constrained through one acceleration. Applying the free-split premise here would contradict the [shared experiment](e29-path2-math.md#93-reuse-and-limits). A vector decomposition alone cannot establish [force membership](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/criticism_history/NML3_FORCE_SUM_FOUNDATIONAL_UNDERSTANDING_2026-08-02.md#L81-L100) either.

## 5. Can we test agreement on a fit without seeing it?

Here is a separate deduction for anyone willing to ask about the **same event again**. It does not need (5).

At a fixed candidate, suppose two orders of opening the same row assign proposal bills $L_1(u),L_2(u)$ to the same true acceleration variable. Each attains the same least value $P$. A third, independently calibrated accelerometer observed that very interval. Its reading $w$ has been covered. This is a redundant observation of one push, an extension of the apparatus in [T33](../definition/theorems/T33.md). A second push would have its own $u$.

Ask one bit after opening it.

> Can this same history, now including $w$, still be explained within the old threshold $P$?

Require that the new check leave a fixed proposal's bill unchanged if $w=u$, and strictly increase it otherwise. The answer is yes exactly when **some** proposal in that order fits within the budget. For instance the new bill could be $L_j(u)+\lambda\|w-u\|^2$ at one fixed $\lambda>0$. We need neither that particular formula nor arbitrarily precise instruments.

For order $j$ the set of $w$ giving yes is **exactly** $\operatorname{argmin} L_j$. An old minimiser with $u=w$ works. Conversely any proposal within the old budget already cost at least $P$, so it must have cost $P$ and escaped any increase. It must equal $w$. Therefore replay of this bit for **every** possible $w$ forces equality of the two entire minimiser sets. In particular a common proposal exists. Testing finitely many actual readings need not identify those sets.

For example let $F=1,a=0,m=1$, with unit variances. Price the first display at one third of its usual squared correction and the last at its full correction. The proposal bills are

$$
L_1(u)=(1-u)^2/3+u^2,\qquad L_2(u)=u^2/3+(1-u)^2 .
$$

Both orders return $P=1/4$, but the fits are $1/4$ and $3/4$. With $w=1/4$ and $\lambda=1$ the new minima are $1/4$ and $11/28$. The discrepancy is now visible in a yes/no answer. This strengthens the [two-order example](../docs/Layer1Overview.md#what-still-needs-to-be-established).

An exact match with a single preassigned $w$ has probability zero under continuous noise. The proof is a substitution test over possible records. The disagreement in this example also survives on an open interval around $w=1/4$ if we ask about the slightly larger budget $9/28$. It lies strictly between the new minima, which vary continuously with $w$.

The real commitment here is **what survives an extension**. We let the same proposals keep their old bills and test the additional display against them. If the program can discard both bills and reanalyse the raw triple by a new rule, deterministic replay of the triple alone implies no such conclusion about the old fits. The experiment also requires a check separating the possible $u$ values. An accelerometer that sees only one component will in general recover only a projection of the minimiser set.

This gives a way to defend the common-proposal premise independently of knowing the final answer. Combined with the fixed-instrument last charges, blindness and the zero anchor it supplies the hypothesis of the [block theorem](e29-path2-math.md#32-block-theorem). [T109 §1](https://github.com/canvalidk/Mass-estimator-testor/blob/84416932381c5cf4bc010d3670f9a552ef829bf5/definition/theorems/T109.md#1-vary-the-precision-require-only-agreement-on-the-cost) instead varies the sensor precisions and restricts what the earlier schedule can know. The check here holds the original precisions fixed and adds a co-timed display.

## 6. What survives if we decline the proposal?

**A rival that changes the mass.** Keep the exact Newtonian relation, the same independent isotropic Gaussian declarations, ordinary predictive uses, visible discrepancies and one corrected pair per push. Charge each channel the fourth power of its correction in standard deviations. For any fixed mass the two orders add the same two charges and have the same unique minimiser by strict convexity. Permutations, change of units, frame rotations, channel exchange with mass inversion, exact compatibility, zero neutrality and independent pooling by addition all work. No push distribution enters.

Take unit scales and scalar observations. The rival row cost is

$$
K_4(m)=\min_u\{(F-mu)^4+(a-u)^4\}
=\frac{(F-ma)^4}{(1+m^{4/3})^3}.
$$

Differentiation gives $a-u=-m^{1/3}(F-mu)$, which gives the formula. Two pushes $(5,1),(5,7)$ separate the rules.

| Candidate | Sum of squared corrections | Sum of fourth powers |
| --- | ---: | ---: |
| $1$ | $10$ | $34$ |
| $1.1$ | $10.1810$ | $29.2120$ |

The squared curve $50-80m/(1+m^2)$ has unique minimum at $1$. The fourth-power curve has derivative $-72$ there. Even their winners differ. This is a counterexample to derivation from the listed structural properties. It makes no claim to meet every project requirement or any particular coverage target.

The rival fails (5) in a laboratory with no unknown mass. At scalar radius $R$ the fourth-power budget is $R^4$, while the absolute-error budget is $R$. Two equal independent gauges each corrected by one standard deviation in the same direction require a net correction of $\sqrt2$ standard deviations. The component fourth powers sum to $2$, whereas the net alone would cost $4$. Thus the rival accepts radius $2^{1/4}$ when the net itself requires $\sqrt2$. The equal split is the cheapest one by convexity. Conversely using the *sum of absolute standardised corrections* would require radius $2$ for this net, exceeding $\sqrt2$. Thus demanding only an upper bound on each scalar consequence would still allow an unnecessarily strict veto. Agreement of the whole attainable interval excludes both rivals.

There is a Gaussian reason to favour (5). For centred Gaussian errors and a **fully specified** proposed signal, the ratio of the observed density to the density at zero error under the same calibration is $\exp(-e^\top\Sigma^{-1}e/2)$. The scalar benchmark with the same ratio has absolute standardised error $\sqrt{e^\top\Sigma^{-1}e}$. Comparing a complete explanation to that benchmark and asking whether **any** explanation qualifies gives §2 again. This justifies the comparison if relative density of a fully specified error is what the audit should preserve. Declaring a Gaussian sampling model by itself still permits other decision rules. [T23](../definition/theorems/T23.md) also records why the Gaussian model itself remains stipulated.

**A rival for history alone.** Keep the squared cost $K_i$ on each individual trial and the same fitted proposals, but combine trials by $\sqrt{\sum_i K_i(m)^2}$. The pointwise join $\sqrt{s^2+t^2}$ is associative, commutative and zero-neutral. It learns nothing about one push from another. For unit rows $(6,2),(7,9)$ the ordinary sum $85-150m/(1+m^2)$ wins at $1$. There the two costs are $8,2$ and their derivatives are $-16,16$. The derivative of the rival's square is $-192$, excluding $1$. This rival fails the complete-sheet question in §3 even though it passes the single-window tests. Requiring that every past receive the same undistorted increment would already exclude it.

We can point to the precise prediction it undercharges. At $m=1$ the discrepancies are $4,-2$. Twice the first minus the second is predicted to be zero and reads $10$. With independent unit sensors its variance is $2(2^2+1)=10$. That one scalar miss already requires squared allowance $10$. The rival offers $\sqrt{68}<10$.

## 7. Where I would press next

The strongest argument I can make is **conditional on the question the reader is entitled to ask**.

| Requirement | What gives it | What still needs defending |
| --- | --- | --- |
| One mass across trials, one acceleration per addressed push | Physical persistence, the same object and window, substitution in Newton II | Which events really share a signal and which degrees of freedom remain free |
| Earlier calculation blind to a hidden display | Predictive availability and replay on identical visible inputs | That the operation is independently callable for a fixed proposal |
| Zero on compatible readings and zero empty cost | A question about required correction admits the unchanged account | A rule about other features of the experiment could charge something else |
| A common fitted proposal | The single witness in §2, or the observable test in §5 | The scope of the audit, or the meaning of extending it to one more display |
| Quadratic metric and conditional last charge | A calibrated scalar and an independent agreeing remainder in §2, or all scalar challenges | Why a compatible remainder may be put aside after an invertible change of variables |
| Pooling and past-independent increments | Cross-window linear predictions, free pushes and independent errors | Why the reader can demand all such consequences on the same scale |
| Signal-plane subtraction and later reuse | Declared reporting convention and specified future questions | These are separate from the raw reconciliation problem |

I would press the simplest case first. **The lab can display the difference and the sum, and recover both original readings exactly. If Newton fixes the difference and leaves the sum free, should correcting the difference cost the same as it would on a lone calibrated difference display?** The fourth-power rule gives the original channels special significance even when the new displays have independent errors. The force-sum experiment tests the same concern without estimating a mass.

Newton gives the family of predictions. The declarative account gives the identities of the quantities, the independence of inputs from their consumers, and the demand for reproducible answers to specified questions. The remaining proposal is that one independent, already agreeing remainder cannot change the **amount of correction required** by a lone scalar discrepancy. Under the instrument model this suffices for completeness of the standardised linear challenges. The fitted pair, the quadratic last charge and the arithmetic of pooling then follow together. I have not derived that completeness from declarativity alone.

## 8. Why square the corrections?

### Three uses of chi-squared

Our [July vector-division argument](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/vector_division_inertial_mass_measurement_d1.md#L310-L389) introduced weighted squares by Gaussian maximum likelihood. [Boggs and Rogers, §1](https://docs.scipy.org/doc/external/odr_ams.pdf#page=4) adjust both noisy coordinates subject to the exact relation. [Zhou et al., equations 18–23](https://uwaterloo.ca/geospatial-intelligence/sites/default/files/uploads/files/2016-zhou-kou-li-fang-jse.pdf#page=4) give the structured version with joint covariance. The [September retrospective](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_mass_estimator_equation/how_we_reached_the_mass_estimator_equation_d1.md#L65-L118) traces that first fit and its limitations.

- **Cost at a specified mass.** For a true fixed mass and known centred Gaussian calibration, $V^{-1/2}r$ has independent standard normal components. Their squared length $K(m)$ has exactly as many chi-squared degrees of freedom as independent equations.
- **Misfit after choosing the mass.** The [2 September calibration discussion](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/what_forces_the_ratio_of_means_readout.md#L188-L200) used an interior small-noise approximation with $d-1$ degrees of freedom for one unrestricted pair. Weak signals and boundaries need separate treatment. The [7 September ruling](https://github.com/canvalidk/Mass-estimator-testor/blob/b25d3fffd38c64072a981d3fca93e1a316fc162c/rulings.md#L37-L42) retired the rejection gate.
- **Comparison among masses.** The [24 November discussion](https://github.com/canvalidk/Mass-estimator-testor/blob/b25d3fffd38c64072a981d3fca93e1a316fc162c/rulings.md#L511-L522) asks why the best comparison reaches zero. In the [likelihood ratio construction of Neyman and Pearson, equation 12](https://errorstatistics.com/wp-content/uploads/2019/01/neymanpearson1933searchable1.pdf#page=8), comparing the best explanation at $m$ with the best across all allowed masses gives $K(m)-\inf_{q>0}K(q)$ in twice-negative-log units. The infimum is zero on that comparison scale. A minimum requires attainment. Other comparisons can also reach zero. The [December update](https://github.com/canvalidk/Mass-estimator-testor/blob/b25d3fffd38c64072a981d3fca93e1a316fc162c/rulings.md#L571-L575) keeps the leftover visible.

### Gauss and the fitted pair

[Legendre in 1805](https://en.wikisource.org/wiki/A_Source_Book_in_Mathematics/Legendre_on_Least_Squares) argued for balance and ease of calculation. [Gauss in 1809](https://galton.uchicago.edu/~stigler/eisenhart.pdf#page=56) began with the arithmetic mean as the most probable value for equally precise independent observations and derived the normal error law under his assumptions. [Helmert](https://www.york.ac.uk/depts/maths/histstat/helmert.pdf#page=3) studied the distribution of the sum of squared deviations after fitting a mean. [Pearson in 1900](https://jhanley.biostat.mcgill.ca/bios601/Proportion/Pearson1900.pdf#page=2) used Gaussian surfaces of equal density to compute a tail probability. In his [1901 paper on fitting lines](https://www.stats.org.uk/factor-analysis/Pearson1901.pdf#page=2) he explicitly acknowledged the choice of what counts as a good fit.

[Gauss's later supplement, §§3–10](https://en.wikisource.org/wiki/Translation:Supplementum_theoriae_combinationis_observationum_erroribus_minimis_obnoxiae) is particularly close to our problem. Under exact constraints, several expressions can estimate the same unknown. Which gives greatest precision? At fixed $m$, for one unrestricted scalar push with independent centred errors, every linear unbiased estimate of acceleration is

$$
\widehat a_c=a+c(F-ma),\qquad
\operatorname{Var}(\widehat a_c)=v_a-2cmv_a+c^2(v_F+m^2v_a).
$$

Indeed unbiasedness for every push fixes the coefficient of $a$ to $1-cm$. The minimum occurs at $c=m v_a/(v_F+m^2v_a)$, giving the fitted acceleration in §2. This argument uses only second moments. It justifies a fit given the precision objective and the class of estimators. The charge across masses still needs an argument.

### Can irrelevant information reverse a preference?

[Fisher, 1934, §2](https://errorstatistics.com/wp-content/uploads/2019/01/fisher-1934-likelihood-searchable.pdf#page=4) asks whether the conditional distribution of the remaining information depends on the parameter. [Birnbaum, 1962, §3](https://errorstatistics.com/wp-content/uploads/2016/07/birnbaum_1962_foundations_statistical_inference2.pdf#page=10) states the principle of sufficiency for evidence. Apply this to a comparison of **two fully specified histories**.

At mass $3$ let A predict $(F,a)=(3,1)$ and B predict $(6,2)$. With independent unit Gaussian errors, $S=3F+a$ and $T=F-3a$ have independent errors. The predictions for $S$ are $10,20$. Both histories predict zero for $T$.

| Observed pair | $S$ | $T$ | Squared costs A, B | Fourth-power costs A, B |
| --- | ---: | ---: | ---: | ---: |
| $(3,6)$ | $15$ | $-15$ | $25,25$ | $625,337$ |
| $(6,-3)$ | $15$ | $15$ | $25,25$ | $337,625$ |

Only the common noise reading changed. The fourth powers reverse the preference. The same $T$ can still matter when comparing other masses.

### A conditional argument for the square

Fix the instrument and express the record in coordinates with identity error covariance. Assume a nonnegative cost $C(e)$ for a specified correction, depending only on the error in those coordinates, with $C(0)=0$. Suppose that the **difference of costs** measures the strength of the evidence between two specified explanations. Require that changing an independent observation with identical distribution under both leave that difference unchanged.

Every displacement between records is available between two Newtonian proposals in the unrestricted one-body experiment. In original coordinates write it as $(\Delta F,\Delta a)$. Choose two distinct positive masses $m,q$ and put

$$
u=\frac{\Delta F-q\Delta a}{q-m},\qquad v=u+\Delta a.
$$

Then $(qv,v)-(mu,u)=(\Delta F,\Delta a)$. This works window by window with the same two masses for free pushes. An invertible change of coordinates preserves the claim. Coupled or restricted protocols require a separate check.

Let the two predictions in the transformed coordinates be $h,h+x$ with $x\ne0$. Only the projection along $x$ distinguishes them. The perpendicular component has the same distribution under both and is independent of that projection by Gaussianity. Compare observations $h+x+y$ and $h+x$ for any $y\perp x$. The requirement gives

$$
C(x+y)-C(y)=C(x)-C(0).
$$

This is orthogonal additivity. [Gudder and Strawther, 1975, Corollary 3.3](https://msp.org/pjm/1975/58-2/pjm-v58-n2-p14-s.pdf#page=9) show that a nonnegative orthogonally additive function on a real inner product space of dimension at least two equals $c\|e\|^2$. Setting a unit correction to cost one fixes $c=1$ for the instrument.

The commitment to a numerical difference is substantive. Preserving the ranking alone admits any strictly increasing recoding. The argument also assumes that the comparison within a pair has the same meaning when other proposals are available. These are proposed measurement premises for review.

[What remains after settling one prediction?](e29-finite-progress.md) asks how far we can get by requiring only that settling an independent discrepancy reduce the correction still owed. For one scalar pair the fit follows before we assign any numerical value to the reduction.

### Reading and checks

The argument uses the [motivation bundle](../docs/motivation/README.md), especially the [introductory counterexamples](../docs/motivation/mass_estimation_introduction_candidate_2026-09-06.md), the [joint measurement analysis](../docs/motivation/why_the_mass_entry_must_be_long_joint_measurement_d3.md), the [three kinds of disagreement](../docs/motivation/disagreement_rule_mass_estimator_trace.md) and the [declarative synthesis](../docs/motivation/declarative_pl_retelling_2026-12-11.md). The managed [mass draft, §§14–16](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_why_mass_estimation/why_inertial_mass_must_be_estimated.md#L788-L855) states the original stopping point. The [witness-sheet discussion](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Theory/witness_sheets/witness_sheets.md#L145-L171) explains why the entries must define what questions a sheet can answer.

[T36](../definition/theorems/T36.md) and [T73](../definition/theorems/T73.md) contain the existing projection and evidence formulas. The argument here asks what would oblige us to use them. Units alone permit dimensionless alternatives, as §6 illustrates. The scalar arguments never split a declared vector reading into separate experimental records ([L8](../definition/premises.md)). The [current rulings](../rulings.md) hold the law true throughout. A large required correction is no rejection gate.

Run `python -m pytest -q tests/test_e29_measurement.py` for the [worked checks](../tests/test_e29_measurement.py). They exercise examples and the agreement with the tester. The quantifier argument and the status of its premises require mathematical and physical review.
