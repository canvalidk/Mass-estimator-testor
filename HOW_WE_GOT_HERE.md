# Stage 3 · How we reached the frontier

[Stage 1](START_HERE.md) left us with three answers to one measurement. We will use that measurement again. In section 9 we will construct two experiments with **the same fit at every possible mass**. A procedure with exact 95% coverage will exclude 1 kg in one experiment and keep it in the other. What information lets it tell them apart?

Read straight through. The links are for checking a step or pursuing a question. The [probe history](GOAL.md#5-the-core-samples-the-probe-history) lists the candidates (`ours…`), the [exploration index](explore/README.md) locates investigations (E), and the numbered results (T) state their assumptions. Open questions (O) and [Can's rulings](rulings.md) have different jobs. A proof can establish what follows from an assumption while the grounds for accepting it remain open.

**As of 14 December 2026.** This follows [the E24–E26 harvest on main](docs/STATE.md). [The equation the work is at](definition/equation.md) is `ours37e` since 14 December ([R-2026-12-14-1](rulings.md#r-2026-12-14-1--the-equation-the-work-is-at-is-ours37e-the-instructions-that-make-the-discount-the-job-are-overwritten)); `ours33` held that place from 17 November. [E13](problems/O20.md) changed the proposed output, and [`ours37e`](met/ours37e.py) is the one-body test of that proposal. Two further arguments below are marked **E27 · exploration** and live on a separate branch. The definition remains open.

## 1. What error would each answer require?

The instruments report net force $\tilde F=(2,1)$ N and acceleration $\tilde a=(1,0)$ m/s². In these units the projection giving 2 holds acceleration fixed. The inverse projection giving 2.5 holds force fixed. Dividing lengths gives $\sqrt5$ even if we turn the force arrow around. Each prescription has decided something about the errors before looking at the instruments.

[Newton II is held true](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/mass_estimator_law_assumed_correct_steering_2026-09-07.md). At a proposed mass $m$, the underlying pair has to be $(mu,u)$ for some true acceleration $u$. Each trial can have its own $u$, called its *push* here. We know the error covariance $\Sigma$ of the two channels together. How far must the reported pair move, in units of those errors, to reach a compatible pair?

$$
K_i(m)=\min_{u\in\operatorname{span}(N_i)}
r_i(m,u)^\top\Sigma_i^{-1}r_i(m,u),
\qquad
r_i(m,u)=
\begin{pmatrix}\tilde F_i-mu\\ \tilde a_i-u\end{pmatrix}.
$$

$N_i$ describes the allowed directions. With all directions available and independent isotropic errors of standard deviations $\sigma_F,\sigma_a$, minimizing gives

$$
K_i(m)=\frac{\|\tilde F_i-m\tilde a_i\|^2}{\sigma_F^2+m^2\sigma_a^2}.
$$

Why does $m$ appear downstairs? Even if this mass is right, the numerator contains acceleration error multiplied by $m$. Ignoring it quietly privileges the acceleration channel. Let its uncertainty shrink to zero and the minimum approaches 2. Make the force channel nearly exact instead and it approaches 2.5.

## 2. The instrument supplies a geometry

Take both standard deviations to be 1 in their respective units. The opening reading now gives

$$
K_0(m)=\frac{m^2-4m+5}{1+m^2}.
$$

At 2 the cost is $1/5$, at 2.5 it is $5/29$. Differentiation gives the best mass $1+\sqrt2$ and least cost $3-2\sqrt2$. Both arrows were allowed to move. For instance, with equal unit errors the best acceleration at a given $m$ is $(m\tilde F+\tilde a)/(1+m^2)$. Substitute it into the two squared errors to recover $K_0$. The [joint measurement argument](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_why_mass_estimation/why_the_mass_entry_must_be_long_joint_measurement_d3.md) explains why we retain the original measurements too.

In general, *whitening* means changing coordinates so the declared errors have identity covariance. The cost becomes ordinary squared distance to the space of compatible pairs. Rotating axes can turn unequal independent errors into correlated errors. If we keep only the new diagonal variances, two observers disagree about distance. That is why `ours26` gave way to full covariance in `ours27`. See [T36](definition/theorems/T36.md).

Independent trials of one body share a mass. They can have quite different pushes. Fit a push separately in each trial and add the costs at the **same** mass, $K(m)=\sum_i K_i(m)$. With Gaussian errors, maximizing over those pushes gives a profile likelihood proportional to $\exp[-K(m)/2]$. Integrating over possible pushes would require deciding how much weight to give each of them.

There is a trap even in finding the minimum. For the scalar pair $(1,-1)$ with unit errors the cost is $(1+m)^2/(1+m^2)$. At 1 its derivative vanishes and the fit is the **worst**. The two best limiting directions are $m\to0$ and $m\to\infty$. We include those directions when optimizing, writing $m=\tan\theta$ in chosen units on $0\le\theta\le\pi/2$. This closes the search interval without attributing infinite physical mass to an object. [T73](definition/theorems/T73.md) and [T81](definition/theorems/T81.md) treat the ends.

We have a comparison of masses. How do we turn it into a value and uncertainty someone else can use?

## 3. Where the starting distribution came from

The [early derivation](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_mass_estimator_equation/how_we_reached_the_mass_estimator_equation_d1.md) put weight on compatible pairs with positive force size $f$, acceleration size $\alpha$ and a common direction. Given such a distribution, should we average the ratios, or average the two sizes and divide?

$$
\frac{\mathbb E[f]}{\mathbb E[\alpha]}
=\frac{\mathbb E[\alpha m]}{\mathbb E[\alpha]}.
$$

A candidate carrying twice the acceleration gets twice the influence in that last average. [The original readout argument](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/what_forces_the_ratio_of_means_readout.md) and [T4](definition/theorems/T04.md) explain the composition assumptions behind this choice **given** a joint law. They leave the construction of that law to us.

Now add a reading reporting two zero vectors, with positive error bars. Its best fit costs zero at every mass. The possible true vectors around the two zeros still have size, and their typical size can depend on the trial mass. [T29](definition/theorems/T29.md) made the distinction visible. Adding 50 null readings moved one candidate's point from 2.2524 to 2.2406 while the distribution of mass stayed the same to numerical precision. The project provisionally switched to the median, which depends only on that distribution. The [October account of `ours30`](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_mass_estimator_equation/the_mass_estimator_equation_d3.md) explains the switch.

But how do we get a probability distribution on mass in the first place? Return to the opening curve. As $m$ grows, $K_0(m)$ tends to 1. The factor $\exp[-K_0(m)/2]$ tends to $e^{-1/2}$. Its integral against $dm$ is infinite. A very large mass can fit a finite force by taking the true acceleration very small and paying a finite acceleration error.

In the later flat-factor construction, a proper starting distribution $\pi$ made $\pi(m)\exp[-K(m)/2]$ normalizable. With no discrimination from the data it supplied the whole answer. A half-Cauchy start gave a proper law whose mean was still infinite ([T19](definition/theorems/T19.md)). Two choices have surfaced here. One concerns the measure over pushes. The other concerns how to allocate probability over masses before the readings discriminate between them. Solving one does not settle the other. See [O6](problems/O6.md) and [O11](problems/O11.md).

The tail argument applies to that way of producing a law. We will later get a confidence set without normalizing a mass density at all.

## 4. Why the attempts to believe a result less kept changing

### Too much apparent precision

In the common Gaussian geometry, rotate each whitened component pair so that the true line runs along the first axis. Then $U_j=r_j+\epsilon_j$ along the line and $V_j=\zeta_j$ across it, with independent standard normal errors. Write $n$ for the number of active component pairs and $E=\sum_j r_j^2$ for the unknown signal energy.

The derivative of the profile log likelihood with respect to line angle, up to orientation, is $\sum_j U_jV_j$. Its variance is $E+n$. The expected downward curvature is $\mathbb E\sum_j(U_j^2-V_j^2)=E$. Treating curvature alone as precision misses the $n$ products of two errors. In the regular, identified large-series calculation of [T18](definition/theorems/T18.md), the sampling variance of the fitted angle divided by the variance suggested by curvature is

$$
\frac{(E+n)/E^2}{1/E}=1+\frac nE.
$$

Many weak trials can give a sharp-looking curve and a much less repeatable answer. This calculation concerns a local Gaussian approximation. It says nothing about the variance of a half-Cauchy tail. It also shows why a count is real information. The observer can count the trials but cannot see $E$.

Could we at least promise success whenever the total signal energy grows without bound? Take pushes with magnitudes proportional to $1/\sqrt j$ and unknown signs. Their energy grows like $\log n$, while the noise in the scatter grows like $\sqrt n$. [T41](definition/theorems/T41.md) uses this construction to rule out that blanket promise. In the scalar common Gaussian model with arbitrary signs, [T53](definition/theorems/T53.md) shows that uniform consistency over a class specified only by energy, on a fixed interior arc, requires and permits $E/\sqrt n\to\infty$. A particular history with additional structure can be easier.

### Guessing the pushes

`ours28` supplied a distribution of push sizes. `ours28b` shared a push scale between readings with the same noise pair. The first specified how the apparatus was usually driven. The second let seeing a strong push here change the assumed size of a different push there. The same body can be struck hard, then very gently, in any order. [The no-borrowing argument](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/ours28b_no_borrowing_between_readings_2026-09-28.md) explains the objection.

Pooling evidence about the shared mass is precisely the aim. Counts, error declarations and which vector carries each declaration are all available. None requires a population model for the pushes. There is also a difference between *reporting* two exact zeros and *driving* the apparatus with zero true push. The latter produces a whole distribution of noisy readings. Requiring indifference to every realization of that distribution would discard informative-looking readings too. See [T77](definition/theorems/T77.md).

### Discounting a suspicious reading

`ours29` judged a reading by its distance from its best line. Oppositely directed arrows fit a negative slope perfectly. The distance was zero. `ours30` asked for the best **positive** slope. That fixed the sign problem and created a selection effect.

Take pure scalar noise $X,Y$ in the two standardized channels. With equal signs, the least positive-ray cost $Q_+$ is zero. With opposite signs it is $\min(X^2,Y^2)$. Downweighting large $Q_+$ keeps positive products $XY$ at full strength while suppressing negative ones of the same magnitude. It manufactures positive association. At weak signal the effect can survive arbitrarily many repeats. [T46](definition/theorems/T46.md) proves the obstruction for fixed nonconstant monotone weights multiplying the quadratic in that model. Other ways of using the residual remain possible.

### Discounting a series

There was a second job for a weight. If the width is too narrow, we might flatten the whole likelihood by raising it to a power $\eta<1$. `ours31` let the caller declare how precisely each error scale was known, using effective degrees of freedom $\nu$. It tried this model without the series correction and lost coverage at weak signal. `ours32` put the power back. Flattening sufficiently heavy tails can leave so much probability far away that even the median fails to converge to the truth as the signal grows. [T39](definition/theorems/T39.md) gives a pair for which the true mass is 2 and the median tends to 1.31 at $\nu=10$.

`ours33` left the raw median alone. For a raw cumulative distribution $F_0$, it reported $\Phi(\sqrt{\eta}\,\Phi^{-1}(F_0))$, with $\Phi$ the standard normal cumulative distribution. The halfway rank stays fixed. But the lower 2.5% endpoint now reads the raw distribution at rank $\Phi(-1.96/\sqrt{\eta})$. At small $\eta$ we are consulting the extreme tail of the **starting distribution**. On the opposed-error pair, a raw interval about 1.5% wide turned into a report spanning about 78 orders of magnitude. See [T47](definition/theorems/T47.md) and [the reference equation](definition/equation.md).

There was a further problem. A supplied $\nu$ and the series weight could discount the same discrepancy twice. The November ruling keeps a handed-over $\nu$ in the case study only. The estimator is supposed to work out its confidence from the declared measurements. Counting the readings with a given error bound and asking someone to supply an extra discount are different operations.

Why is the problem hard even with honest error bars? Imagine two independent direct Gaussian mass readings with known equal errors of 0.1 kg. Both $(5.5,5.6)$ and $(5,6)$ give the usual 95% half-width $1.96(0.1)/\sqrt2\approx0.139$ kg. Their averages and differences are independent. The second disagreement is striking, yet does not by itself show that the average has become less precise. The project asks [how much confidence the discrepancy should cost](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_dscn_mass_estimator/readings_are_evidence_just_less_2026-09-29.md) while believing every declared error. Any proposed answer has to show how that discount and its coverage can coexist.

## 5. Why E13 changed the output

Set every true push to zero. Every possible mass now gives exactly the same distribution of the measurements. Suppose the reported set $C$ has a finite upper end $H$ with probability one. Under this **one common distribution**,

$$
\Pr(m\in C)\leq\Pr(H\geq m)\longrightarrow0
\qquad (m\longrightarrow\infty).
$$

No tuning of a finite central interval can give even a positive uniform coverage guarantee here. A proper probability law on finite masses can be useful, but its ordinary central 95% interval has this problem however heavy the tails. [T80](definition/theorems/T80.md) makes explicit which requirement forces the change. The reported set must be able to run out to arbitrarily large masses. It can also have gaps.

Can's E13 proposal separated the evidence we carry forward from the statement we quote. In the curve approach, put

$$
L=\min_m K(m),\qquad D(m)=K(m)-L.
$$

$L$ is the error cost we have to live with whichever mass is true. It includes both misalignment within trials and disagreement about the common mass. We can see the two pieces by writing

$$
L=\sum_i\min_m K_i(m)+
\min_m\sum_i\big[K_i(m)-\min_v K_i(v)\big].
$$

$D(m)$ is the extra cost of insisting on this mass. The best Newtonian likelihood at that mass divided by the best anywhere is $e^{-D(m)/2}$. Even if $L$ is enormous there is a best Newtonian fit. The law itself is never on trial.

The next question is how to turn comparisons into a set. A colleague might need our evidence for a later combination, a range to quote now, or a single point. Those jobs can require different information. We can keep the whole record while investigating what suffices for each job.

## 6. How to get 95% exactly

[The success criterion](GOAL.md#0-short-form) asks what fraction of repeated experiments keep the **true mass**. At a stated 95%, systematic overcoverage fails too. The rule must be specified before seeing the readings. Keeping as few false masses as possible matters once the truth is covered at the stated rate.

### Three useful failures

1. **Test the slope of the fit.** At a proposed mass, rotate the common whitened geometry into along and across coordinates $U,V$. If that mass is true, then conditional on $U\ne0$, $U^\top V/\|U\|$ is standard normal. This gives an exact test. But at a stationary maximum of cost the slope is zero too. A test of stationarity can accept the worst fit. The curve-only uniqueness argument for the score (see [O20](problems/O20.md#24-nov-same-curve-same-result-the-premise-the-explorations-call-l17-or-reading-splitting-sorted-claude-provisional) and [T76](definition/theorems/T76.md)) assumes the test cannot see the reading count. Giving a test the count takes it outside that argument.
2. **Hold the error size fixed as well.** Testing only directions can guarantee performance at each radius, a stronger request than averaging over Gaussian radii. Sometimes half or more of those directions improve the fit at least as much as an observed hilltop does. The hilltop survives. An additional check in `ours36` can instead leave the set empty ([T82](definition/theorems/T82.md) and [T85](definition/theorems/T85.md) show why changing what we condition on changes the guarantee).
3. **Keep everything within one allowance of the best fit.** The familiar large-signal cutoff $D\leq3.84$ kept the truth in only 77.6% of the two-reading simulations at zero push and 45.9% with ten readings. The wider `ours37c` rule went too far in every one of 54 test cases, from 95.99% up to 100%. [T88](definition/theorems/T88.md) separates the effect of the minimum allowance from the rest of the rule.

The score test found a way to remove the unknown pushes. The rise compares a candidate with the best mass anywhere on the arc. Can we combine those two ideas?

### E24 · Hold the fitted part fixed and refit the rest

Fix a nonempty design with independent Gaussian readings, known positive definite covariance blocks and freely varying pushes in the declared subspaces. After whitening, work in the span swept out by the compatible spaces. Any component orthogonal to this span costs the same at every mass and is dropped here. If the subspace dimensions sum to $n>0$, we have $n$ fitted and $n$ residual coordinates.

For **each** proposed mass $m$ do the following.

1. Project the observed record onto its compatible space. Call that projection $U$ and the perpendicular residual $V$. Calculate $D_{\rm obs}(m)$ by searching the whole allowed mass arc.
2. Hold $U$ fixed. Draw $V^*$ from the standard Gaussian in the residual space. Reconstruct $U+V^*$ and find the best mass **again**. Record the new rise $D^*(m)$ at the original candidate.
3. Compute $p(m)=\Pr(D^*(m)\geq D_{\rm obs}(m)\mid U)$. Keep the mass if $p(m)>0.05$. The ideal rule uses this probability. Simulation and quadrature are ways to approximate it.

Why can the observer do this without knowing the pushes? If $m$ is true, the entire unknown mean lies in the fitted space. Whitened Gaussian errors have independent projections onto the two orthogonal spaces. The redraw therefore has exactly the right conditional law for **every** possible list of pushes. We never estimate a population of pushes or feed the simulated truth into the observer.

Why exactly 95%? For a fixed fitted part and residual direction, increase the residual length from zero. The possible improvement is the maximum of convex quadratics in that length, starts at zero and is nonnegative. Once positive it increases strictly. A continuous Gaussian radius therefore gives no ties at a positive rise. There can be a tie at zero, especially at an endpoint. But at least half the redraws allow some improvement there, since the inward derivative has either sign with equal probability for nonzero $U$. At $U=0$ a different space improves almost surely. Thus the upper 5% tail is continuous and has exactly the required probability. A best fit has $D=0$, hence $p=1$, and always survives.

[T89](definition/theorems/T89.md) proves this for the ideal test, including the endpoints. Even with zero true push, each fixed mass survives in 95% of experiments. That is different from keeping all masses together in 95% of experiments. With one common geometry the set concentrates as $E/\sqrt n$ grows without bound, at angular scale $\sqrt{n+E}/E$. This is the width calculation in section 4 returning in a different role. [The implementation study](problems/O18.md#12-dec-2026-one-body-under-ours37e-codex-pressure) measured 94.7625% to 95.2125% across 54 cases. A simulation can check the implementation. The equality claim rests on the argument above.

## 7. Why exact coverage leaves choices

There are two comparisons in that algorithm. First compare masses **within this record** to find the best one. Then compare this record **with possible redraws** at a fixed mass. Agreement on the first comparison leaves room for disagreement on the second.

For example, take one 3D row with unit errors, $\tilde F=1.8e_1$ and $\tilde a=10e_1$, where $e_1$ is the first unit vector. [T90 section 5](definition/theorems/T90.md#5-a-common-cutoff-fails-for-this-ordering) gives the following results for the rise test.

| Trial mass | Rise above the best | Conditional tail | Decision |
|---:|---:|---:|---|
| 0.0001 | 3.236401 | 0.037447 | Exclude |
| 0.3801 | 3.498545 | 0.064052 | Keep |

The **larger** rise survives. Very near the lower boundary a redraw has little room to improve to the left. Farther inside, either direction can help. One cutoff on this record's rise curve cannot reproduce these two decisions. This is a property of the conditional rise test. It leaves other tests to be examined.

More deeply, requiring exact size for every possible fitted mean forces the conditional rejection probability to be 5% for almost every $U$ in this Gaussian experiment. Otherwise averaging over all possible shifts of the Gaussian fitted coordinates would reveal the difference. This is completeness of the normal location family. It fixes the **amount** of residual probability we may reject. It leaves open **which** residuals occupy that 5%. [T89 section 4](definition/theorems/T89.md) constructs distinct orderings. [T90 section 6](definition/theorems/T90.md#6-which-alternatives-a-test-detects) shows how different false alternatives can reward different choices.

## 8. What does combination actually force?

Consider a later colleague who receives two independent batches about the same body. Adding costs works because each batch may fit its own pushes at the common mass. If only the two rise curves were saved, we could still reconstruct the pooled rise,

$$
D_{A+B}=D_A+D_B-\min_m(D_A(m)+D_B(m)).
$$

This gives a way to **derive** a score if we require enough of it. [T90](definition/theorems/T90.md) starts with a score that sees only the curve up to a constant, vanishes exactly at all best fits, is nonnegative, and itself adds by this formula. If every batch from two distinct instrument geometries can be pooled, the score must be $cD$ for a single $c>0$. The common multiplier cancels when comparing a record with redraws. On a single geometry those assumptions still leave choices. For instance, on the right-angle arc certain symmetric positive weights on the derivative preserve the best fits while changing other comparisons. The project gives particular priority to the one-instrument problem.

The extra demand is easy to miss. A colleague can keep both records, join them in either order and recompute a score from scratch. This promises order-independent combination. It gives no reason yet why adding the two **separately computed scores** must work. Nor does it require the two quoted 95% sets to suffice.

There is another kind of combination. Two independent bodies have unknown masses whose **total** is $M$. Each possible split is a different physical explanation of the same total. Their best joint cost is

$$
K_{\rm total}(M)=\min_{0\leq s\leq M}\{K_A(s)+K_B(M-s)\}.
$$

Minimizing over $M$ now recovers sums of individually best masses, since every pair can realize its own sum. A companion with completely flat cost contributes no preference over its mass, yet changes the first body's curve to its running minimum up to $M$, apart from a constant. For reduced mass, [T74](definition/theorems/T74.md) does the same calculation with $1/M=1/m_A+1/m_B$.

This brings the earliest point estimate back into consideration. [T81](definition/theorems/T81.md) starts with curves having a unique interior minimum and closes the class under these two combinations and unit changes. If the **point itself** obeys both composition laws, respects units and tracks concentration even on the composite curves, it must pick the minimum. Whether to require all that of the point is a separate decision. The old argument for the ratio of means concerned a different operation on a different object.

The apparatus matters. For [independent measurements](docs/Layer1Claims.md) we can add the two costs at each split. With [one shared acceleration](docs/TwoBodyClaims.md) we fit it once. Summing the forces can discard evidence about the split. With [equal and opposite net forces](docs/CoupledBodyClaims.md) the same issue arises when we difference the accelerations to estimate reduced mass. In an isolated collision without a force sensor, both acceleration readings can be retained in a one-body fit for the **ratio**. [T94](definition/theorems/T94.md) derives all three cases.

For independent bodies, fitting the total still leaves the calibration problem. Under a proposed total the true split is unknown. Redrawing at the fitted split as if it were true can under-cover. In [T92](definition/theorems/T92.md) the limiting coverage near a boundary is about 94.14%, and the failure persists for positive masses. Taking the largest tail over possible splits can protect coverage but may give too much. The one-body conditioning argument has no automatic extension here.

## 9. What the full record changes

**Use all the information the experiment supplies.** This includes the vector pairs, which components and time windows belong together, the declared subspaces and covariances, the number of readings and how many have each error bound. We can count directly. We cannot look up the true pushes or true mass used by the simulator. Any proposal to discard information needs a reason tied to the calculation we want to preserve.

### Back to the opening measurement

Add a third component of zero to both arrows, with full 3D unit errors. Compare one strong reading with 25 weaker readings. In each experiment the displayed values below are possible outcomes of independent trials with independent errors. Repeating a line of code specifies identical observed values for the example. Copying a measurement in the lab would give no new independent trial.

| Record | Number of pairs | Force in each | Acceleration in each | Active component pairs $n$ |
|---|---:|---|---|---:|
| A | 1 | $(6,3,0)$ | $(3,0,0)$ | 3 |
| B | 25 | $(1.2,0.6,0)$ | $(0.6,0,0)$ | 75 |

Scaling both observed arrows by $b$ multiplies the cost by $b^2$. Since $3^2=25(0.6)^2$, **both curves are exactly $9K_0(m)$**. Both fit best at $1+\sqrt2$. At 1 kg both have cost 9, fitted energy $\|U\|^2=45$ and rise $18(\sqrt2-1)\approx7.456$.

Run this from the repository root with the [tester dependencies](requirements.txt) installed.

```python
from met.ours37e import isotropic, p_value

for count in (1, 25):
    b = 3 / count**0.5
    row = isotropic([2*b, b, 0], [b, 0, 0], 1., 1.)
    print(count, round(p_value([row] * count, 1.), 6))
```

| Record | Conditional tail at 1 kg | 95% decision |
|---|---:|---|
| A | 0.007515 | Exclude |
| B | 0.969030 | Keep |

Here is a way to see the difference without trusting the last decimal. The squared length $B^*=\|V^*\|^2$ of a fresh residual has a chi-square distribution with $n$ degrees of freedom. Its mean is 3 in A and 75 in B. In B the two endpoint fits divide the total energy $45+B^*$ between them. The better one gains at least $(B^*-45)/2$ over the fitted energy 45. Whenever $B^*\ge60$ this already beats the observed rise, even before trying intermediate masses. That happens over 89% of the time.

In A even a fit allowed to turn to any line rarely gains that much. With $z$ the standard normal residual component along the fitted vector in paired coordinates, the unrestricted best fitted energy is the larger eigenvalue of

$$
\begin{pmatrix}45&\sqrt{45}\,z\\\sqrt{45}\,z&B^*\end{pmatrix}.
$$

For that eigenvalue to reach $45+d$ with $d=18(\sqrt2-1)$, either $B^*>10$ or $z^2\ge d(45+d-10)/45$. The sum of those two tail probabilities is below 2.7%. So the opposite decisions follow even from bounds. **The number of ways that noise alone can improve a fit changed.** The entire observed cost curve stayed fixed.

[T91](definition/theorems/T91.md) goes further. With one known common geometry, the absolute curve and active count suffice for every future pooled T89 decision under its active-row convention. The three entries of the two-channel scatter matrix encode that curve. If two records differ in the curve or count, some allowed common continuation of full 3D readings and some candidate distinguish them. The difference might become visible only after pooling. Storing just the rise loses the floor. With several geometries, even the summed curve and counts can lose the allocation of fitted energy. In the independent groups treated there, keeping a scatter matrix and a count **per geometry** suffices.

### E27 · Exploration — counts at each error bound

[The separate branch, T105 sections 1–2](https://github.com/canvalidk/Mass-estimator-testor/blob/3c61bdf47b31f9d02849fb94c266ee934092882e/definition/theorems/T105.md) keeps even the **same eleven observed pairs**. All accelerations lie along one axis, $\tilde F=3\tilde a$, and the acceleration standard deviation is 1. Only the force error assignments change.

| Acceleration length | Number | Force SD in A | Force SD in B |
|---:|---:|---:|---:|
| 1.5 | 1 | 1 | 50 |
| 0.5 | 9 | 50 | 1 |
| 20 | 1 | 50 | 50 |

The squared acceleration sum at force SD 1 is $1.5^2=9(0.5)^2$ in both. It also matches at SD 50. Even the two separate group curves match. The active counts per group are $(3,30)$ and $(27,6)$. At mass 0.1, T105 bounds the first conditional tail below 0.00471 and the second above 0.157. Which readings carry which errors can decide the answer. This mixed-instrument example illustrates information loss beyond the primary single-instrument question.

## 10. Where uniqueness is still open

### E27 · Exploration — what would force one comparison?

[T104](https://github.com/canvalidk/Mass-estimator-testor/blob/3c61bdf47b31f9d02849fb94c266ee934092882e/definition/theorems/T104.md) asks whether two masses tied for best on a restricted interval must stay tied **with each other** when the interval opens. Must new evidence indifferent between them leave their order unchanged? Together with the specified best fits these conditions can force the order even on one instrument. Transporting the confidence decision in the same way goes too far. A candidate that wins on a tiny interval can lose badly once competitors return.

[T105 section 3](https://github.com/canvalidk/Mass-estimator-testor/blob/3c61bdf47b31f9d02849fb94c266ee934092882e/definition/theorems/T105.md) lets a score use the whole record. Suppose a later question can leave the mass unrestricted, impose a known total $t$ with an otherwise unknown nonnegative companion, or impose a known reduced mass $t$ with that companion. With flat evidence for the companion, the allowed ranges are respectively $[0,\infty]$, $[0,t]$ and $[t,\infty]$.

Why are these useful? If two records disagree about a cost difference between endpoints, we can add the same further evidence to both. It can make the interior unattractive and put the two endpoints close enough that the disputed difference flips the winner. So agreement on **all future best fits** reveals every cost difference, even when we start with the whole record.

Now require that adding the two scores calculated separately before learning the constraint must always select the correct unique joint winner whenever there is one. The same construction orders score differences by cost differences. Differences across three masses must add consistently, leaving a single positive conversion factor. Under these extra conditions $\Phi_Y(m)=cK_Y(m)+b_Y$, with $c>0$ common to the blocks being pooled and $b_Y$ independent of mass. Re-zeroing gives $cD$. The outstanding question is what in the physics or the VD commitments requires this particular way of combining scores.

### Two exact procedures that disagree

Consider the alternative in [T105 section 4](https://github.com/canvalidk/Mass-estimator-testor/blob/3c61bdf47b31f9d02849fb94c266ee934092882e/definition/theorems/T105.md), on the common unit instrument with $n>0$,

$$
J(m)=\frac{D(m)}{1+L/n}.
$$

On any one record the denominator is a positive constant across masses. Every ranking and every best fit agrees with $D$. When we redraw, the leftover changes. Calibrate $J$ against **its own** redraws, recomputing that denominator each time. T105 proves exact 95% coverage in this setting for both procedures.

At mass 1 take the 3D fitted and residual coordinates $U=10e_1$, $V=\sqrt{109}\,e_2$. Here $D=4.5$ and $L=104.5$. The rise test gives a tail about 0.0357 and excludes 1. The discounted test gives a tail above 0.316 and keeps it. Both used the same complete evidence. This example isolates what a uniqueness argument still has to decide even after the input, fit, mass order and level have all been fixed.

### The point is a separate problem

Return to the bad stationary fit from section 2. With $\tilde F=10e_1$, $\tilde a=-10e_1$ and unit errors, swapping the channels is equivalent to rotating the arrows. Rotation should preserve a single point and exchange should invert it. The only positive point satisfying both demands is 1. Yet the [one-body 95% set](problems/O18.md#12-dec-2026-one-body-under-ours37e-codex-pressure) is approximately

$$
[0,0.014]\ \cup\ [72.401,\infty].
$$

The point lands in the gap, exactly at the worst fit. [T87](definition/theorems/T87.md) explains the conflict. Insisting on a single symmetric point inside the set would require revisiting at least one of those demands.

**Where to resume.** For the comparison question, start with [O20 on ranking and pooling](problems/O20.md#12-dec-2026-later-which-ranking-and-what-has-to-survive-pooling-codex-pressure) and try to separate $D$ and $J$ by a requirement the observer actually needs. On disagreement between readings, read [R-2026-12-14-1](rulings.md#r-2026-12-14-1--the-equation-the-work-is-at-is-ours37e-the-instructions-that-make-the-discount-the-job-are-overwritten) first; [O14](problems/O14.md) holds the earlier attempts. For a total, start with the unknown split in [T92](definition/theorems/T92.md). A useful next argument should name the two answers it separates, the experiment or commitment that separates them, and the parts of the full record it uses.

---

**Source scope.** The path above follows the tester's probe history, rulings, theorem files, executable examples and open questions through the linked harvest. The two E27 discussions refer to [the separate exploration commit](https://github.com/canvalidk/Mass-estimator-testor/tree/3c61bdf47b31f9d02849fb94c266ee934092882e). For the historical reasoning the linked VD-docs texts and [October lemma list](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_mass_estimator_lemmas/mass_estimator_lemmas_2026-10-10.md) were selected from the [managed catalog](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/catalog.yaml) at one snapshot. The tester carries the subsequent experiments. The older equation and lemma numbering describe their own stage of the work.
