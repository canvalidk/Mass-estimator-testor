# What the mass readout composition proof can force about a quote

The [audited composition proof](../docs/vd-docs-context/mass_readout_composition_uniqueness_2026-09-06.md) concerns a *supplied joint law* of positive force and acceleration magnitudes \(X,Y\). Its two identities are evaluated on the same coupling. They force the point \(E[X]/E[Y]\) on the stated domain with calibration, magnitude-law dependence and continuity. The proof assumes neither a way to infer the joint law from readings nor a confidence level. Here are two ways to test whether those identities can also select the width of a quote.

## Transferring both identities to standalone sets collapses the sets

Work in fixed reference units. For strictly positive bounded \(X,Y\), let \(Q(X,Y)\) be a nonempty set of positive masses. Require exact deterministic calibration \(Q(x,y)=\{x/y\}\). For sets write \(S+T=\{s+t:s\in S,t\in T\}\) and \(S^{-1}=\{1/s:s\in S\}\). Suppose the two point identities lift to the following equalities for all the couplings allowed by the source:
\[
\begin{aligned}
Q(X_1+X_2,Y)&=Q(X_1,Y)+Q(X_2,Y),\\
Q(X,Y_1+Y_2)^{-1}&=Q(X,Y_1)^{-1}+Q(X,Y_2)^{-1}.
\end{aligned}
\]
Then **every \(Q(X,Y)\) is a singleton**. This holds for disconnected and nonclosed sets as well as intervals. It needs no coverage or continuity assumption.

Take constants \(a>\operatorname{ess\,sup} X\) and \(b>\operatorname{ess\,sup} Y\). In the second identity, hold force \(a\) fixed and use the complementary accelerations \(Y,b-Y\). The output on the left is the singleton \(\{b/a\}\), so \(Q(a,Y)^{-1}\) has to be a singleton. Indeed any two distinct elements of one summand would remain distinct after addition to the very same element of the other nonempty summand. Now hold acceleration \(Y\) fixed and use the complementary forces \(X,a-X\) in the first identity. The resulting \(Q(a,Y)\) is a singleton, forcing \(Q(X,Y)\) to be a singleton too. On bounded positive laws the additional point-readout assumptions of the source identify its member as \(E[X]/E[Y]\): the two-order argument uses constants and additions and its averaging argument uses bounded iid copies, all available on this domain.

For an explicit coupling, take \(Y=1\), let \(X\) be equally likely to be 1 or 3, and let the second force be \(4-X\). Both marginal laws are identical. The total force is exactly 4. Any law-dependent quote obeying the first identity therefore gives \(\{2\}\) for the first ratio, even though its two realized values are 1 and 3. Changing to the coupling with second force \(X\) leaves the marginals identical but makes the total force 2 or 6. Exact propagation from a joint law can distinguish the two couplings. Combining two cuts by Cartesian addition discards that information. The counterexample concerns the necessary closure of the old readout theorem. A propagated ratio law, a fixed true mass, and a repeated-sampling coverage claim are three distinct objects.

## A witness using four readings of one fixed body

There is also an obstruction within E22's actual type. It needs no second body and no assumption about the readout of a latent magnitude law. Consider the common scalar instrument with independent unit channel errors. Each singleton \((5,5)\) or \((5,-5)\) has energy 50, measured count \(1-e^{-25}<1\), and therefore gives the same full quoted ray, even if the count is carried with it. Consider these two series:

* Series A consists of four copies of \((5,5)\).
* Series B consists of two copies of \((5,5)\) and two of \((5,-5)\).

The variable signs are measured values; both series are legitimate observations in a one-body experiment at a fixed true mass. The aggregate count is exactly the same, \(4(1-e^{-25})>3\). At mass \(m\), the two pooled curves are
\[
 K_A(m)=100(1-m)^2/(1+m^2),\qquad K_B(m)=100.
\]
Series A has minimum zero at 1. Only the 95% resolution floor, \(\chi^2_{1,.95}<4\), remains above the minimum in the E21 formula. It rejects \(m=1/3\) at cost 40. Series B is flat and keeps every mass. Every singleton quote and count available to a proposed pooled-quote operation is identical across the two series. Hence *no deterministic function of those standalone cuts and counts*, even one allowed to take all four at once, can reproduce both results. This also holds for exact singleton dimension in place of measured count. The [common-instrument cutoff](e22_common_signal.md) receives the uncut cost curve, which distinguishes the series.

The point theorem supplies a forcing argument for the mass readout conditional on its latent-law hypotheses. At the level of an E22 fixed-mass report, preserving the information to combine readings requires keeping more than their quoted intervals. That conclusion agrees with [T83 on the combination rule](../definition/theorems/T83.md) and the [main ruling on uncut evidence and reporting](https://github.com/canvalidk/Mass-estimator-testor/blob/61d0de8/definition/bounds.md). The reciprocal-spread power remains a separate question about reporting on the pooled curve.
