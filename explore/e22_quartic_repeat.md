# Five more additive sums suffice for a repeat-calibrated scalar report

The [four-versus-three proof](e22_repeat_information.md) shows that a cost curve and E21's effective count cannot give both all-radius coverage and sharp ordinary repeat width. The [energy-function repair](e22_zero_neutral_repeat.md) proves existence by retaining a function of the scalar row energies. Here a fixed-size addition suffices. The key is knowing what the residual vector looks like at *the true mass*, a consequence of the two measured channels and the shared spherical error.

## Carried evidence

Use one common scalar instrument. Let \(z_i\) be each whitened pair and \(n_t\) the whitened unit normal to a candidate mass line. In addition to the Gram matrix (equivalently the physical curve \(K\)) and effective count \(c\), carry the binary quartic
\[
 Q_4(t)=\sum_i(n_t^\top z_i)^4 .
\]
It has just five coefficients, the sums of \(z_{i1}^{4-j}z_{i2}^j\) for \(0\le j\le4\). Frame changes transform a fourth-order tensor, and evaluating on the transformed normal gives the same scalar. These entries add across same-body batches, and each is zero on an exactly zero row. The carry does not need an external push scale, an integer row count, or an energy multiset. No minimality of five entries is claimed.

At the true mass \(t\), conditional on any positive shared radius, the \(M\) scalar residuals form a spherically symmetric vector with zero mean and uniform direction. In particular if \(K(t)>0\),
\[
 W(t)=Q_4(t)/K(t)^2\ \overset{\rm law}=\sum_{i=1}^{M}D_i^4,\qquad D\sim{\rm Unif}(S^{M-1}).
\]
Its mean and variance are
\[
 m_j=3/(j+2),\qquad v_j=24(j-1)/[(j+2)^2(j+4)(j+6)]
\]
at dimension \(j\). Indeed \(E W^2=(9j+96)/[(j+2)(j+4)(j+6)]\) by the fourth and eighth moments of a uniform direction (equivalently the Dirichlet law of its squared coordinates). These calculations also give \(W=1\) for a single coordinate. This is a pivot under the candidate being true; applying it to a best fit as if it were truth would require another argument.

## Finite-radius construction

For example, in the matched four-row and three-row experiments, at their common truth the expected added \(Q_4\) is respectively \(4\cdot3=12\) and \(3\cdot3(4/3)^2=16\) per block. Thus this statistic separates the specific experiments by ordinary averaging even though their four original means agree and their original aggregate laws are mutually contiguous. The estimator can evaluate the tensor on every candidate; the construction does not ask which candidate is true in advance.

Fix \(0<\alpha\le0.1\) and set \(\delta_j=\min(\alpha/2,j^{-1/4})\). The choice is provisional. Let \(L_j=\max(1/j,m_j-\sqrt{v_j/\delta_j})\). The deterministic inequality \(W\ge1/j\) at true dimension \(j\) and Chebyshev's inequality give \(\Pr(W<L_j)\le\delta_j\).

For each integer \(j\ge\max(1,\lceil c\rceil)\), use the [known-dimension cost cutoff](e22_persistent_push.md) at rejection level \(\alpha-\delta_j\), denoted \(C_j\). Use the full interval for \(j=1\). For clarity use the scale-free cutoff enlarged by the *same* absolute floor \(k+q,\ q=\chi^2_{1,1-\alpha}\) for every \(j\). Coverage of the scale-free cutoff already holds before enlargement. The set \(S\) of candidate masses consists of those for which at least one such \(j\) satisfies
\[
              K(t)\le C_j,\qquad K(t)=0\ \text{or}\ W(t)\ge L_j .
\]
The two conditions in this display are conjunctive, with the disjunction confined to the second condition. Report the physical cost sublevel with absolute threshold
\[
        \min\{\ell,\ \max(k+q,\ \sup_{t\in S}K(t))\}.
\]
Use just the floor when \(S\) is empty. This last step enforces ordering by fit and keeps every best mass. The construction is a mathematical quote. It does not depend on dividing an observed data series into artificial blocks.

The actual physical dimension \(M\) is eligible since \(c\le M\). On any positive error sphere its cost test loses at most \(\alpha-\delta_M\) and its residual-direction test loses at most \(\delta_M\) at the true mass. A union bound and the final enlargement give at least \(1-\alpha\) coverage with no independence assumption. At radius zero the truth has cost zero. Flat curves retain the whole ray. The same carried values and quote survive any exact zero padding. This proof does not claim global continuity at a test boundary or on fading rows.

## A finite evaluation with an explicit conservative calibration

The existence construction can also use an explicit upper bound on the central bump. At level \(\beta\) and residual dimension \(d\), let \(\rho=\sqrt{1-\beta^{2/d}}\). The central \(1-\beta\) quantile of the full spread is \(2\rho/(1-\rho)\). Taking the bump location \(a=4\rho/(1-\rho)\) dominates the calibrated location by the [central-tail argument](e22_persistent_push.md). The cutoff therefore remains covered and \(a=O(d^{-1/2})\) keeps all the ordinary-repeat conclusions. This conservative version relinquishes exact central calibration.

For a fixed nonflat curve with \(0<X<\infty\), only finitely many \(j\) can improve on the floor. A termination check uses \(\beta=\alpha/2\), which dominates every eligible cutoff in the following upper bound. As \(d\) increases, \(\rho\) and \(u=F^{-1}_{1,d}(1-\beta)/d\) decrease to zero, as does \(X_c(d)=2u+2\sqrt{u^2+u}\). Once \(a<X,\ X_c(d)<X\), the bump has vanished for all subsequent dimensions and all actual levels \(\alpha-\delta_j\). The actual lower root there is bounded above by the lower root at this \(u\), since it increases with \(u\) on that branch. Once \(k\) times that upper root is at most \(q\), all subsequent cuts contribute only the floor. Doubling a trial dimension finds such a bound. At \(X=\infty\) the lower root is \(u\); at \(k=0\) every dimension at least two already contributes just the floor. The finite \(j=1\) case is handled separately. [Student coefficient monotonicity](e22_effective_count.md)

At each remaining dimension the eligibility inequality is \(Q_4(t)\ge L_j K(t)^2\), including \(K(t)=0\) since both sides then vanish. In a slope chart the common positive denominator clears and this is a polynomial inequality of degree at most four. The cost bound has degree at most two. Their endpoints, the two physical boundaries, and stationary points of \(K\) inside the eligible arcs suffice to compute the largest passing cost; retain isolated roots as well as intervals. The result is a finite specification without a mass grid. A polynomial solver with certified endpoint handling has not been implemented in this cycle.

## Repeat-width proof

Take independent unit Gaussian scalar pairs, one fixed interior true mass, and deterministic pushes with total squared signal divided by \(M\) tending to \(s\in(0,\infty)\). Convergence of the block energies is unnecessary. The normalized cost curvature \(D/M\to s\), \(X=D/\lambda_{\min}\to s\), \(k/M\to1\), and \(\hat t-t=O_p(M^{-1/2})\) by the [repeat theorem](e22_persistent_push.md). Put \(b_*=q(1+1/s)>q\).

1. **All possible passes are local.** The bounded independent row counts have means at least \(1/2\) by Gaussian integration. With probability tending to one \(c\ge M/3\). For all eligible \(j\) the critical spreads and central bumps of \(C_j\) are then \(O(j^{-1/2})\) uniformly, because \(\alpha-\delta_j\ge\alpha/2\). The active branch on a compact neighborhood of \(s\) is the quadratic lower root. Its relative allowance is \((q(1+1/X)+o(1))/j\), uniformly for all \(j\ge M/3\), since the Student quantiles at level \(1-\alpha+\delta_j\) tend to \(q\). All candidate costs passing any \(C_j\) lie within \(O_p(1)\) of the minimum, hence within \(O_p(M^{-1/2})\) of truth. On a fixed proper projective arc and at an interior truth this is a single local neighborhood with probability tending to one.

2. **Their residuals measure dimension.** Uniformly on any such tight neighborhood \(MW(t')\to3\) in probability. At truth the residual entries are independent standard normals, so \(K(t)/M\to1\) and \(Q_4(t)/M\to3\). At displacement \(O_p(M^{-1/2})\), the residual vector changes in fourth norm by \(O_p(M^{-1/2})\|U\|_4+O_p(M^{-1})\|V\|_4=O_p(1)\), since \(\|U\|_4\le\|U\|_2=O_p(\sqrt M)\). This change is negligible compared with \(\|V\|_4\) of order \(M^{1/4}\). The same argument in second norm gives uniform \(K(t')/M\to1\). Concentrated pushes are included.

3. **The dimension test determines the leading width.** Here \(L_j=(3+o(1))/j\) since \(j\delta_j\to\infty\). Uniformly over \(j\ge M/3\) and candidate passes, \(W(t')\ge L_j\) therefore implies \(j\ge(1-o_p(1))M\). This bounds the final absolute rise above \(k\) by \(b_*+o_p(1)\), since the floor is smaller. Conversely, for any fixed \(\epsilon>0\) take \(j=\lceil(1+\epsilon)M\rceil\). It is eligible on every sample and \(M L_j\to 3/(1+\epsilon)<3\). With probability tending to one **all** angles of its local sublevel pass the dimension test, by step 2. Its unclipped upper rise tends to \(\max(q,b_* /(1+\epsilon))\), and ordinary sublevel boundary angles on the arc attain it. Letting \(\epsilon\downarrow0\) gives convergence in probability of the final absolute rise to \(b_*\). The half-width thus matches the \(1-\alpha\) quantile of the actual point motion.

The information that the earlier impossibility proof requires can therefore be supplied by five additive measurement statistics. Normalized fourth residual moments distinguish dimensions where channel energies and effective count alone allow incompatible repeat precisions. The choices made to exhibit sufficiency leave the finite-sample rule open. [Executable checks](../tests/test_e22_repeat_precision.py)

## A continuous version with the same five sums

The hard feasibility cut above proved coverage and sharp repeat width. The following enlargement proves that global continuity of the *clipped cost threshold* is compatible with both. It also preserves exact zero padding. Use the explicit conservative bump and the common floor \(B=k+q\). Put \(h(x)=\max(0,\min(1,x))\). At \(K(t)>0\) define
\[
 V_j(t)=[\min\{K(t),C_j\}-B]_+
 \,h(1+j-c)
 \,h\!\left(1+j^{5/4}[W(t)-L_j]\right)
 \,h\!\left(1-[K(t)-C_j]_+/q\right).
\]
Set \(V_j(t)=0\) at \(K(t)=0\), and take the threshold
\[
                  C=\min\{\ell,\ B+\sup_{j\ge1}\max_{t\in I}V_j(t)\}.
\]
For any candidate passing the hard tests at an eligible \(j\), all three factors equal one, so the new sublevel includes it. Thus the coverage proof survives pointwise enlargement. The factors permit a discrepancy of at most one in the count, \(j^{-5/4}\) in the dimension test, and \(q\) in the candidate's cost. These tolerances are provisional numerical choices, functions of already specified quantities.

At any positive contribution \(j>c-1\), \(W(t)>L_j-j^{-5/4}\), and \(K(t)<C_j+q\). Thus step 1 of the repeat proof still localizes contributing angles to \(O_p(M^{-1/2})\). In step 3 the relaxed dimension threshold is still \((3+o(1))/j\), so \(j\ge(1-o_p(1))M\). Each contribution is at most \([C_j-B]_+\). This gives the same asymptotic upper bound, while inclusion of the hard rule gives the lower bound. The continuous version has the same sharp repeat width.

For continuity, if \(\ell-k<q\) the clipped threshold is identically the physical maximum in a neighborhood. At any other observation the contrast is nonzero, \(k\) is locally bounded, and the full spread \(X\) is locally bounded away from zero (possibly infinite at rank one). The finite termination check above holds uniformly in a neighborhood by using a smaller fixed positive lower bound on \(X\) and a larger upper bound on \(k\). Monotonicity of the lower root in \(X\) on the large-spread branch follows from \(t(X-t)=u(X+1)\), giving \(t'=(u-t)/(X-2t)\le0\). Thus only finitely many \(j\) can contribute in that neighborhood. Each \(C_j\) is continuous there, also at \(X=\infty\) by the lower-root limit. At \(K(t)=0\) the entire contribution vanishes in a neighborhood since \(B\ge q>0\). Everywhere else all factors are continuous in the observations and physical angle. Maximizing a continuous function over the compact arc, taking a finite maximum, and clipping preserve continuity. This claims continuity of the threshold in the evidence, including a row approaching zero, with no claim about individual endpoint labels at a change of set topology. The softened angular maximization is piecewise rational in a slope chart and remains a finite mathematical prescription.
