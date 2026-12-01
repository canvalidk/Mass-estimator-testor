# Using the reading count on the full 3D input type

One reading supplies two measured 3D vectors and their uncertainty, including on transverse components in a nominally one-direction setup. The list has a known length \(N\). On E22's full common rotating instrument there are \(M=3N\) scalar component pairs; this is arithmetic on the declared list. The reported mass is one scalar. The energy count \(c\) in E21's default is a different statistic. Denote the pooled cost curve and that statistic by \(S=(K,c)\). The present results use a full common rotating design, including the isotropic instrument with six finite unit errors per reading. There is no claim here for every full \(6\times6\) covariance.

There are two distinct promises concerning an observed zero-zero vector pair \(0\). Its contribution to \(S\) is identically zero. One may additionally require the *quoted set* to be unchanged on inserting it. The latter is the hypothesis in the zero-neutral quote results below. The project records L20 as a property of the law and separately discusses the scope of the report. A nonzero noisy observation from a physically unpushed body has its ordinary contribution. [L20](../definition/premises.md) · [Two-layer ruling on main](https://github.com/canvalidk/Mass-estimator-testor/blob/61d0de8/definition/bounds.md)

## If the quote sees the count and only the old summary

Let \(T_N(S)\) be any deterministic answer after pooling. If appending an observed zero leaves the quote unchanged, then for every summary attainable at length \(N\),
\[
                         T_N(S)=T_{N+1}(S).
\]
Consequently any two lists with the same \(S\) receive the same quote, even when their declared lengths differ. Pad the shorter list with observed zeros to the length of the longer one. The first equality preserves its answer at each step; the final report sees identical \(N,S\). Conversely every function of \(S\) alone satisfies this padding condition. This is an exact characterization on attainable data. It uses no continuity, estimation model, test level or asymptotics. The same argument works for any zero-neutral summary on a fixed instrument.

This corrects the interpretation of the [four-versus-three proof](e22_full_3d_readings.md). Supplying \(N\) removes that proof's information restriction if a report is free to depend on raw length. If the quote must also be exactly zero-neutral, then \(N\) alongside just \(K,c\) cannot remove the obstruction. Explicitly, apply \(T_{4n}\) to the two experiments' Gram-and-count summaries. In B this function agrees with \(T_{3n}\) by padding B's observations. The contiguity argument now applies to the same measurable function at each \(n\). A sharp ordinary 95% repeat width in A again gives limiting coverage 91.0375% in B. No one is being asked to estimate how many readings were submitted. The argument concerns which distinctions can affect an invariant quote after compression.

## What can be inferred about occupied readings even after pooling

If only the summary and list length remain, there is an exact test of whether some submitted reading *could have been* zero. This is a different question from counting the submitted list. On the isotropic 3D instrument put \(f(e)=3F_{\chi^2_6}(e)\) and read \(E\) as the trace of the Gram. For \(E>0\) and \(j\ge1\) define
\[
 L_j=\min_{0\le x\le E/j}\{(j-1)f(x)+f(E-(j-1)x)\},
 \qquad U_j=\max_{1\le h\le j}h f(E/h).
\]
Then **\(j\) submitted readings, permitting observed zeros, can produce the exact pooled curve and count if and only if \(L_j\le c\le U_j\)**. If \(N>1\), a zero block is possible in an \(N\)-reading representation precisely when the criterion holds at \(j=N-1\). The first feasible \(j\) is the sharp minimum number of nonzero readings consistent with the evidence. At \(E=0\) that minimum is zero.

For the proof, any nonnegative energy allocation with sum \(E\) can realize the given Gram \(H\): assign block \(i\) the Gram \((e_i/E)H\), always realizable by two three-component columns. Thus it is enough to optimize \(\sum f(e_i)\) on an ordinary simplex. Continuity and connectedness give the whole interval between the extremes. Here \(f'(x)=3x^2e^{-x/2}/16\), strictly increasing for \(0<x<4\) and strictly decreasing for \(x>4\). At a constrained extremum all positive entries have equal derivative, hence at most two distinct positive energies. A minimum cannot contain a zero since transferring a small amount from a positive entry lowers the sum. Two entries greater than 4 cannot occur at a minimum because their second derivatives are negative. Equal derivatives therefore make all its entries equal, or give one larger entry and \(j-1\) equal smaller ones. This gives \(L_j\).

For a maximum, distinct positive entries \(a<b\) of equal derivative would obey \(b-a=4\log(b/a)\). Along their two-entry energy transfer the second derivative equals \(f'(a)(2/a+2/b-1)>0\). Indeed with \(r=b/a>1\) the inequality is \(r-1/r>2\log r\), strict by differentiation. Such a pair cannot be maximal, even on a boundary face. All occupied entries at a maximum therefore share the energy equally, giving \(U_j\).

For example, four full vector readings with whitened energy 1 each have \(E=4\) and \(c=4f(1)\approx0.17265\) in the convention whose maximum is \(3N\). On \([0,4]\) the count function is strictly convex, so three slots with the same total energy must give \(c\ge3 f(4/3)\approx0.27191\). Here the pooled evidence certifies that all four readings were nonzero even though their fractional count is tiny. This is an occupancy statement, not evidence that the mass is tightly determined. The calculation can also be used conservatively by comparing at three times the minimum feasible number (at least three on a nonempty list), via the monotonicity below. This yields a zero-neutral comparison without extra summaries. Sharp ordinary repeat width on all admissible experiments would still contradict the padding result above.

## If the quote can inspect the submitted readings

Using the supplied \(3N\) directly in the [known-count report](e22_persistent_push.md) gives its all-radius coverage and its ordinary repeat-width result. It can also change the reported set when an identically zero reading is appended.

For an explicit 95% example, let the smaller eigenvalue of the whitened Gram be \(k=100\), the eigenvalue gap \(D=40000\), and the minimizing physical mass be 1 on the unit instrument. One *single 3D reading* realizes this: in the parallel/residual basis at mass 1 choose spatial vectors \((\sqrt{40100},0,0)\) and \((0,10,0)\), then rotate back to the force/acceleration channels. The third measured components have the same unit uncertainty as the others. At mass \(6/5\) the cost rise is \(40000(m-1)^2/[2(1+m^2)]=20000/61\). The full spread \(X=D/k=400\) exceeds both calibrated bump transitions for \(d=2\) and \(d=5\), as checked by the explicit upper bump below. With \(M=3\) the allowed rise is about 950.54; with \(M=6\) it is about 132.93. Both exceed the resolution floor. Thus adding an observed zero vector pair to the list reverses this decision in the raw-length formula. [Numerical witness](../tests/test_e22_known_reading_count.py)

If exact-zero identity alone is required, count the complete vector readings whose measured six-vector is nonzero and use that count in place of \(N\). This uses only the original input. On every positive sphere a particular full reading being exactly zero has probability zero (for a single reading its zero set is at most one direction). At radius zero all observations fit the true mass. Thus this convention preserves coverage and ordinary repeat precision. In the example above it is discontinuous: append \(\epsilon z\) for any fixed nonzero vector pair \(z\). Every positive \(\epsilon\) uses \(M=6\), while \(\epsilon=0\) recovers \(M=3\); the candidate decision has a strict gap on both sides.

## A continuous use of known length, with no additional measurement input

Here is one existence construction on the actual list. It illustrates the difference between *available at acquisition* and *recoverable after compression*. Let \(e_i\) be the full six-dimensional whitened energy of reading \(i\), \(E=\sum_i e_i\), and choose
\[
            n_z=\max\{1,\ N-\textstyle\sum_i (1-E e_i)_+\}
                =\max\{1,\ \textstyle\sum_i\min(1,E e_i)\}
\]
on a nonempty list. Give the empty list the full ray. The correction discounts only readings within this small neighborhood of zero. It is one provisional rule in squared noise units. Its shape is not a project ruling or a fitted parameter. Adding an exact zero increments \(N\) and the correction by exactly one. The whole curve and \(n_z\) vary continuously on fading a reading. Every nonempty list has \(1\le n_z\le N\), including a singleton, whose comparison always uses all three component pairs.

For \(d=3n_z-1\ge2\) and \(0<\alpha\le0.1\) use the conservative closed-form variant of the known-count shape. Write \(u=F^{-1}_{1,d}(1-\alpha)/d,\ \rho=\sqrt{1-\alpha^{2/d}},\ a=4\rho/(1-\rho)\), \(X_c=2u+2\sqrt{u^2+u}\). Let \(k,\ell\) denote the *physical* extrema. Compute the full-Gram eigenvalue gap relative to its smaller eigenvalue, \(X\), from the physical curve. Define
\[
 b_d(X)=(a-X)_+ +
 \begin{cases}
 X_c/2,& X\le X_c,\\
 2u(1+X)/(X+\sqrt{X^2-4u(1+X)}),&X>X_c .
 \end{cases}
\]
At \(X=\infty\) use \(b_d=u\). On a flat curve return the whole ray. Otherwise use the clipped cutoff \(\min(\ell,k+\max(q,k b_d(X)))\) with \(q=\chi^2_{1,1-\alpha}\). At a positive integer physical dimension this upper bump gives the known coverage by the [central bump bound](e22_persistent_push.md). It may be conservative at weak signals.

For fixed \(X\), \(b_d(X)\) decreases weakly as real \(d\) increases. Both \(a\) and \(u\) decrease, the latter by the [Student comparison](e22_effective_count.md). In the root branch, \(b_0(X-b_0)=u(1+X)\) with \(b_0<X/2\), so the lower root increases with \(u\). The plateau increases with \(u\) as well, and the two expressions join at \(X=X_c\). Since \(3n_z\le3N\), this data-dependent rule contains the covered known-\(3N\) report pointwise. There is no independence assumption about the calculated discount. The clipped cutoff is continuous: the branches match, \(u\) is the limit at infinite spread, and the positive floor retains the full ray in a neighborhood of every flat curve. With \(E=0\) the retained set is likewise the entire ray. These conclusions include exact-zero identity for the quote. The raw energies can be read directly from the list. If batches are discarded before quoting, it suffices to retain their energy multisets along with the additive Gram and merge by multiset union; \(n_z\) itself is computed after pooling. A caller restricted to \(N,K,c\) cannot assume that access.

**Why the ordinary repeat width survives.** On ordinary full 3D Gaussian repeats this construction uses *exactly* \(n_z=N\) with probability tending to one, even for very uneven deterministic pushes. The same holds on spheres of radii \(R_N\) with \(R_N/\sqrt{6N}\to\tau>0\). At fixed radius put \(P=\|\mu\|^2\). Since \(E=P+R_N^2+2\mu^\top\varepsilon\) and the variance of the last term is \(4PR_N^2/(6N)\), Chebyshev gives
\[
 \Pr\{E<(P+R_N^2)/2\}\le16PR_N^2/[6N(P+R_N^2)^2]\le4/(6N).
\]
For \(N\ge2\) the marginal six-dimensional error of any single reading has maximum density \(\Gamma(3N)/[\pi^3 R_N^6\Gamma(3N-3)]\), bounded uniformly when the radius per component is bounded away from zero. This follows by projecting the uniform sphere onto six coordinates (the squared length fraction is \({\rm Beta}(3,3N-3)\)). Translation by an arbitrary fixed signal cannot increase the maximum density. A ball of squared radius \(h\) in six coordinates has volume \(\pi^3 h^3/6\). On the preceding high-energy event any \(Ee_i<1\) entails \(e_i<2/R_N^2\). By a union bound the probability of even one such small block is at most \(O(N^{-2})+4/(6N)\). For Gaussian errors, condition on their radius, whose squared length divided by \(6N\) tends to one; the bounds are uniform on a fixed neighborhood of that value. Thus the continuous rule agrees with the known-count rule on the whole observed curve with probability tending to one. It inherits that rule's sharp width on identifying repeat sequences wherever the floor permits it. Nothing here selects a unique treatment of intermediate finite-energy readings.
