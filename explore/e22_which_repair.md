# Which parts of the common-instrument repair are forced?

All observations are of one fixed mass. The class is E22's common whitened rotation, including proportional correlated scalar instruments, with uniform error direction at every shared radius. Write \(c\) for the additive energy count, \(k,\ell\) for the minimum and maximum physical costs and \(q\) for the fixed Gaussian floor allowance. For \(c>1,\ell>k>0\), E21 accepts rises up to
\[
     \max\{q,\ u(c)k + a(c)k^2/(\ell-k)\}.
\]
E21 uses the Student coefficient \(u(c)\) and the coefficient \(a(c)\) given by its central integral. Exact agreement uses the floor. All comparisons below use exact curves.

Three earlier arguments bear directly on the question. E19 motivates the chi-square energy count; main's T82 explicitly records the freedom to choose an increasing count. E20 obtains identifiably sharp coefficients by constructing a sequence of experiments that violates coverage for any smaller choice. Its two-reading analysis also checks whether proposals that are optimal at separate inputs can hold simultaneously. T83 separates the additive evidence carried between batches from the function read off it. The fractional-count example below keeps E19's count itself fixed, so its freedom survives even after that earlier choice is granted. [E19](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e19-door-b-shared-fluke/SUMMARY.md) · [T82](../definition/theorems/T82.md) · [T83](../definition/theorems/T83.md)

## A necessary correction at each integer dimension

Fix \(M\ge2\) and \(0<\alpha\le0.1\). Keep the sharp Student coefficient \(u(M)\) and the displayed dependence on \(k,\ell\). Consider any alternative calibration with finite coefficient limits as \(c\uparrow M\), where the first coefficient tends to \(u(M)\) and the second tends to \(a_0\). Allow any floor negligible compared with \(R^2\) in the experiment below. Uniform coverage over common instruments at every radius **requires \(a_0\ge a(M)\)**. Together with E22's sufficiency proof, this makes \(a(M)\) the sharp lower boundary at this fixed Student coefficient, among rules of this form. The constraint is on the limiting coefficient from below. Finite nonzero observations in physical dimension \(M\) have \(c<M\).

Take \(M\) scalar readings, zero true pushes, a fixed physical truth (say mass 1), and the same unit-variance channel covariance with correlation \(\rho\) in every reading. In noise units draw a single uniform sphere direction and multiply by \(R\). For every fixed \(\rho<1\), each row energy diverges almost surely as \(R\to\infty\), hence \(c\uparrow M\). All costs divided by \(R^2\) depend only on the direction. First consider the unrestricted projective line. Its central Gram has spread \(G=\ell/k-1>0\), independent of the angle factor \(Z=\sin^2\theta\) of the true line from the minimizing line. The limiting rejection event is
\[
                      G^2 Z-u(M)G>a_0 .
\]
Its probability is exactly the defining central tail. The angle and spread have positive densities in their interiors, the spread has full positive support, and the boundary has zero probability. For \(0\le a_0<a(M)\) the limiting tail is therefore strictly above \(\alpha\). Smaller negative choices can only enlarge it. These statements also hold when the truth is fixed before choosing the covariance, by rotational invariance of the central Gram. [Central law and sufficiency](e22_common_signal.md)

The physical arc omits an angle \(\delta=\arccos\rho\) on a projective circle of length \(\pi\). Each unrestricted extremum has uniform projective direction, so the probability of losing either is at most \(2\delta/\pi\). Choose one *finite positive-definite common covariance* with this loss less than half the strict excess. On the event where both extrema are physical the costs entering the two tests coincide. On that event the normalized floor vanishes as \(R\) increases. Bounded convergence for the unrestricted rejection indicators then gives a **finite radius** where the physical rejection exceeds \(\alpha\). This proves necessity. For a fixed, prescribed instrument whose whitened arc is short, this argument alone does not establish sharpness.

This is the least-favorable-limit method from E20, now applied to the finite-spread correction. E20 used high signal followed by large radius to force the Student coefficient in the normal-floor and linear-scatter family. Here zero push and a long physical arc give an independent restriction on the other coefficient. Neither argument selects the formula \(k^2/(\ell-k)\) among all possible functions. [E20 width proof](https://github.com/canvalidk/Mass-estimator-testor/blob/ca5a26a/explore/e20_repeat_selection.md)

## At a fractional count the original calibration is uniformly improvable

For every observation with \(c>1\), the physical dimension \(M\) is an integer at least \(\lceil c\rceil\). For any deterministically chosen \(g\) satisfying
\[
                    c\le g(c)\le\lceil c\rceil,
\]
use the original coefficients at \(g(c)\) in the quote and retain the same floor as a function of the *original* count. This rule contains the covered fixed-\(M\) comparison on each observation, by E22's proved monotonicity. Its interval is contained in E21's at the same floor. The rule still carries and adds the original \(c\) when pooling batches. Only the report uses \(g\). At \(c\le1\) keep the original full ray. [Coefficient monotonicity](e22_effective_count.md)

For example, take \(g(n+s)=n+2s-s^2\) for integers \(n\ge1\), \(0\le s<1\). It is continuous across the integers, agrees there and is strictly larger at every noninteger. Both rules have the same strong-signal coefficient when \(c\to M\). Either can use the same diverging count-one floor to make its clipped cutoff continuous. This construction gives a strict improvement even if both rules must satisfy that continuity requirement.

**A finite distinction.** Take three unit scalar instruments measuring one body, with readings \((50,50),(50,50),(1,-1)\). The cost is \([5000(1-m)^2+(1+m)^2]/(1+m^2)\), with \(k=2,\ \ell=5001\). The effective count \(c=3-2e^{-2500}-e^{-1}\) lies between 2.63 and 2.633. Hence \(g(c)>2.86\). At 95%, the certified Student coefficient lower bound at 2.633 puts the original absolute cutoff above 37.26. The certified upper coefficients at 2.86 put the modified cutoff below 27.28. Mass 1.12 costs about 33.93. **The original accepts it and the tighter rule excludes it.** The proof applies over the same whole model, independent of how often these particular readings occur. [Executable coefficient and cost checks](../tests/test_e22_which_repair.py)

Moreover, iterating this continuous \(g\) increases each noninteger count toward its ceiling, since each application squares the distance from the next integer. Thus the first tightening is itself a provisional choice. The ceiling is the pointwise supremum of continuous reporting counts in this comparison on open integer bands. It jumps immediately to the right of an integer. Declaring tightness desirable rules out some choices but does not automatically produce a continuous optimizer. This argument proves dominance for the reported set; an additional power or reporting objective would be needed to elevate tightness to an axiom.

## Continuity at count one forces divergence, with no least continuous enlargement

Suppose the full ray is required at \(c\le1\). On exactly agreeing data with \(c>1\), the Student allowance vanishes, so a count-only floor \(b(c)\) is the entire allowance. Continuity of the clipped absolute cutoff on all unit scalar data requires
\[
                          \lim_{c\downarrow1} b(c)=+\infty .
\]
Indeed take \((L,L),(y,y)\). Then \(k=0,\ \ell=L^2+y^2,\ c=2-e^{-L^2}-e^{-y^2}\). For any fixed \(L>0\), \(c\) varies continuously and strictly through 1 at a positive \(y\). At that input the cutoff is \(\ell\). Continuity from above requires \(\liminf_{c\downarrow1}b(c)\ge L^2\). Let \(L\) be arbitrarily large. The same argument permits a data-dependent floor to depend on \(\ell\); it does not force all such floors to diverge along each bounded data path.

There is also **no pointwise least continuous clipped-cutoff majorant of the original E21 rule**, even restricted to covered majorants with its ordering and pooling. For every \(1<t<2\) the [E22 floor correction](e22_effective_count.md) is one such majorant. It agrees exactly with E21 for all \(c\ge t\), and at \(c\le1\). At each \(c>1\) choose \(t<c\). The pointwise infimum of these majorants is thus the original rule everywhere. That original clipped cutoff jumps on the agreeing path above for \(L^2>q\), so a least continuous majorant cannot exist. Many rates of divergence work. Continuity fixes the boundary behavior but does not fix the transition profile. This extends the infimum argument from E20's different two-reading problem to the actual ours37 count threshold. [Earlier two-reading proof](https://github.com/canvalidk/Mass-estimator-testor/blob/ca5a26a/explore/e20_agreement_width.md)
