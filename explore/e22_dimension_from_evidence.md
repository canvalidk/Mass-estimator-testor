# How many scalar readings does the evidence require?

For scalar readings of one body on a common instrument, the full evidence \((K,c)\) forces a stronger dimension bound than the count alone. In particular four moderate, equal-energy rows can prove that at least four readings were taken even when \(c<3\). The resulting covered quote can exclude a positive mass that even the ceiling of \(c\) retains. The physical energies here are in the declared noise units.

## Exact compatibility with a number of readings

Whiten the scalar rows in the common channel chart and write \(z_i\in\mathbb R^2\), \(e_i=\|z_i\|^2\),
\[
 G=\sum_i z_i z_i^\top,\qquad E=\operatorname{tr}G,\qquad
 c=\sum_i f(e_i),\qquad f(e)=1-e^{-e/2}.
\]
The cost on each whitened line is the quadratic form of \(G\) at its unit normal. Its values on a nondegenerate physical arc determine that symmetric matrix uniquely, since a homogeneous quadratic vanishing on an interval of slopes is zero. Thus \(E\), the ordered eigenvalues \(\lambda_1\ge\lambda_2\ge0\), and the rank \(r\) are already present in the full curve. No extra summary of the rows is assumed.

For \(E>0\), exactly \(n\) scalar slots allowing zeros can have these same \(K,c\) **if and only if**
\[
 n\ge r,\qquad
 c_{\min}:=f(\lambda_1)+f(\lambda_2)\ \le c\le\
 H_E(n):=n f(E/n).
\]
The upper equality forces all row energies to be equal. The lower equality forces the nonzero energies to be precisely the nonzero eigenvalues, up to permutation. If counting **nonzero** rows, for \(n>r\) the lower inequality must be strict. For \(n=r\) both endpoints are attained. At \(E=0\) all rows vanish and \(c=0\).

Here is an elementary proof, including attainability. For a proposed nonnegative energy vector with sum \(E\), the Gram is realizable exactly when \(\max_i e_i\le\lambda_1\) and there are enough rows for rank \(r\). Write each row as \(\sqrt{e_i}(\cos\theta_i,\sin\theta_i)\). The eigenvalue gap of their Gram is \(|\sum_i e_i\exp(2\mathrm i\theta_i)|\). The resultant lengths attainable by planar segments \(e_i\) form the entire interval \([\max(0,2\max_i e_i-E),E]\). Starting from one segment, appending a segment of length \(e\) to a resultant \(t\) permits lengths \([|t-e|,t+e]\). The continuously varying lengths form an interval and the endpoints give the stated formula by induction. Thus a gap \(\lambda_1-\lambda_2\) is achievable exactly under the claimed energy bound, and rotating the whole assembly aligns the desired eigendirections.

Concavity gives the upper bound on \(c\) by averaging. To minimize \(c\), move energy from a smaller occupied slot to a larger one until one empties or the larger reaches \(\lambda_1\). Strict concavity decreases the sum for any positive transfer. Since \(E=\lambda_1+\lambda_2\le2\lambda_1\), the endpoint vector is the spectrum padded by zeros. Conversely interpolate these padded energies linearly to the uniform vector \((E/n,\ldots,E/n)\). The maximal entry stays at most \(\lambda_1\), so every intermediate energy vector is realizable. The count varies continuously between extremes and all slots are occupied after leaving the padded endpoint. This proves the interval assertion including strict endpoint cases.

## A forced integer bound and a continuous comparison

\(H_E(x)=x(1-e^{-E/(2x)})\) increases strictly from zero to \(E/2\) as \(x\) runs from zero to infinity. Its derivative is \(1-(1+t)e^{-t}>0\), \(t=E/(2x)>0\). Every finite positive-energy input has \(0<c<E/2\). Write \(\nu(E,c)\) for the unique positive solution of \(H_E(\nu)=c\). On physically realizable data,
\[
           1\le\nu\le n,\qquad c<\nu,\qquad
           n_{\min}(K,c)=\max\bigl(r,\lceil\nu\rceil\bigr).
\]
The interval theorem makes \(n_{\min}\) the *largest universally valid lower bound on the integer dimension that these data imply*. An actual realization with exactly \(n_{\min}\) nonzero rows always exists. If \(c=c_{\min}\), only \(r\) nonzero rows are possible, and all larger slot counts differ by padding. If \(c>c_{\min}\), all integer counts above the minimum are also possible with every row nonzero.

If the raw list of rows is available its length can of course be counted. The compatibility theorem addresses a series which has been pooled to the existing carried state; it also explains which lower bounds survive arbitrary exact zero padding.

The number \(\nu\) is continuous on realizable inputs with \(E>0\), equals \(n\) for equal energies, and equals 1 precisely when only one row has positive energy. Indeed \(H_E(1)=f(E)\) and \(f(x)+f(y)-f(x+y)=f(x)f(y)>0\) for two positive energies. In particular, observing \(c=1\) at a finite \(E\) implies \(\nu>1\). This separates the observable one-row face from the reporting convention that keeps all masses for every \(c\le1\).

E22's monotone-coefficient result lets the quote use either \(\nu\) or \(n_{\min}\) as a comparison dimension while continuing to pool the original \((K,c)\). At every observation the comparison dimension is at most the true physical dimension, so the resulting set contains the covered physical-dimension comparison. The ceiling and rank in the integer rule can jump. For the continuous comparison use the full ray at \(\nu=1\), and at \(\nu>1\) use coefficients at \(\nu\) plus E22's decreasing floor \(b(\nu)\), with \(b(x)\to\infty\) as \(x\downarrow1\) and \(b(x)=q\) above the chosen transition. Continuity of the clipped cutoff follows from the earlier proof with \(\nu\) as argument. At zero total energy \(0\le K\le E\), so the resolution floor already includes the entire ray nearby. At \(c>1\) the repaired quote is contained in the corresponding earlier continuous quote because \(\nu>c\) and both coefficients and floor decrease. For \(c\le1\) the earlier quote was the full ray. Thus the physical one-scalar requirement can be met while passing continuously through \(c=1\) at finite energy. [Earlier continuity argument](e22_effective_count.md) · [Count-only comparison and its limits](e22_which_repair.md)

Dimension compatibility is exact under these premises. Efficiency of a confidence rule remains a separate question. Comparing to \(\nu\) is one continuous choice. For instance applying the earlier fractional-count tightening to \(\nu\) also preserves the upper bound by the physical dimension and still agrees at all integer \(\nu\). The rank and energy conclusions use scalar row counts. A declared vector reading applies a different chi-square CDF to its block energy.

## Applying the fixed-instrument bound after pooling

For independent scalar force and acceleration channels, the whitened physical arc is a quadrant. At 95% the proved dimension-three E21 comparison on this quadrant has sharp coefficient \(u_3=361/39\) for the Student term and a uniquely least second coefficient \(a_*\approx299.104\). The code uses its proved upper bound \(299.16\). This improves the earlier common-instrument bound derived over all channel correlations. The corresponding physical cutoff \(C_3\) uses the usual Gaussian floor. [Fixed-instrument proof and directed certificate](e22_fixed_arc_forcing.md)

The evaluator can exploit this result without storing the physical row count. Call the inferred reporting dimension \(x\), either \(\nu\) or the integer comparison. For \(x\le2\) use the preceding cutoff \(C_x\). For \(x>2\), with both cutoffs clipped to the physical maximum, use
\[
          (1-w)C_x+w\min(C_x,C_3),\qquad w=\min(1,x-2).
\]
If the true dimension is three, \(x\le3\) and \(C_x\) contains \(C_3\), since the original coefficients are monotone and its dimension-three second coefficient exceeds 299.16. Both cutoffs then retain the certified three-dimensional set. If the true dimension is at least four, \(C_x\) contains the covered original fixed-dimension set. So does \(C_3\), since \(u(4)<3.4<361/39\), \(a(4)<227<299.16\), and both coefficients decrease thereafter. A true dimension below three cannot trigger the change. For \(x>2\) the fading floor is already the ordinary Gaussian floor. These inclusions prove coverage for the exact comparison even with a data-dependent weight. The linear transition is one continuous choice. It does not claim to be forced. Computing with a smaller certified \(x\) and outward bounds on the physical extrema preserves containment, because the original cutoff decreases with \(x\) and the weight on the tighter cutoff increases with \(x\).

At 1,024 calibration cells the reference gives about **[0.74853, 2.11005]** on the unit-instrument readings \((11,10),(10,9),(12,8)\). Switching the fixed-arc refinement off gives about **[0.59921, 2.82833]**. Both quote the evidence for the same physical mass at the same nominal level.

## Four rows that visibly need four

Use unit scalar covariances, two readings \((5/4,1)\) and two \((1,5/4)\). Every energy is \(41/16\), \(E=41/4\), and \(c=4(1-e^{-41/32})\) lies strictly between 2.88 and 2.90. At this energy even three optimally balanced readings could supply only \(3(1-e^{-41/24})<2.46\). Here \(\nu=n_{\min}=4\). The eigenvalues are \(81/8,1/8\), the physical minimum is \(k=1/8\), and the cost at either physical endpoint is the maximum \(\ell=41/8\).

Every previous count-only comparison \(c\le g(c)\le\lceil c\rceil=3\) retains the whole ray at 95%. Already at 3 the Student odds are \(361/39\) and the second coefficient exceeds 1300 by a directed lower sum for its central tail. The absolute cutoff exceeds \(\ell\) before clipping. At the forced dimension 4 the upper Student cutoff is below 1.26; the larger Gaussian floor gives \(k+q\approx3.96646\). Mass \(1/20\) costs more than 4.62, so it is excluded. The floor correction for fading evidence gives the same conclusion since both comparison counts are beyond its transition. [Executable checks](../tests/test_e22_dimension_from_evidence.py)

## A certified scalar quote

The [scalar evaluator](e22_scalar_dimension.py) pools the same rational arc and lower count as the original common-instrument export. If \(K(m)=(A+B m+C m^2)/(1+e m+f m^2)\), the whitened trace is \([4(fA+C)-2eB]/(4f-e^2)\). This follows from the projected energy identity in the [common export](e22_common_export.md). Rank is determined exactly by whether \(4AC-B^2\) is positive, with the zero-energy case handled separately.

Starting at the safe lower bound \(\max(1,c_{\rm lo})\) for positive energy, the code promotes a trial value \(x\) only if an upper bound on \(H_E(x)\) lies at or below the supplied lower bound \(c_{\rm lo}\). For this comparison the exponential in \(H_E\) is bounded **below**, then subtracted. A successful trial certifies \(x\le\nu\), including at exact equality. Doubling followed by bisection returns a rational lower bound \(\nu_{\rm lo}\); \(\max(r,\lceil\nu_{\rm lo}\rceil)\) is consequently safe in the integer comparison. An inconclusive numerical comparison can give a conservative count. The outward-containment guarantee covers the returned mass intervals on the supplied numeric inputs. Finite precision can leave extra width.

~~~python
from explore.e22_scalar_dimension import scalar_dimension_quote_95
from met.ours34 import scalar

rows = [scalar(1.25, 1, 1, 1), scalar(1, 1.25, 1, 1)] * 2
quote = scalar_dimension_quote_95(rows)  # lower enclosure of the real comparison count
~~~

On these readings the outer interval endpoints are approximately 0.1174523 and 8.5140937. Set \(\texttt{integer=True}\) to use the certified lower bound on the integer dimension; its ideal cutoff can jump. Both comparisons use the same stated count-fading floor on their own reporting count and reject vector-block input.
