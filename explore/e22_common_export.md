# A 95% quote for one fixed mass, from input readings to outward interval endpoints

The [reference evaluator](e22_common_export.py) accepts the project's scalar or vector readings on the common-rotation geometry. It accumulates a rational cost curve and a certified lower bound on the measured count. The reported closed intervals contain the exact mathematical ours37 set for those input numbers. E22 gives the sampling guarantee for the underlying spherical measurement law. The executable guarantee is pointwise containment at the supplied readings. A separate model would be needed to transfer the sampling guarantee across upstream measurement rounding.

## Which vector instruments actually share a rotation?

Let \(N\) be the declared signal basis of a reading, \(U=\operatorname{diag}(N,N)\), \(\Sigma\) its noise covariance, and \(y=(F,a)\) the measurement. On the retained span put
\[
 G=U^\top\Sigma^{-1}U,\qquad v=G^{-1}U^\top\Sigma^{-1}y.
\]
The coordinates \(v=(f,g)\) are those of the projection onto the retained span in the noise metric. This accounts for correlations with measured coordinates outside that span. Merely taking the covariance submatrix on the signal coordinates would in general give a different answer.

The common-rotation hypothesis holds precisely when the retained covariances have the form
\[
       G_i^{-1}=\begin{pmatrix}1&r\\r&h\end{pmatrix}\otimes T_i ,
       \qquad h>r^2,\quad T_i>0 ,
\]
with the same \(r,h\) throughout the series. A single scalar always qualifies. A vector sensor may have spatial anisotropy and correlated force and acceleration errors.

For sufficiency, whiten the two-channel and spatial factors separately. At mass \(m\) the same whitened two-channel line then multiplies every spatial coordinate. For necessity, assume the common rotation in E22's sense, one orthogonal representation in which each candidate space is a real line in channel coordinates times the whole spatial coefficient space. In that representation write the whitened force and acceleration endpoint frames as \(u_F\otimes B_F\) and \(u_a\otimes B_a\), with invertible spatial maps \(B_F,B_a\). The two endpoint lines are independent by invertibility of the original whitening. The mass-one space consists of \(u_F\otimes B_F c+u_a\otimes B_a c\) and must itself be one line times the whole space. Comparing its two coefficients in the independent endpoint basis gives \(B_a=\lambda B_F\) for a fixed nonzero scalar \(\lambda\). Taking frame inner products gives a two-channel Gram times a spatial Gram. Applying the argument to the stacked series and using block independence of its declared metric yields a common channel factor with separate spatial blocks. This characterizes the geometry of the proof. It asserts no converse about coverage for every design outside that class.

For example, the two scalar axes in the [earlier counterexample](e22_heterogeneous_certificate.md) may also be the two spatial axes of **one fixed vector reading**, with the corresponding block-diagonal covariance permuted into force-first order. There is still one true mass and one four-dimensional noise sphere. The candidate costs and the rejection events in that proof are unchanged. The effective count for a single two-dimensional reading is now \(2[1-e^{-E/2}(1+E/2)]\). In the radius-four experiment \(E\ge96^2\), so the count minus one still lies between 0.99 and 1, as required for every bound there. Hence this particular single vector instrument has physical 95% coverage at most 94.0395%. Its axes have different channel shapes. The separability check distinguishes it from the covered vector instruments.

## Pooling the same mass

For one reading form the three entries of the Gram of \(f,g\) in the metric \(T_i^{-1}\). Write these entries as \(A_i,B_i,C_i\) in force, cross, acceleration order. The least correction needed to satisfy \(f=mg\) has squared length
\[
 K_i(m)=\frac{A_i-2mB_i+m^2 C_i}{1-2rm+hm^2},\qquad
 E_i=\frac{hA_i-2rB_i+C_i}{h-r^2}.
\]
Indeed the residual map \((f,g)\mapsto f-mg\) has covariance \((1-2rm+hm^2)T_i\). The second identity is the full retained squared length. Summing three rational numerator coefficients and one lower count gives the entire numerical evidence state for this chart. Grouping and order are immaterial in exact rational arithmetic, including when supplied coordinates are binary floats interpreted as their exact stored fractions. The implementation checks geometry by rational identities. Rounding a nonseparable declaration to a nearby separable one would change the problem.

For \(x=E_i/2\) and physical block dimension \(k_i\le3\), the count contribution is \(k_i[1-e^{-x}\sum_{j=0}^{k_i-1}x^j/j!]\). The implementation bounds the subtracted term upward using rational powers and adjacent directed decimal bounds for the exponential. For \(x\ge256\), the gamma moment bound \(\Pr(Y\ge x)\le 2^{k_i}e^{-x/2}<10^{-50}\), \(Y\sim\mathrm{Gamma}(k_i,1)\), suffices. Adding these per-reading count bounds gives \(c_\mathrm{lo}\le c\). Zero energy contributes exactly zero. The number of accumulated coordinates is fixed. The bit length of an exact rational can grow.

## Why the returned intervals cover the ideal set

Let \(k\) and \(\ell\) be the physical minimum and maximum. The numerical rule uses \(k_+\ge k,\ \ell_-\le\ell,\ \ell_+\ge\ell\). When \(c_\mathrm{lo}>1\) and \(\ell_->k_+\), it uses an upper cutoff
\[
 \min\!\left(\ell_+,\;\max\!\left(k_++q_+,\,
 k_+(1+u_+)+a_+\,\frac{k_+^2}{\ell_--k_+}\right)\right).
\]
Here \(u_+,a_+\) bound the exact coefficients at \(c_\mathrm{lo}\) from above. Both exact coefficients decrease with count at 95%, so the calculation can use \(\min(c_\mathrm{lo},1025)\) and still bound the coefficients at the original \(c\). Every replacement has the indicated direction. Clipping to an upper bound on the maximum can never remove a physical mass. If the spread is unresolved or the lower count is at most one, the quote retains the whole ray. At an exact zero minimum the Student allowance vanishes for every fixed \(c>1\), so that case needs only the Gaussian floor. The final quadratic inequalities use outward rational mass endpoints. Keeping the returned fractions preserves the enclosure under very large or small changes of measurement units. [Count monotonicity](e22_effective_count.md) · [Calibration bounds](e22_calibration_export.md) · [Physical extrema and intervals](e22_common_arc.md)

For any \(d=c_\mathrm{lo}-1>0\) there is also a certified fallback. In the central calibration write \(T\) for its uniform variable. The spread \(G\) obeys \(G\le4/T^{2/d}\). Since \(G^2\sin^2\theta-u_dG\le G^2\), its 95th percentile satisfies \(a_d\le16\,20^{4/d}\). The proved lower bound \(a_d>u_d(1+u_d)\) then gives \(u_d<4\,20^{2/d}\). With \(U=4\,2^{\lceil9/d\rceil}\), one may therefore use \(U,U^2\) for the two upper coefficients. This is used if the sharper calculation falls outside its numerical domain or cannot certify its proposal. It can be wide, yet can still quote a finite informative interval at a count below \(9/8\) when the observed disagreement is small. An exponent that would already send the cutoff beyond the maximum is handled by comparing rational bit lengths before forming the power. [Central quantile and lower bound](e22_effective_count.md)

The default encloses the original mathematical cutoff. With \(\texttt{continuous_floor=True}\) it encloses the count-threshold repair with \(c_0=1.5\), since its floor is also decreasing in \(c\). Containment is the numerical guarantee. Finite precision and full-ray fallbacks can introduce extra width or changes in the numerical cutoff.

## Two quotes through the reading interface

For three agreeing scalar readings \((10,8)\), with unit standard errors, both force units from the [export audit](e22_export_audit.md) give the same outer interval after conversion back. Its endpoints are about 1.04537347 and 1.50566672. The minimum is exactly at \(5/4\). The evaluator returns all minimizing masses, with outward enclosures when an endpoint is irrational.

For the project's three unit-error readings \((11,10),(10,9),(12,8)\), an independent high-accuracy integration of the mathematical cutoff gives an interval of approximately \([0.599934,2.823564]\). With 256 calibration cells the certified quote has endpoints about 0.597054 and 2.842705. With 1,024 cells they move to about 0.599213 and 2.828334. The original E21 export gives \([0.602211,2.808625]\) to six decimals. This example measures the cost of the enclosure at an ordinary level of scatter. The certified outputs themselves carry rational endpoints.

~~~python
from explore.e22_common_export import CommonEvidence, common_quote_95
from met.ours34 import scalar

rows = [scalar(f, a, 1, 1) for f, a in [(11, 10), (10, 9), (12, 8)]]
one_batch = CommonEvidence.from_readings(rows)
two_batches = CommonEvidence.from_readings(rows[:2]) + CommonEvidence.from_readings(rows[2:])
assert one_batch == two_batches
quote = common_quote_95(two_batches, cells=1024)
~~~

[End-to-end checks](../tests/test_e22_common_export.py)
