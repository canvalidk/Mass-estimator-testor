# What the point's motion on repeated measurements requires of the gamma correction

The 29 September ruling on property N asks for a true statement on a null series. The project goal and T31 interpret width in long series with signal through how far the point moves under repeats. Applying that interpretation to the cost-ordered report is the premise tested here. T81's point in this line is the physical minimum of the cost curve. T43 already proves its Gaussian sampling limit, including concentrated signal allocations. The calculation below obtains the corresponding fixed-radius law and identifies the resulting gamma term in reported cost units. [Property N ruling](../rulings.md#r-2026-09-29-4--property-n-on-a-null-series-the-result-must-stay-a-true-statement) · [Project goal](../GOAL.md) · [T31](../definition/theorems/T31.md) · [T43](../definition/theorems/T43.md) · [T84](../definition/theorems/T84.md)

## Repeating a measurement with finite signal per coordinate

Let \(M\to\infty\) be the supplied physical signal dimension, \(d=M-1\), and fix an interior true line \(t\) on a common whitened physical arc \(I\). Take a common spherical error of radius \(R_M\) in \(2M\) coordinates with \(R_M/\sqrt{2M}\to\tau>0\). The fixed signal along the true line has row vector \(\mu_M\), with \(\|\mu_M\|^2/(M\tau^2)\to s\in(0,\infty)\). Every coordinate can have the same signal. The proof also permits the signal energy to concentrate in a few coordinates. Independent unit Gaussian errors give the same ordinary repeat limits with \(\tau=1\). Define
\[
 J(t)=\max_{v\in I}\sin^2(v-t),\qquad q=\chi^2_{1,1-\alpha}.
\]
Write \(k_0,\ell_0\) for the whole-line Gram eigenvalues and \(k,\ell\) for extrema on the physical arc. With \(\hat t\) the physical minimum,
\[
 \sqrt M(\hat t-t)\ \Rightarrow\ N(0,(1+s)/s^2),\qquad
 X=\ell_0/k_0-1\ \longrightarrow s,\qquad G_+=\ell/k-1\ \longrightarrow J(t)s .
\]
All unlabeled statistical limits are in probability. In particular the scale-free cost at the truth obeys
\[
              d[K(t)/k-1]\ \Rightarrow\ (1+1/s)\chi^2_1.
\]

**Proof.** In truth coordinates let \(U=\mu_M+h_M Z,\ V=h_M W\) where \(Z,W\) are independent standard Gaussian vectors and \(h_M=R_M/\sqrt{\|Z\|^2+\|W\|^2}\to\tau\). Gaussian repeats use \(h_M=1\). Put \(H=\|U\|^2,\ K=\|V\|^2,\ S=U^\top V\). Then \(H/M\to\tau^2(1+s)\) and \(K/M\to\tau^2\). To handle concentrated signals rotate the row coordinates so that \(\mu_M\) lies on the first axis. The random variable \(M^{-1/2}\sum_{i=2}^M Z_i W_i\) converges to a standard normal independent of \(W_1\), while \(Z_1W_1/\sqrt M\to0\). Slutsky's theorem gives \(S/(\tau^2\sqrt M)\Rightarrow N(0,1+s)\). This rotation is a proof for the Gram law, with no regrouping of declared readings.

Since \(H-K\) is positive of order \(M\), the fitted line makes an angle \(\tfrac12\arctan(2S/(H-K))\) relative to truth with probability tending to one (up to the orientation sign). This yields the stated point law, and the interior truth ensures the fitted line lies in \(I\) with probability tending to one. The eigenvalue gap \(D=\sqrt{(H-K)^2+4S^2}\) satisfies \(D/M\to\tau^2s\), and \(k_0/M\to\tau^2\). The angular form \(K(v)=k_0+D\sin^2(v-\hat t)\) on this event gives the two spread limits. Multiplying \(D\sin^2(t-\hat t)\) by \(d/k_0\) gives the truth-cost limit.

## A width forced by what repeats actually do

For a symmetric local report with relative allowance \(B_M/d\), suppose \(B_M\to B\in(0,\infty)\). Then the squared angular half-width times \(M\) tends to \(B/s\), since its sine squared is \(k B_M/(dD)\). Exact asymptotic \(1-\alpha\) coverage at this finite signal, equivalently the normal \(1-\alpha\) quantile of the absolute repeat motion of the point as half-width, requires and suffices that
\[
                         B=q(1+1/s).
\]
Merely requiring coverage at least \(1-\alpha\) forces the lower bound \(B\ge q(1+1/s)\). In mass coordinates with a differentiable chart of nonzero derivative, point motion and half-width acquire the same local conversion factor. An additional absolute resolution floor \(q\) changes the actual limiting \(B\) to \(\max(B,q/\tau^2)\). At \(\tau=1\) the matching value is strictly above that floor. Where the floor exceeds it, a report retaining the floor necessarily overcovers on these repeats.

For a regular limiting threshold depending only on physical \(G_+\), the demanded value is \(q(1+J(t)/G_+)\). On the unit quadrant \(J(\pi/4)=1/2\) and \(J(\arctan(1/2))=4/5\). At the same physical \(G_+=1\), choose \(s=2\) and \(s=5/4\) respectively. The two limiting thresholds must be \(1.5q\) and \(1.8q\). Therefore **the physical spread alone cannot deliver locally repeat-calibrated width at every interior truth even on one instrument**. The whole curve instead determines \(X\to s\) by its two-channel Gram, or equivalently the arc geometry and fitted direction provide \(J(\hat t)\). Using the full Gram here requires only the physical cost curve on a nondegenerate interval of slopes. [Physical curve and Gram recovery](e22_dimension_from_evidence.md)

There is a weaker consequence that does not demand exact matching. Require just that on one ordinary finite-signal repeat sequence the width has the same order as the point's repeat motion. For a pure-power correction \(A_d/G_+^p\) in Student units \(q_d=F^{-1}_{1,d}(1-\alpha)\), a bounded order ratio on this sequence forces \(\sup_{d\text{ large}} A_d<\infty\). Indeed \(G_+\) converges to a positive constant and \(d\) times squared local half-width is proportional to the allowance until clipping; a nonlocal or clipped width already violates this order condition. At zero signal, even one fixed physical arc requires \(A_d\gtrsim d^{(1-p)/2}\). Thus \(p<1\) fails. Every finite coefficient for \(p>1\) fails coverage on some common instrument at strong finite signal. At \(p=1\) the centrally calibrated coefficients are bounded, give the correct repeat *order*, and cover at every radius and signal for \(0<\alpha\le0.1\). This derives the earlier coefficient condition from a physical width comparison. Consistency of the point and shrinkage of the report without a rate would not be sufficient. [Central dimension scaling](e22_gamma_central_scaling.md) · [Large-signal necessity](e22_forced_large_spread.md)

The distinction between order and size is substantial. E21's common-instrument mathematical coefficient \(A_d\) tends to \(4q\); the ordinary finite-signal limit demands \(q\) when using \(X\) instead of \(G_+\). Thus its all-geometry central calibration keeps extra width on these ordinary repeats. Correct repeat *size* is a stronger reading of N than correct order. Neither reading changes a lower-coverage requirement into exact calibration in all experiments.

## A finite-radius covered shape that attains the repeat limit

The [E22 two-branch construction](e22_forced_large_spread.md) gives a witness for \(0<\alpha\le0.1\), using the supplied physical dimension. On the full line put \(u=q_d/d\), \(X_c=2u+2\sqrt{u^2+u}\), and
\[
 b_0(X)=
 \begin{cases}
 X_c/2,&0\le X<X_c,\\
 \dfrac{2u(X+1)}{X+\sqrt{X^2-4u(X+1)}},& X\ge X_c .
 \end{cases}
\]
Add \((a_d-X)_+\) to \(b_0(X)\) and choose \(a_d\) by the existing zero-signal calibration. That proof establishes full-line coverage at all radii and fixed signals. The transition satisfies \(0\le a_d\le2 Q_{1-\alpha}(X\mid\mu=0)=O(d^{-1/2})\): at the upper bound the added term already covers all full-line candidate rises whenever \(X\le a_d/2\). Choose the least calibrating value if needed, using continuity of central rejection. The central spread limit gives the order, and \(X_c=O(d^{-1/2})\) as well.

For the physical report, use the physical minimum \(k\) and the full-Gram spread \(X\), giving cutoff \(k[1+b_0(X)+(a_d-X)_+]\), optionally enlarged to \(k+q\). This contains all full-line accepts on the arc because \(k\ge k_0\) and the allowance is nonnegative. It retains a physical minimizer and is ordered by the physical cost. Flat curves give the full ray; for rank one take \(X=\infty\) and the continuous limiting allowance \(u\). Zero error radius retains truth (zero cost). This is a common rotating instrument result, with no guarantee transferred to mixed geometries.

At each fixed \(s>0\), eventually the random \(X\) exceeds both transitions with probability tending to one. The rationalized lower branch then gives
\[
 d b_0(X)=\frac{2q_d(X+1)}{X+\sqrt{X^2-4u(X+1)}}\ \longrightarrow\ q(1+1/s).
\]
Hence the construction has finite-radius coverage and sharp asymptotic repeat width on ordinary interior measurements at every fixed positive signal per coordinate when the floor is inactive. Exact central calibration on the full line survives because its high-dimension probability is concentrated at spreads of order \(d^{-1/2}\). No choice of transition within that shrinking regime is proved unique.

## Scope of the count

A declared dimension and an effective count are different inputs to a reporting formula. With independent scalar unit Gaussian errors and identical true row signal length \(\sqrt s\), the default scalar count satisfies \(c/M\to r(s)=1-\tfrac12e^{-s/4}<1\). Indeed the per-row count is \(1-e^{-\|z\|^2/2}\), and elementary Gaussian integration gives the displayed mean. A rule that literally inserts \(c-1\) in place of \(d\) need not have the sharp width derived for a known physical dimension. For example E21's original full-projective integral coefficient, evaluated at \(c-1\) with physical \(G_+\), yields limiting squared-width ratio \([1+4/(Js)]/[r(s)(1+1/s)]\) relative to the ordinary repeat quantile. The central quantile limit applies to real \(d\to\infty\) by the same beta-law coupling. This example uses independent Gaussian errors, a permitted radial mixture. Achieving the same pointwise result for a report restricted to the additive state \((K,c)\) at unknown physical dimension is a separate question.
