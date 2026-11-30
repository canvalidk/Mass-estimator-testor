# E22. Original effective-count coverage on a common instrument

For every \(0<\alpha\le 0.10\), both coefficients in E21's exact Student cost-rise allowance

\[
u_d+\frac{a_d}{\gamma_+-1},\qquad
u_d=F^{-1}_{1,d}(1-\alpha)/d,\qquad a_d=A(d+1,\alpha)/d
\]

decrease strictly with the real parameter \(d>0\). Consequently the **original** measured count \(c=M_{\rm eff}\le M\) gives at least \(1-\alpha\) coverage for every fixed push and shared error radius in the [E22 common rotating geometry](e22_common_signal.md). For \(c>1\), put \(d=c-1\). Both terms dominate the physical-\(M\) rule on the same observation, and E22 proves coverage for that rule. The full-ray rule covers at \(c\le1\). This includes multiple blocks and arbitrary dependence of the count on their measured energies. Physical arc restriction and the Gaussian floor preserve the conclusion. The theorem concerns the mathematical calibration integral. The exported quadrature and the general heterogeneous geometry have separate proof obligations.

## A count-threshold repair that leaves the original cutoff exact above a chosen count

The coverage theorem lets the common-instrument rule keep the original calibration on both sides of its effective-count range. There is still a continuity defect at \(c=1\) on exactly agreeing rows. There E21 can switch from the whole ray to a finite interval when the second row varies by an arbitrarily small amount. [E22's two-row example](e22_ours37_proof.md)

Fix any \(1<c_0<2\) before observing data, for example \(c_0=1.5\). For \(c\le1\) keep the whole ray. For \(c>1\) replace just the constant chi-square allowance \(q\) in the exact E21 rule by
\[
              q\left[1+\max\!\left(0,\frac{1}{c-1}-\frac{1}{c_0-1}\right)\right].
\]
The new rule contains the covered original pointwise and agrees with it **exactly for every observation with \(c\ge c_0\)**. Its absolute cutoff clipped to the maximum physical cost is continuous. As \(c\downarrow1\) the displayed allowance exceeds the range of the entire cost curve in a neighborhood of any finite observation at the threshold. At a flat curve the clipped cutoff is trapped between the minimum and maximum, which coalesce. Elsewhere continuity follows from the calibration quantile's continuity established below and the exact cost-rise formula, including \(k=0\). An exactly zero row contributes nothing to either \(K\) or \(c\). With growing signals in every retained block and physical dimension at least two, \(c\to M\ge2\), so even before taking the width limit the repair eventually equals the original. The choice of \(c_0\) is free. This is a common-geometry comparison; E22's different-instrument coverage counterexample still applies to the unmodified calibration on its domain.

## Real counts and a lower bound on the critical value

Write \(G=g-1\) for the unrestricted eigenvalue spread and \(Z=\sin^2\theta\) for the eigenvector angle factor. In central calibration, \(T\) is uniform on \((0,1)\), independent of \(\theta\) uniform on \((0,\pi/2)\), and

\[
 T=\left[\frac{4(1+G)}{(2+G)^2}\right]^{d/2}.
\]

The upper \(\alpha\) quantile of \(G^2 Z-u_d G\) is \(a_d\). We need E22's strict lower bound \(a_d>u_d+u_d^2\) at **every real** \(d>0\). Here is why its crossing proof extends. Use the probability density on positive definite symmetric \(2\times2\) matrices proportional to \((\det W)^{(d-2)/2}\exp(-\operatorname{tr}W/2)\). In diagonal/off-diagonal coordinates \(H,K,S=t\sqrt{HK}\), its Jacobian is \(\sqrt{HK}\). Thus \(H,K\) are independent \(\chi^2_{d+1}\) variables, independent of \(t\), and \(t^2\sim{\rm Beta}(1/2,d/2)\). This also proves integrability. In coordinates \(H+K,\rho,\theta\), where \(\rho=(G/(G+2))\), the two traceless entries are polar coordinates with radius proportional to \((H+K)\rho\). The marginal density of \(\rho\) is proportional to \(\rho(1-\rho^2)^{(d-2)/2}\) and the eigenvector angle is uniform independently. This yields exactly the displayed \(T\) law. E22's determinant identity at the upper angular quantile therefore applies unchanged. With \(q=d u_d\), the rejection product there is \((x^2+dq)/d>q+q^2/d\) for every finite \(H/K>0\), since \(x>q\). A threshold \(A\le q+q^2/d\) would reject with probability strictly greater than \(\alpha\) conditional on each \(H/K\), contradicting calibration.

## How each calibration boundary moves

Hold \(T,\theta\) fixed. Logarithmic differentiation of the spread gives

\[
 -\partial_{\log d}\log G=\lambda(G)
 =\frac{(1+G)(2+G)}{G^2}\log\!\left(1+\frac{G^2}{4(1+G)}\right).
\]

Write \(L=-\partial_{\log d}\log u_d\). At the calibrated boundary \(G^2Z-u_dG=a_d\), the derivative of the statistic with respect to \(\log d\) is \(u_dG[L-\lambda(G)(1+2a_d/(u_dG))]\). In view of the strict lower bound on \(a_d\), it suffices to show

\[
 \lambda(G)\left(1+\frac{2(1+u_d)}G\right)>L
 \quad\text{for every }G>0. \tag{1}
\]

Indeed, at positive threshold \(a\) each angle in the open interval has a unique positive boundary spread, with positive statistic derivative in \(G\). Since spread decreases with \(T\), the miss event is \(T<T_{\rm boundary}\). A negative statistic derivative at fixed \(T\) gives a negative derivative of this boundary's \(T\) at fixed \(a=a_d\), for every angle. Integrating yields a negative derivative of the miss probability in \(d\). Differentiating in \(a\) also gives a strictly negative derivative. The implicit quantile consequently decreases strictly. For differentiation under the integral, the boundary spread is \(G=(u_d+\sqrt{u_d^2+4aZ})/(2Z)\). Its relative derivatives in \(a,d\) are bounded locally, uniformly in \(Z>0\), since \(u_d,a>0\). The derivative of \(T\) at this boundary is locally bounded using \(0<T<1\), bounded \(T|\log T|\), and \(0<G\,\partial_G\log(1+G^2/[4(1+G)])<1\).

## A bound on the motion of the Student quantile

Put \(k=d/2,\ x=\log(1+u_d)\). This \(x\) is the upper \(\alpha\) quantile of a variable \(X\) with density \(e^{-kx}/[B(k,1/2)\sqrt{1-e^{-x}}]\) on \(x>0\), by the beta-odds form of the Student quantile. Its hazard \(h(x)\ge k\), by bounding the decreasing factor \((1-e^{-x})^{-1/2}\) in the survival integral. Integrating the hazard bound beyond \(x\) gives \(E[X-x\mid X>x]\le1/k\). Differentiating the survival equation in \(k\) gives

\[
-k x'(k)=\frac{k}{h(x)}(E[X\mid X>x]-EX)>0,\qquad
L\le\frac{x+\delta}{1-e^{-x}},\qquad \delta=1/k-EX.
\]

The log derivative of the beta normalization gives \(EX=\psi(k+1/2)-\psi(k)\), with \(\psi\) the digamma function. Subtracting its integral representation from \(1/k\) yields

\[
\delta=\int_0^\infty e^{-ks}\frac{e^{-s/2}}{1+e^{-s/2}}\,ds
 \ \le\ \min(\log4,1/(2k)).
\]

Two bounds sharpen this for small and intermediate \(x\).

* The Student squared upper quantile exceeds \(2.5\) for \(\alpha\le0.10\). Indeed, conditional on \(Y\sim\chi^2_d\), its upper tail at 2.5 is \(2\Phi(-\sqrt{2.5Y/d})\). The integrand is convex in \(Y>0\), so Jensen bounds it below by \(2\Phi(-\sqrt{2.5})>0.10\). The last inequality follows, for example, from the Gaussian tail lower bound \(\Phi(-t)\ge\varphi(t)t/(1+t^2)\). Thus \(\delta\le1/d\le(e^x-1)/2.5\).
* The survival integral gives \(\alpha\ge e^{-kx}/[kB(k,1/2)]\). The normalization \(kB(k,1/2)\) increases in \(k\), since it is the expectation of \((1-V)^{-1/2}\) at \(V\sim{\rm Beta}(k,1)\), a stochastically increasing family. For \(k\le2\), \(kB(k,1/2)\le8/3\), hence \(kx\ge\log(3.75)>1.3\) and \(\delta\le x/2.6\). For \(k\ge2\), \(\delta\le1/4\).

Combining these bounds, the following function bounds \(L\) from above:

\[
 U(x)=\frac{x}{1-e^{-x}}+
 \min\!\left(\frac{e^x}{2.5},\
   \frac{\min(1.4,\max(1/4,x/2.6))}{1-e^{-x}}\right). \tag{2}
\]

## A uniform inequality with a finite arithmetic certificate

Write \(b=e^x\). We verify (1) against (2) over the full positive quadrant. The function \(\lambda\) increases from \(1/2\), since

\[
\lambda'(G)=\frac1G-\frac{3G+4}{G^3}
\log\!\left(1+\frac{G^2}{4(1+G)}\right)>0
\]

by \(\log(1+s)\le s\). Also \(\lambda(G)\ge\log(G/4)\) for \(G\ge4\).

For \(x\ge36\), \(U(x)\le(x+1.4)/(1-e^{-x})<x+1.5\). The following lower bounds for the left side of (1) each exceed \(x+1.5\) on the specified range.

| Range of \(G\) | Lower bound |
| --- | --- |
| \(G\le\sqrt b\) | \(\sqrt b\) |
| \(\sqrt b\le G\le b\) | \(3(x/2-\log4)\) |
| \(b\le G\le20b\) | \(1.1(x-\log4)\) |
| \(20b\le G\) | \(x+\log5\) |

For \(0<x\le36\), \(G\le e^{-1}<1/2\) gives a left side larger than \(2b\), while \(U(x)\le1.4b\) since \(x\le b-1\). When \(G\ge e^{40}\), the left side exceeds \(40-\log4\). For \(x\le1\) use \(U(x)\le1.4e\), for \(1\le x\le4\) use \(U(x)\le5.4/(1-e^{-1})\), and for \(4\le x\le36\) use \(U(x)\le37.4/(1-e^{-4})<40-\log4\).

The [reproducible certificate](../tests/test_e22_effective_count.py) covers the remaining **closed rectangle** \(0\le x\le36,\ -1\le\log G\le40\). Use a grid of spacing \(1/32\) on both axes. On a cell \([p,q]\times[r,s]\), a lower bound for the left side is \(\lambda(e^r)(1+2e^{p-s})\). For \(U\), bound its first term by \(q/(1-e^{-q})\), since that quotient increases. Bound the second term by the lesser of \(e^q/2.5\) and \(\min(1.4,\max(1/4,q/2.6))/(1-e^{-p})\), omitting the latter at \(p=0\). All \(1{,}511{,}424\) cells have lower minus upper bound greater than \(0.0118\). The test encloses each logarithm and exponential between adjacent 40-digit decimals and rounds all subsequent arithmetic outward. This proves (1) also between grid points, including arbitrarily small positive \(x\), and completes the adaptive-count proof.
