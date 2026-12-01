# From T84's expected rise and T31's repeat variance to a gamma correction

One common rotating instrument measures a body of fixed mass. With \(M\ge2\) retained coordinates, let \(U=\mu+X\) and \(V\) be the columns parallel and perpendicular to its true line. The error \((X,V)\) is uniform on a sphere of radius \(R\). Write
\[
 P=\|\mu\|^2,\quad \tau^2=R^2/(2M),\quad H=\|U\|^2,\quad
 K=\|V\|^2,\quad S=U^\top V,\quad d=M-1 .
\]
Here \(P\) is a fixed push energy in a performance calculation. The estimator need not know it. The working score for angle, obtained by differentiating minus one half the cost at truth, is \(S\), up to orientation sign. The corresponding curvature is \(H-K\).

**What the old arguments fix.** The noiseless curve rises from the true mass as \(P\sin^2\delta\) under a change in whitened angle \(\delta\). The expected rise is the same at every radius, since the expected error cost is the same at every candidate (T84). In particular \(E(H-K)=P\). The width of the fitted angle under repetition depends also on the variance of its score (T31 and T43). At fixed radius,
\[
 V_S:=\operatorname{Var} S = \underbrace{\tau^2 P}_{\text{true push times residual noise}}
            +\underbrace{\frac{M^2}{M+1}\tau^4}_{\text{noise in both measured channels}} .
\]
Indeed \(S=\mu^\top V+X^\top V\) has mean zero. The two terms are uncorrelated by sign symmetry. Distinct cross-products \(X_i V_i\) are uncorrelated, and the fourth moment of two distinct coordinates of the sphere is \(R^4/[2M(2M+2)]\). For independent Gaussian errors of variance \(\tau^2\) the second term is \(M\tau^4\). Both identities are exact for every allocation of the fixed pushes. [T84](../definition/theorems/T84.md) · [T31](../definition/theorems/T31.md) · [T43](../definition/theorems/T43.md)

There is thus a physical source for the reciprocal. If \(P>0,\tau>0\), put \(s=P/(M\tau^2)\), the push energy per coordinate in units of conditional noise variance. On the sphere \(V_S/(\tau^2 P)=1+M/[(M+1)s]\), and under the Gaussian it is \(1+1/s\). This is the ratio of score variance to noise-scaled expected curvature. The second term arises because the quantity being multiplied by the residual error is *itself a measured channel*. In concentrated repeat experiments \(s\) is recovered by the eigenvalue ratio minus one; the raw physical maximum can miss part of that contrast. The ratio of means here is a population identity for the score and curvature. It does not imply that their data-dependent ratio is unbiased.

## One measured quantity has both project interpretations

Let \(A\) denote the observed two-channel Gram, \(D=\lambda_{\max}-\lambda_{\min}\) its gap, and \(Q=\det A\). Under the true mass, conditional on \(U\) and \(K>0\) at positive radius, the residual direction is uniform. Thus
\[
 E(S^2\mid U,K)=HK/M,\qquad Q=HK-S^2,\qquad E(Q/d)=E(S^2)=V_S .
\]
Consequently \(Q/d\), computed from the additive Gram and physical dimension, estimates the repeat score variance **in mean at every radius**, with no signal-size distribution and no assumption that the point already fits well. The same statistic is one eighth of the unbiased noise contribution to the *observed squared contrast* in the [contrast-share proof](e22_mean_contrast_share.md). These are exact identities linking the earlier mean-share reasoning to the specific variance a width calculation needs. The population ratio in T31 and the quartic share alone do not give a finite-sample mass interval.

There is a stronger distributional link. For \(R>0\) and nondegenerate observations the squared conditional angular cosine \(S^2/(HK)\) has beta law with parameters \(1/2,d/2\). Therefore \(S^2/(Q/d)\) has the \(F_{1,d}\) law at the true mass. For a trial cost \(K(t)\), let \(r=K(t)-\lambda_{\min}\). The identity \(S(t)^2=r(D-r)\) yields the exact quantile boundary
\[
 r(D-r)=F^{-1}_{1,d}(1-\alpha)\,Q/d .
\]
At small \(r/D\) the lower root is asymptotic to \(F^{-1}_{1,d}(1-\alpha)\,Q/(dD)\). Writing \(X=D/\lambda_{\min}\), this is \(F^{-1}_{1,d}(1-\alpha)\,\lambda_{\min}(1+1/X)/d\). The observable reciprocal term has emerged from the uncertainty of the *true-mass score* as distinct from the [gain when refitting after an added reading](e22_gamma_refit.md). The pivot is also small at the wrong orthogonal stationary line. Exact inversion alone therefore fails the ordered-cost requirement. The calibrated small-spread repair and its all-radius proof address this issue in the [persistent-push note](e22_persistent_push.md).

## The repair tracks every identifying Gaussian repeat rate, including weakening signals

For completeness, the known-dimension result extends beyond fixed \(s>0\). In a sequence with \(M\to\infty\) let \(\tau_M=R_M/\sqrt{2M}\to\tau>0\), and \(s_M=P_M/(M\tau_M^2)>0\). Assume
\[
       \frac{M s_M^2}{1+s_M}\longrightarrow\infty .
\]
The notation for a Gaussian sequence uses its fixed per-coordinate variance \(\tau_M^2\). This is T42/T43's information-growth condition in noise units. It admits \(s_M\to0\) and \(s_M\to\infty\), with arbitrary concentration of signal in individual rows. Fix the interior true angle \(t\).

In the Gaussian representation of the sphere used in the [repeat proof](e22_persistent_push.md), rotate rows to put the mean in the first coordinate. Then \(S/(\tau_M^2\sqrt{M(1+s_M)})\Rightarrow N(0,1)\). Along any subsequence take a further subsequence with \(s_M\) converging in the extended nonnegative reals. The two independent asymptotic normals (the first residual coordinate and the remaining Gaussian cross-products) then enter with limiting squared weights \(s_M/(1+s_M)\) and \(1/(1+s_M)\). The common spherical normalization divided by \(\tau_M\) tends to one, so the same conclusion holds at fixed radii. Direct expansion gives \((H-K)-P_M=O_p(\tau_M^2\sqrt{M(1+s_M)})=o_p(P_M)\); the pure-noise difference has order \(\tau_M^2\sqrt M\). Hence \(D/P_M\to1\), the fitted point is interior with probability tending to one, and
\[
 \frac{\sqrt M\,s_M}{\sqrt{1+s_M}}(\hat t-t)\Rightarrow N(0,1),\qquad
 \frac{K(t)-k}{\tau_M^2(1+1/s_M)}\Rightarrow\chi^2_1 .
\]
For the second conclusion use the smaller root \(r=2S^2/[D+(H-K)]\) on that event. Also \(K/(M\tau_M^2)\to1\) and \(r/(M\tau_M^2)\to0\), so \(\lambda_{\min}/(M\tau_M^2)\to1\) and \(X/s_M\to1\).

The covered known-dimension construction's two transitions are \(O(1/\sqrt M)\). The information condition implies \(\sqrt M X\to\infty\) in probability and \(u(1+X)/X^2\to0\), for \(u=F^{-1}_{1,d}(1-\alpha)/d\). Its lower-root allowance \(b_0(X)\) therefore obeys \(b_0(X)/[u(1+1/X)]\to1\), even with a weakening signal. Its absolute cost allowance divided by \(\tau_M^2(1+1/s_M)\) tends to \(q=\chi^2_{1,1-\alpha}\). With the Gaussian floor retained, this conclusion holds whenever \(\limsup[\tau_M^2(1+1/s_M)]^{-1}\le1\), including ordinary unit-noise repeats. In other regimes the floor can impose extra width. The construction's existing finite-radius coverage remains in force throughout. Neither this limit nor the earlier conditional pivot proves a unique transition in the weakly identifying region. [T42](../definition/theorems/T42.md) · [T43](../definition/theorems/T43.md) · [Checks](../tests/test_e22_repeat_precision.py)
