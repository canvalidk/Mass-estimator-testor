# The mean noise share of the observed squared contrast

The [earlier misfit-share argument](../docs/vd-docs-context/o12_the_middle_of_the_misfit_weight_2026-09-30.md) assigned a specific meaning to its numerator: the discrepancy attributable *in mean* to measurement noise. Here the [common rotating instrument](e22_common_signal.md) permits that question to be asked of the spread of the *pooled* evidence. Fix a known physical signal dimension \(M\ge2\), put \(d=M-1\), and write the whitened observation as a real \(M\times 2\) matrix \(Z=B+E\). One body with one true mass imposes \(\operatorname{rank} B\le1\), including arbitrarily different push sizes or signs across rows. The error is uniform on a sphere of arbitrary fixed radius \(R\) in \(2M\) dimensions. Set
\[
 H=Z^\top Z,\qquad T=\operatorname{tr}H,\qquad D=\lambda_{\max}(H)-\lambda_{\min}(H),\qquad s=\|B\|_F^2 .
\]
In a noiseless experiment \(D=T=s\). In the following \(D\) is always the eigenvalue gap; its relation to the physical arc is given below.

## The unique unbiased invariant quartic

Among degree-four homogeneous polynomials in the reading coordinates, invariant under row \(O(M)\) and channel \(O(2)\) rotations and reflections, there is a unique unbiased estimator of the *intrinsic squared contrast* \(s^2\) for every \(B,R\). It is
\[
   P(Z)=\frac{(M+1)D^2-2T^2}{d}
       =D^2-\frac{8\det H}{d}.
\]
The symmetry here means the quantity estimates the size of the intrinsic rank-one contrast, independently of its orientation. A statistic for a restricted physical arc can use that orientation and need not belong to this class. The polynomial may be negative at weak contrast; truncating it changes its mean.

**Proof.** By singular-value decomposition the invariant polynomial is determined on positive diagonal singular-value representatives. Row sign reversals make it even in each singular value and permutations make it symmetric. Homogeneity therefore leaves a two-dimensional space with basis \(D^2,T^2\). For columns \(a,b\) of \(Z\), put \(X=\|a\|^2-\|b\|^2\) and \(Y=2a^\top b\). Then \(D^2=X^2+Y^2\). The coordinate Laplacians satisfy \(\Delta X=\Delta Y=0\), \(\|\nabla X\|^2=\|\nabla Y\|^2=4T\). Since \(T=\|Z\|_F^2\), this gives
\[
       \Delta D^2=16T,\qquad \Delta T^2=8(M+1)T .
\]
The stated combination is harmonic and equals \(s^2\) on rank-one signals. The mean-value property on spheres gives \(E[P(B+E)]=P(B)=s^2\) at every radius, including \(R=0\). Conversely a polynomial \(a_0 D^2+b_0 T^2\) estimating \(s^2\) has \(a_0+b_0=1\) by noiseless calibration. At any nonzero rank-one \(B\), the coefficient of \(R^2\) in its spherical mean is its Laplacian there divided by \(4M\), by the isotropic second moments. Unbiasedness at small positive radii therefore requires \(16a_0+8(M+1)b_0=0\), giving the stated coefficients.

A check at every signal strength follows by taking spherical moments of \(D^2\). In dimension \(n=2M\), the quadratic and quartic Taylor terms of its spherical mean are \(R^2\Delta D^2/(2n)\) and \(R^4\Delta^2 D^2/[8n(n+2)]\), using the uniform sphere's second and fourth coordinate moments. Evaluated at \(B\), these give
\[
       E[D^2]=s^2+\frac{4sR^2}{M}+\frac{2R^4}{M+1}.
\]
Thus \(8\det H/d\) is nonnegative and estimates exactly the two noise terms together in mean. At zero signal this also follows from the central contrast law \(E[(D/T)^2]=2/(M+1)\) and \(T=R^2\). At \(R=0\) the determinant vanishes identically.

## The resulting gamma factor

If the proposed share is explicitly the estimated noise contribution to observed **squared** contrast, divided by that observed squared contrast, its uncapped value when \(D>0\) is
\[
  w=\frac{8\det H}{dD^2}
    =\frac8d\left(\frac1G+\frac1{G^2}\right),\qquad
  G=\frac{\lambda_{\max}}{\lambda_{\min}}-1 .
\]
The determinant formula covers positive rank-one observations with \(\lambda_{\min}=0\) by giving zero. At \(D=0\) the ratio is undefined; that is a flat curve and all masses fit equally well. The [old share interpretation](../docs/vd-docs-context/readings_are_evidence_just_less_2026-09-29.md) suggests \(\min(1,w)\) *if* a fraction bounded by one is the intended output. Neither the ratio nor its cap inherits the unbiasedness of numerator and intrinsic-contrast estimator. In particular \(w\) is not a conditional probability.

For the physical mass arc \(I\), write \(K(v)=\lambda_{\min}+D\sin^2(v-\theta)\), with minimizing eigenline \(\theta\). Let \(l=\min_I\sin^2(v-\theta)\), \(J=\max_I\sin^2(v-\theta)-l\) and \(G_+=(\ell-k)/k\) from the physical extrema. Then \(\lambda_{\min}/D=J/G_+-l\). The exact physical-chart expression uses \(x=J/G_+-l\) and gives \(w=8x(1+x)/d\). For a physical minimizing eigenline \(l=0\). The arc factor \(J\) can still differ from one. The Gram uses the same additive scalar evidence that determines the curve in the known instrument geometry. No negative mass needs to be observed or reported.

## Where the confidence argument changes

There is a further obstruction to replacing the spectral target with the *noiseless squared physical gap*. On the identity instrument's quarter-circle, a rank-one mean with fitted angle \(\theta\) and energy \(s>0\) has noiseless physical gap \(s\max\{\sin^2\theta,\cos^2\theta\}\). Its square has a cusp at the interior mass \(\theta=\pi/4\). No measurable statistic of polynomial growth can estimate this squared target in mean at every push and sphere radius on this one instrument. Indeed mixing the sphere radii according to the norm of a centered isotropic Gaussian yields unbiasedness at any positive Gaussian variance. The expectation under such a Gaussian is smooth in the mean matrix: every derivative of its density is a polynomial times a Gaussian and may be integrated under the growth bound. Take the rank-one means with fixed row direction and signal energy, parametrized smoothly by \(\theta\) so that the noiseless minimizing line is \(\theta\). Their expected statistic is differentiable at \(\pi/4\), unlike the required target. This obstruction holds even for nonpolynomial statistics satisfying the growth bound. It concerns unbiased estimation; it leaves nonlinear confidence guarantees open.


On the full line multiplying the *uncapped* fraction by the linear spread gives
\[
     D w=\frac{8\lambda_{\min}}{d}\left(1+\frac1G\right).
\]
After subtracting the large-spread baseline in units of \(\lambda_{\min}\), this has exactly the reciprocal dependence in E21. Applying a fraction of a squared quantity to its linear spread is an extra normalization. The calculation identifies which observed statistic it produces; coverage does not follow from an equality of means.

In fact setting the leading relative allowance equal to the sharp Student value \(u=F^{-1}_{1,d}(1-\alpha)/d\) while retaining this factor literally gives \(b(G)=u+u/G\). Its inverse-spread coefficient \(u\) is below the necessary \(u(1+u)\) for true-mass coverage over common instruments when \(0<\alpha\le0.1\). The earlier [large-spread proof](e22_forced_large_spread.md) yields a finite-radius undercoverage example, including the usual resolution floor by scaling. The reason appears in the exact angular score. At truth write \(U,V\) for fitted and residual columns, \(S=U^\top V\), and \(K=\|V\|^2\). Then
\[
 S^2=(K-\lambda_{\min})(\lambda_{\max}-K),
 \qquad d S^2/\det H\sim F_{1,d}
\]
at positive radius with nondegenerate lengths, since the conditional squared angular cosine is beta. Replacing the second factor by \(D\) gives the same \(\det H/D\) shape as the linear-spread calculation. Keeping it gives \(t(G-t)=u(G+1)\) at the quantile, for \(t=K/\lambda_{\min}-1\), as in the exact conditional proof. Thus the project’s mean-share reasoning produces a specific all-spread statistic with a dimension-independent reciprocal term in \(d w\). Its intended target is contrast contamination. Converting it directly into a true-mass confidence allowance fails a proved requirement.
