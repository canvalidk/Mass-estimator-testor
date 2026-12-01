# A quoted level cannot be attained at every push and error radius

The measurement argument keeps Newton II true, allows every fixed push including zero, and promises a set covering a specified true mass with probability **at least** \(1-\alpha\). Could one select a unique gamma correction by requiring equality for every push and radius? Even on one common instrument, that stronger promise conflicts with the sharp Student limit of the ordered cost report. The obstruction applies before selecting any particular finite-spread correction. [What is promised about mass](../definition/theorems/T80.md) · [One-body angular model](e22_common_signal.md)

## Exact unconditional calibration forces exact conditional calibration

Fix a physical candidate \(t\) and \(M\ge2\). In the common whitened coordinates let \(U\in\mathbb R^M\) be the projection on its signal space and \(V\in\mathbb R^M\) its residual vector. When \(t\) is true the observation is \((\mu,0)+R\omega\), with \(\mu\) arbitrary and \(\omega\) uniform on the \(2M\)-dimensional unit sphere's surface. Write \(\varphi_t(u,v)\in[0,1]\) for the measurable probability of rejecting \(t\) given the observed data. This includes deterministic reports. The function is fixed by the instrument and the data, independently of the true push and actual error radius.

**Claim.** If \(E_{\mu,R}\varphi_t=\alpha\) for every \(\mu\) and every \(R>0\), then, for Lebesgue-almost every \((u,r)\in\mathbb R^M\times(0,\infty)\),
\[
                   g(u,r):=E_D\varphi_t(u,rD)=\alpha ,
\]
where \(D\) is uniform on the unit sphere in the residual space.

For each \(\sigma>0\), mix the equality in \(R\) using the radius of a centered \(2M\)-dimensional Gaussian with component variance \(\sigma^2\). The resulting \(U\) and \(V\) are independent normals with means \(\mu,0\) and that same component variance. This mixing is a mathematical consequence of the all-radius premise and introduces no push prior or new instrument declaration. Put \(h_\sigma(u)=E_{V\sim N(0,\sigma^2 I)}\varphi_t(u,V)\). Equality for every \(\mu\) gives the identically zero Gaussian convolution of \(h_\sigma-\alpha\). Thus \(h_\sigma(u)=\alpha\) almost everywhere. For an explicit justification multiply the shifted Gaussian integral by \(\exp(\|\mu\|^2/(2\sigma^2))\). The finite signed measure with density \((h_\sigma(u)-\alpha)\exp(-\|u\|^2/(2\sigma^2))\) has vanishing bilateral Laplace transform at every real argument. It has all exponential moments, so uniqueness of the transform gives the assertion.

Use a countable dense family of positive \(\sigma\) to take one common full-measure set of \(u\). For each such \(u\), radial integration with \(x=r^2\) gives
\[
 \int_0^\infty [g(u,\sqrt{x})-\alpha]x^{M/2-1}e^{-x/(2\sigma^2)}\,dx=0 .
\]
Boundedness gives continuity in \(1/(2\sigma^2)>0\). Hence this integral vanishes at every positive Laplace argument. Uniqueness, for example after an exponential tilt to make the measure finite, gives the claim almost everywhere in \(r\). This argument requires equality. Convolving a one-sided coverage inequality does not justify inverting it as a pointwise inequality.

## An open set on which every residual direction rejects

Use a fixed common instrument for which \(t\) and its perpendicular line are both physical. The unit-error quadrant with \(t\) an endpoint suffices. For strictly positive finite true and alternative masses use a common covariance with a physical whitened arc longer than \(\pi/2\), and take perpendicular lines in its interior. Let \(H=\|u\|^2,\ K=\|v\|^2=K(t)\), and \(k,\ell\) be the physical minimum and maximum cost. The perpendicular line has cost \(H\), so \(k\le H,\ \ell\ge K\) for every residual orientation.

Consider an ordered quote with acceptance criterion \(K(t)-k\le\max\{q,k b(G)\}\), with any finite fixed floor \(q\ge0\), \(G=\ell/k-1\), and \(b(G)\le B<\infty\) for all \(G>G_0\). Every sharp Student limit satisfies the bounded-tail condition. At \(k=0\) use the floor, as in E22. Choose any \(L>q\) and sufficiently small \(H>0\) that \(H+q<L,\ (1+B)H<L,\ (1+G_0)H<L\). For **every** \(K>L\), if \(k>0\) then \(G\ge K/H-1>G_0\). The largest possible candidate cutoff is bounded above by \(\max\{H+q,(1+B)H\}<K\). At \(k=0\) the candidate fails the floor. Thus \(g(u,\sqrt K)=1\) on an open set of positive measure, contradicting the exact conditional requirement at every \(0<\alpha<1\).

There is a stronger conclusion for rules with the project's all-radius lower coverage guarantee. Fix any \(\sigma\) large enough that \(\Pr(\sigma^2\chi_M^2>q)>\alpha\), and choose \(L>q\) with \(\Pr(\sigma^2\chi_M^2>L)>\alpha\). Then \(h_\sigma(u)>\alpha\) throughout a ball around zero by the same argument. The Gaussian rejection probability as a function of \(\mu\) cannot be identically \(\alpha\), by injectivity above. It is everywhere at most \(\alpha\) by coverage and is real analytic by Gaussian convolution of a bounded function. Its strict sublevel set is therefore open and dense in push space (an analytic function constant on a nonempty open set is constant everywhere). For each such push the coverage must be strictly above nominal on a set of shared error radii of positive Gaussian radial probability. Exactness at a least-favorable experiment or in a limit remains possible.

This result concerns one fixed dimension, unknown push, and no supplied error radius. It rules out promoting unconditional nominal coverage at every nuisance value to a uniqueness axiom for the spread correction. Exact conditional pivots may still exist with a different ordering. In particular, the directional score is small when the data line is either parallel or perpendicular to the candidate. Accepting both is one way such a pivot avoids the contradiction. [Directional pivot and its two roots](e22_forced_large_spread.md) · [Separate obstruction to calibration within observed-gamma groups](e22_gamma_conditioning.md)
