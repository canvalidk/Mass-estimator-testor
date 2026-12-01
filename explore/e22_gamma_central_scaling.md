# What accumulating noise dimensions does to the gamma correction

E21 observed that at zero push the spread \(G=\gamma-1\) shrinks as \(1/\sqrt d\), where \(d=M-1\) and \(M\) is the total retained signal dimension. Its reciprocal-spread correction has an order-one coefficient in Student \(F\) units at large \(M\). We can characterize exactly what this observation selects within the power family. [E21, spread at zero push](e21-positive-sublevel.md)

## Central calibration on the whole projective line

Fix \(0<\alpha<1/2\), one common rotating instrument, and zero true push. Work first with the scale-free rule on the full projective line. Let \(k,\ell\) be the least and greatest cost, \(G=(\ell-k)/k\), \(d=M-1\), \(q_d=F^{-1}_{1,d}(1-\alpha)\). Consider the family of allowances
\[
 d\left(K(m)/k-1\right)\le q_d+A_{d,p}/G^p,\qquad p>0 .
\]
Write \(A_{d,p}\) for the upper \(1-\alpha\) quantile that calibrates central rejection. With \(R\) chi-distributed with two degrees of freedom and \(Z\sim{\rm Beta}(1/2,1/2)\) independent of \(R\),
\[
 \frac{A_{d,p}}{d^{(1-p)/2}}
 \longrightarrow Q_{1-\alpha}\left((2R)^{p+1}Z\right).
\]
The limit is finite and strictly positive. Thus among fixed pure powers, \(p=1\) is the unique exponent whose centrally sharp coefficient in these units has a finite, nonzero limit. At \(p=1\) the coefficient tends to \(4\chi^2_{1,1-\alpha}\), approximately \(15.366\) at 95%.

**Proof.** On every positive error sphere, zero push gives uniform minimizing orientation \(\theta\) independent of the Gram contrast \(\rho=(\ell-k)/(\ell+k)\). With truth angle \(t\), \(Z=\sin^2(\theta-t)\) has the stated beta law, \(K(t)/k-1=GZ\), and \(1-\rho^2\sim{\rm Beta}(d/2,1)\). These are the [central angular and Gram laws](e22_common_signal.md). For a coupling over \(d\), choose an independent unit exponential \(E_0\), put \(1-\rho_d^2=\exp(-2E_0/d)\), and use the same orientation at all dimensions. Then \(\sqrt d\,\rho_d\to\sqrt{2E_0}=R\) almost surely. Consequently \(\sqrt d\,G_d=2\sqrt d\,\rho_d/(1-\rho_d)\to 2R\).

The finite-dimensional calibration variable is \(G_d^p(dG_dZ-q_d)\). After division by \(d^{(1-p)/2}\) this equals
\[
 (\sqrt d\,G_d)^p\left((\sqrt d\,G_d)Z-q_d/\sqrt d\right).
\]
The quantiles \(q_d\) converge to \(\chi^2_{1,1-\alpha}\), so the variable converges almost surely to the claimed limit. Conditional on any \(Z>0\), its limiting distribution is continuous and strictly increasing on positive thresholds. The unconditional distribution shares these properties and has no atom at zero, which proves quantile convergence. For \(p=1\), \(R^2 Z\) is one squared component of a two-dimensional standard Gaussian by polar decomposition.

## The physical mass interval

Fix any whitened physical arc \(I\) of positive length, including a quadrant. For trial truth \(t\in I\), put \(z_\theta(v)=\sin^2(\theta-v)\), \(l_\theta=\min_I z_\theta\), \(J_\theta=\max_I z_\theta-l_\theta>0\), and \(D_{\theta,t}=z_\theta(t)-l_\theta\). With \(k_I,\ell_I\) the physical extrema, the exact finite-dimensional formulas are
\[
 G_I=\frac{\ell_I-k_I}{k_I}=\frac{2\rho J_\theta}{1-\rho+2\rho l_\theta},
 \qquad
 K(t)/k_I-1=\frac{2\rho D_{\theta,t}}{1-\rho+2\rho l_\theta}.
\]
The same coupling gives
\[
 d^{-(1-p)/2}G_I^p\big[d(K(t)/k_I-1)-q_d\big]
 \longrightarrow (2R)^{p+1} J_\theta^p D_{\theta,t}.
\]
For an interior \(t\), \(D_{\theta,t}>0\) almost surely. At an endpoint of a proper arc the inward derivative of \(z_\theta\) is negative with probability \(1/2\), hence \(D_{\theta,t}>0\) with probability at least \(1/2\). The upper \(1-\alpha\) quantile is therefore positive for every \(t\), even if the law has an atom at zero. On positive thresholds the distribution is continuous and strictly increasing by conditioning on orientations with \(D_{\theta,t}>0\).

The smallest coefficient protecting every truth **at zero push** is the supremum of the individual quantiles. Its normalized limit is the maximum over \(t\in I\) of the quantiles of the displayed limit. Indeed, the coupling also works for any \(t_d\to t\), since \(D_{\theta,t}\) is continuous in \(t\). Quantiles converge along each such sequence by the same positive-threshold argument. The limiting quantile is continuous in \(t\) by applying that argument directly to the limiting variables. Compactness of \(I\) now gives convergence of the suprema, by taking nearly maximizing truths along a subsequence and comparing with any fixed maximizing truth. Thus the exponent remains the same on a fixed physical instrument. The limiting coefficient may depend on the arc.

## What this says about additivity

**One bounded coefficient across all dimensions.** Fix \(0<\alpha\le0.1\), the sharp Student term, and an exact pure-power correction \(A_d/G^p\) in Student \(F\) units. Suppose one demands coverage for every dimension \(M\ge2\), every common instrument, push and shared error radius, with \(\sup_d A_d<\infty\). Then **\(p=1\) is necessary and sufficient for such coefficients to exist**. For \(p<1\) even the central coefficients on one fixed physical arc diverge by the limit above. For \(p>1\) any finite coefficient at a single fixed dimension fails at sufficiently strong signal on some common instrument, by the [large-spread necessity theorem](e22_forced_large_spread.md). For \(p=1\) the full-projective centrally calibrated sequence covers all those experiments by the [common-instrument proof](e22_common_signal.md). It is bounded by the limit above and finiteness of each initial term. Even a single conservative constant, the supremum of that sequence, suffices at every dimension. This concerns dimension supplied by the experiment. Requiring the same numerical coefficient bound in these specified units is an additional design condition.

The many-dimension limit follows under spherical errors for one mass, with dimension supplied by the experiment. It is exact for the scale-free central calibration. With a fixed Gaussian floor, arbitrarily large radii recover this calibration at each fixed dimension. The same sequential limit applies to E21's energy count on a fixed finite collection of nonempty blocks, since each block has positive energy almost surely and its count then saturates as the radius grows. No uniform interchange of radius and dimension limits is needed.

Grouping gives no reason that \(A_{d,p}\) in \(F\) units must have a finite, nonzero limit. In units of \(K/k-1\) the coefficient is \(A_{d,p}/d\). Even more directly, for any fixed \(p\), the rescaled statistical expression above uses \(\sqrt d\,G\) and has an order-one calibration. Therefore E21's exponent is selected by a **specific extra demand about the coefficient** as well as the central law. More general shapes that agree for small \(G\) can differ at moderate spread. Coverage at nonzero push needs a separate argument. In the established power family every \(0<p\le1\) has such an argument and the same additive evidence. [Power-family coverage proof](e22_conditional_spread.md)

Even a bounded envelope on the correction at every spread leaves the exact shape open. At 95%, keep E21 at every physical dimension except \(M=3\), where one can use the [centrally calibrated alternative](e22_forced_large_spread.md) with relative allowance \(b_A(G)\). In Student units \(G[d b_A(G)-q_d]\) is bounded at dimension three. It is continuous, tends to zero at zero spread and tends to \(d u(1+u)\) at infinite spread, with \(u=q_d/d\). Every other dimension uses the bounded E21 coefficient. This alternative therefore keeps the global \(C/G\) envelope, sharp Student limit, central calibration and coverage at every push, but gives different finite-spread answers at dimension three.

The earlier pointwise composition theorem identifies the additive evidence scale under a mass-by-mass joining hypothesis. The expected cost rise also adds, because a declared-covariance error adds a mass-independent expected projection cost to each reading. Neither imposes a many-dimension normalization on a coefficient used for reporting. [T83, combining in any order](../definition/theorems/T83.md) · [T84, expected cost rise](../definition/theorems/T84.md)
