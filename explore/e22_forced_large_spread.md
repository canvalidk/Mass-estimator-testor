# How fast can the finite-spread correction disappear?

For one fixed mass, consider a common rotating instrument with physical signal dimension \(M\ge2\). Use the angular model and the prescribed coverage at every shared error radius from E22. Fix \(0<\alpha\le0.1\) and the sharp strong-signal Student coefficient \(u=F^{-1}_{1,M-1}(1-\alpha)/(M-1)\). Write \(k,\ell\) for the best and worst costs, \(G=\ell/k-1\) for their relative spread. Study continuous nonnegative nonincreasing functions \(b(G)\to u\) used in an ordered cutoff \(K\le k(1+b(G))\), optionally enlarged by the usual floor \(k+q\). At \(k=0\) use the floor, and a flat curve retains all masses. The result here describes the fixed-dimension rule. A comparison using the measured fractional count needs its own nesting argument.

**A necessary rate.** If \(b(G)=u+D/G+o(1/G)\), uniform coverage over common instruments forces \(D\ge u(1+u)\). In particular **no finite coefficient on \(G^{-p}\) with \(p>1\) can repair the sharp Student cutoff by itself**. Conversely, there is a covered, centrally calibrated, continuous rule with \(D=u(1+u)\). E21 has a strictly larger \(D\). Its coefficient was sharp when it had to multiply \(1/G\) at *every* spread. Allowing the shape to change at moderate spread removes that restriction.

## The boundary seen by a strong signal

First allow all projective directions. At the truth let \(H\) and \(K\) be fitted and residual energies, \(S\) their row-vector inner product, \(h=H/K\), \(z=S^2/(HK)\), and \(t=K/k-1\). Conditional on \(h\), \(z\sim\mathrm{Beta}(1/2,(M-1)/2)\) for every fixed signal and radius. Its upper \(\alpha\) quantile is \(z_\alpha=u/(1+u)\). The Gram determinant gives
\[
           z=\frac{t(G-t)}{(1+t)(1+G-t)} .
\]
At fixed \(h\), both \(t\) and \(G\) strictly increase with \(z\) on the interior. At \(z=z_\alpha\), \(t(G-t)=u(G+1)\). Define
\[
  G_c=2u+2\sqrt{u^2+u},\qquad
  t_\pm(G)=\frac{G\pm\sqrt{G^2-4u(G+1)}}{2}\quad(G\ge G_c).
\]
Since \(H+K=k(2+G)\), \(h\ge1\) selects the lower root and \(h<1\) the upper root. The lower branch decreases toward \(u\) and satisfies \(G(t_--u)=t_-^2+u\); hence its inverse-spread coefficient is exactly \(u(1+u)\). [E22 angular reduction](e22_common_signal.md)

More generally, **a rule with \(b(G)<t_-(G)\) for every sufficiently large \(G\) fails**. Rescale the joint error radius to one and choose a finite signal of norm \(v\) so large that \(h\ge(v-1)^2>1\) on the whole sphere and \(G\ge h-1\) exceeds that threshold. At the conditional \(\alpha\)-quantile \(t=t_->b(G)\). By continuity the rule already rejects some \(z<z_\alpha\), and it rejects all larger values by monotonicity. The conditional rejection probability is strictly above \(\alpha\) at each attainable finite \(h\), so the unconditional excess is strictly positive.

To see this on a physical experiment, use identical scalar instruments with channel correlation tending to one and true mass 1. Choose whitened coordinates at the truth and keep the normalized signal \(v\) fixed. The omitted projective arc shrinks to a point, with its center perpendicular to the true line by symmetry. For fixed \(v\), neither extremizing line has an atom at this direction. Indeed such an eigenvector would require \(S=0\), which has probability zero conditional on nonzero fitted and residual lengths. The probability that either extremum is lost therefore tends to zero. Choose a finite positive-definite instrument for which that probability is less than half the excess. Scaling signal and noise together now sends the fixed Gaussian floor divided by the radius squared to zero, while the normalized angular experiment stays fixed. Bounded convergence gives a finite radius with excess rejection. This proves the necessary rate, including when physical masses are restricted to the positive arc.

## A rule attaining the boundary for all sufficiently large spreads

Put \(b_0(G)=G_c/2\) for \(G<G_c\) and \(b_0(G)=t_-(G)\) thereafter. For \(A\ge0\) put
\[
                      b_A(G)= b_0(G)+\max(A-G,0).
\]
Choose \(A\) so the unrestricted zero-push rejection probability is \(\alpha\). Such a finite \(A\) exists. At \(A=0\) every ordinary angular rejection \(z>z_\alpha\) has \(G>G_c\) and \(t_-<t<t_+\), so the ordered test rejects it. It additionally rejects a positive central probability where \(t>t_+\) and \(z<z_\alpha\). At zero push, conditional on \(G\), \(t/G\) has the arcsine law on \((0,1)\), with positive continuous density there. This proves the positive excess and continuity of the rejection probability in \(A\). As \(A\to\infty\), rejection tends to zero by dominated convergence.

For nonzero pushes, let \(f(h)\) be the conditional probability of rejection. At \(h\ge1\), \(b_A(G)\ge t_-(G)\) at \(z_\alpha\), so \(f(h)\le\alpha\). For \(h<1\), at \(z_\alpha\), \(G\) strictly increases as \(h\) decreases from 1 to zero. For example \((\ell-k)^2/(\ell+k)^2=1-4h(1-z_\alpha)/(1+h)^2\). Consequently \(t_+(G)-b_A(G)\) increases as \(h\) decreases, from a nonpositive value to a positive one. Thus \(f(h)-\alpha\) has one sign change, positive at small \(h\). E22 proved that translating the spherical error by a fixed true signal tilts the distribution of \(h\) by a nondecreasing likelihood ratio. Subtract its value at the crossing when integrating \(f(h)-\alpha\) under the central law. The central integral is zero, and the remaining integrand is everywhere nonpositive. This proves coverage for all pushes and radii. Restricting to the physical arc increases \(k\) and decreases \(G\), which can only increase the absolute allowance and the cutoff. The floor also preserves coverage. [Likelihood ratio on translated spheres](e22_common_signal.md#a-translated-sphere-favors-larger-fitted-to-residual-ratios)

Above \(\max(A,G_c)\) this rule agrees *exactly* with \(t_-(G)\). In this regime it uses the smallest inverse-spread coefficient permitted by the obstruction. The bump at moderate spread is a construction chosen to prove attainability. Coverage has not selected its profile.

## Why the two exact calibrations cannot be improved everywhere at once

Take 95% and \(M=3\). Here \(u=361/39,\ G_c=38\). Directed bounds give a solution \(85<A<100\). The central E21 coefficient \(a(3)\) lies between 1650 and 1750. At \(G=55\) the rule above is wider than E21 even after clipping to the whole range. At \(G=100\) it is tighter. For instance at spread 55, the E21 rise divided by \(k\) is below 41.08 while \(b_A(55)>42\); at spread 100, E21's ratio exceeds 25 while \(b_A(100)<11\). Intervals of positive length around both spreads inherit the inequalities. [Directed numerical checks](../tests/test_e22_forced_large_spread.py)

Both rules attain exact unrestricted central coverage. Their crossing means the intersection misses strictly more than \(\alpha\) there, since the orientation at each spread has full support. The same long-arc and large-radius transfer yields a finite physical experiment where the intersection fails. **No covered rule can be contained in both on every observation** in this fixed-dimension comparison. Selecting E21's finite-spread shape by minimizing every reported interval simultaneously is therefore impossible. This conclusion compares two procedures with the same sharp Student limit, the same floor, exact central calibration and all-radius coverage.
