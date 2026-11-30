# Two different spread corrections can both be sharp

For one body on a common rotating instrument, uniform coverage at each shared error radius, the sharp interior Student width, and exact calibration in the least-favorable limit still permit different shapes for the finite-spread correction. The examples below use the same additive state \((K,c)\), continuous clipped cutoffs and the same Gaussian floor. On one pair of readings the first rule retains a candidate the second excludes. On another pair the inclusion reverses.

## A continuum of sharp fixed-dimension rules

Let \(M\ge2,\ d=M-1,\ u=F^{-1}_{1,d}(1-\alpha)/d\), and \(q=du\). First work on the entire projective line for the coverage proof. Let \(k,\ell\) be the smaller and larger eigenvalues of the two-channel Gram, and \(G=\ell/k-1\). Fix \(0<p\le1\). Retain a candidate of cost \(K\) if
\[
                  K/k-1\ \le\ u+a_p/G^p .
\]
At zero push the whole-line calibration equation for \(a_p\) is
\[
             \Pr\{G^p(GZ-u)>a_p\}=\alpha .
\]
The normalized eigenvector angle has \(Z=\sin^2\theta,\ \theta\sim{\rm Unif}(0,\pi/2)\), independently of \(G\), on every sphere. The positive part of the displayed statistic has a continuous strictly decreasing survival with full positive support, by the joint positive densities of \(G\) and \(\theta\). At threshold zero its probability exceeds \(\alpha\), as shown below, so a unique positive \(a_p\) exists. \(p=1\) is E21 at fixed count.

At the true mass let \(H\) be the fitted squared length and write \(h=H/K,\ z=S^2/(HK)\), where \(S\) is the fitted/residual cross term. Conditional on \(H,K\), \(z\sim{\rm Beta}(1/2,d/2)\) for every true push and radius. At fixed \(h\), \(x=d(K/k-1)\) and \(G\) increase with \(z\); in the region \(x>q\) their rejection product \((x-q)G^p\) increases strictly. At the upper \(\alpha\) quantile of \(z\) E22's determinant identity gives
\[
  (x-q)G^p=(x-q)^{1-p}\big[(x^2+dq)/d\big]^p,\qquad x>q.
\]
Here \(x\) decreases strictly from infinity to \(q\) as \(h\) increases from zero to infinity. This identity first proves the rejection probability at zero threshold is greater than \(\alpha\) for every finite \(h>0\). Its right side increases strictly in \(x\) for every \(0<p\le1\). Consequently the conditional rejection probability minus \(\alpha\) changes sign once from positive to negative as \(h\) increases when using the calibrated threshold \(d a_p\). Both signs must occur, since its integral is zero at zero push and the boundary expression is strictly monotone. Under a nonzero push the likelihood ratio of the \(h\) law relative to zero push is nondecreasing at every radius. Subtract its value at the crossing inside the central expectation of the conditional excess. The result is nonpositive. This proves coverage for every push on each sphere. [Determinant and shifted-sphere arguments](e22_common_signal.md)

For the physical report, use the minimum and maximum on the physical arc, add the Gaussian floor as the other allowance, treat exact agreement with the floor alone, and return the full ray for flat costs. Restricting to this arc increases the minimum and reduces the spread, enlarging the absolute cutoff before clipping to the physical maximum. This preserves coverage. At strong interior signal \(G\to\infty\) for fixed positive limiting scatter, while \(k=O(1)\); if \(k\to0\) the floor determines the edge. In either case the correction contributes \(o(1)\) to the absolute cutoff, giving the original sharp Student coefficient in the stated normal-floor and linear-scatter family. For any fixed \(p\) and this \(u\), a smaller \(a_p\) yields strictly excessive central rejection in the unrestricted experiment. Take the common physical arc arbitrarily near a whole projective line and increase the error radius until the floor vanishes after normalization. The strict excess implies failure at *finite* covariance and radius. [Transfer to physical arcs](e22_which_repair.md)

**Powers above one fail for every finite coefficient.** If \(p>1\), the same checkpoint \((x-q)^{1-p}[(x^2+dq)/d]^p\) tends to infinity as \(h\to\infty\) and \(x\downarrow q\). Fix any finite \(a_p\). Above some \(h_0\) the checkpoint exceeds \(d a_p\). Since rejection increases strictly in \(z\) near the checkpoint, its conditional probability is then strictly greater than \(\alpha\). Fix \(v=\|\mu\|/R\) large enough that \((v-1)^2>h_0\). Every direction gives \(h\ge(v-1)^2\), since \(\|U\|\ge \|\mu\|-R\) and \(\|V\|\le R\). Thus the integrated *unrestricted* rejection is strictly above \(\alpha\). The argument also rules out a bounded sequence of coefficients along counts approaching \(M\) by using their common upper bound, for the stated fixed Student coefficient or coefficients converging to it in the scaled experiment.

To transfer the failure to a physical instrument, keep this finite \(v\), let the common whitened arc approach the whole projective line, and keep truth at its midpoint (mass 1 for equal channel variances). At finite \(v\) the translated angular law is absolutely continuous relative to the central sphere-direction law. This follows from E22's radial-intersection density and the measure-zero set of tangent rays. Under the central law both stationary directions have continuous angular distributions. Thus the probability of losing either from the physical arc tends to zero even after translation. Choose a finite arc losing less than half the strict excess. Finally scale both push and radius up at fixed ratio so the Gaussian floor disappears compared with squared radius. The equality boundary has zero measure by the continuous conditional cosine law at positive fixed levels. Some finite radius still fails. In particular among positive powers of \(1/G\), a correction decaying faster than \(1/G\) cannot preserve uniform coverage at the sharp Student coefficient.

## Two comparisons with the original measured-count state

Here is one explicit extension to every measured count at 95%. It establishes nonuniqueness without needing a fractional-dimensional monotonicity theorem for \(p\ne1\). Compare \(p=1\) with \(p=1/2\) at **dimension two**. Use the same [continuous E22 floor](e22_effective_count.md) with threshold 1.5 for both quotes. On a given dataset write \(C_2^{(p)}\) for its clipped fixed-two physical cutoff just proved and \(C_3^{(1)}\) for its clipped fixed-three E21 cutoff, each with this common floor. With \(c\) the original additive measured count, set

| Measured count | Clipped absolute cutoff |
| --- | --- |
| \(c\le1\) | Physical maximum |
| \(1<c\le2\) | \(C_2^{(p)}\) |
| \(2<c<3\) | \((3-c)C_2^{(p)}+(c-2)C_3^{(1)}\) |
| \(c\ge3\) | E21 mathematical cutoff at \(c\), clipped |

Both dimension-two cutoffs contain the entire fixed-three set. Indeed if \(G\le u(2)\) the fixed-two rule keeps every mass. If \(G>u(2)>160\), the fixed-three coefficient \(u(3)+a(3)/G\) is below 160 by a certified bound. The fixed-two coefficient exceeds 160 for both powers. At \(k=0\) the floors agree. At \(M=2\) the data have \(c<2\) so the report contains its own covered fixed-two set. At \(M\ge3\), all branches with \(c<3\) contain the fixed-\(M\) E21 set, by monotonicity of the original integer coefficients and the common floor's enlargement of the ordinary floor. The \(c\ge3\) branch contains that same fixed-\(M\) set since \(c\le M\). This proves coverage despite using the data to decide the branch.

The cutoffs are continuous at 1 by the divergent common floor, at 2 and 3 by the matching boundary values, and at flat curves by clipping. They use the same carried state in any grouping of readings. With all block signals growing and \(M\ge2\), \(c\to M\). The strong interior scatter coefficient is sharp at each such dimension. Under zero push and growing radius \(c\to M\) almost surely, so both reports attain central calibration in the long-arc limit at all integer dimensions. The interpolation on \((2,3)\) is an explicit existence construction.

**Finite comparison.** Use identity scalar covariances on both rows. The data are \((L,0),(0,10)\) for \(L=290\) or \(500\). Then \(k=100,\ \ell=L^2,\ c\in(1.5,2)\), and at mass \(m\) the normalized cost rise is \(G/(1+m^2)\). Directed central integration gives \(160<u(2)<163\), \(550000<a_1<630000\), \(15000<a_{1/2}<18000\). For \(p=1/2\) the calibration boundary at \(Z=z\) satisfies \(a_{1/2}v^3+uv^2=z\), \(v=G_{\rm crit}^{-1/2}\). Rational bisection and left and right angle sums bracket the probability, independently of floating-point proposals. The Gaussian floor is below each candidate rise.

| Readings | Mass | \(G\) | Power \(1\) | Power \(1/2\) |
| --- | --- | --- | --- | --- |
| \((290,0),(0,10)\) | 0.2 | 840 | Retain | Exclude |
| \((500,0),(0,10)\) | 2.2 | 2499 | Exclude | Retain |

Thus changing the spread correction can trade precision between finite datasets after fixing both the strong-signal coefficient and the limiting central size. These examples concern one instrument and one fixed-mass measurement model. [Executable enclosures and finite decisions](../tests/test_e22_conditional_spread.py)

## What an extra promise at each observed spread would force

On the whole projective line, require central coverage at each \(G\) and use an ordered allowance \(b(G)(\ell-k)\). At zero push the conditional rejection probability is \(\Pr(\sin^2\theta>b(G))\). Thus \(b(G)\ge\cos^2(\pi\alpha/2)\) almost everywhere, with equality giving the pointwise smallest normalized allowance there. This cutoff remains conditionally covered at every nonzero push. The joint likelihood ratio for the normalized Gram shape \((h,z)\) is E22's nondecreasing ratio in \(h\), since the conditional law of \(z\) given \(h\) is the same at all pushes. At fixed \(G\), \(h=[1+G(1-Z)]/[1+GZ]\) decreases with \(Z\). Therefore the shifted conditional law tilts the central law toward smaller \(Z\), wherever that conditional law has positive mass in the spread distribution. The conditional bound follows.

This stronger promise admits no contraction in the spread-only class. The smallest allowed report already keeps a fixed fraction \(1-\alpha\) of the full angular circle even at arbitrarily large spread. Intersecting it with a fixed physical arc containing an interior true mass still retains a neighborhood of fixed angular width as the fitted direction converges to truth. Consequently exact calibration averaged over the spread and exact calibration *at each measured spread* are materially different requirements for an informative procedure.
