# A sharp-coefficient test on one fixed orthogonal instrument

Consider one fixed mass and \(M=3\) total spatial coordinates on the common instrument whose whitened force and acceleration endpoints are orthogonal. The physical angle lies in \([0,\pi/2]\). This includes three unit scalar readings. Fix 95% confidence and the Student rise coefficient \(u=361/39\). Use the physical-dimension cost allowance \(uk+a k^2/(\ell-k)\), where \(k,\ell\) are the physical minimum and maximum. The allowed Gaussian floor can only improve coverage. This note bounds the **least** \(a\ge0\) that covers every physical truth at every push and shared error radius. The coefficient is in E22's \(a=A/(M-1)\) convention.

The **unique smallest coefficient is the root of the central physical-endpoint calibration equation**, approximately **299.104**; the certified bracket is \(299.05<a_*<299.16\). Every smaller coefficient undercovers at some finite radius. This coefficient itself covers every push, physical truth and radius on this design. E21 calibrates approximately 1692.13 to allow all common instrument geometries. The change of least-favorable experiment accounts for the difference. The figure 299.104 is a numerical approximation to the root; 299.16 is a certified upper choice. [Directed arithmetic checks](../tests/test_e22_fixed_arc_forcing.py)

## Physical rejection at zero push

Normalize squared costs by the unrestricted minimum. On the projective circle they read \(1+G\sin^2(\theta-t)\), where \(G\) is the unrestricted maximum/minimum ratio minus one, \(\theta\) the unrestricted minimizing angle and \(t\) the physical truth. At zero push \(\theta\) is uniform on \([0,\pi]\), independent of \(G\). At \(M=3\), \(\rho^2=(G/(2+G))^2\) is uniform on \([0,1]\). Write \(z=\sin^2(\theta-t)\), let \(l,h\) be the extrema of that sine square over the physical arc, let \(D=z-l,\ J=h-l\). For \(\theta\) in the physical half of the circle, \(l=0,\ h=\max(\sin^2\theta,\cos^2\theta)\). In the other half \(l=\min(\sin^2\theta,\cos^2\theta),\ h=1\).

Without the floor the rejection inequality is \(D>u(l+1/G)+a(l+1/G)^2/J\). Thus the central conditional miss probability at this orientation is
\[
 w=\max\{0,\ 2D/(u+\sqrt{u^2+4aD/J})-l\},\qquad
 P=1-(1+2w)^{-2}.
\]
The eligible observations satisfy \(\rho\ge(1+2w)^{-1}\), up to zero-measure boundaries. The root before subtracting \(l\) is increasing in \(D,J\). At the endpoint \(t=0\), two directed 32,768-cell sums on each half give \(p(299.05)>0.05000054\) and \(p(299.16)<0.04999937\). Ordinary quadrature gives approximately 299.104. The area is continuous and strictly decreasing here because an interval of orientations with \(l=0,\ D>0\) decreases strictly. At fixed zero push the floor divided by the squared error radius vanishes as that radius grows. Thus undercoverage for \(a=299.05\) occurs on a finite error sphere. This necessity also applies to a measured-count rule with coefficients tending to \(u,a\) from below dimension three.

## All pushes from a two-dimensional integral

Put \(v=\|\mu\|/R,\ y=v^2\) at nonzero error radius \(R\). The rejection event without a floor depends only on the full observed direction. The central angular density must be tilted when the true along-space mean is \(\mu\). The tilt after averaging its along-space bearing is an explicit function of \(X=H/(H+K)=[1+\rho(1-2z)]/2\), where \(K\) is the cost at truth and \(H\) its fitted energy. At a fixed angle \(t\), rotation invariance within the spatial coordinates keeps the event invariant while that bearing is averaged. Specifically, conditional on the \(2\times2\) Gram the along-vector bearing is uniform in three dimensions. Its cosine with \(\mu\) is uniform on \([-1,1]\). Put \(s=yX\).

* For \(0\le y\le1\) the density relative to the central direction law is \(B=(1-y)^2+4(1-y)s+16s^2/5\).
* For \(y>1\), put \(b=y-1,\ f=s-b\). The density is zero for \(f\le0\) and otherwise \(B=\sqrt{f/s}\,[b^2+4bf+16f^2/5]\).

For the derivation, a radial ray of the shifted sphere has intersections \(r=p\pm\sqrt{1-y+p^2}\) with \(p=\sqrt{s}\) times that bearing cosine. Its directional density sums \(r^5/|r-p|\) over positive roots. The normalization is fixed by equal surface areas of the unit sphere and its translate. This is also the radial delta-function Jacobian in the E22 shift proof. For \(y\le1\), averaging the single positive-root contribution over the sign gives \((1-y)^2+12(1-y)p^2+16p^4\). For \(y>1\), the positive-bearing two-root sum after symmetrization is \(|p|[b^2+12b(p^2-b)+16(p^2-b)^2]/\sqrt{p^2-b}\) when \(p^2>b\). Substitute \(q=\sqrt{p^2-b}\) in the integral over \(|p|\) uniform on \([0,\sqrt{s}]\). These two integrations give the displayed \(B\). [E22 shifted-sphere proof](e22_common_signal.md)

Consequently for all pushes the exact floor-free miss probability is
\[
 p_a(y,t)=\frac1\pi\int_0^\pi\int_{1-P}^1
 B\left(y,\frac{1+\sqrt{r}(1-2z)}2\right)\,dr\,d\theta .
\]
By reflection it suffices to consider \(0\le t\le\pi/4\). The normalized shift \(y\) and truth angle are the only nuisance parameters. A parameterized direction can have a larger miss rate at a nonzero push than at zero, so a central comparison by itself does not prove coverage.

## Excluding arbitrarily large push and checking the remaining rectangle

For any \(a\ge298\), put \(d=2,\ q=du,\ x=\sqrt{d(298d-q)}\). E22's determinant crossing gives conditional full-projective miss at most .05 whenever
\[
 H/K\ge h_*=\frac{x(d+q)}{(d+x)(x-q)} < 1.501^2-1.
\]
This follows by evaluating the full-line rejection product at the .95 beta squared-cosine quantile under the truth. At \(a=298\) it equals the calibrated comparison precisely at \(h_*\); the product is smaller on the larger-\(H/K\) side. Increasing \(a\) or restricting to the physical arc only decreases rejection. For \(v>1\), let \(r\in[0,1]\) be the along-error length divided by \(R\). Then \(H/K\ge(v-r)^2/(1-r^2)\ge v^2-1\), the last inequality being \((1-vr)^2\ge0\). Thus every \(v\ge1.501\) is already covered.

On the remaining rectangle the certificate partitions orientation into 512 equal cells, truth angle into cells of the same width, and \(y\) into intervals of width \(1/256\). Bounds for \(\sin^2\) at all dyadic vertices come from repeated cosine half-angles with directed square-root enclosures. Extrema in any cell or difference of two cells occur at its vertices or an included multiple of \(\pi/2\), which is also a grid vertex. The upper bound for \(P\) uses an upper \(D,J\), a lower \(l\) and a lower \(u\). A lower \(\rho\) on the rejection sector then yields an upper \(X\) by maximizing \([1+\rho(1-2z)]/2\) with a lower \(z\). For \(y\le1\) bound each positive term in \(B\) upwards. For \(y>1\) use \(f=1-y(1-X)\) and \(f/s=1-(1-1/y)/X\), increasing with \(X\) and decreasing with \(y\), to bound the positive branch. Multiplying this upper density by an upper \(P\), averaging over the orientation cells, and maximizing over parameter cells gives **at most 0.049939** at \(a=310\). The enclosed sums use integers with 20 binary fractional bits; integer square roots are checked by squaring both neighboring integers. No Monte Carlo estimate enters either bound.

## Identifying the least-favorable experiment at the critical coefficient

Write \(a_*\) for the unique solution of \(p_a(0,0)=.05\), bracketed above between 298 and 300. To establish full uniform coverage at this particular coefficient, consider the corner
\[
                       0\le y\le 1/4,\qquad 0\le t\le\pi/32.
\]
On its complement in the compact rectangle, the same outward cell proof gives \(p_{298}<0.04754\). All these cases remain covered at \(a_*\). The strong-push proof covers the unbounded remainder. The following two signed derivative bounds apply **throughout the entire coefficient interval \([298,300]\)**.

1. In the corner, increasing \(y\) at fixed \(t\) reduces \(p_a\). The integration domain is independent of \(y\), and at \(y\le1/4\) the differentiated density is
   \[
       B_y=-2(1-y)+4(1-2y)X+(32/5)yX^2 .
   \]
   This increases in \(X\) and is affine in \(y\). Bound it above by its maximum at \(X_{\rm hi}\) and \(y\in\{0,1/4\}\). In each cell multiply a nonnegative upper derivative by \(P_{\rm hi}\), and a negative upper derivative by \(P_{\rm lo}\). The orientation average is below \(-0.02\) for every corner truth cell.
2. At \(y=0\), increasing \(t\) away from the endpoint reduces \(p_a\) up to \(\pi/32\). The angular integrand \(P\) is uniformly Lipschitz in \(t\) since \(u>0,\ J\ge1/2\); it can be differentiated almost everywhere. Where \(w>0\),
   \[
       P_t=-\sin(2(\theta-t))\,
       \frac{4(1+2w)^{-3}}{\sqrt{u^2+4aD/J}}.
   \]
   Where the positive part is inactive the derivative is zero almost everywhere. Bound the first factor above by \(1-2\min\sin^2(\theta-t+\pi/4)\) over the cell. For a positive upper sign multiply by an upper bound on the nonnegative second factor; for a negative upper sign multiply by its lower bound, using zero if the cell could be inactive. The orientation average is below \(-0.03\). Bounded derivatives and absolute continuity justify integration of these inequalities up to the endpoints, including cells crossed by an activation boundary.

For these signed bounds the certificate uses orientation cells of width \(\pi/256\), truth cells of the same width, and rational square-root enclosures with 64 relative bits. To bound the derivative radical use lower \(a,D\) and upper \(J\) for its lower bound, and the reverse choices for its upper bound. These also give the bounds on \(w,P\); the lower bound on \(P\) matters when integrating a negative derivative. All final derivative sums round upwards.

In the corner it follows that \(p_{a_*}(y,t)\le p_{a_*}(0,t)\le p_{a_*}(0,0)=.05\). The corner complement and large-push bounds prove that \(a_*\) suffices. At \(R=0\) truth minimizes the cost. At positive \(R\), adding the Gaussian floor can only shrink rejection. Conversely any smaller coefficient gives a strict central endpoint excess, which survives the floor at sufficiently large finite \(R\) by bounded convergence. Hence this is a necessary **and** sufficient scalar correction with the Student coefficient and E21 cost dependence fixed. The argument also applies to the reflected endpoint. An adaptive rule must account for which physical dimensions its state permits before using the three-coordinate result.

If truth is required to be strictly inside the physical interval, the same necessity follows by continuity from the endpoint excess for every \(a<a_*\). The critical value is then a supremum approached by positive finite masses.

## A strict improvement exists on each fixed proper arc

Here \(M\ge2\) is any fixed integer, \(u=u(M)\), and \(a_{\mathrm{all}}\) denotes E21's full-projective central coefficient. On **every fixed arc of length strictly less than \(\pi\)** there is some \(a'<a_{\mathrm{all}}\) that still covers all signals, radii and truths on that arc. The following proof gives existence, with the value above providing a sharp quantitative result for one design.

Choose a provisional \(a_1\) strictly between \(u(1+u)\) and \(a_{\mathrm{all}}\), possible by E22's determinant-crossing inequality. The conditional full-line miss at \(a_1\) is below level whenever \(H/K\) is sufficiently large. This bounds all sufficiently large \(\|\mu\|/R\) uniformly in the physical truth, as above. It remains to treat a compact parameter rectangle. For nonzero finite shift, full-line miss at \(a_{\mathrm{all}}\) is **strictly** below nominal: E22's likelihood ratio in \(H/K\) is increasing, nonconstant on a set of positive central probability, and the full-line conditional miss minus nominal has a strict single crossing from positive to negative. Subtracting the likelihood ratio at the crossing gives a strictly negative integral. Nonconstancy follows directly from E22's positive polynomial for a shift below one, the positive power at one, and its vanishing on an interval and positivity thereafter for a shift above one. Restriction to the physical arc can only help.

At zero shift the full-line miss attains nominal. With positive probability its minimizing eigenline lies strictly inside the omitted gap. For any such orientation with nonzero squared angular displacement from the truth, choose the spread at the full-line rejection boundary. At that boundary the physical minimum rises strictly and the physical maximum can only fall. Thus the physical test strictly accepts. A neighborhood of these orientations and spreads just past the boundary has positive central probability and is saved by the arc. This proves strict slack for every physical truth at zero shift.

Finally, clear denominators in the floor-free rejection comparison as \(\bigl(K-(1+u)k\bigr)(\ell-k)\ge a k^2\). This closed event has a continuous defining function in the parameters and observations. Its full-line equality boundary has zero probability under the central law and each shifted angular law. The physical closed rejection probability is therefore also strictly below nominal throughout the compact parameter rectangle by the preceding bounds (no physical-boundary null claim is needed). Under parameter convergence, couple the same error direction. The upper limit of closed-event indicators lies below the closed-event indicator at the limit. Compactness and the reverse Fatou inequality now show that strict slack persists for some coefficient smaller than \(a_{\mathrm{all}}\) on the entire rectangle; otherwise a sequence of coefficients increasing to \(a_{\mathrm{all}}\) and failing parameters would have a contradictory limit. Take this smaller coefficient at least \(a_1\) to include the large shifts. The reduction need not be uniform over different geometries as their arcs approach a full projective circle.
