# Strong-signal width of the conditional repair on general instruments

The [E22 conditional comparison](e22_conditional_repair.md) attains the interior Student width on **every fixed positive-definite instrument design**. The angular speed of the whitened physical graph converts the answer to mass units. At a true endpoint, an error pointing out of the physical range gives two different angular tails. This gives a strictly smaller limiting reference cutoff than the original ours37 endpoint expression. The common positive floor can make their reported sets coincide.

## Statement

Use the E22 standalone, physical-cost-ordered rule. After exact-zero deletion let the fixed retained design have dimension \(2M\), with \(M\ge2\). At angle \(t=\arctan m\), its signal space \(T_t\) has orthogonal projector \(P_t\). Put \(Q_t=I-P_t\), \(K_z(t)=\|Q_tz\|^2\) and \(k(z)=\min_h K_z(h)\) over the whole physical arc. Let
\[
 z_L=Ls+e_L,\qquad 0\ne s\in T_{t_0},\qquad e_L\longrightarrow e.
\]
Individual retained readings may have zero leading signal. The allowance above \(k\) from the floor is \(q=\chi^2_{1,1-\alpha}\). The same calculation applies to a positive data-dependent allowance converging to \(q\), including E22's two-scalar floor when both energies diverge.

Take the angular derivative in the increasing direction in the interior and in the inward direction at either endpoint. With the same convention for the signed displacement, define
\[
 w=P'_{t_0}s,\qquad x=L\|w\|(t-t_0),\qquad
 Z=\langle Q_{t_0}e,w/\|w\|\rangle,\qquad
 B=\|Q_{t_0}e\|^2-Z^2.
\]
At the upper endpoint the inward displacement in this display is \(t_0-t\). The vector \(w\) is nonzero. Write \(d=M-1\) and \(u=t_{d,1-\alpha/2}^2/d\).

* **Interior.** In \(x\) coordinates the reported set converges in Hausdorff distance to \([Z-\sqrt{\max(q,uB)},Z+\sqrt{\max(q,uB)}]\). This is the sharp scatter coefficient of E20's specified normal-floor and linear-scatter family.
* **Endpoint with \(Z\ge0\).** Intersect that same interval with \(x\ge0\).
* **Endpoint with \(Z<0\).** Put \(k_0=B+Z^2\). Write \(T(a)=\Pr(W\ge a)\) for the upper tail of one coordinate of a uniformly distributed point on the unit sphere in \(\mathbb R^M\). Let \(V_*\) be the supremum of \(k_0\) and all \(V>k_0\) satisfying
  \[
    T\big(\sqrt{1-k_0/V}\big)+T\big(\sqrt{1-B/V}\big)>\alpha .
  \]
  The limiting set is \([0,Z+\sqrt{\max(k_0+q,V_*)-B}]\). For \(0<\alpha<1/2\), \(V_*\) is the unique solution above \(k_0\) with equality. For every \(0<\alpha<1\), \(V_*<k_0(1+u)\).

All three conclusions are pathwise. E22 already supplies finite-sample coverage at each error radius. Here the design stays fixed throughout the limit.

## Steepness of a whitened graph

Choose orthonormal bases of the declared subspaces. Before whitening, stack the row coefficients into \(c\in\mathbb R^M\), and write \(A_t c=(\sin(t)c,\cos(t)c)\) after reordering coordinates. Let \(G\) embed these \(2M\) coordinates into the physical readings and whiten. Restricted to these coordinates \(G\) is injective, with image the retained span. Write \(\kappa=\sigma_{\max}(G)/\sigma_{\min}(G)\). For \(u=GA_t c\),
\[
 \|Q_hu\|=\min_b\|G(A_t c-A_h b)\|
 \ \ge\ \sigma_{\min}(G)\|c\|\,|\sin(h-t)|
 \ \ge\ \kappa^{-1}\|u\|\,|\sin(h-t)|.
\]
The frame \(GA_t\) has full column rank on a compact arc. Thus \(P_t\) has bounded derivatives through second order. Taking \(h\to t\) gives \(\|P'_tu\|\ge\|u\|/\kappa\), and differentiation of \(P_t^2=P_t\) puts \(P'_tu\) in \(T_t^\perp\).

Taking \(u=Ls\) in the inequality localizes every angle of bounded observed cost to bounded \(x\). Taylor expansion there gives, uniformly on compact \(x\) ranges,
\[
 K_{z_L}(t)=B+(x-Z)^2+o(1).
\]
The truth has bounded cost, so the minimum converges to \(k_0=B\) in the interior and to \(k_0=B+\min(Z,0)^2\) at an endpoint.

## Refitting a conditional residual sphere

At the candidate write \(u_L=P_tz_L\), \(v_L=\|Q_tz_L\|\). Suppose \(t\to t_0\), \(v_L>0\), and \(v_L/L\to0\). Then \(u_L/L\to s\). Consider a conditional draw \(u_L+v_LD\), with \(D\) a unit vector in \(T_t^\perp\). Its minimum physical distance is at most \(v_L\) by using angle \(t\). At any competing minimizer \(h\), the triangle inequality therefore gives \(\|Q_hu_L\|\le2v_L\). The steepness bound gives \(|h-t|=O(v_L/L)\) uniformly across the entire residual sphere.

Set \(a_L=\|P'_tu_L\|\), \(b_L=P'_tu_L/a_L\), and \(y=a_L(h-t)/v_L\), with the local orientation above. At localized angles,
\[
 \frac{Q_h(u_L+v_LD)}{v_L}
     =D-yb_L+O(v_L/L).
\]
Indeed the two remainder terms before division are bounded by constants times \(L|h-t|^2+v_L|h-t|\). Also \(a_L/L\to\|w\|\). Write \(W=\langle D,b_L\rangle\). The law of \(W\) is exactly the sphere-coordinate law for every \(L\), and \(W^2\sim\mathrm{Beta}(1/2,d/2)\).

In the interior every \(y\in[-1,1]\) is physically available for large \(L\). Minimizing the quadratic at \(y=W\) and using the uniform lower bound at every actual minimizer gives
\[
     \frac{k(u_L+v_LD)}{v_L^2}=1-W^2+o(1)
\]
uniformly in \(D\). The lower bound \(1-W^2-o(1)\) holds at endpoints too. In particular, if E22 passes a sequence of candidates, its global contraction first forces \(t\to t_0\). If \(|x|\to\infty\) along that sequence, steepness forces \(v_L\to\infty\), while \(v_L/L\to0\) and \(k(z_L)=O(1)\). Hence its conditional lower-tail rank tends to zero since \(\Pr(W^2=1)=0\). This contradicts the positive passing threshold. All passing \(x\) are therefore bounded. The supremum of passing costs is bounded, and steepness gives the same localization for every angle in the ordered report.

## Interior rank and the effect of physical-cost ordering

Take \(x_L\to x\) with \(V=B+(x-Z)^2>0\). The observed threshold divided by its conditional shell radius squared tends to \(B/V\). The beta law has no atoms. Hence the conditional rank tends to
\[
    2T\left(\frac{|x-Z|}{\sqrt{B+(x-Z)^2}}\right).
\]
The favorable branch of the radial gate applies because \(\|u_L\|^2\) diverges and \(v_L^2\) stays bounded. For \(B>0\), the rank exceeds \(\alpha\) precisely on \((x-Z)^2<uB\) in the limit, using \(dW^2/(1-W^2)\sim F_{1,d}\). Strict interior points yield passing costs arbitrarily close to \(B+uB\). A subsequence with a strictly larger limiting cost has rank below \(\alpha\), so the supremum converges to \(B+uB\). If \(B=0\), every passing sequence has cost tending to zero, including sequences with \(V=0\). The floor consequently gives cutoff \(B+\max(q,uB)\) in both cases. Uniform local cost convergence and strict inequalities on either side of each outer edge give Hausdorff convergence of the reported set. In particular the supremum over passes cannot create an additional distant component in this limit.

## A one-sided physical arc

At an endpoint take \(x_L\to x>0\) and \(V=B+(x-Z)^2>0\). The available \(y\)'s now start at \(-x/\sqrt V+o(1)\). Clipping \(W\) to this half-line in the preceding refit gives the limiting simulated best cost
\[
      V(1-W^2)+\min(x+\sqrt V W,0)^2 .
\]
For \(x>0\) this function has no flat segment in \(W\). At a candidate of cost \(V>k_0\) put \(r=\sqrt{V-k_0}\). Allowing a positive displacement attains cost at most \(k_0\) on the tail \(W\ge r/\sqrt V\). Negative displacements are restricted to length \(x\) in \(x\) units. The negative-direction tail has the same size when \(x\ge r\). When \(0<x<r\), reaching \(k_0\) requires \(W\le-(r^2+x^2)/(2x\sqrt V)\). This follows by minimizing the required cosine \((r^2+y^2)/(2|y|\sqrt V)\) over \(0<|y|\le x\).

For \(Z\ge0\), \(r=|x-Z|\). Every \(x>Z\) has the full two tails. On the left the restriction can only lower the rank at a given cost. At \(x_L\to0\) and \(V>k_0\) the same upper bound holds by allowing all real \(y\) in the quadratic. At \(V=k_0\) the cutoff already exceeds the candidate cost. Thus the supremum of passing costs has the same effective upper edge as in the interior, attained from the right when \(B>0\). For \(B=0\) the floor determines the edge. This gives the clipped interval in the statement.

For \(Z<0\), \(r^2=x^2-2xZ>x^2\) at every \(x>0\). Substitution gives the two tails in \(V_*\), since \((r^2+x^2)/(2x\sqrt V)=(x-Z)/\sqrt V=\sqrt{1-B/V}\). Their sum is continuous and strictly decreasing for \(V>k_0\) and tends to zero. As \(V\downarrow k_0\) its limit is at least \(1/2\). The floor covers the possibility of an atom at the physical boundary itself, whose limiting cost is \(k_0\). Strict passing points and the subsequence upper bound therefore give the ordered cutoff \(\max(k_0+q,V_*)\). Here \(V\) increases strictly from \(k_0\) as \(x\) moves inward, proving the endpoint limit.

Finally, \(B<k_0\) makes the second tail strictly smaller than the first at \(V=k_0(1+u)\), where the first equals \(\alpha/2\). This gives the stated strict comparison with the reference part of [the original ours37 endpoint limit](e22_ours37_proof.md#a-full-type-strong-signal-result-that-survives). For example, with \(M=2\), \(Z=-1\), \(B=0\), and 95% confidence, the conditional cutoff is \(1+t_{1,.95}^2\approx40.86\) and ours37 gives \(1+t_{1,.975}^2\approx162.45\). Both exceed the floor \(1+3.84\).

[Numerical checks](../tests/test_e22_conditional_width.py) refit the physical curve on a dense, correlated four-coordinate instrument. They check both sides of a Student edge, the unequal endpoint tails and a candidate whose displacement grows in local units. They use a deterministic grid inside the proved global localization interval. The limit and coverage proofs do not use numerical quadrature.
