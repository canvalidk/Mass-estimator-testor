# Can the observed spread calibrate its own confidence threshold?

Fix one mass, one common rotating instrument, and a declared signal dimension \(M\ge2\). Its physical lines occupy an arc \(I\) of projective length \(0<L\le\pi\) in whitened coordinates. Write \(k,\ell\) for the physical extrema, \(G=\ell/k-1=\gamma_+-1\), and \(q\) for a fixed finite resolution floor. Consider the ordered report
\[
 K(t)-k\le\max\{q,k b(G)\}
\]
at the true line \(t\in I\). A finite strong-signal Student limit makes \(b(G)\) bounded for all sufficiently large \(G\). The result concerns this fixed-dimension mathematical report.

## The gamma factor that converts a cost allowance to an angle

Let \(k_0,\ell_0\) be the extrema on the whole projective circle and \(\theta\) the minimizing eigenline. Diagonalizing the two-channel Gram matrix gives \(K(v)=k_0+(\ell_0-k_0)\sin^2(v-\theta)\). Whenever \(\theta\in I\) and \(0<k<\ell\), set \(J=\max_{v\in I}\sin^2(v-\theta)\). Then \(k=k_0\) and the relative allowance \(K(t)-k\le kb\) is exactly
\[
                   \sin^2(t-\theta)\le J b/G .
\]
The same identity includes the floor by replacing \(b\) with \(\max\{b,q/k\}\). Thus converting a relative cost rise to a squared angular width supplies one inverse-spread factor for any chosen allowance. This identity leaves the choice of the allowance itself open.

## Conditioning on large observed gamma fails on a single instrument

At zero push on a shared spherical error of radius \(R>0\), \(\theta\) is uniform on the projective circle and independent of \(X=\ell_0/k_0-1\). The central Gram law gives
\[
 S(x)=\Pr(X>x)=\left[\frac{4(x+1)}{(x+2)^2}\right]^{(M-1)/2},
 \qquad \ell_0-k_0=R^2 X/(X+2).
\]
These facts follow from the eigenvalue spread law and rotational invariance in the [common-instrument proof](e22_common_signal.md). On the whole circle, without the floor, exact conditional coverage \(1-\alpha\) at each \(X=x\) would uniquely prescribe \(b(x)=x\cos^2(\pi\alpha/2)\), since \((K(t)-k)/k=x\sin^2(t-\theta)\) and the angle is uniform. This allowance grows without bound.

The obstruction also holds for the *observed physical* spread on every fixed arc. For every fixed \(t\in I\),
\[
 \Pr\{t\text{ is retained}\mid G>H,\ \text{zero push}\}\longrightarrow0
 \quad\text{as }H\to\infty,\qquad R^2\ge H .
\]
The radius condition specifies an ordinary sequence of finite error spheres and keeps the fixed resolution floor in the calculation.

To prove it, put \(m_0=\min_I\sin^2(v-\theta)\) and \(J=\max_I\sin^2(v-\theta)\). Then \(G=(J-m_0)/(1/X+m_0)\le X\). When \(\theta\in I\), \(G=JX\), with \(J\ge j=\sin^2(L/2)>0\) since from any point in the arc at least one arc direction extends by \(L/2\). Hence \(\Pr(G>H)\ge(L/\pi) S(H/j)\).

On \(G>H\), an exterior \(\theta\) lies within projective distance \(\arcsin(H^{-1/2})\) of the arc, since \(m_0<1/H\). For an interior \(\theta\), take \(b(G)\le B\) for \(G>H\) with \(B\ge0\). Retention then implies
\[
 \sin^2(t-\theta)\le\max\{B/X, q(X+2)/(R^2 X)\}\le C/H,\qquad C=\max\{B,3q\},\ H\ge1 .
\]
Since \(X>H\) on both events, independence bounds the joint probability of retention and \(G>H\) by \((2/\pi)[\arcsin(H^{-1/2})+\arcsin\sqrt{C/H}]S(H)\) for \(H>\max(1,C)\). The ratio \(S(H)/S(H/j)\) tends to \(j^{-(M-1)/2}\), proving the limit.

For example, take \(M=3\), a quadrant, \(R=100\), and \(H=10{,}000\). With \(u=361/39\) and any \(b(G)=u+a/G\) with \(0\le a\le6000\), one may take \(B=10\). At 95% the floor is below 4. Here \(j=1/2\) and \(S(H)/S(2H)<2\), so the conditional coverage is below \((8/\pi)[\arcsin(0.01)+\arcsin(\sqrt{12}/100)]<0.114\). This is a bound on a selected subset of zero-push observations. The project's unconditional coverage averages over those observations together with the rest of the sphere.
