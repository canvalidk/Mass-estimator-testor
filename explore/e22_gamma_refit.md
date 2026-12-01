# The reciprocal gap in the cost of refitting one body

Consider the [common scalar instrument](e22_common_arc.md). In whitened angular coordinates write the old batch's residual cost as \(K(v)=v^\top H v\) for a unit vector \(v\) on the physical arc \(I\). The mass is fixed throughout the experiment. The fitted mass can move when new readings arrive. Suppose the smaller eigenline \(v_0\) of \(H\) lies on the arc, \(k=K(v_0)>0\), and the eigenvalue gap is \(D>0\). In angular coordinates relative to \(v_0\),
\[
 K(\theta)=k+D\sin^2\theta,\qquad s_I=\max_{\theta\in I}|\sin\theta|,
 \qquad \ell-k=D s_I^2,\quad G=\gamma_+-1=(\ell-k)/k.
\]

After appending a batch with Gram matrix \(P\), define its **refit gain** as the pooled cost at the old best mass minus the best pooled cost,
\[
 J(P)=k+v_0^\top P v_0-\min_{v\in I} v^\top(H+P)v .
\]
This quantity is measured in the same squared-residual units as the reporting cutoff. Its dependence on spread is exactly calculable.

## A sharp deterministic pooling identity

Give the next batch a whitened energy budget \(\operatorname{tr}P\le e\). The largest possible refit gain is
\[
 \max_{P\succeq0,\ \operatorname{tr}P\le e}J(P)
 =\max_{0\le s\le s_I} (es-Ds^2)
 =\begin{cases}
 e^2/(4D),& e\le 2Ds_I,\\
 e s_I-Ds_I^2,&e\ge2Ds_I.
 \end{cases}
\]
For a trial angle the old cost increases by \(D\sin^2\theta\). The change in the new block's cost in the opposite direction is the pairing of \(P\) with \(v_0v_0^\top-vv^\top\). That difference has trace zero and eigenvalues \(\pm|\sin\theta|\). The greatest pairing therefore equals \(e|\sin\theta|\), attained by one scalar reading along the positive eigenvector. Any \(s\) in the indicated interval is attained by continuity. Taking the maximum over both \(P\) and \(v\) proves the identity including sharpness.

In its quadratic regime the relative gain is
\[
              \max_P J(P)/k=\frac{s_I^2}{4G}(e/k)^2 .
\]
Thus an inverse \(G\) arises from physical pooling and re-estimation. The factor \(e/k\) describes a new observation. The physical angular factor \(s_I^2\) describes which part of the old curve is observable.

For an exact witness, take the unit-error quadrant, \(H=\mathrm{diag}(1,5)\), and the new rank-one matrix \(P=(24/25)\left(\begin{smallmatrix}4&-2\\-2&1\end{smallmatrix}\right)\). The best physical direction moves from \((1,0)\) to \((4/5,3/5)\). The pooled cost drops from \(121/25\) at the old fit to \(17/5\) at the new fit. Their difference \(36/25\) attains the bound.

## A probability law for one new zero-push reading

The deterministic identity also has a stochastic analogue with an exact finite-energy quantile. Suppose the next scalar reading has zero true push and energy \(e>0\). Under joint spherical errors at one shared radius, conditional on the previous readings and \(e\), its whitened direction is uniform by rotations of the new pair. This step requires zero push only on the new reading. Write \(0<e<D\) and suppose the old fitted eigenline is interior with angular distance to both endpoints exceeding \(\tfrac12\arcsin(e/D)\). The pooled eigenminimum stays on the arc for every new direction. Indeed in doubled-angle coordinates the old anisotropy vector has length \(D\) and the addition has length \(e\), so its rotation is at most \(\arcsin(e/D)\).

Let \(x\) be the cosine of the uniformly distributed doubled angle between the two batches' minimum eigenlines. It has the arcsine law on \((-1,1)\). The pooled eigenvalue gap is \(\sqrt{D^2+2Dex+e^2}\) and the additional cost at the old fit is \(e(1-x)/2\). Subtracting the pooled minimum yields
\[
 J=\tfrac12\big(\sqrt{D^2+2Dex+e^2}-D-ex\big).
\]
For \(0<\alpha<1\), set \(a=\pi\alpha/2\). The exact upper \(1-\alpha\) quantile is
\[
 j_\alpha=\frac{e^2\cos^2 a}{2\big(D+\sqrt{D^2-e^2\sin^2 a}\big)} .
\]

To verify it, \(J>j\) is equivalent to \((ex+2j)^2<e^2-4Dj\) for \(0<j<e^2/(4D)\). Here \(D+ex+2j>0\) justifies squaring. The two roots in \(x\) are internal to \((-1,1)\). Their arccosines differ by \(\pi\alpha\) at the quantile. Writing those two angles as \(b\pm a\), the roots have midpoint \(\cos b\cos a=-2j/e\) and half-distance \(\sin b\sin a=\sqrt{e^2-4Dj}/e\). The identity \(\cos^2 b+\sin^2 b=1\) yields \(4j^2\tan^2 a-4Dj+e^2\cos^2 a=0\). The smaller root is the displayed value, by continuity from \(\alpha=0\) and distinct roots for \(e<D\). The tail probability decreases strictly between the two endpoints of the gain range.

For \(e/D\to0\), this quantile is asymptotic to \(e^2\cos^2(a)/(4D)\). It supplies an inverse gap even when the additional observation is governed by the project's noise law. The observed energy and old residual minimum remain separate quantities.

## Why this does not prescribe the reporting threshold

Even on the same instrument two old batches can have identical \((k,\ell,c)\) and different maximal refit gains for the same energy budget. On the quadrant take \(k=1,\ell=3\). One smaller eigenline is at \(\pi/4\) with gap \(4\), the other at \(\arctan(1/2)\) with gap \(5/2\). Their respective \(s_I^2\) are \(1/2,4/5\). Both matrices admit two scalar readings with measured count \(c=4/3\). For each spectrum \((1,1+D)\), that count lies strictly between \(f(1)+f(1+D)\) and \(2 f(1+D/2)\) for \(f(x)=1-e^{-x/2}\). Rotating the two rows from eigenvector rows to equal-energy rows attains every intermediate value. [Scalar count compatibility](e22_dimension_from_evidence.md)

At \(e=k=1\) the exact maximal gains are respectively \(1/16\) and \(1/10\). The confidence question, in turn, compares the cost at the *true* mass with the pooled minimum. The refit calculation compares the cost at the *previous fitted* mass with that minimum. The previous fit is data-dependent and generally differs from truth. Turning the identity into E21's confidence cutoff would require relating those two comparisons and accounting for the energy and arc factors. [Direct coverage comparisons with different spread powers](e22_conditional_spread.md) · [Executable checks](../tests/test_e22_gamma_pooling.py)
