# Proof audit of ours37

The source is the E21 positive-sublevel probe at commit `77f4c98`. E20 at `ca5a26a` supplies the fixed-radius confidence question and the local Student-width comparison. The probability statements below concern one body with a fixed signal and an error direction uniform on each sphere after whitening by the declared instrument covariances. In each experiment the physical mass is held true. The 95% requirement must hold separately at every error radius.

## What the original rule guarantees

Write \(k=\min_{m\in[0,\infty]} K(m)\), \(l=\max K(m)\), and \(c=M_{\rm eff}\). The physical domain includes both endpoint limits. With \(d=c-1>0\), \(l>k>0\), and confidence \(1-\alpha\), the mathematical E21 allowance above the minimum is

\[
 D=\max\left\{q_\chi,\ u(c)\,k+a(c)\frac{k^2}{l-k}\right\},\qquad
 q_\chi=\chi^2_{1,1-\alpha},\quad u(c)=F_{1,d;1-\alpha}/d,\quad a(c)=A(c,\alpha)/d .
\]

The return is the sublevel \(K(m)\le k+D\). A flat curve or \(c\le1\) keeps every mass. On exact agreement \(k=0<l\), the continuous interpretation at fixed \(c>1\) gives \(D=q_\chi\). For fixed finite \(c>1\), both mathematical calibration constants are finite. The Wishart calibration tail tends to zero as \(A\to\infty\) by bounded convergence.

1. **Existence, ordering, and the best fit.** Compactness and continuity give a minimum. Since \(q_\chi>0\), a relative neighborhood of every minimizer survives. Every cheaper mass survives whenever a more costly one does. This holds for the full instrument type on exact curves. A disconnected sublevel is possible.
2. **Pooling one body's readings.** Exact cost curves and counts add. A measured zero contributes zero to each. The exact curve in this statement is a function. E21's Python implementation retains per-reading representations to evaluate it between grid nodes. A sampled array by itself does not supply arbitrary-precision extrema.
3. **Coverage.** The two-instrument construction gives a strictly positive measure of directions where even the ideal rule rejects the true mass too often. The issue is the opportunity to choose between different physical fits. Neither numerical integration nor denser mass sampling repairs that failure. The same construction gives a necessary adjustment in its limiting experiment. [Finite certificate](e22_heterogeneous_certificate.md).
4. **A positive common-instrument result.** With a common rotation of the whitened channel pairs, the mathematical calibration evaluated at the integer physical dimension has coverage at every signal and every sphere. Its proof compares the observed ratio of fitted to residual energy with the corresponding ratio at zero signal. Replacing the dimension by E21's random count requires a nesting argument. A sufficient monotonicity inequality for its exact \(a(c)\) remains open. [Proof, scope and count correction](e22_common_signal.md).

## Symmetries and a tied point

A change of force or acceleration units maps the graphs and covariances together. Mahalanobis squared distances and the per-reading whitened energies are invariant, with the mass coordinate multiplied by the force-to-acceleration unit ratio. Orthogonal frame changes give the same costs at the same mass. Exchanging channels maps each graph to its reciprocal and preserves these distances, the count, and both physical extrema. Hence the exact E21 *set* and the set of all minimizing masses transform as required. A unique minimizing point inherits those properties.

A scalar tie-break has an obstruction even on an informative set. Take twelve independent readings with identity 3D channel covariances, all \(F=10e_1,\ a=-10e_1\). Then
\[
 K(m)=1200(1+m)^2/(1+m^2).
\]
The two minima are \(0,\infty\). The reciprocal fixed point \(m=1\) is the unique maximum. E21 reports \([0,0.84992]\cup[1.17658,\infty]\) to five decimal places. Swapping the channels is also a 180-degree spatial rotation on these data. A frame-invariant scalar must therefore have the same value on swapping, while reciprocal equivariance requires \(p=1/p\). The only possible scalar is 1 and the interval excludes it. E21 in fact returns 0 before and after the swap, both times marking the point as nonconventional.

This rules out even a deterministic *compatible* scalar with both symmetries on these data. T81's point theorem starts with a unique minimum. The equivariant repair is to carry the complete minimizing set. The matched reference also supplies a scalar representative and marks ties as conventional; any symmetry statement on a tie concerns the minimizing set. If a compatible, invariant scalar is required anyway, physical-cost ordering forces the **whole ray** on this example because accepting 1 accepts the worst fit. Changing the output contract or widening the interval imposes a genuine additional choice. [Public-probe and repaired-return checks](../tests/test_e22_matched_repair.py).

## A full-type strong-signal result that survives

Fix a finite instrument design with positive-definite covariances. In the retained whitened span take \(z_L=Ls+e\), with \(s\) on the true mass space, a fixed error realization \(e\), and a nonzero signal in **each** declared reading of positive dimension. Then \(c\to M=\sum_i k_i\); assume \(M\ge2\). Write \(P_\phi\) for the fitted projection at physical angle \(\phi=\arctan m\). Use the inward angle at an endpoint. This proof is for mathematical calibration and exact curves.

Let \(w=P'_0s\), where subscript zero denotes the true angle, let \(v=(I-P_0)e\), and put
\[
 x=L\|w\|(\phi-\phi_0),\quad Z=w^\top v/\|w\|,\qquad B=\|v\|^2-Z^2 .
\]
Use inward displacement for \(x\) at either boundary. The whitened graph frame has full column rank and depends smoothly on angle through the closed arc. Its derivative acting on a nonzero signal has a nonzero normal component. Before whitening its coefficient direction \((\cos\phi,-\sin\phi)\) is independent of \((\sin\phi,\cos\phi)\); invertible whitening preserves that independence. Differentiating the projection identity puts \(w\) in the residual space. Uniformly on bounded \(x\), Taylor expansion gives \(K_L(\phi)=B+(x-Z)^2+o(1)\).

For localization, a distinct physical slope cannot fit \(s\). By the nonzero first derivative and compactness, \(\|(I-P_\phi)s\|\ge b|\phi-\phi_0|\) for some design-dependent \(b>0\). The true cost bounds the minimum by \(\|e\|^2\), and the maximum grows at order \(L^2\). The exact calibration is bounded near the fixed \(M>1\) by central quantiles (see the envelope below). Thus the physical cutoff stays bounded, and every kept angle or minimizing angle has displacement \(O(1/L)\). This excludes additional distant intervals. It also justifies taking the minimum in the local expansion.

Set \(D_0=0\) in the interior and \(D_0=\min(Z,0)^2\) at an endpoint. The minimum tends to \(B+D_0\), the term proportional to \(k^2/(l-k)\) vanishes, and the limiting interval is
\[
 (x-Z)^2\le D_0+\max\{q_\chi,\ u(M)(B+D_0)\}.
\]
Take \(x\ge0\) at an endpoint. The positive floor gives actual interval edges by continuity and the strict inequalities on either side of each outer edge. In the interior this reproduces the sharp Student scatter coefficient of E20 within the normal-floor and linear-scatter family. At an endpoint the one-sided minimum enters the Student allowance as well. At truth, the event \(Z^2\le u(M)B\) suffices for inclusion and has probability \(1-\alpha\) under a uniform residual direction, with degeneracies retained. The limiting procedure therefore has at least the nominal coverage on each sphere. Convergence of the coverage lower bound follows from strict interior inclusion on that event except for null directions, with the Gaussian floor covering the zero-radius case. The proof keeps the instruments fixed while the signal grows. Changing geometries across experiments permits the two-competitive-fit counterexample.

## Why the ideal cutoff can jump even with perfectly agreeing readings

Take scalar pairs \((3,3)\) and \((y,y)\) with independent unit channel errors. All positive \(y\) give the same best mass 1 and zero best cost. Exactly,
\[
 c=2-e^{-9}-e^{-y^2},\qquad K(m)=(9+y^2)(1-m)^2/(1+m^2).
\]
At \(y_0=\sqrt{-\log(1-e^{-9})}\approx0.01110934\), \(c=1\), so the whole ray is reported. Approaching from above along these agreeing data gives \(D=q_\chi\) for every \(c>1\). The limiting 95% interval from that side is approximately \([0.31503,3.17429]\). The ideal rule therefore has a finite jump. Calibration overflow in the implementation moves the visible jump. With \(y=0.58622\) the public probe returns the whole ray; at \(0.58624\) it returns \([0.32566,3.07067]\). The two defects have different thresholds.

## A continuous, covered repair for a common instrument

For \(c>1\) take \(d=c-1\), \(p=\sqrt{1-\alpha^{2/d}}\), \(b(c)=[2p/(1-p)]^2\), and \(w(c)=\min(1,d)\). Replace the allowance by
\[
 D_*=\max\left\{\frac{q_\chi}{w(c)},\ u(c)k+b(c)\frac{k^2}{l-k}\right\}.
\]
Return all masses at \(c\le1\) or flat cost. Elsewhere use the clipped cutoff \(\min(l,k+D_*)\). The coefficients \(b(c)\) and \(u(c)\) decrease with \(c\). The central Wishart bound gives \(b(c)\ge a(c)\) for every \(c>1\), including fractional degrees of freedom. Since \(c\le M\), the rule contains the covered fixed-dimension comparison on **every** dataset in the common rotating geometry. It retains fixed-radius coverage at every signal, including the difficult intermediate signals. The \(w\)-term enforces continuity across \(c=1\): in a neighborhood of any finite data at that threshold it exceeds the whole cost range. At \(l=k\) continuity of the clipped cutoff follows from \(k\le C\le l\). Elsewhere the formula is continuous. A zero row leaves all three inputs fixed. Endpoint tangencies of a sublevel still need not preserve the number of components.

For strongly measured signals with integer \(M\ge2\), \(w\to1\), so the repair has the same sharp interior limit and the same endpoint formula derived above. The [reference implementation](e22_matched_repair.py) inverts both monotone portions of the scalar unit-instrument curve. A common diagonal instrument is reduced to these units by dividing each channel by its declared standard deviation and transforming mass by their ratio. The theorem covers more common geometries than this interface implements.

**Uniqueness remains open for the project.** The obligations just proved do not determine the amount of discount. For example \(w(c)=\min(1,c-1)^r\) gives every one of the above guarantees for any fixed \(r>0\). On \((10,10),(.8,.8)\), the cost at \(m=0.6\) is about 11.84; the \(r=1\) rule excludes it and the \(r=2\) rule includes it. This is a choice in a construction, not a new instrument input. [Executable limits, inversion checks and non-uniqueness example](../tests/test_e22_matched_repair.py).

## Returning to different instruments

The common-geometry proof gives no general license to change the effective count or tune a scalar threshold on a different geometry. A separate repair accounts for every available competing physical fit when it calibrates a candidate. Conditional on that candidate's fitted vector and residual length, it uses a fresh uniform residual direction, re-fits all physical masses, and ranks the observed best cost against that distribution. An additional test on the relative fitted and residual lengths retains information at zero and infinite mass. Ordering the accepted masses by physical cost from the minimum up produces a nonempty set with the required finite-sample shell coverage for arbitrary declared covariance blocks. It contracts at strong signal on fixed identifying designs. The price is that the calculation uses the instrument geometry and, in general, the fitted observations. Exact zero neutrality is proved; continuity for a fading reading and a sufficient compact carried state for this repair remain open. [Proof and numerical scope](e22_conditional_repair.md).

## What carries to a second body

With a known mass \(b>0\), adding it sends \(C\) to \(\{m+b:m\in C\}\). Membership of the true sum is equivalent to membership of the original truth. For common force the same argument holds for the strictly increasing map \(m\mapsto mb/(m+b)\) on the closed ray, including its endpoint limits. Thus both the original coverage failure and the repair's single-body coverage transfer exactly when the other mass is known. The public known-addition control is in the [heterogeneous tests](../tests/test_e22_heterogeneous_certificate.py).

With two independently measured bodies, choose levels \(1-\alpha_i\) before the experiments with \((1-\alpha_1)(1-\alpha_2)\ge1-\alpha\). Apply the covered repair to each, then project their Cartesian product through mass addition or the common-force map (defined at both zero by continuity). Conditional on both radii and independent error directions, simultaneous inclusion has probability at least the product. This gives a conservative two-body construction. Sharpness, choice of allocation, equality in precision with measuring the combined body directly, and E21's original Fisher projection remain separate questions. This is the elementary projection principle of the project's T74.

The general reference repair's fixed floor can itself jump when the second of two agreeing scalar rows fades. A further two-row floor restores the whole one-row ray continuously and preserves the coverage proof. More than two different readings, a compact sufficient state, and a unique finite width remain open. [Counterexample and second repair](e22_conditional_repair.md#when-a-second-scalar-reading-fades).

The standard \(F\) and regularized beta conventions used in the derivations are recorded in the [NIST statistical handbook](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3665.htm) and the [NIST DLMF](https://dlmf.nist.gov/8.17).
