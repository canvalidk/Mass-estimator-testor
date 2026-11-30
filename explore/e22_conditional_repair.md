# A covered positive-mass comparison for arbitrary instrument blocks

Ours37 keeps a sublevel set of physical cost. Its disputed step is the size of the sublevel. Here is an alternative cutoff with a finite-sample coverage proof. It uses conditional test inversion (a conditional randomization test) and the shifted-ball bound from E20. Everything is single-body. The proof permits any finite list of positive-definite instrument blocks, any fixed signals in the declared subspaces, and any error law with uniform direction on each stacked whitened error sphere. It also permits either endpoint as true. It does not assume that the E21 cutoff already covers.

## Construction

Work in the retained whitened span of dimension \(2M\), with \(M=\sum_i k_i\). At candidate angle \(t\in[0,\pi/2]\), let \(T_t\) be its \(M\)-dimensional signal space and \(P_t\) its orthogonal projector. Write
\[
 u=P_t z,\quad v=\|(I-P_t)z\|,\quad H=\|u\|^2,\quad K(t)=v^2,\quad
 k(z)=\min_{h\in[0,\pi/2]}K_z(h).
\]
Every distance and extremum uses the physical arc. Delete readings exactly zero in the retained span before forming this reference test. For \(M\le1\), retain all masses. Otherwise draw \(D\) uniformly on the unit sphere of \(T_t^\perp\) and define the deterministic conditional probability
\[
 p_t(z)=\Pr_D\{ k(u+vD)\le k(z)\}.
\]
Small values mean that the measured residual direction permits an unusually good alternative physical fit among directions at that same residual length. Ties count in full. This convention matters, including at \(v=0\).

Fix \(0<\alpha<1\), \(\delta=\alpha/2\), and \(s=\min(\delta/9,1/36)\). A candidate passes the reference test as follows.

| Region at the candidate | Requirements |
| --- | --- |
| \(H\ge K\) | \(p_t>\alpha\) |
| \(H<K\) | \(H\ge sK\) and \(p_t>\alpha-\delta\) |

For \(M\ge2\) put \(q=\chi^2_1(1-\alpha)>0\) (the quantile) and return
\[
   K_z(t)\le C(z),\qquad
   C(z)=\max\{k(z)+q,\ \sup_{h\ \mathrm{passing}}K_z(h)\}.
\]
Use the floor alone when nothing passes. The positive floor ensures a relative neighborhood of **every** best mass. It may be changed to another positive finite constant for this proof. Taking the maximum with the original E21 cutoff gives a covered enlargement of E21, although any excessive width or discontinuity already present in E21 can then survive. The contraction proof below concerns the standalone rule.

## Why the stated confidence holds on each error sphere

At the true candidate, the fixed signal is in \(T_t\). Conditional on the error radius, \(u\) and \(v\), the observed residual has the same uniform direction as \(D\). Thus \(p_t\) is a lower-tail probability evaluated at a draw from its own conditional distribution. Its chance of being at most \(a\) is at most \(a\), atoms included.

For \(M\ge2\), on each positive error sphere the additional radial rejection obeys
\[
   \Pr(H<sK)\le\delta\Pr(H<K).
\]
Here is the bound on the unit sphere. The along-space error \(X\) has density proportional to \((1-\|X\|^2)^{M/2-1}\) on the unit ball, \(K=1-\|X\|^2\) and \(H=\|\mu+X\|^2\). The event \(H<aK\) is a ball with center \(-\mu/(1+a)\) and squared radius \(a/(1+a)-a\|\mu\|^2/(1+a)^2\). If the event for \(a=s\) has positive probability then \(\|\mu\|^2<1+s\). Its ball has radius at most \(\sqrt{s}\). The ball for \(a=1\) contains the ball of radius \(1/3\) at \(-\mu/2\), since its radius is at least \(\sqrt{(1-s)/4}>1/3\). Throughout that smaller ball \(\|X\|\le\sqrt{1+s}/2+1/3<\sqrt{3}/2\). Upper-bounding the numerator density by its peak and lower-bounding the denominator density by \(4^{1-M/2}\) times that peak gives the probability ratio at most \((36s)^{M/2}/4\le9s\le\delta\). Rescale for other radii. This is the dimension-only bound in E20's fading-ordered-angle proof. Whitening and projection give equal dimensions regardless of the individual instrument shapes.

Conditional angular failure contributes at most \(\alpha\Pr(H\ge K)+(\alpha-\delta)\Pr(H<K)\). Adding the radial bound yields at most \(\alpha\). The output contains every reference pass, including the true candidate whenever it passes. At radius zero the truth has cost zero and the floor contains it. If the original error sphere is larger than the retained span, condition first on its projected radius and integrate.

Deleting an exactly zero observed block does not affect this argument. At positive retained radius each nontrivial block has probability zero of taking any one prescribed vector. This also holds when it is the only block (a uniform positive-radius sphere in dimension at least two has no point masses). At zero radius the floor or the full-ray convention keeps the truth. Explicitly appending or deleting zero blocks therefore leaves the procedure unchanged. Continuity as a row *approaches* zero is a separate property and has not been established.

## Contraction under strong signals

Fix the instrument geometry and \(M\ge2\) after exact-zero deletion. Suppose \(z_L=Lz_0+O(1)\) with \(z_0\ne0\) on the true physical space \(T_{t_0}\). Then every reported angle converges to \(t_0\), including when the true angle is an endpoint. This is qualitative global contraction. If the exact-zero deletion pattern varies one can apply the proof on the finitely many possible subsequences provided every recurring retained design has \(M\ge2\) and nonzero limiting signal.

First consider possible passing angles \(t_L\to t\ne t_0\). Distinct candidate spaces intersect only at zero: undo the invertible whitening and use the two independent coefficient pairs defining distinct physical slopes in each signal subspace. Consequently \(v_L/L\to v_0>0\). The radial check gives \(\|u_L\|^2\ge s v_L^2\), so \(u_L/L\to u_0=P_t z_0\ne0\). Meanwhile \(k(z_L)/L^2\to0\).

For these fixed nonzero \(u_0\in T_t\) and \(v_0>0\), the random vector \(u_0+v_0D\) has probability zero of lying on *any* physical candidate space. To see this on a single compact chart, use \(b=m/(1+m)\in[0,1]\). A full-column-rank frame \(B(b)\) for a candidate is the stack by blocks (a block diagonal matrix) of the whitened designs \((bN_i;(1-b)N_i)\). Its entries are affine in \(b\). Fix \(B_t\) at \(t\). A perfect fit on \(B(b)\) with the prescribed projection \(u_0\) solves
\[
 B_t^\top B(b)c=B_t^\top u_0 .
\]
The determinant of this \(M\)-square matrix is a polynomial nonzero at the chart coordinate of \(t\). Outside finitely many roots, \(c\) is rational in \(b\). The squared residual \(\|B(b)c-u_0\|^2\) is rational and cannot equal \(v_0^2\) identically because it is zero at \(t\). Only finitely many regular coordinates qualify. At a singular coordinate either there is no solution, or the affine space of coefficient solutions has dimension at most \(M-1\). Indeed rank zero cannot solve for the nonzero right side. The corresponding residuals lie in a proper affine subspace of \(T_t^\perp\). Its intersection with the positive-radius residual sphere has surface measure zero for \(M\ge2\). Finite unions preserve the conclusion.

Choose orthogonal identifications of the residual spaces at \(t_L\) with the one at \(t\) that converge to the identity. The minimum squared distance to the union of the candidate spaces is continuous: its square root is a distance to a set and is 1-Lipschitz. The preceding zero-probability statement and dominated convergence now give \(p_{t_L}(z_L)\to0\). This contradicts a pass, which requires \(p_{t_L}>\alpha-\delta>0\).

Compactness hence forces every sequence of passing angles to approach the true one. The normalized cost curves converge uniformly to \(K_{z_0}\), so the supremum of passing costs divided by \(L^2\) tends to zero; the floor divided by \(L^2\) also tends to zero. The limiting curve has its unique zero at \(t_0\), which proves global contraction for the whole reported sublevel. This does not identify an optimal finite-sample allocation, a contraction rate, or the global continuity of \(C\) in the readings.

## A closed angular calculation on matched scalar instruments

For matched scalar channels with orthogonal physical endpoints after whitening, rotating from a candidate \(t\) to \(t+d\) is the same rotation for all rows. For \(H,K>0\), write \(W\) for the inner product of a random uniform residual direction with the unit fitted vector in row coordinates. Its sign is symmetric and \(W^2\sim{\rm Beta}(1/2,(M-1)/2)\). The cost at the alternative in a conditional draw is
\[
 K\cos^2d+H\sin^2d-2\sqrt{HK}\,W\sin d\cos d .
\]
If \(k=K\) then \(p_t=1\). For \(k<K\), the right direction \(0<d\le\pi/2-t\) gives an upper tail of \(W\); the left direction \(-t\le d<0\) gives an upper tail of \(-W\). In each direction the threshold is the infimum of
\[
 \frac{(K-k)/w+(H-k)w}{2\sqrt{HK}},
 \qquad w=\tan|d| ,
\]
over the available values in that direction. If \(H>k\) the unrestricted minimizing \(w=\sqrt{(K-k)/(H-k)}\) is clipped to the available range. For \(H\le k\) the expression decreases in \(w\). An unavailable direction gives an empty tail. At an allowed \(|d|=\pi/2\) the cost is \(H\) for every \(W\), so that \(H\le k\) there gives rank one. Taking the union of the two cosine tails computes the desired probability. If \(H=0\) or \(K=0\) every conditional draw has the same cost curve, hence rank one.

This also gives the sharp interior strong-signal width on this matched design. Let the signal amplitudes be \(Lq_i\) at an interior true angle, with fixed ordinary error vector and \(\|q\|>0\). Assume at least two scalar rows remain. In \(x=L\|q\|(t-t_0)\) coordinates, write \(w_0\) for the true-angle residual errors in row coordinates, \(Z=q^\top w_0/\|q\|\) and \(B=\|w_0\|^2-Z^2\). Expanding the row rotation gives \(K\to B+(x-Z)^2\) on bounded \(x\), \(H\sim L^2\|q\|^2\), \(k\to B\). The last limit follows since \(\sqrt K\ge L\|q\||\sin(t-t_0)|-\|\mathrm{error}\|\), and the cost at truth is bounded. The local test spends all \(\alpha\) on the angular tail. The minimizing \(w\) above is available in both physical directions for large \(L\), and both cosine thresholds tend to \(|x-Z|/\sqrt{B+(x-Z)^2}\) when the denominator is positive. For \(B>0\) the limiting reference cut is consequently
\((x-Z)^2\le [t_{M-1,1-\alpha/2}^2/(M-1)]B\).

There can be no passing sequence with unbounded \(|x|\). By global contraction it must approach \(t_0\), where unbounded \(|x|\) makes \(K,H\to\infty\) while \(k=O(1)\). Both direction thresholds are at least \(\sqrt{(1-k/K)(1-k/H)}\to1\), so the pass probability tends to zero. The limits are uniform on compact sets away from the threshold by the same subsequence argument. Interior points of the limiting reference interval attain costs arbitrarily close to its edge. The supremum enlargement and positive floor thus give the limiting half-width
\[
 \max\left\{z_{1-\alpha/2},\ t_{M-1,1-\alpha/2}\sqrt{B/(M-1)}\right\}
\]
in \(x\) units, centered at \(Z\). If \(B=0\), every sequence bounded away from \(Z\) in local coordinates has conditional rank tending to zero, and the floor fixes the positive limiting width. This is the sharp coefficient in E20's specified normal-floor and linear-scatter family. It does not imply a unique finite-signal rule.

## When a second scalar reading fades

The bare conditional repair with a fixed floor has a counterexample. Take two unit-instrument pairs \((3,3)\) and \((y,y)\), \(y>0\). Their best cost is zero at mass 1. At any other physical candidate both the fitted and residual lengths are positive. For a conditional pseudo-observation to fit *any* common mass exactly, its residual direction in the two-row plane must be parallel or antiparallel to its fitted row vector. These at most two directions have zero circle probability. Only the best mass passes, hence the bare cutoff is \(q_\chi\); the endpoint cost \(9+y^2\) exceeds it at 95%. At \(y=0\) deleting the row gives the whole ray.

For **two scalar readings** the implementation consequently uses the additional floor \(k+q_\chi/(p_1p_2)\), where \(p_i=1-\exp(-E_i/2)\) and \(E_i\) is the squared whitened length of row \(i\). Return the full ray if either row vanishes. This only enlarges the covered sublevel. As either row tends to zero with the other bounded, the floor eventually exceeds the total observed energy, so the report is exactly the one-row answer in a neighborhood of padding. If both signals grow, \(p_1p_2\to1\); the sharp matched interior limit is retained. The general contraction argument also applies when \(p_1p_2\) stays bounded away from zero. It need not apply when a row vanishes at the same time that a different signal diverges. The two-row outer enclosure below includes this floor. Its generalization to all counts with a continuous cutoff is open.

## Executable deterministic bounds for two different scalar instruments

The [reference implementation](e22_conditional_repair.py) encloses \(p_t\) at a supplied mass and can also enclose the entire reported set. For a block covariance \(L_iL_i^\top\), its unit whitened residual normal is proportional to \(L_i^\top(\cos t,-\sin t)\). Its angular speed is at most \(\operatorname{cond}_2(L_i)\) by differentiating the normalized vector. The distance of any \(y\) to \(T_t\) therefore has Lipschitz constant at most \(\|y\|\max_i\operatorname{cond}_2(L_i)\) in \(t\). A physical-angle grid gives an upper bound on the minimum distance and gives a lower bound after subtracting that constant times half the largest step.

The two-dimensional residual direction is a circle. In a uniform cell of width \(2\pi/n\) two pseudo-observations, one at the center and one anywhere in the cell, differ by at most \(2v\sin(\pi/(2n))\). Their norms equal \(\|z\|\). Widen the physical-angle distance bounds by this amount. Count a cell as certain if its entire distance interval falls below the observed lower distance bound, and as possible if its lower distance bound is at most the observed upper bound. Dividing the two counts by \(n\) brackets the exact conditional rank, including ties. Using the upper bound for retention is conservative in exact arithmetic. The script uses ordinary floating-point arithmetic and does not implement directed roundoff. Tests check an exact rank of \(1/3\), a heterogeneous correlated instrument, a radial rejection, and exact zero padding. [Executable tests](../tests/test_e22_conditional_repair.py).

For the full outward enclosure, cover the physical candidates by cells of half-width \(h\). Put \(J=\|z\|\max_i\operatorname{cond}_2(L_i)\). Between the candidate at the cell center and any point in the cell, the fitted vector and residual length each vary by at most \(Jh\): each rank-one projector has derivative norm equal to the angular speed of its generating unit normal. At uniform circle coordinate \(\theta\), the direction \(D=\cos\theta\,n_1\oplus\sin\theta\,n_2\) varies by at most \(Jh/\|z\|\). As \(v\le\|z\|\), the resulting simulated vector varies by at most \(3Jh\). This bound is added to the pseudo-observation slack for every circle cell. A candidate cell is discarded only if its radial condition is impossible or its rank upper bound is below or equal to the smallest angular threshold applicable in the cell. The supremum of the remaining cell cost upper bounds, together with the upper-bounded floor, bounds the true cutoff above. The code clips both cutoffs to \(\|z\|^2\), which cannot change either sublevel set. The physical-cost-ordered numerical result is \(K(m)\le C_{\rm upper}\); whole candidate cells meeting its outer bound give the displayed enclosing intervals. The mesh sets accuracy, not the confidence level. This bound may keep the whole ray on a coarse mesh.

For \((24,24),(12,12)\) with covariance blocks \(((2,.3),(.3,1))\) and \(((.7,-.2),(-.2,1.5))\), respectively, 256 cells on all three angular axes give \(C_{\rm upper}=105.49123\) rounded upward and an outer mass interval approximately \([0.48807,1.81689]\). The guaranteed envelope can be narrower. The scalar checker needs the individual instrument shapes and fitted observations. The construction does not prove that E21's carried state \((K,M_{\rm eff})\) suffices to evaluate its conditional rank. Pooling raw blocks is associative but uses growing storage. A finite-signal uniqueness theorem, continuity under padding beyond the two-scalar repair, and precision under two-body composition remain open.
