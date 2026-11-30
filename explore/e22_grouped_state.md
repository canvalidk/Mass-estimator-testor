# What a pooled series must remember to reproduce E22's test

The E21 series state is the whole physical cost curve \(K\) and one real effective count \(c\). Two series can have exactly the same state and instruments while E22 keeps every mass on one and excludes every mass above 8 on the other. An additive replacement has bounded size when the instruments repeat a finite set of geometries.

## An additive state for repeated instruments

Fix a common whitened coordinate system for each distinct instrument geometry \(j\). Write the \(n_j\) retained observations in that group as the rows of \(Z_j\). Delete readings whose entire retained observation is exactly zero, as in E22. Within the group each row uses the same family of whitened signal projectors \(P_j(t)\). This includes proportional scalar covariance matrices after row-specific noise scaling. The sufficient state for the conditional test consists of the declared geometries and
\[
                 n_j,\qquad G_j=Z_j^\top Z_j.
\]
Counts and Gram matrices add when pooling lists of readings on the **same body**. Their errors follow the single shared spherical law used by E22.

To prove sufficiency, two matrices with the same column Gram and row count have columns related by an orthogonal map of their row-index space. The map on the column span preserves inner products and extends to an orthogonal transformation on the whole row-index space. Applied to each data group, these transformations commute with every channel projector \(P_j(t)\). They preserve the observed cost curve, map the candidate fit to its counterpart, and carry uniform residual sphere measure to uniform measure. They therefore preserve the joint conditional cost *process* indexed by competing masses. Minimization, tie-inclusive rank, both gate comparisons and the E22 ordered cutoff with constant floor all follow. The proof includes vector instruments. A group with \(2k_j\) retained coordinates needs at most \(2k_j(2k_j+1)/2\) real Gram entries and a count regardless of its number of observations. The bound grows when new geometries arrive.

For E22's optional two-scalar floor, carry in addition the product of \(1-\exp(-\|z_i\|^2/2)\) over nonzero scalar rows. It merges by multiplication. The conclusion above concerns the conditional experiment. A padding rule that acts on individual subseries can require additional state.

### How much of the scalar Gram information is already in the cost curve?

For \(J\) known, distinct, nonproportional scalar covariance shapes, the curve determines all \(J\) Gram matrices up to **\(J-1\) isotropic offsets**. To see this, write \(s=(m,1)^\top\), let \(L_j\) be the whitening map and let \(R\) rotate the whitened plane through a right angle. The group cost is a quotient of quadratic forms \(N_j(m)/Q_j(m)\), with
\[
 Q_j=\|L_j s\|^2,\qquad N_j=(R L_j s)^\top G_j(R L_j s).
\]
The positive definite \(Q_j\) have no real roots, so distinct nonproportional ones are coprime over the reals. If two collections of Grams give the same curve on the physical ray, clear all denominators in the difference. Reduction modulo \(Q_j\) shows \(Q_j\) divides \(\Delta N_j\). Both are of degree at most two, hence \(\Delta N_j=\ell_j Q_j\), and equality of the total cost gives \(\sum_j\ell_j=0\). Invertibility gives \(\Delta G_j=\ell_j I\). Conversely every such redistribution that preserves valid Grams leaves \(K\) unchanged. Thus the curve together with any \(J-1\) of the group traces recovers all the Grams. The exact retained group counts are also sufficient to specify the reference law. This counts missing *Gram coordinates* and does not assert a lower bound for arbitrary encodings of the final confidence set.

### Direct scalar calculation

Let \(b_j(t),\nu_j(t)\) be unit vectors along and normal to the scalar signal line. At the candidate set \(H_j=b_j(t)^\top G_j b_j(t)\) and \(v^2=K(t)=\sum_j \nu_j(t)^\top G_j \nu_j(t)\). A uniform direction of the residual is a normalized standard Gaussian vector in row-index coordinates. Its squared group lengths \(W_j\) consequently have the Dirichlet law with parameters \(n_j/2\). Independently its unit directions are uniform within each group. Their cosines \(X_j\) with the fitted row vector are mutually independent and symmetric, with \(X_j^2\sim{\rm Beta}(1/2,(n_j-1)/2)\) for counts greater than one. A singleton gives a fair sign. The cosine drops out at \(H_j=0\).

At an alternative \(h\) put \(A_j=\nu_j(h)^\top b_j(t)\), \(B_j=\nu_j(h)^\top \nu_j(t)\). A single conditional draw has cost
\[
 \sum_j \left(A_j^2 H_j+2A_j B_j v\sqrt{H_j W_j}\,X_j+B_j^2v^2W_j\right).
\]
The same draw of all \(W_j,X_j\) is used along the entire physical arc. This gives an evaluator using only the grouped state. The reference rank itself requires the probability of the minimum of this process. [Grouped scalar implementation](e22_grouped_state.py)

## Same instruments and same E21 state, different final confidence sets

Ten scalar rows fall into two known groups of sizes 8 and 2. Use the whitening maps
\[
 L_1(F,a)=(F-a,a),\qquad L_2(F,a)=(F+a,\epsilon a),\qquad \epsilon=10^{-4}.
\]
The covariance of each group is \((L_j^\top L_j)^{-1}\), which is positive definite. Data below are in these whitened coordinates. The group 1 graph is the line through \((m-1,1)\), horizontal at infinity and vertical at 1. The group 2 graph varies between horizontal and an angle of \(\arctan\epsilon\) on the entire physical ray, endpoints included.

A pair of energy \(l\) consists of the two readings \((\sqrt l,0),(0,\sqrt l)\). Put one such pair in each group. Choose \(a=0.01,\ b=2,\ d=100\), where \(a\) now denotes an energy. Give series A the pair energies \(b,a\) in groups 1,2 and give series B the pair energies \(a,b\). In both cases append six rows \((0,\sqrt{d/6})\) in group 1. All rows are nonzero.

An isotropic pair contributes the constant \(l\) to physical cost at every mass. Both series have exactly the same curve, minimum and cost rise,
\[
    K(m)=k+D(m),\qquad k=a+b,\qquad
    D(m)=d\frac{(m-1)^2}{1+(m-1)^2}.
\]
They have the identical multiset of row energies, hence the same E21 effective count. Their total energy is \(E=d+2(a+b)=104.02\). For any candidate and any conditional draw, refitting the entire group 2 at a different mass can change its cost by at most \(\Delta=\epsilon E=0.010402\). Indeed the operator-norm diameter of its line projectors is at most \(\sin(\arctan\epsilon)\), and the group energy of a draw is at most the total \(E\).

### Series A excludes every mass above 8

At any candidate of rise \(D\ge98\), group 1 has fitted energy \(H_1=b+d-D\le4\). In a conditional draw its residual energy is \(V_1=K W\) with \(W\sim{\rm Beta}(4,1)\). Independently, the group-1 direction has fitted-vector cosine \(X\) with \({\mathbb E}X^2=1/8\). Even allowing an unrestricted rotation in group 1, the largest possible cost reduction there is
\[
 I=\tfrac12\left(V_1-H_1+\sqrt{(V_1-H_1)^2+4H_1V_1X^2}\right).
\]
This is \(V_1\) minus the smaller eigenvalue of the group's two-channel Gram. For the simulated best fit to reach \(k\), the improvement must be at least \(D\), so \(I\ge D'=D-\Delta>0\) is necessary. Solving the eigenvalue inequality gives
\[
 W\ \ge\ \frac{c}{1+(H_1/D')X^2},\qquad
 c=\frac{H_1+D'}{K}\ge c_0=\frac{b+d-\Delta}{d+b+a}.
\]
Using the beta tail \(1-w^4\), the fact that \(0<c_0<1\), and \(1-(1+y)^{-4}\le4y\) for \(y\ge0\), every such candidate has
\[
 p_{\rm A}\le 4(1-c_0)+4\,\frac{4}{98-\Delta}\,{\mathbb E}X^2
             <0.0213.
\]
Both branches of E22's 95% gate require a rank strictly above \(0.025\). Therefore the supremum of passing costs is at most \(k+98\). The chi-square floor is \(k+3.842\) rounded upward and also lies below that value. For every \(m>8\) the rise exceeds 98, so the final ordered set excludes that entire range.

### Series B keeps the whole ray

At \(m=\infty\) the cost is the global maximum \(K=k+d\), the candidate fit is horizontal in both groups and its ratio \(H/K=(a+b)/(k+d)\) lies strictly between \(1/360\) and 1. Consider the single available competing fit at mass 1. In group 1 its vertical line exchanges fitted and residual coordinates, so its reduction is exactly \(K W-a\). Even if the second group loses \(\Delta\), this alternative attains cost at most \(k\) whenever \(KW\ge d+a+\Delta\). Consequently
\[
 p_{\rm B}\ \ge\ 1-\left(\frac{d+a+\Delta}{d+k}\right)^4>0.075 .
\]
The maximum therefore passes the \(0.025\) gate, and physical-cost ordering retains the whole ray. For example, mass 10 is accepted on B and excluded on A.

This is a finite, single-body counterexample for the E22 conditional rule with its stated floor. Known instrument geometry, known counts, the full E21 curve and even the multiset of energies still fail to determine the final set. The group assignments of energy matter. The separate padding enlargement may change these particular sets. [Checks](../tests/test_e22_grouped_state.py)
