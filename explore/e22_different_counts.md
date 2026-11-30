# The E21 state can lose the final ordered E22 decision

At 95% confidence, two lists of nonzero scalar readings from the same unit instrument have exactly the same physical cost curve and effective count. At mass \(m=(\sqrt8+1)/(\sqrt8-1)\), the [E22 conditional repair](e22_conditional_repair.md) keeps the mass for the three-row list and excludes it for the four-row list, even after taking the supremum over all passing candidates. This short example uses different physical row counts. The [two-group construction](e22_grouped_state.md) treats two series on the same list of ten scalar instruments.

## Two series with the same carried state

In the physical \((F,a)\) plane let \(b=(1,1)/\sqrt2\) be the mass-one direction and \(n=(1,-1)/\sqrt2\) its normal. Both series contain one row \(8\sqrt B\,b\). All other rows are transverse, of the form \(\sqrt{-2\log w_i}\,n\). Use

\[
 (w_1,w_2)=(2/9,2/9)\quad\hbox{or}\quad
 (w_1,w_2,w_3)=(2/3,2/3,1/9),\qquad B=-2\log(4/81).
\]

Both products of weights equal \(4/81\), giving identical transverse energy \(B\). The scalar effective-count contributions \(\sum_i(1-w_i)\) are \(14/9\) in both lists. The shared parallel row adds the same count \(1-e^{-32B}\) in each. At physical angle \(t=\arctan m\), put \(\eta=t-\pi/4\). The curves of both lists satisfy

\[
 K=B+63B\sin^2\eta,\qquad H=65B-K,\qquad k=\min K=B .
\]

Thus \(K\le H\) on the whole physical arc, and the E22 reference pass condition is \(p_t>0.05\) everywhere.

## A common candidate survives the ordered cutoff only for three rows

For an angular displacement \(\Delta\), one conditional draw has cost \(K\cos^2\Delta+H\sin^2\Delta-2\sqrt{HK}\,W\sin\Delta\cos\Delta\). Here \(W\) is the first coordinate of a uniform point on the residual sphere in \(M\) row coordinates. For \(K>k,\ H>k\), minimizing over the entire projective line gives a cost at most \(k\) exactly when

\[
 |W|\ge r(K),\qquad r(K)^2=(1-k/K)(1-k/H)
                =1-\frac{k(65B-k)}{K(65B-K)} .
\]

This follows by minimizing \(((K-k)/w+(H-k)w)/(2\sqrt{HK})\) over positive \(w=|\tan\Delta|\). The threshold is attained at \(w=\sqrt{(K-k)/(H-k)}\). Restricting to physical alternatives gives an upper bound \(p_t\le\Pr(|W|\ge r(K))\), with equality if both threshold-attaining displacements are available. Since \(K\le65B/2\), \(r(K)\) increases with \(K\).

* **Three rows.** Choose \(\eta=\arcsin(1/3)\), equivalently \(\tan\eta=1/\sqrt8\), giving the mass in the statement. Here \(K=8B,\ H=57B\) and the optimizing displacements are exactly \(\pm\eta\). Both are physical since \(\eta<\pi/8\), so the candidate rank equals the unrestricted probability. The coordinate \(W\) is uniform on \([-1,1]\). Its tail is \(1-7/\sqrt{57}>0.05\). This candidate passes, so the final cutoff \(C_3\ge8B\).
* **Four rows.** Whenever \(K\ge7B\), monotonicity gives \(r(K)^2\ge(6/7)(57/58)>0.84\). The coordinate now has density \((2/\pi)\sqrt{1-w^2}\) on \([-1,1]\). Its two-sided tail is at most \((4/\pi)(1-r)\sqrt{1-r^2}<(4/3)(0.09)(0.4)=0.048\). Every candidate of cost at least \(7B\) fails. The floor \(B+\chi^2_{1,0.95}<B+4<7B\) also lies below the candidate. Thus \(C_4\le7B\).

The interval of excluded costs between \(7B\) and \(8B\) ensures that taking the supremum over passing candidates preserves the separation. Every observation is finite and has identity covariance. [Numerical checks from the physical rows](../tests/test_e22_different_counts.py)
