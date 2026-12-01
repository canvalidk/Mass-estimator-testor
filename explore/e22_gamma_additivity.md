# What pooling forces about the gamma factor

Take repeated readings of one fixed mass on a common scalar instrument with independent unit errors in force and acceleration. Write each observed row as \(z_i=(F_i,-a_i)\) and put \(H=\sum_i z_i z_i^\top\). The physical mass chart is \(v=(\cos\theta,\sin\theta)\), \(0\le\theta\le\pi/2\), with \(m=\tan\theta\). Its cost is \(K_H(\theta)=v^\top H v\). Every positive semidefinite two-by-two matrix is realizable by at most two rows, by its eigendecomposition. With the default scalar count \(c=\sum_i(1-e^{-\|z_i\|^2/2})\), pooling two batches adds both \(H\) and \(c\). These are the same-body premises in the [E21 probe](e21-positive-sublevel.md). Write \(k=\min K_H\), \(\ell=\max K_H\) over the physical quarter-circle. Where \(k>0\), \(\gamma_+=\ell/k\).

## The weight for pooling normalized cost differences

On any nonflat batch \(B\) let \(N_B(m)=(K_B(m)-k_B)/(\ell_B-k_B)\). Suppose we assign it a scalar weight \(w_B\), independent of the candidate mass, and require **all candidate-to-candidate differences** in \(w_B N_B\) to add when batches are pooled. Then there is one constant \(C\) such that on every nonflat batch

\[
              w_B=C(\ell_B-k_B)=C k_B(\gamma_{+,B}-1).
\]

The second expression needs \(k_B>0\). The gap expression also works at zero minimum. Conventional ordering of unequal fits requires \(C>0\). Any weight on a flat batch has zero effect if its weighted differences are defined as zero.

To prove necessity, discard the constant part of each cost. The two coefficients of \(\cos 2\theta,\sin 2\theta\) give a vector \(V_B=((H_{11}-H_{22})/2,H_{12})\). These trigonometric functions are independent modulo constants on the physical arc. Hence equality of all candidate differences is equality of the corresponding vectors. Write \(h_B=w_B/(\ell_B-k_B)\). If \(V_B,V_D\) are independent, additivity gives

\[
       (h_{B+D}-h_B)V_B+(h_{B+D}-h_D)V_D=0.
\]

Both coefficients vanish. For collinear nonzero vectors, compare each batch with a third batch whose vector lies off that line. Any direction is realizable by adding a sufficiently large multiple of the identity to a traceless symmetric matrix in that direction. This proves that \(h_B\) is constant, even if the weights may depend on the measured counts. Conversely, this weight recovers \(C[K_B(m)-K_B(m')]\) exactly, and those differences do add. Pooling normalized absolute rises additionally requires recentering at the pooled minimum, since distinct batches can favor distinct masses.

This is a forcing result **conditional on the chosen linear normalized score and additivity of its differences**. In E21 the quantity added by the physical model is already \(K\). Its confidence allowance is a separate function of the pooled data.

## An additive scalar allowance loses all physical-extrema information

Suppose a continuous scalar \(T(k,\ell,c)\) adds under **every** pooling of realizable scalar batches. Then \(T(k,\ell,c)=\beta c\) for some constant \(\beta\). This stronger demand would therefore eliminate any dependence of the additive allowance on \(\gamma_+\).

First consider a continuous additive scalar depending only on \(k,\ell\). On diagonal matrices the attainable extrema are the smaller and larger diagonal entries. The two coordinate axes give the same scalar for the same energy, and continuity and additivity along one axis make it proportional to that energy. Thus the value on a diagonal with entries \(k,\ell\) is \(a(k+\ell)\). Every attainable extrema pair has such a diagonal representative, so this formula would hold everywhere. Consider

\[
 H_1=\begin{pmatrix}2&0\\0&1\end{pmatrix},\qquad
 H_2=\begin{pmatrix}1&1\\1&1\end{pmatrix}.
\]

Each physical pair is \((1,2)\). Their sum has physical minimum 2 at the second coordinate axis, since its diagonal part is at least 2 and the cross term is nonnegative throughout the quadrant. Its positive top eigenvector is physical, so its maximum is \((5+\sqrt5)/2\). The sum of the pooled extrema differs from 6. Thus \(a=0\). On the whole projective circle the sum of the extrema is the additive trace. Restricting to the physical quadrant is essential to this particular no-go result.

To allow the measured count, let \(S\) be the additive set of realizable pairs \((H,c)\) in the four-dimensional real space of a symmetric matrix and a scalar. It contains an open ball. To see this, vary the four positive energies of rows in directions \(e_1,e_2,(e_1+e_2)/\sqrt2,e_1\), taking unequal energies for the first and last rows. The derivative column for energy \(s\) in direction \(v\) is \((vv^\top,e^{-s/2}/2)\). The repeated direction supplies a pure count direction by subtraction. The three distinct matrices span the symmetric matrices. The Jacobian is invertible, so the inverse function theorem supplies the ball.

The group of differences \(S-S\) contains a neighborhood of zero and hence the whole space. An additive \(T\) extends by \(T(x-y)=T(x)-T(y)\), well-defined since equality of differences gives equality of cross-sums in \(S\). The extension is continuous at zero by translating into the open ball and using continuity of the original scalar there. A continuous additive functional on a real vector space is linear. Thus the pullback of \(T\) is \(L(H)+\beta c\).

It remains to show that \(L\) depends only on the physical extrema. Given two nonzero matrices with identical extrema, scale them by the same factor until both traces exceed 6. Each scaled matrix can realize **exactly the same count 3**. Indeed its eigenvalue decomposition has count below 2, while the largest count at \(n\) slots tends to half the trace, strictly above 3. Every intermediate count is realized for sufficiently large finite \(n\). [Exact scalar count compatibility](e22_dimension_from_evidence.md) The scaled extrema and counts now agree, giving equality of the two \(L\) values after division by their common scale. The only matrix with physical maximum zero is zero. Applying the preceding two-matrix argument to \(L\) proves \(L=0\), as claimed.

E21 does not require a quoted allowance to add. In fact [two covered reports](e22_conditional_spread.md) respect every regrouping of the same uncut evidence while using distinct powers of \(\gamma_+-1\). The gap weight derived here converts a normalized fit difference back into an extensive quantity. It does not select the power used in the reporting cutoff.
