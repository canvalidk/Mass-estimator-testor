# Continuous loss of influence from a fading scalar reading

For scalar readings of one body on independent unit instruments, a weighted version of the conditional angular test can keep 95% coverage at every fixed shared error radius, recover the old cost cutoff continuously when any row vanishes, and attain the [sharp strong-signal width](e20_repeat_selection.md#what-sets-the-width-near-a-strongly-measured-mass). The fixed-count test admitted mass 1.75 on $(11,10),(10,9),(12,8)$ and excluded it upon adding an arbitrarily small nonzero $(\epsilon,\epsilon)$. The construction here keeps 1.75 throughout a neighborhood of the padding face. [Implementation](e20_smooth_weighted_angle.py), [regression checks](../tests/test_e20_smooth_weighted_angle.py).

## Conditioning that permits a changing weight

At candidate angle $\theta\in[0,\pi/2]$ rotate each observed pair into fitted and residual coordinates $u_i=F_i\sin\theta+a_i\cos\theta$ and $v_i=F_i\cos\theta-a_i\sin\theta$. Put $H=\|u\|^2$, $K=\|v\|^2$, $E=H+K$. At truth, conditional on $u,\|v\|$ and the shared error radius, the direction of $v$ is uniform in the residual space. This follows by rotating the spherical noise within that subspace while fixing its other coordinates. A weight depending on $u$ is fixed under this redraw. For this comparison use
$$
w_i=\frac{u_i^2}{1+u_i^2},\quad a_i^*=w_i u_i,\quad
A(x)=\sum_i a_i^* x_i,\quad B(x)=\sum_i w_ix_i^2.
$$
Draw independent $g_i\sim N(0,1)$ for the reference direction. The weighted score $A(x)^2/B(x)$ is homogeneous of degree zero, so its conditional direction law is exactly the law on $g$. A weight cannot be derived this way from the individual residual magnitudes: those change under the redraw. The unweighted physical correction $K$ continues to rank the candidate masses.

The sign of $D=A(v)^2B(g)-A(g)^2B(v)$ ranks the observed score against the reference. Its conditional redraw distribution is $g^\top M g$, where
$$
 M=A(v)^2\operatorname{diag}(w)-B(v)a^*(a^*)^\top .
$$
Let $p_j$ be its positive eigenvalues, and let $c=\max(0,-\lambda_{\min})$. A positive semidefinite matrix minus a rank-one matrix has at most one negative eigenvalue. Thus $D$ has the law $Y-cX$, for $Y=\sum_j p_j X_j$ and independent standard chi-squares $X,X_j$ with one degree of freedom. If $B(v)>0$ and two weights are positive, the ordinary inclusive ranks give valid upper and lower p-values. With fewer active weights or $B(v)=0$, $D$ is identically zero when fewer than two weights are positive or all weighted residuals vanish; both branches below give one. When a nonzero conditional residual length leads to $B(v)=0$ only on a null direction, no conditional level is spent there. At radius zero the best physical cost vanishes at truth.

## A continuous upper bound on each rank tail

A rank statistic can jump when its conditional distribution collapses to a point. For fixed $j>0$ define $F(s,P)=\Pr(\sum_{p\in P}p X_p\le sX)$. Use the enlarged tails
$$
 p_+=F(c+j,\{p_i\}),\qquad
 p_-=1-F(c,\{p_i\}\cup\{j\}).
$$
Increasing $c$ to $c+j$ enlarges the upper-tail event $D\le0$. Adding $j$ times an independent chi-square to $Y$ enlarges the lower-tail event $D\ge0$. When the entire matrix vanishes both enlarged tails equal one. These bounds remain valid when $M$ is positive or negative semidefinite. One surviving scalar row therefore gives no angular exclusion.

For $s>0$, conditioning on $Y$ gives an integral with nonnegative decreasing integrand:
$$
 F(s,P)=\frac{2}{\pi}\int_0^{\pi/2}\prod_{p\in P}
 \left(1+\frac{p}{s\cos^2 t}\right)^{-1/2}\,dt .
$$
Indeed $2\bar\Phi(\sqrt z)=(2/\pi)\int_0^{\pi/2}\exp[-z/(2\cos^2t)]\,dt$ by writing a standard bivariate normal in polar coordinates. Averaging each Gaussian square in $Y$ supplies one factor. At $s=0$ with a positive entry in $P$ the probability is zero, and an empty $P$ with $s>0$ gives one. The two enlarged tails are continuous in the eigenvalues, including at rank changes: the first has $s\ge j$, and the second has a fixed positive entry $j$. Zero eigenvalues contribute factors one. When a row is padded, the new matrix adds only a zero eigenvalue even at angles where other fitted readings vanish. Matrix continuity and the integral now give joint continuity in data and candidate angle.

Allocate $\ell=\tfrac{\alpha}{2}(K-H)_+/(1+E)$ to the lower tail and $\alpha-\ell$ to the upper tail. Both amounts are fixed under the conditional angular redraw. A union bound controls the probability of any rejection by $\alpha$, conditional on the stated quantities and hence on the whole shell. No special conditional promise about repeats is being imposed.

## A continuous ordered cutoff

Write $k_0,k_1$ for the least and greatest physical cost, and $t=\min(p_+-(\alpha-\ell),p_--\ell)$. Let $\eta=\alpha/(1+\sqrt E)$ and $b=\min(1,\max(0,1+t/\eta))$. Use the physical cost sublevel with allowed rise
$$
 C=\min\left(k_1-k_0,\,
 \max\left(z_{1-\alpha/2}^2,\ \max_{\theta\in[0,\pi/2]}(K(\theta)-k_0)b(\theta)\right)\right).
$$
Every conditional pass has $b=1$. Taking this maximum and allowing every cheaper mass only enlarges the set, so the finite-sample fixed-radius guarantee survives. The resolution allowance keeps a relative neighborhood of every best mass. The objective is jointly continuous and the search arc is compact, hence its maximum and the clipped cutoff are continuous in the readings. Adding a zero row leaves every quantity exactly unchanged. These facts prove convergence of the whole cutoff as any row fades at any fixed finite dataset, including at a change in the number of angular coordinates. At level tangency individual components or individual boundary verdicts may still change.

The reference encloses both tails using endpoint Riemann sums. Each gap is at most the reciprocal of the number of bins. For the outer maximum it subdivides angle intervals, bounding the change of each $u_i,v_i$ by the row norm times the half-cell width. The scalar functions $w(u)$ and $uw(u)$ have Lipschitz constants at most $1$ and $9/8$. Telescoping the matrix formula gives an operator-norm variation bound, hence a Weyl bound on every eigenvalue. Monotonicity of $F$ in its scale and weights then bounds both tails throughout the cell. The code bounds $K$ independently by $|K'|\le E$ and by coordinate variation. All upper bounds include unsampled angles. Finite precision of the linear algebra and quadrature arithmetic is assumed; the implementation does not use directed rounding. Finite cell budgets can leave broad brackets.

For the varied triple, $j=1$, $\alpha=.05$, 1,024 quadrature bins and 4,096 cells enclose $C$ in $[29.1210,29.1859]$. The lower mass endpoint lies in $[.78216,.78258]$ and the upper in $[1.99809,1.99935]$. The interval therefore keeps mass 1.75 and excludes mass 2. The 512-cell bounds already keep mass 1.75 after adding $(10^{-7},-10^{-7})$. Three $(10,10)$ rows give the normal-resolution allowance, within the reported numerical bracket. [Controls](../tests/test_e20_smooth_weighted_angle.py).

## Why the strong-signal coefficient survives

Take the scalar unit-instrument local experiment with interior true angle $\phi$, at least two rows, signals $L q_i$ on that line, every $q_i\ne0$, and fixed bounded noise. At $\theta=\phi+x/(L\|q\|)$ for bounded $x$, $u/L\to q$ and all weights tend to one. Write $Z$ for the component of the perpendicular error in direction $q$ and $B_0$ for its remaining squared length. Then $K\to (x-Z)^2+B_0$, $k_0\to B_0$, and the upper weighted rank tends to the ordinary Student upper tail away from equality and the zero-residual point. Indeed $M/L^2$ tends to the ordinary angular comparison matrix, and the fixed $j$ divided by $L^2$ tends to zero. A nonzero comparison quadratic has no atom at zero. If $B_0=0$ and $x\ne Z$, the limit matrix is positive semidefinite with a positive eigenvalue, so the upper tail tends to zero. Since $H$ diverges and $K$ stays bounded, $\ell=0$ locally. Thus in the limit the upper pass occurs precisely for $|x-Z|<t_{M_0-1,1-\alpha/2}\sqrt{B_0/(M_0-1)}$, where $M_0$ is the number of scalar coordinates. The normal allowance covers the degeneracy at zero local rise.

There is no distant piece that ordering could bring back. Along a sequence with $L|\theta-\phi|\to\infty$, all fitted coordinates grow proportionally to $L$ since the physical angle arc stays strictly away from the line perpendicular to an interior true mass. The residual vector grows in length and approaches the direction of $\pm q$. Dividing $M$ by $L^2\|v\|^2$ gives a positive multiple of the projection perpendicular to $q$, with at least one positive eigenvalue. The upper p-value tends to zero, $\alpha-\ell\ge\alpha/2$, and eventually the objective weight is zero. Any remaining maximizing sequence has bounded local angles, so compact subsequences give the same local upper bound. Approaching the Student boundary from strictly accepted points gives the lower bound. The limiting cutoff is consequently $\max(z_{1-\alpha/2}^2,t_{M_0-1,1-\alpha/2}^2 B_0/(M_0-1))$, the sharp local scatter coefficient proved earlier. This argument applies at each fixed error radius as the signals grow.

**Remaining choice.** On $(10,-3),(10,-3.1)$, unit jitter keeps the unique stationary worst mass near $0.305007$ and ordering then admits the full ray. At predeclared $j=10^{-12}$ the upper p-value there exceeds $.997$ and the lower lies in $[.00592,.00691]$. This makes $b=0$ there. Continuity and uniqueness of the maximum imply a strictly smaller ordered cutoff, which excludes that mass. Both predeclared settings obey the finite-sample coverage, padding and sharp strong-signal theorems, with different conclusions on the same numbers. The smoothing, weights and error allocations in this construction provide an existence result. The premises examined here do not pick one setting. The analysis uses scalar unit instruments on one body.
