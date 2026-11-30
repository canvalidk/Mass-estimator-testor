# Transverse rise on different instruments

At each retained dimension $M\ge2$, one finite multiplier of the transverse scatter suffices for shared-fluke coverage over **all** positive-definite instruments, signals and error radii. At $M=2$ the multiplier needed for this larger class exceeds the common-profile 95% multiplier. Two independent scalar instruments already give a counterexample on the physical mass ray.

## Geometry of a fixed declaration

Reading $i$ has a fixed $k_i$-dimensional spatial subspace with orthonormal basis $N_i$. Its unwhitened signal at finite mass $m$ is $(m N_i a_i,N_i a_i)$, with unrestricted latent push $a_i$. Fix units of force and acceleration and write the projective mass coordinate as $\theta$, with $m=\tan\theta$ and the physical arc $0\le\theta\le\pi/2$. A fixed positive conversion factor between units can be absorbed into the force embedding. The two endpoint subspaces are defined by continuity.

Take any fixed full positive-definite within-reading covariance, whiten, and let $W$ be the span of the whitened force and acceleration embeddings for all readings. These embeddings have $2M$ linearly independent columns, where $M=\sum_i k_i$. Their images in any orthonormal coordinates on $W$ form an invertible $2M\times 2M$ matrix $T$, with force coordinates ordered first. Thus the retained signal subspaces are

$$
 E_\theta=T B_\theta\mathbb R^M,\qquad
 B_\theta a=(\sin\theta\,a,\cos\theta\,a).
$$

This construction permits different channel correlations, anisotropic spatial covariances, nonseparable force/spatial covariance, unequal instrument scales, and proper declared subspaces. The argument actually allows any fixed invertible joint whitening before projection. Its probabilistic hypothesis is that the whitened error is jointly spherical, including a law supported on one sphere. A collection of independently chosen non-Gaussian block radii generally has a different joint law.

Let $P_\theta$ be orthogonal projection onto $E_\theta$, and define all costs inside $W$:

$$
 K_y(\theta)=\|(I-P_\theta)y\|^2,\qquad
 s(y)=\min_{\psi\in\mathbb{RP}^1}K_y(\psi),\qquad
 K_+(y)=\min_{0\le\psi\le\pi/2}K_y(\psi).
$$

Thus $s$ is the least whitened correction to any common-slope fit, including a negative slope. For heterogeneous instruments it is a one-dimensional minimization of the true cost curve. The $2\times2$ pooled Gram eigenvalue formula requires common geometry. Define $D_\theta(y)=1-s(y)/K_y(\theta)$ when $K_y(\theta)>0$, and set $D_\theta(y)=0$ when $K_y(\theta)=0$.

## A uniform cutoff exists across instruments of the same dimension

**Theorem.** Fix $M\ge2$ and $0<\alpha<1$. Let $e$ be uniform on the retained unit sphere in $\mathbb R^{2M}$. Then

$$
 \lim_{d\uparrow1}
 \sup_{T\ {\rm invertible},\,\theta\in\mathbb{RP}^1,\,\mu\in E_\theta}
 \Pr\!\left\{D_\theta(\mu+e)>d\right\}=0.
$$

Consequently there exists $d<1$ for which the displayed supremum is at most $\alpha$. With $t=d/(1-d)$, accepting $K_y(\theta)-K_+(y)\le t\,s(y)$ covers every true physical mass with probability at least $1-\alpha$ at every push and every fixed shared radius. The supremum of the individual $1-\alpha$ quantiles is also a valid cutoff, using closed acceptance at equality.

**Proof.** Reshape $T^{-1}y$ into two columns of length $M$. The union of all $E_\psi$ is precisely the set on which the columns have rank at most one. The determinant $p(y)$ of their first two rows is a nonzero homogeneous quadratic polynomial in the retained data, since $T$ is invertible. It vanishes on every $E_\psi$, including at the true signal $\mu$. Translate it by $\mu$ and normalize the nonzero vector of its monomial coefficients to length one. The resulting polynomial $g(x)$ has degree at most two and **zero constant term**.

Write $\epsilon=\sqrt{1-d}$ for $0<d<1$. Since $K_{\mu+e}(\theta)=\|(I-P_\theta)e\|^2\le1$, the event $D_\theta>d$ implies $s(\mu+e)<\epsilon^2$. There is therefore an $x$ with $\|x-e\|<\epsilon$ and $\mu+x\in E_\psi$ for some $\psi$. In particular $g(x)=0$. The gradients of all such normalized polynomials on the radius-two ball have a common finite bound $C_M$, by compactness. Hence the rejection event implies $|g(e)|\le C_M\epsilon$.

The normalized, zero-constant polynomials form a compact family. No member vanishes identically on the unit sphere: writing $g=\ell+Q$ for its homogeneous degree-one and degree-two terms, the sum and difference of the values at $e$ and $-e$ would force both $\ell$ and $Q$ to vanish on the sphere and hence everywhere. Each restriction is real analytic on a connected sphere, so its zero set has surface measure zero. Suppose $\epsilon_n\downarrow0$ and a sequence $g_n$ had probabilities $\Pr\{|g_n(e)|\le C_M\epsilon_n\}$ bounded below by a positive constant. A subsequence converges coefficientwise to a normalized $g$, uniformly on the sphere. The event indicators then converge to zero at every $e$ with $g(e)\ne0$, a contradiction by bounded convergence. This proves the uniform tail, including along arbitrarily ill-conditioned declarations and unbounded signal strengths.

At positive radius $R$, divide data and signal by $R$, since $D$ is invariant under this rescaling. A true candidate at radius zero has zero cost and is kept. When the declared subspaces are proper, conditioning on the ambient radius gives a mixture over the retained error radius, with uniform retained direction at each positive radius. Finally, $s\le K_+$ and $D\le d$ implies $K_y(\theta)-K_+\le K_y(\theta)-s\le t s$. This proves the physical claim, including at both endpoints. For $M=1$ the unrestricted fit goes through every retained observation and $s=0$; the theorem's strict upper-tail property fails.

## The large-signal limit on a fixed instrument

For a fixed $T$, the large-signal limiting distribution of the whole-line statistic is available explicitly. Write $\mu=L u$ with $\|u\|=1$, $u\in E_\theta$, and put $\kappa=\|T\|/\sigma_{\min}(T)$. The distance from $B_\theta a$ to the range of $B_\psi$ is $\|a\|\,|\sin(\psi-\theta)|$. Applying the two singular-value bounds to $u=TB_\theta a$ gives

$$
 \operatorname{dist}(u,E_\psi)\ \ge\ \kappa^{-1}|\sin(\psi-\theta)|.
$$

At a minimizing $\psi$, $\operatorname{dist}(Lu+e,E_\psi)\le\operatorname{dist}(Lu+e,E_\theta)\le1$, so $L\operatorname{dist}(u,E_\psi)\le2$. Taking angular distance modulo $\pi$, every minimizer has the form $\psi=\theta+b/L$ with $|b|$ bounded by a constant depending only on $T$, for all sufficiently large $L$. The same separation inequality at infinitesimal $\psi-\theta$ gives $\|P'_\theta u\|\ge1/\kappa$. Differentiating $P_\theta^2=P_\theta$ places $P'_\theta u$ in $E_\theta^\perp$.

For bounded $b$, smoothness on the compact projective line gives the uniform expansion

$$
 (I-P_{\theta+b/L})(Lu+e)=V-bP'_\theta u+O_T(1/L),
 \qquad V=(I-P_\theta)e .
$$

The least-squares coefficient for this linear expression has magnitude at most $\kappa$ and is admissible on the whole projective line. Evaluating there gives the upper bound on $s$, and applying the same expansion at a true minimizer gives the matching lower bound:

$$
 s(Lu+e)=\|V\|^2-(V^\top v)^2+O_T(1/L),
 \qquad v=P'_\theta u/\|P'_\theta u\|.
$$

Along any subsequence where $(\theta_n,u_n)$ converges and $L_n\to\infty$, the candidate cost is $\|(I-P_{\theta_n})e\|^2$ and converges almost surely to $\|V\|^2>0$ at the limiting $\theta$. Thus the limiting $D$ is the squared cosine of $V$ with the limiting $v$. By sphere symmetry this has distribution $\mathrm{Beta}(1/2,(M-1)/2)$, strictly below 1 almost surely.

## The common-profile 95% multiplier fails on the physical ray

Consider independent scalar instruments with force standard deviations $L,L^2$, respectively, and both acceleration standard deviations 1. Give the true mass the interior value $m=1$, set both latent pushes to zero, and fix the whitened radius. Write the standardized forces as $X,Y$ and accelerations as $Z,H$. The rejection comparison is homogeneous, so independent standard normals for these four variables give the same directional probability as the fixed sphere. In these coordinates

$$
 K(m)=\frac{(X-mZ/L)^2}{1+(m/L)^2}+
       \frac{(Y-mH/L^2)^2}{1+(m/L^2)^2}.
$$

Couple the instruments as $L\to\infty$. Put $A=X^2+Y^2$, $B=Z^2+H^2$, $y=Y^2/A$, $z=Z^2/B$, and $\lambda=B/A$. The candidate cost $K(1)/A\to1$. The unrestricted rivals $m=LX/Z$ and $m=L^2Y/H$ fit the first and second rows respectively and have limiting total costs divided by $A$ equal to $y$ and $\lambda z$. They are physical when $p=\{XZ>0\}$ and $q=\{YH>0\}$, respectively. Two additional physical rivals, $m=L^{3/2}$ and $m=\infty$, give limiting costs $y+\lambda z$ and $\lambda$. Zero coordinates are null events.

For each draw form a list $\mathcal L$ of affine functions of $\lambda$: start with $y+\lambda z,\lambda$, add $y$ if $p$, and add $\lambda z$ if $q$. Then

$$
 \min\mathcal L+t\min(y,\lambda z)<1
 \quad\Longrightarrow\quad
 K(1)-K_+>t\,s\quad\text{for all sufficiently large }L.
$$

Here each upper bound on the best cost is obtained by evaluating an explicit rival. This implication needs no interchange of minimization and limits.

By independent polar coordinates for $(X,Y)$ and $(Z,H)$, $y,z$ are independent copies of $\sin^2\beta$ with $\beta$ uniform on $[0,\pi/2]$. Both sign matches are independent fair coins, independent of the squares. Also $\lambda$ is independent of $y,z,p,q$ and has CDF $h\mapsto h/(1+h)$ for $h\ge0$, by the ratio of two independent $\chi^2_2$'s. Conditional on $y,z,p,q$, each affine line $a+b\lambda$ in $\mathcal L$ gives two tests, with coefficient pairs $(a+t y,b)$ and $(a,b+t z)$. For each updated pair $(a',b')$, the event $a'+b'\lambda<1$ has probability $c/(c+b')$, where $c=(1-a')_+$, defining $0/0=0$. All these events are initial intervals for $\lambda$, so the conditional union probability is the largest of these numbers. It decreases as either $y$ or $z$ increases.

For $t=650$ a lower Riemann sum of this probability exceeds $0.05219$. The following certificate uses only integers and rational arithmetic. In each of 256 equal angular cells the right-end squared sine is bounded above using $\pi<22/7$ and $\sin x\le P(x)=x-x^3/6+x^5/120$ on this interval. The polynomial increases up to $11/7$ since $P'=1-x^2/2+x^4/24>0$ there. Each squared-sine bound rounds upwards, and every probability rounds downwards.

~~~python
from fractions import Fraction
from math import ceil

n, scale, t = 256, 10**6, 650
angles = [Fraction(11*j, 7*n) for j in range(1, n + 1)]
upper = [min(scale, ceil(scale * (x - x**3/6 + x**5/120)**2))
         for x in angles]

def cell(y, z, p, q):
    lines = [(y, z), (0, scale)]
    if p:
        lines.append((y, 0))
    if q:
        lines.append((0, z))
    best = 0
    for a, b in lines:
        for intercept, slope in [(a + t*y, b), (a, b + t*z)]:
            c = max(0, scale - intercept)
            best = max(best, c * scale // max(1, c + slope))
    return best

counts = [sum(cell(y, z, p, q) for y in upper for z in upper)
          for p in (False, True) for q in (False, True)]
assert counts == [2924831711, 3279517717, 3562690378, 3916205750]
assert sum(counts) > 4 * n**2 * scale // 20
~~~

The certified lower probability is $13683245556/262144000000=0.0521974394\ldots$. Fatou's lemma transfers it to the liminf of the finite-$L$ rejection probabilities. Meanwhile at $d=t/(1+t)$ the common $M=2$ reference tail is at most $4/(\pi\sqrt{t})$, by applying $1-(1+x)^{-2}\le2x$ inside its disk integral with $x=(1+\cos u)/t$. At $t=650$ this upper bound is below $0.05$. The common 95% multiplier is therefore below 650, so it undercovers on some finite positive-definite instruments in the example. [Common-profile integral](e20_fractional_rise.md).

This undercoverage survives a finite absolute floor in squared noise units. Fix one finite $L$ for which the strict rejection probability at 650 exceeds 5%, and rescale the whitened sphere by $R\to\infty$. Each physical rise and $s$ scales by $R^2$, and on every strict rejection draw the physical rise is positive. Consequently a bounded absolute floor eventually cannot rescue that draw. In the informative-count version each of the two block energies diverges almost surely, so $c\to2$, the radial multiplier converges to the common $t_{2,.05}<650$, and the squared Student allowance converges to a finite number. The same lower bound on the liminf of rejection probabilities applies as $R\to\infty$. This supplies a finite $L,R$ counterexample to transplanting those common-profile allowances to heterogeneous costs. [Informative-count comparison](e20_transverse_rise.md).

## What the theorem leaves open

The theorem supplies a finite multiplier for all declarations at a given $M$, and each declaration could instead use its own smaller least-favorable quantile. The proof gives neither numerical value nor a certified numerical method for computing the least multiplier. Fine instrument, angle and signal grids alone would need tail and interpolation error bounds. Appending a zero block preserves all observed costs but changes the dimension used for calibration. The theorem supplies no ordering of its cutoffs under padding or at noninteger informative counts.

At exact agreement $s=0$. Even an exactly calibrated finite multiplier then prices every positive rise above the best fit at zero allowance. A physically warranted instrument-error allowance is still needed if the report must retain a neighborhood of each best mass on those observations. This limitation and the requirement to reproduce a physically specified width are independent of the coverage theorem.
