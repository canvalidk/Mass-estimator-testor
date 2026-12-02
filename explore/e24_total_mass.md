# E24 · Two measured bodies with only their total specified

For finite total mass $M=1$, the ideal fitted-split Gaussian conditional LR rule can keep the true total **less than 95%**. The effect survives arbitrarily strong signals when a component mass is within a measurement error of zero. Deterministic quadrature gives limiting coverage **94.7171%** at the boundary. The strict inequality follows below. Continuity gives examples with both component masses positive. This is a statement about exact profile minimization, the full conditional reference distribution, and exact inversion. The implementation additionally uses finite draws, a numerical split search and a strong-interior chi-square shortcut.

Boundary inconsistency of a plug-in bootstrap is a known statistical phenomenon. The calculation below derives its size for the estimator's own force/acceleration experiment. [Andrews, *Econometrica* (2000)](https://doi.org/10.1111/1468-0262.00114)

## A total and a fitted split

For two independent bodies, define $D_M=\inf_{0\le s\le M}(K_1(s)+K_2(M-s))-\inf K_1-\inf K_2$. The Gaussian likelihood factors, so this is exactly the profile likelihood-ratio rise. For a *specified* split each body can condition on its projection along its own candidate. The conditional law of the two residual vectors then gives a valid tail $p_s$ at that split. The code uses $p_{\hat s}$, where $\hat s$ minimizes the observed cost at the proposed total. T74(6) instead bounds the tail over the entire split parameter. [T74](../definition/theorems/T74.md) · [T75](../definition/theorems/T75.md)

Take one independent scalar pair per body, with unit Gaussian errors on both channels. Write masses $m_1=u/L, m_2=1+v/L$, with true $u=h, v=-h$ and true accelerations $L,\sqrt2 L$. The total is exactly one. For bounded $(u,v)$, the sum of the two candidate costs converges uniformly on compact sets to

$$
 (X-u)^2+(Y-v)^2,\qquad X=h+Z_1,\quad Y=-h+Z_2 ,
$$

with independent standard normals. Indeed $K_i(m)=(F_i-ma_i)^2/(1+m^2)$; the limiting residuals at the reference masses 0 and 1 are $Z_1=e_{F1}$ and $Z_2=(e_{F2}-e_{a2})/\sqrt2$. This construction also works with one full isotropic 3D reading per body, placing the signal on the first axis. The four transverse residual components contribute a random constant independent of the bounded local displacements, and that constant cancels in the LR.

The full local parameter region is $u\ge0, v\in\mathbb R$; the total imposes $v=-u$. The convergence gives the unrestricted and constrained minima: at the true parameters each cost is bounded for each fixed realization; any competing fits with bounded total cost have angular displacement $O(1/L)$ from their true directions, since their noiseless residual length is the signal length times the sine of that displacement. Thus all minimizers stay in a bounded local region. The limiting constrained objective is strictly convex and has a unique minimizer. At that fitted split the along-line observations equal signals of sizes $L+O(1)$ and $2L+O(1)$ in whitened coordinates. Conditional normal residual redraws consequently give the same local quadratic experiment centred at the fitted split, by the same expansion and localization for each fixed redraw. The limiting fitted-null distribution has a unique, continuous positive 95% quantile. The observed statistic equals its random critical value with probability zero by conditioning on $A$ below. This justifies passage of the plug-in rejection probability to the limit.

## Where the five percent goes

Rotate to $A=(X-Y)/\sqrt2, B=(X+Y)/\sqrt2$. Under the true total these are independent normals of unit variance and means $a=\sqrt2h,0$. The full region becomes $A+B\ge0$; the null is the ray $(a,0)$ for $a\ge0$. Write $x_+=\max(x,0)$ and $x_-=\min(x,0)$. Subtracting the two squared distances gives

$$
 D(A,B)=B^2+A_-^2-\tfrac12(A+B)_-^2,\qquad \hat a=A_+ .
$$

Let $q(t)$ be the 95% point of $D(t+U,V)$ for independent standard normals. The fitted rule rejects when $D(A,B)>q(A_+)$. For each fixed $A$, the statistic is a continuous piecewise strictly convex quadratic in $B$ with minimum zero and unbounded range, so the tail is continuous and strictly decreases at every positive threshold.

**Claim.** $q(t)<q(0)$ for every $t>0$. Write $d=q(0)$; the simple enclosure $3.844<d<3.850$ is checked below. Put $g(x)=P[D(x,V)>d]$. For $x\ge0$, $D(x,V)\le V^2$, hence $g(x)\le2\Phi(-\sqrt d)<0.05$. For $x<0$, write $j=\sqrt{2d}$. Solving the quadratic inequalities gives

$$
g(x)=\Phi(x-j)+
\begin{cases}
 \Phi(-x-j), &x\le-j/2,\\
 \Phi(-\sqrt{d-x^2}), &-j/2<x<0.
\end{cases}
$$

This falls strictly on $x\le-j/2$. It still falls on $[-j/2,-1]$: differentiating, the positive derivative term is at most $\varphi(1+j)<0.001$, whereas the negative term has magnitude at least $\varphi(\sqrt{d-1})/\sqrt{d-1}>0.05$. On $[-1,0]$, the whole probability is at most $\Phi(-j)+\Phi(-\sqrt{d-1})<0.049$. As $g(x)\to1$ at minus infinity, $g(x)-0.05$ changes sign exactly once, from positive to negative. By the definition of $d$, its standard normal mean is zero. Tilting that density by $\exp(tx-t^2/2)$ for $t>0$ makes the mean strictly negative (subtract the value of the increasing tilt at the crossing before integrating). Hence the rejection probability at threshold $d$ falls below 0.05 and $q(t)<d$.

At the true split $a=0$, a fixed threshold $d$ rejects with probability 0.05. The fitted rule uses exactly this threshold on $A\le0$ and a strictly smaller threshold on $A>0$. Its rejection probability is therefore **strictly greater than 0.05**. The probability varies continuously in the true location $a$, since translating a normal density is continuous in total variation. Thus all sufficiently small fixed positive $h$ also give strict undercoverage at sufficiently large but finite $L$. This argument disproves universal 95% coverage at finite positive total even when zero is allowed only as a limiting component mass.

**Numerical check of the cutoff bracket.** At $a=0$, write $D=R^2 f(\theta)$, where $R^2\sim\chi^2_2$, the angle is uniform and $f(\theta)=D(\cos\theta,\sin\theta)$. The tail is the angular average of $\exp[-d/(2f)]$, extended continuously by zero at $f=0$. The 2,048-panel midpoint averages are 0.05007552 at 3.844 and 0.04989855 at 3.850. The deterministic error is at most $25(2\pi/2048)^2/24<0.000010$: $|f'|\le3, |f''|\le6$ piecewise and $f'$ is continuous. For $g(f)=e^{-c/f}, c=d/2$, $|g'|\le4e^{-2}/c$, $|g''|\le(256e^{-4}+54e^{-3})/c^2$, by maximizing $v^k e^{-v}$. These give the stated bound 25 on the angular second derivative. The test evaluates the sums at 40 decimal places. The step rotation uses Taylor expansions through degree 14 for cosine and 15 for sine at arguments at most 0.0031 with one-step truncation below $10^{-49}$; even after 2,048 rotations the accumulated roundoff is below $10^{-30}$. Dropping terms with $f\le0.01$ changes the average by less than $10^{-80}$. The same test independently integrates the conditional quadratic tails. It estimates rejection as 0.05282936 at $a=0$, 0.05066392 at $a=0.1$, and 0.04666239 at $a=1$. The first strict inequality rests on the sign argument; the last decimals are numerical. [Reproducible checks](../tests/test_e24_total_mass.py)

## What can be carried across

**A necessary and sufficient finite-sample target for a replacement.** Fix a total $M$ and write $R_M(y)$ for one rejection decision (or rejection probability), computed from the data and $M$ alone. For **each** possible split $s$, write $U_s$ for the stack of along-line projections at $(s,M-s)$ and $V_s$ for an independent standard Gaussian in its orthogonal complement. Exact size at that split for every pair of pushes is equivalent to

$$E_{V_s}[R_M(u+V_s)]=0.05\qquad\text{for almost every }u\text{ in the split's mean space}.$$

Necessity is the Gaussian completeness argument in the [one-body proof](e24_one_body.md), now on the direct sum of both fitted spaces. Sufficiency follows by averaging over $U_s$. Apply this separately for every admissible $s$. Thus a total-only replacement must use **one rejection region satisfying all these equations**. Each equation may have its own null set of exceptional fitted vectors. Choosing the fitted split on each dataset verifies none of these identities by itself. If a proposed region is also upper-ordered by $D_M$ on a particular slice, the corresponding conditional quantile fixes it there whenever the cutoff has no ties. This gives a finite-sample way to test candidate repairs without assuming a distribution for the split.

- **An exact repair within this local experiment.** Under every true split, $B\mid A\sim N(0,1)$. Hold the observed $A$ fixed and calibrate $D(A,B)$ against $D(A,V)$. This attains the stated level. The simpler acceptance rule $|B|\le\Phi^{-1}(.975)\approx1.95996$ is also exact at every split, with a different ordering of observations. In fact any test exact at every split has conditional rejection probability 0.05 given almost every $A$: convolution of that probability minus 0.05 with the normal density vanishes for all locations $a>0$, hence its Gaussian-weighted bilateral Laplace transform vanishes on an open interval and identically. With LR ordering fixed, the conditional critical point is therefore forced. This conclusion concerns the local experiment. At regular, strongly identified interior splits with both masses a fixed positive distance from their boundaries, the null becomes a whole line locally and $D=B^2$ after standardization; the one-degree Gaussian limit then does carry over.
- **A finite-sample guarantee.** Use the LR rise at the proposed total with each fixed split's conditional reference law. The supremum of the resulting p-values dominates the valid p-value at the true split and thus controls rejection at most at the stated rate. A rigorous numerical lower bound on that supremum can certify acceptance, while rejection needs an upper bound over the entire split. Exact equality of coverage requires another argument. [T74(6)](../definition/theorems/T74.md)
- **Why projecting out both unknowns is harder.** For finite $M>0$, the null means of two scalar readings include $(s b,b,0,0)$ and $(0,0,(M-s)c,c)$ for all $0<s<M$ and arbitrary $b,c$. Their linear span is all of four-space. Two different $s$'s span each body's entire plane. The Gaussian likelihood ratio between observations $y,y'$ is constant as a function of the null mean precisely when $y-y'$ is orthogonal to this whole span. Consequently the full observation is minimal sufficient for the whole null family. A single fixed linear projection cannot remove every split and leave a Gaussian residual for calibration. Whether a deterministic rule retaining the profiled LR ordering can attain equality at every nuisance parameter remains open here.
- **Endpoints and known components.** At $M=0$ the split is uniquely $(0,0)$, so the fixed-split conditional test applies. Adding a known mass carries any one-body coverage result across by shifting the reported set. On the compactified ray the code takes the maximum of the two one-body endpoint p-values at total infinity. If both masses are infinite and these independent tests each reject at probability 0.05, the total is rejected only when both reject, with probability 0.0025. Its coverage there is 99.75%. The finite-total counterexample above uses no infinite masses.
