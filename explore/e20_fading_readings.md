# How much confirmation does a fading reading supply?

Use the same scalar instrument for both readings. The arrangement fixes each true push separately. It does not assume the second push repeats the first. On the existing mixed-strength control $(50,10),(5.05,1)$, the prior E20 comparison gave $[2.0812,\infty]$. The original regression requires a finite interval within $(3.5,7)$. This is a measured failure of the repair on a project control. L19 itself rules out borrowing a signal distribution across readings and does not stipulate numerical endpoints. [Control](../tests/test_ours36.py) and [previous comparison](e20_transverse_rise.md).

## Where the original and repaired rules break

In unit channel errors take $(3,3)$ and $(3e,3e)$. The original count $c$ crosses one at $e_*=\sqrt{-\log(1-\exp(-9))/9}=0.0037031131$. Through that value ours36 retains all masses. Just above it, on the exact curve at interior $m=0.1$, the fitted and residual vectors over the two readings are proportional and nonzero. The Student tail is therefore zero. The two-sided Gaussian score tail tends to 0.007218, below its allocated size 0.025641. An open interval around 0.1 immediately disappears. Smoothness of the count does not imply continuity of the reported set. This argument is about the exact comparison. The code's fixed-grid interpolation can also affect its output. [Original calculation and numerical checks](../tests/test_e20_fading_readings.py).

For $(10,10),(10e,10e)$ the prior E20 Student allowance retains every mass through **$e=0.78388544$**. The second observation can exceed eleven noise units in length. The transverse scatter $s$ vanishes, the greatest rise is $100(1+e^2)$, and the squared Student allowance is then about 161.45. The problem here is the absolute allowance even after both rows count fully.

## Use the information in the original count

For reading $i$ the existing $h_i=F_{\chi^2_{2k_i}}(E_i)$ is the probability that a Gaussian reference error has less energy than the observed whitened energy $E_i$. Make those reference draws independently. Let $I_i$ indicate that the reference energy is smaller and $D=\sum_i k_i I_i$. Then $E[D]=c$ is exactly the count ours36 carries. We can also compute

$$r=P(D\ge2),\qquad d=E[D\mid D\ge2].$$

Two scalar rows give $r=h_1h_2$ and $d=2$ if $r>0$. An exact zero contributes nothing. A single vector reading can supply several measured directions. These are probabilities in an auxiliary **declared Gaussian comparison**. The shared spherical errors in the actual experiment may be dependent. The Gaussian comparison and the all-radius coverage proof have different roles.

The added information has a fixed-size rule for pooling blocks of readings of one body. Carry $p_0=P(D=0),p_1=P(D=1)$ and $c=E[D]$ alongside the additive two-channel Gram. For blocks $A,B$, the new values are $p_{0A}p_{0B}$, $p_{1A}p_{0B}+p_{0A}p_{1B}$, and $c_A+c_B$. This is associative by multiplication of the count generating functions. Then $r=1-p_0-p_1$ and $d=(c-p_1)/r$ when $r>0$. The implementation accumulates the upper probability and moment directly to preserve small positive values. Pooling observations of a single body and composing the masses of two different bodies are separate obligations.

**First attempt, which fails.** Give the Gaussian squared-score allowance a $\chi^2_1$ reference when $D\ge2$ and infinite allowance otherwise. Its $1-\alpha$ quantile is infinite for $r\le1-\alpha$, and otherwise the $(1-\alpha)/r$ Gaussian quantile. Using this in place of the old Student allowance fixes the mixed control. But make one true push arbitrarily strong and let the second true push be zero under the declared Gaussian. The second observed energy percentile is uniform on $(0,1)$; the first percentile tends to one. At least 95% of these experiments continue to keep the *entire* ray, however precise the first reading becomes. The atom at infinity causes the failure. The intermediate comparison is reproducible with the confirmation precision option.

**Carry the expected rise instead.** Write $J(m)=K(m)-K_+$ for the extra cost above the best physical mass. Assign this cost its ordinary value on an auxiliary draw with at least two directions and zero evidential weight otherwise. The expected cost is $rJ(m)$. Keeping its declared-resolution check together with the transverse-scatter check gives

$$ J(m)\ \le\ \max\{z_{1-\alpha/2}^2/r,\ t_{d,\alpha}\,s\}. $$

If $r=0$, keep all masses. Here $t_{d,\alpha}$ is the odds from the E20 fractional-rise calibration. The choice to average the cost this way is a research hypothesis. A bound on $rJ$ is a bound on expected rise over the reference draws. It supplies neither an exact Gaussian quantile for the data-dependent statistic nor exact Gaussian precision on every finite agreeing pair.

**What is proved.** On a common instrument $2\le d\le M$ whenever $r>0$. The radial multiplier decreases with dimension, so $t_{d,\alpha}\ge t_{M,\alpha}$ on every data set. The set contains the radial reference proved to cover the true mass with probability at least $1-\alpha$ at each shared error radius and each fixed signal. The positive Gaussian allowance keeps a relative neighborhood of every best physical mass. Exact zero padding preserves $r,d$ and both costs. As $r\downarrow0$ the absolute allowance diverges while the entire rise is locally bounded, so the whole ray survives in a neighborhood of each finite input with $r=0$. At positive $r$ the comparison varies continuously and decisions with strict margins persist. This permits tied components at exact equality. The calculation uses a fixed number of probability sums regardless of list length. [Radial proof](e20_fractional_rise.md) and [implementation](e20_transverse_rise.py).

**Strength and width.** For coherent scalar rows of whitened lengths $A,B$ and common true angle $\theta_*$ in the physical arc, $s=0$ and $J=(A^2+B^2)\sin^2(\theta-\theta_*)$. The angular aperture is therefore determined by the effective squared length
$(A^2+B^2)(1-e^{-A^2/2})(1-e^{-B^2/2})$. At fixed $A$ the full ray survives when $B$ is sufficiently small. If $A\to\infty$ and $B\to0$, this expression is asymptotic to $A^2B^2/2$. The product $AB$ controls contraction along this path. No continuous zero-neutral rule retaining the whole ray on one scalar reading can contract on *all* such observed paths. For each growing $A$, choose $B>0$ sufficiently small that the set is still close to the one-reading full ray. Continuity forces existence of slow paths, and does not select the product rate.

For a growing interior push of whitened length $L$ and a second row with fixed nonzero observed vector $y_2$, couple increasing strengths using fixed additive errors. Then $r\to1-\exp(-\|y_2\|^2/2)>0$, $d=2$, and $s$ tends to the square of the component of $y_2$ perpendicular to the true line. The latter follows by taking the Gram determinant divided by its largest eigenvalue. The eigenvalue gap is asymptotic to $L^2$ and the leading direction tends to the true line. Hence the angular half-width about the best fit is of order $1/L$. This holds almost surely for a second reading with true push zero under Gaussian errors. A radial law with an atom at zero can place positive probability on an exactly zero second row, which retains the full ray.

| 95% control | Prior Student allowance | Expected-rise comparison |
| --- | --- | --- |
| $(10,10),(10e,10e)$, unit errors, largest $e$ giving the full ray | 0.78388544 | 0.01978794 |
| Mixed $(50,10),(5.05,1)$, unit errors | $[2.0812,\infty]$ | $[4.16512,6.23130]$ |
| Opposed $(10,-3),(10,-3.1)$, unit errors | $[0.89385,\infty]$ | $[33.15289,\infty]$ |
| Two identical $(5.5,1)$, both SDs 0.1 | $[2.81553,54.24972]$ | $[4.81804,6.39738]$ |
| Two nearby forces 5.5, 5.6 at acceleration 1, SDs $(0.1,10^{-6})$ | $[4.27873,6.82127]$ | $[4.27873,6.82127]$ |

## The next failed obligation is in the radial term

The near-pair fixture asks for an upper endpoint below 6.5. Here $s=0.4999999985$ and $J(6.5)/s=360.9999996$. Even choosing the optimal fixed multiplier **for this instrument and this mass** cannot make a rule of the form $J\le\max(b(Y),ts)$ exclude 6.5 at 95%, provided the nonnegative absolute allowance satisfies $b(Ru)/R^2\to0$ for almost every zero-signal direction $u$. Both finite Gaussian allowances above satisfy this condition on two energetic rows.

**Proof on the actual instrument.** With zero true signal, whiten to a uniform sphere of any positive radius. The physical arc is $[0,\pi/2]$ and the candidate angle is $\theta=\arctan(6.5\,10^{-5})$. Let $v$ be the leading direction of the two-column Gram matrix, uniform on $[0,\pi)$ independently of its fractional eigenvalue gap $\kappa=(\lambda_{\rm hi}-s)/(\lambda_{\rm hi}+s)$. The [central disk law](e20_fractional_rise.md) gives $P(\kappa>x)=\sqrt{1-x^2}$. Put

$$g_\theta(v)=\sin^2(\theta-v)-\min_{\psi\in[0,\pi/2]}\sin^2(\psi-v).$$

Then $J/s=2\kappa g_\theta/(1-\kappa)$ and its exact upper tail is the angular mean of $\sqrt{1-[t/(t+2g_\theta)]^2}$. At $t=362$ it is about **0.05351**. The central 95% quantile alone is about **414.96**; other pushes might require still more. At arbitrarily large shared radius the absolute allowance divided by $R^2$ tends to zero, whereas $s/R^2>0$ almost surely. A multiplier at or below 362 therefore misses more than 5% on some fixed radius. A larger multiplier already keeps 6.5 on the observed near pair.

An elementary lower bound avoids relying on quadrature for the strict comparison. Since $0\le g_\theta\le1$, the integrand is at least $2\sqrt{g_\theta}/[\sqrt t(1+2/t)]$. The squared sine is 1-Lipschitz, so $\sqrt{g_\theta}\ge\sqrt{g_0}-\sqrt{\theta}$. At the endpoint, the mean of $\sqrt{g_0}$ is $[1+\tfrac12\int_0^{\pi/2}\sqrt{\cos u}\,du]/\pi$, by integrating separately over the admissible leading directions and the nearest exterior quadrant. Using $\sqrt{x}\ge x+x(1-x)/2$ on $[0,1]$ gives a probability lower bound **greater than 0.05085** at $t=362$. [Independent numerical controls](../tests/test_e20_fading_readings.py).

## Carry the repair through the near-pair obstruction

The extra information needed is already in the curve. On a common instrument write $U,V$ for the along-line and residual coordinates of a candidate, $H=\|U\|^2$, $K=\|V\|^2$, and $E=H+K$. Conditional on $U,K$ at the true mass on a shared sphere, $V$ has uniform direction. Its squared cosine with $U$ has the $\mathrm{Beta}(1/2,(M-1)/2)$ law for $M\ge2$ and nonzero lengths. The unrestricted best-line improvement is the larger root of $x^2+(H-K)x-HK\cos^2(U,V)=0$. Its physical counterpart $J=K-k_0$, $k_0=K_+$, is nonnegative and no larger. Therefore with probability at least $1-a$,

$$J^2+(H-K)J\le HKq,\quad\text{or equivalently}\quad (1-q)K(E-K)\le k_0(E-k_0),$$

where $q$ is the upper $1-a$ beta quantile. At zero lengths the inequality holds directly. The quantile increases if the fixed dimension $M$ is replaced by the auxiliary $d\le M$, so the same probability bound holds pointwise under that replacement. This uses only an upper bound on the conditional fit improvement. It does not require an exact conditional ranking of every physical mass.

Use $h=\alpha/4$ for the previous transverse-scatter check and $a=\alpha-h$ for this conditional one. The ratio gives the original two-strong-scalar hill share in ours36. Fixing it across data and dimensions avoids spending a data-dependent share, and the union bound requires no independence. This split is an explicit choice. The argument works for any predeclared positive shares with sum $\alpha$ and does not select one.

Both checks can be expressed as **a single cutoff on the physical cost rise**. Put $H_0=E-k_0$ and $C=\min(t_{d,h}s,\lambda_{\rm hi}-k_0)$, with $\lambda_{\rm hi}$ the largest Gram eigenvalue. On the first event $J\le C$. On the second,

$$ (1-q)J(H_0-k_0-J)\le q k_0H_0.$$

When $H_0-k_0>C$, substituting $C$ for $J$ in the decreasing factor gives the combined upper allowance

$$B=\min\!\left(C,\ \frac{k_0q/(1-q)}{1-(k_0+C)/H_0}\right).$$

Otherwise set $B=C$. The set carried forward keeps $J(m)\le\max(z^2/r,B)$, and keeps the full ray when $r=0$. Joint occurrence of the two reference events has probability at least $1-\alpha$ at each radius and fixed signal. On that event the true rise is below $B$, proving coverage on the common instrument. The allowance varies continuously at $H_0-k_0=C$ because the second bound there tends to infinity when $k_0H_0>0$. When $k_0\to0$ the global cap tends to zero since $s\le k_0$ and $d\ge2$. The Gaussian term preserves the zero-reading and best-mass neighborhood proofs. On exactly aligned measurements $s=0$, so the entire fading-partner calculation above carries over. The positive allowance and finite value of $t_{2,h}$ preserve inverse-strength contraction in the growing-push case. The reference accepts or rejects masses by their physical cost rise, with the same threshold for every candidate on a given observation. [Reference implementation](e20_transverse_rise.py).

| 95% scene | Final common-instrument comparison |
| --- | --- |
| Near $5.5,5.6$, measured acceleration 1 | $[4.70216,6.39784]$ |
| Far $5,6$, same instrument | $[0,13.97845]$ |
| Six forces $5.45,5.47,\ldots,5.55$, same instrument | $[5.41998,5.58002]$ |
| Mixed $(50,10),(5.05,1)$, unit errors | $[4.16512,6.23130]$ |
| Opposed $(10,-3),(10,-3.1)$, unit errors | $[3.40095,\infty]$ |
| Correlated 3D example on which ours36 excluded every mass | $[0,\infty]$ |

The first three rows have SDs $(0.1,10^{-6})$. The original numerical criteria for the near, far, six-reading and mixed examples all hold here. In particular the far width exceeds five times the near width. The extra conditional information fixes the near-pair failure while keeping the opposed hilltop excluded. The Gaussian reference weighting, the tail shares, and the choice to use this continuous upper bound remain unforced. With a different instrument for every reading the common-angle improvement formula needs a new proof. A separate result establishes that some finite transverse multiplier exists uniformly across positive-definite instruments of a given dimension, and that the old common-profile transverse multiplier can undercover there. This shows exactly which calibration can already transfer in principle. [Heterogeneous proof and counterexample](e20_heterogeneous_rise.md).
