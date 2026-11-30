# What determines the width of two agreeing readings?

For two equally precise direct readings the 95% coverage requirement at each shared fluke size forces a half-width of at least 6.3531 times their absolute difference, under a symmetric interval whose width grows with disagreement. At exact agreement this lower bound is zero. A distinct, testable precision requirement supplies a positive lower bound. Measuring acceleration adds two error coordinates and changes what the shared-radius requirement can force. The comparison below is for a specified class of tests. It separates three possible meanings of the quoted precision.

## Two direct readings

Take $x_i=m+\sigma e_i$ with equal declared $\sigma>0$. Under the candidate $m$ write

$$Z=\frac{x_1+x_2-2m}{\sqrt2\,\sigma},\qquad W=\frac{x_1-x_2}{\sqrt2\,\sigma}.$$

Consider rules that retain $m$ when $|Z|\le B(|W|)$, with one nondecreasing function $B$. Their mass half-width is $\sigma B/\sqrt2$. This describes translation-equivariant, mean-centered symmetric intervals, including their intersection with the physical ray for purposes of true-mass coverage. A boundary-specific asymmetric ordering has further freedom. [Positive-ray direct comparison](e20_direct_rise.md).

Let $0<\alpha<1/2$ and put $k=\cot(\pi\alpha/2)$. The pair $(Z,W)$ is uniform on a circle given any positive shared error radius. If $B(w)=b$ then all observations with $|W|\le w$ and $|Z|>b$ must reject. For $w,b>0$, the largest probability of that rectangle over circles is $(2/\pi)\arctan(w/b)$. At radius $\sqrt{w^2+b^2}$ the two inequalities cut out the same pair of arcs up to endpoints. At smaller radii the score threshold $b$ limits the arcs and at larger radii the disagreement threshold $w$ limits them. Consequently $B(w)\ge kw$ at every $w>0$. Conversely, the angular wedge $|Z|>k|W|$ occupies fraction $\alpha$ of every circle. Hence $B(w)\ge kw$ is also sufficient. This derives the Student width without assuming the width scales with the observed scatter. T82 (3)–(4) already gives the Student rule; T82 (11) gives a weaker bound when coverage is averaged over Gaussian scales. [Existing results](../definition/theorems/T82.md).

**At agreement.** Each $B_h(w)=\max(h,kw)$ for $h>0$ is continuous, retains a neighborhood of the best mass on positive agreeing readings, and has at least the required coverage on every circle. The constants give different widths on entire neighborhoods of agreement. If exact coverage is required on every positive circle, the only monotone width is $kw$. Indeed any strict excess at a point persists above the wedge boundary on a right interval by monotonicity. Some circle crossing that region has strictly greater coverage. A continuous positive width at zero therefore requires allowing overcoverage.

## What an additional Gaussian precision requirement would select

Under the declared independent Gaussian errors $Z$ and $W$ are independent standard normals. Suppose the report must cover at least $1-\alpha$ under that Gaussian **at each observed disagreement**, as well as at each shared radius under the spherical model. The conditional Gaussian coverage is $2\Phi(B(w))-1$, so $B(w)\ge z=\Phi^{-1}(1-\alpha/2)$. A continuous width has the same lower bound at zero. Equivalently, near agreement one can condition on the positive-probability event $|W|\le\epsilon$ and take $\epsilon$ down to zero. That local promise only bounds $B(0)$; monotonicity also gives the bound for larger $w$. Exact nominal Gaussian coverage in this limit fixes $B(0)=z$. Under the two lower-coverage promises the unique pointwise smallest direct width is

$$ B_{\min}(w)=\max\{z,kw\}. $$

For two direct readings of 5.5 with SD 0.1 it gives $5.5\pm0.13859$. For 5.5 and 5.6 with the same SD the sharp direct half-width is 0.63531. Declaring $\sigma$ determines the Gaussian distribution used for this calculation. The further requirements that the interval cover *within* agreement strata and that it be as small as possible are distinct decisions. The project's ruling leaves the numerical width of the near pair open. [R-2026-11-24-2](../rulings.md).

These two coverage demands concern **separate** conditionings. If coverage had to hold conditional on *both* the radius and arbitrarily close agreement simultaneously, every finite continuous $B(0)$ would fail. On a circle of radius $R>B(0)$, as $|W|\to0$ one has $|Z|\to R$. Almost all sufficiently close pairs then reject. Even ordinary marginal Gaussian coverage cannot equal 95% for the minimal positive-floor rule. All circles of radius below $z$ have 100% coverage and every other circle has at least 95%, giving the lower bound $0.95+0.05\,P(\chi^2_2<z^2)=0.992675$.

## When both force and acceleration have measurement error

Take two scalar $(F_i,a_i)$ readings with the same positive definite channel covariance $C$ and arbitrary fixed true accelerations. At a finite candidate mass set

$$v_i=\frac{F_i-ma_i}{\sqrt{C_{FF}-2mC_{Fa}+m^2 C_{aa}}},\qquad
 Z=(v_1+v_2)/\sqrt2,\quad W=(v_1-v_2)/\sqrt2.$$

At the true candidate the two $v_i$ are orthonormal projections of the four whitened errors. Conditioned only on the full shared radius $R$, $(Z,W)$ is **uniform in the disk** of radius $R$. To see this, generate a uniform direction by normalizing four independent standard Gaussians. The share of squared radius in the two residual coordinates is a ratio of independent chi-squares, $X/(X+Y)$ for $X,Y\sim\chi^2_2$, hence uniform on $[0,1]$. Rotation symmetry supplies the independent uniform angle. This is a special case of the sphere projection law. [Projection law, Lemma 2.1.2](https://research-explorer.ista.ac.at/download/6287/6289/2017_Thesis_Nikitenko.pdf).

For the same central monotone test $|Z|\le B(|W|)$, the exact supremum of the forced rejection rectangle over disks is

$$\sup_R P_R\{|W|\le w,\ |Z|>b\}=\frac{2}{\pi}\arctan\frac{w}{2b},\qquad R_*=\sqrt{w^2+4b^2}.$$

For $R\le\sqrt{w^2+b^2}$ the rectangle captures the entire cap $|Z|>b$ and its probability increases from zero. Above that radius integrate vertical slices of the disk. Writing $u=w/R$ and $a=b/w$, the probability is $(2/\pi)[\arcsin u+u\sqrt{1-u^2}-2au^2]$. Its derivative with respect to $u$ has the sign of $\sqrt{1-u^2}-2au$, giving the stated maximum.

**A pointwise bound without a smallest rule.** Now every valid $B$ must satisfy $B(w)\ge kw/2$. At any one $w>0$, setting $B(t)=kw/2$ up to $w$ and $B(t)=\infty$ beyond it attains the bound. Finite continuous nondecreasing rules approach it as closely as desired. Take $b'>kw/2$ and $w'>w$ sufficiently close to $w$ that the rectangle for $(w',b')$ has rejection probability strictly below $\alpha$. Use the constant $b'$ up to $w$, increase continuously to $Lw'$ at $w'$, and use $Lt$ afterwards. Its rejection set lies inside the rectangle together with an angular wedge of probability $(2/\pi)\arctan(1/L)$. Choose $L$ to fit within the slack. Yet using $kw/2$ at *every* $w$ rejects $(2/\pi)\arctan(2/k)$ on every disk, about **9.94%** at nominal 5%. Thus the pointwise infimum fails coverage. This class has no pointwise smallest valid width.

Adding the Gaussian stratum lower bound makes the pointwise infimum $\max(z,kw/2)$, by enlarging each construction to include $|Z|\le z$. At large $R$ this envelope still rejects 9.94% in the limit, so a smallest rule still does not exist. The larger $\max(z,kw)$ does cover, because the residual angle is uniform. Its width at agreement attains $z$. Thus even “use the smallest everywhere” has different mathematical consequences in the two experiments. Conditional calibration at every *residual* radius would restore the circle calculation. A positive acceleration SD, however small, retains four whitened coordinates in the full-radius promise.

## What carries over at exact agreement

Under two independent declared Gaussian readings with the same covariance, their vector average is independent of their vector difference, because the cross-covariance vanishes. This holds even with different fixed true pushes. Consequently the standardized average residual $Z$ at a true mass is standard normal in every positive-probability band where the measured **two-channel rows** are nearly identical. There $|W|\to0$ as the band shrinks at fixed instrument and candidate. A continuous central test with exact Gaussian coverage in that limit must have $B(0)=z$. On two identical rows $(f,a)$ its 95% region is the physical part of

$$ 2(f-ma)^2\le z^2(C_{FF}-2mC_{Fa}+m^2 C_{aa}). $$

For two $(5.5,1)$ readings with independent channel SDs both 0.1 this gives **$[4.81804,6.39738]$**. In the same experiment the two zero-padding-invariant E20 comparisons in T82 (26), with Student degrees of freedom $c-1$ and $2(c-1)$, give **$[2.81553,54.24972]$** and **$[4.18955,7.93252]$**. Here $c$ differs from 2 by less than double precision, the scatter is zero, and the physical rise is the left hand side divided by the covariance expression. Both E20 comparisons cover at every full shared radius. Their different finite widths persist for nearby measurements. [Derivation of both E20 comparisons](e20_transverse_rise.md#a-repair-that-respects-zero-readings).

**Identical readings and identical ratios lead to different commitments.** Suppose the last Gaussian formula is extended by using the vector averages for every two rows that have the same positive ratio, even at unequal measured pushes. Take $(10,10)$ and $(10\epsilon,10\epsilon)$ with identity covariances and $\epsilon>0$. At mass $0.1$ the squared Gaussian score is $81(1+\epsilon)^2/(2\cdot1.01)>40$, well above the cutoff 3.841. An open interval about $0.1$ is excluded uniformly as $\epsilon$ decreases to zero. At $\epsilon=0$, exact-zero neutrality reduces the data to one scalar reading, which keeps the whole ray under T82 (18). This extension would have a jump. It cannot meet a requirement that the set approach the single-reading set as the second reading vanishes. The argument uses continuity there in addition to exact zero neutrality. The identical-row Gaussian calculation itself requires no assumption that the two true pushes repeat, since the average and difference remain independent at fixed unequal pushes.

The disk result concerns tests based on the signed average residual and the size of its contrast. A procedure may also use the along-line measurements, boundary asymmetry or different orderings. The central test alone need not retain a physical best fit on arbitrary opposed data. The remaining physical question is whether a central Gaussian precision statement **on measured rows that agree in both channels** is owed. Answering it would fix the agreement benchmark while leaving room for different wider reports elsewhere. [Deterministic checks](../tests/test_e20_agreement_width.py).
