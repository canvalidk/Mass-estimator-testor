# A conditional determinant comparison for two different scalar instruments

On two scalar readings, raw agreement on a common force-to-acceleration ratio means the determinant of their two measured rows vanishes. This property survives any instrument change. Conditional calibration of that determinant gives a computable physical-rise set for any two positive-definite channel covariances. In particular, two exactly coherent, strongly measured positive readings shrink the set even when their instruments have different force/acceleration noise ratios. [Implementation](e20_heterogeneous_determinant.py) and [checks](../tests/test_e20_heterogeneous_determinant.py).

## The determinant on the residual circle

Write the raw rows as $x_i=(F_i,a_i)$ with SPD covariances $\Sigma_i$. Whiten both physical rows by the **same** linear change of coordinates that makes $\Sigma_1=I$, and rotate the common axes to make $\Sigma_2=\mathrm{diag}(a^2,b^2)$ with $a\ge b>0$. The physical arc transforms with this common change. Let $\kappa=a/b$ and let $P$ be the absolute determinant of the two transformed rows divided by $b$. In the original coordinates these quantities satisfy

$$
\kappa^2=\lambda_{\max}(\Sigma_1^{-1}\Sigma_2)/\lambda_{\min}(\Sigma_1^{-1}\Sigma_2),
\qquad
P=|\det(x_1,x_2)|\,\frac{\sqrt\kappa}{(\det\Sigma_1\det\Sigma_2)^{1/4}}.
$$

Both values are invariant to exchanging the rows and to any invertible common change of physical coordinates. Under that change the physical candidate lines must be transformed as well.

At a candidate, let $d=(\cos\theta,\sin\theta)$ be its common physical direction and $n$ its oriented unit normal in the transformed coordinates. In each row's own whitened plane write the observation in the candidate's along and perpendicular coordinates as $(U_i,V_i)$. Define $H=\|U\|^2$, $K=\|V\|^2$ and $E=H+K$. With $w^2=\cos^2\theta/a^2+\sin^2\theta/b^2$, the first raw transformed row is $U_1d+V_1n$, while the second is

$$
 (U_2/w+B V_2)d+ab w V_2 n,\qquad
 B=(b/a-a/b)\cos\theta\sin\theta/w.
$$

Indeed, the second whitened along direction is $(\cos\theta/a,\sin\theta/b)/w$. Apply $\mathrm{diag}(a,b)$ to it and its oriented normal. The two cross coefficients in the determinant have magnitudes $ab w$ and $1/w$, both at least $b$. Also $|B|\le a-b$, by maximizing its square over $\tan^2\theta$ (maximum at $b/a$). Consequently the **signed** normalized determinant on $V=\sqrt K(\cos\phi,\sin\phi)$ has form

$$
 L\sqrt{KH}\cos(\phi-\eta)+D K\sin(2\phi),
 \qquad L\ge1,\quad |D|\le\gamma=(\kappa-1)/2 .
$$

For $KH>0$, $\eta,L,D$ are fixed by the declared instrument, the candidate and the along observation. At a true candidate under shared spherical noise, $\phi$ is uniform conditional on $U,K$ at each fixed radius. At $KH=0$ the upper bounds below on $KH$ hold directly. This calculation conditions on a fixed instrument and fixed latent pushes of either sign.

## Three certified bounds on the conditional angular quantile

Put $v\in(0,1)$ for the angular rejection share and $\delta=\sin(\pi v/2)$. For the exact conditional test reject small $P$. The lower $v$-quantile of $P$ is at least each of

$$
 u\sqrt{KH},\qquad \delta\sqrt{KH}-\gamma K,\qquad
 w(\rho_0)\sqrt{KH}\ \ \text{whenever } \rho_0\ge\gamma\sqrt{K/H},
$$

where

$$
 u=\frac{\sin^3(\pi v/4)}{8\sqrt2},\qquad
 w(\rho)=\min\!\left\{\delta,\frac{\pi v}{2}
 \left[\sqrt{1-(\delta+\rho)^2}-2\rho\right]_+\right\}.
$$

Set $w=0$ if $\delta+\rho\ge1$. The second bound follows from the lower $v$-quantile $\delta$ of $|\cos\phi|$ and the triangle inequality. It is exact when the covariance shapes agree, because then $\kappa=L=1$ and $D=0$.

**Universal bound.** Divide the harmonic expression by $L\sqrt{KH}$ and write $f(\phi)=\cos(\phi-\eta)+c\sin(2\phi)$, where $c$ can have either sign and any magnitude. For $c\ne0$, $z^2 f(\phi)$ on $z=e^{i\phi}$ is a quartic $G(z)$ with nonzero leading coefficient $g$, zero quadratic coefficient and cubic coefficient of modulus $1/2$. Its roots $r_j$ are nonzero. The cubic coefficient gives $|g|\prod_j\max(1,|r_j|)\ge1/8$, since it is $-g\sum_j r_j$. The zero quadratic coefficient gives $\sum_{i<j}r_i r_j=0$. At every $z$, at least one root differs from its argument by at least $\pi/4$: otherwise all six pair products, after rotation by $z^{-2}$, have strictly positive real part. The corresponding normalized distance $|z-r_j|/\max(1,|r_j|)$ is at least $1/\sqrt2$.

If $|f|\le u$, at least one of the other three normalized distances is at most $(8\sqrt2 u)^{1/3}$. For $\epsilon<1$, normalized distance at most $\epsilon$ puts the argument in a root-centered arc of half-width at most $\arcsin\epsilon$, by minimizing the chord over the root modulus or its reciprocal. Four such arcs cover fraction at most $4\arcsin((8\sqrt2u)^{1/3})/\pi=v$ of the circle. For $c=0$ the claim follows directly from the cosine law. The cubic small-probability scale reflects a real degeneracy: $\sin\phi-\tfrac12\sin(2\phi)$ has a triple zero. The numerical constant is conservative.

**Nearby profiles.** When $|c|\le\rho$, $|f|\le\tau\le\delta$ implies $|\cos(\phi-\eta)|\le\delta+\rho$. On each of the two corresponding arcs the derivative of the cosine has fixed sign and magnitude at least $\sqrt{1-(\delta+\rho)^2}$. The derivative of the added term has magnitude at most $2\rho$. If the difference of these bounds is $m>0$, then $f$ is monotone on each arc with slope magnitude at least $m$. Total angular measure of $|f|\le\tau$ is at most $4\tau/m$. Choosing $\tau=w(\rho)$ proves the third bound. It avoids a first-order shift of the entire angular cutoff by the size of the added harmonic.

All three statements bound the same lower quantile. One exact conditional acceptance event therefore implies all three inequalities. This nesting allows a data-dependent upper bound on $K/H$ when translating the inequalities below. For a fixed orbit the exact angular CDF can also be calculated by solving $f(\phi)=\pm t$: half-angle substitution gives quartics, and summing the lengths of qualifying angular intervals gives the probability, including all ties by continuity for $KH>0$.

## Continuous inversion in the physical rise

Let $k_0$ be the observed minimum physical cost. Use a second, predeclared share $h>0$ with $h+v=\alpha$. For two scalar rows, on a positive-radius true sphere, $K/E$ is stochastically bounded by a uniform variable at every signal. Thus $K\le(1-h)E$ with probability at least $1-h$. Enlarge its bound to $C_0=E-h(E-k_0)$ to include every physical minimizer. For nonzero data $k_0<E$ since the physical endpoints span the data space. [Sphere proof](e20_shared_radius.md).

Given $0<C<E$ already bounding $K$ on the joint pass, define

$$
 \rho=\gamma\sqrt{C/(E-C)},\qquad
 C'=\min\left\{C,\
 \frac{P^2}{\max\{u,w(\rho)\}^2(E-C)},\
 \frac{(P+\gamma C)^2}{\delta^2(E-C)}
 \right\}.
$$

Indeed $H\ge E-C$ and $K/H\le C/(E-C)$ on the joint event, so each angular inequality implies the respective new upper bound. Apply this operation twice starting at $C_0$, leaving zero unchanged. Two passes allow the improved estimate from the first pass to tighten the bound on $H$ and on the second harmonic. Every fixed finite number of passes is valid. The two-pass choice is an explicit comparison, with no discontinuous choice of the last accepted component.

Let $r=(1-e^{-E_1/2})(1-e^{-E_2/2})$ for the two individual whitened energies. If $r=0$, return the full ray. Otherwise accept the closed set

$$
 K(m)-k_0\le \max\{0,\ C_2-k_0,\ z_{1-\alpha/2}^2/r\}.
$$

The union bound for the hill and conditional tests gives coverage $1-\alpha$ at every fixed shared radius and push. At radius zero the true cost is zero. The absolute floor uses the [expected Gaussian rise](e20_fading_readings.md), and its particular value is an independent choice. The allowance respects ordering by the actual physical cost on each fixed data set and keeps a neighborhood of each physical minimizer. At nonzero data with $r>0$, all real-arithmetic operations in the rule are continuous, including at $P=0$ where the universal bound forces $C_1\to0$. As a finite reading fades to zero the absolute floor diverges and the full ray persists locally. This is a two-row scalar experiment; the construction does not specify a rule for an arbitrary number of nonzero rows.

## Strong signals and pressure cases

For exactly coherent data with $r>0$, $P=C_1=C_2=0$ at any instrument shape. For fixed additive errors and signal $L\mu$ along a fixed true line, $E$ grows as $L^2$ and $P=O(L)$, by bilinearity and $\det(\mu_1,\mu_2)=0$. The true cost remains bounded, so $k_0=O(1)$ and $E-C_0\sim hE$. The universal bound gives $C_1=O(1)$ at fixed instruments. In the next pass $\rho=O(1/L)$, and the second bound shows $C_2\le P^2/(\delta^2 E)+o(1)$, since $P=O(\sqrt E)$. For at least one nonzero signal row and $r$ bounded away from zero, the total allowance remains bounded. The angle to a fixed interior true mass therefore contracts at rate $O(1/L)$: at a kept mass the whitened distance of the noiseless growing signal to that candidate subspace is bounded, and the fixed positive-definite instrument bounds this distance below by a constant times $L|\sin(\theta-\theta_{\rm true})|$. Holding the second row exactly zero instead gives $r=0$ and the full ray.

The following use $h=0.0125$ and $v=0.0375$. Parenthesized pairs are raw $(F,a)$.

| Input | Kept physical masses |
| --- | --- |
| $(5.5,1),(5.6,1)$, same SDs $(0.1,10^{-6})$ | $[4.70216,6.39784]$ |
| $(5,1),(6,1)$, same SDs $(0.1,10^{-6})$ | $[0,13.97845]$ |
| $(50,10),(5.05,1)$, both covariances $I$ | $[4.16512,6.23130]$ |
| $(10,-3),(10,-3.1)$, both covariances $I$ | $[33.15289,\infty]$ |
| Same opposed rows, second covariance $\mathrm{diag}(1.01,1)$ | $[33.15202,\infty]$ |
| Same opposed rows, second covariance $\mathrm{diag}(4,1)$ | $[0,\infty]$ |
| $(10,10),(10,10)$, covariances $I,\mathrm{diag}(4,1)$ | $[0.78551,1.26073]$ |
| $(100,100),(100,100)$, same different covariances | $[0.97680,1.02366]$ |

The finite-range price on dissimilar instruments is real for this bound. With a fourfold second force variance the reference admits the entire opposed example, although its unrestricted measured scatter is small. The cubic constant at $v=.0375$ is about $2.26\times10^{-6}$. Its role is a finite global safeguard and the strong-signal contraction guarantee. It alone does little to distinguish moderate signals on very different instruments. The exact conditional CDF, a sharper uniform small-ball inequality, or an additional calibrated transverse comparison could distinguish more on those inputs. No optimality of the three analytic bounds or of the reported finite widths is claimed.

## Which part of the fourfold-variance hill survives exact conditioning?

On $(10,-3),(10,-3.1)$ with covariances $I,\mathrm{diag}(4,1)$, the largest actual cost is $138.60633632$ near $m=0.36597872$. The exact conditional lower-tail probability of the observed absolute determinant there is **0.02512357**. The angular share $v=0.0375$ therefore excludes this worst-fitting candidate. Its survival in the preceding whole-ray result comes from the conservative angular bounds and their conversion to a single allowance.

| Candidate $m$ | $K(m)$ | Conditional determinant probability |
| ---: | ---: | ---: |
| $0$ | 125.00000 | 0.00843156 |
| $0.260$ | 137.55739 | 0.06891205 |
| $0.274$ | 137.82234 | 0.03752809 |
| $0.36597872$ | 138.60634 | 0.02512357 |
| $0.5$ | 137.18882 | 0.03792736 |
| $1$ | 118.82200 | 0.05444734 |
| $\infty$ | 18.61000 | 0.01043545 |

The effect extends across the peak. **Every candidate with $K(m)\ge137.83$ has conditional probability below 0.0375**. Conversely $m=0.274$ passes. Thus any rule that retains every ordinary angular pass and all lower costs must retain through at least $137.82234$, within $0.7840$ of the largest cost. The separate relative hill cap here is $142.0475$, above the maximum. Exact angular conditioning can remove the top, but on this example the monotone ordering itself preserves many poor fits. The conditional test considered alone can also reject the physical best at infinity. The final comparison needs to restore a neighborhood of every minimizer.

For the calculation, on each quadrant set $x=\tan(\phi/2)$ in its local angle and rotate $A,B,C$ accordingly. The numerator of $A\cos\phi+B\sin\phi+C\sin2\phi$ is $A+ (2B+4C)x+(2B-4C)x^3-Ax^4$, with positive denominator $(1+x^2)^2$. Rational Sturm brackets for the two level quartics isolate all crossings, including tangencies. Summing arctangent differences on the accepted intervals gives the circle probability. The generic raw orbit coefficients use floating-point linear algebra; the quartic calculation treats its supplied coefficients as exact and pads the final floating-point angular sum. For the continuum check, the physical quartic solver confines the high-cost set to $[0.2744,0.464]$. Subdivide that interval, enclose $A,B,C$ on each entire cell using rational arithmetic and outward square-root bounds, and inflate the observed threshold by the sum of the three coefficient half-widths. The resulting angular upper probability is below the cutoff on every final cell. This bound uses the stated decimal readings as rationals. [Conditional tail calculation](e20_determinant_tail.py) and [continuum certificate](../tests/test_e20_determinant_tail.py).

**A twofold force variance gives an obstruction for these two checks.** Change only the second covariance to $\mathrm{diag}(2,1)$. The unique worst mass lies in $[0.3708064,0.3708066]$. The numerator of $K'$ up to a positive constant is $9100-22239m+4650m^2-26278m^3-4500m^4-8589m^5-3050m^6$. It changes sign on that bracket and decreases throughout the positive ray: even the first three terms of its derivative have a strictly negative sum. On the bracket, rational interval arithmetic gives $166.71665<K<166.71670$. For the conditional calculation the three coefficient intervals have total half-width less than $0.00003511$, and evaluation at their midpoints with thresholds $1$ minus and plus that error gives $0.0780738<p<0.0780767$. The worst mass therefore passes the exact angular check at $v=0.0375$. It also passes the relative hill check at $h=0.0125$, since $E-h(E-k_0)=166.735$. **Any physical-rise comparison containing these joint passes and all lower observed costs must return the full ray on this example.** The chosen hill share matters: its relative hill probability at the maximum is about $0.01262217$. A separate transverse-scatter check or a different predeclared allocation need not give the same answer.

## The absolute hill resolves the doubled-variance example

Keep the same prespecified shares $h=1/80$, $v=3/80$ and use the original calibrated hill cap $C=(1-h)E$. The final rise comparison already supplies a positive allowance at every physical minimizer; it can use $\max(0,C-k_0)$ as an upper bound on the rise of every absolute-hill pass. Coverage therefore requires no enlargement of $C$ by $hk_0$. In the combined comparison the Gaussian allowance and the allowance that preserves the common-profile result are also checked when reporting the final contour.

For the doubled force variance, $E=168.61$ and $C=1332019/8000=166.502375$. Clearing the positive denominators in $K(m)>C$ gives

$$
 -264038+1456000m-2175177m^2+976000m^3-1183139m^4>0 .
$$

Rational root isolation excludes the open interval **$(0.32654210,0.41632358)$**, with both exact roots retained. It contains the worst mass $0.37080650$. The combined comparison produces this same contour. Mass $0.30$ survives both reference checks, with $K=166.16024$ and conditional determinant probability $0.06364$. For comparison, changing the *relative* hill share in advance to $h=.015$, $v=.035$ would give $C=166.36$ and exclude $(0.31390261,0.42979730)$ by the hill alone. The absolute comparison obtains an exclusion without changing shares.

With fourfold force variance the absolute hill gives $C=1134519/8000=141.814875$, above the maximum $138.60634$. The angular envelope then supplies the exclusion. The combined finite-resolution upper bound excludes $(0.33021183,0.40265285)$, including the peak, and retains $0.26$, whose exact angular probability is $0.06891$. At **exactly matched** covariance the combined procedure allocates zero share to the separate hill. On the matched opposed pair its set $[3.40095391,\infty]$ and rise allowance $47.45211234$ reproduce the previous common-profile conditional-rise comparison. The standalone determinant comparison in the earlier table uses a different allowance and remains a separate experiment. [Combined implementation](e20_heterogeneous_determinant.py), [physical root isolation](e20_heterogeneous_cost.py), and [prior common-profile comparison](e20_fading_readings.md).
