# Two scalar instruments can make ours37 miss more than 5% on one error sphere

At the stated 95% level, the **continuous single-body E21 rule** has coverage at most **92.8474%** on the finite experiment below. The example uses two scalar readings of the same positive mass, the same true acceleration in both, and a positive-definite covariance for each reading. The bound concerns coverage conditional on a fixed joint error radius in whitened coordinates. For Gaussian instruments this is a constraint on coverage within error sizes. The argument does not give this number for coverage averaged over the Gaussian radius.

## The measurement

Use force first and acceleration second. For instrument $j$ define

```text
t₁ = 1, t₂ = 2, ε = 10⁻⁶, L = 10,000, true mass m₀ = 3.
Bⱼ(F,a) = (F − tⱼ a, ε a).
```

Declare $Σ_j=B_j^{-1}B_j^{-\mathsf T}$, or in coordinates

$$
\Sigma_j=\begin{pmatrix}1+t_j^2/\epsilon^2&t_j/\epsilon^2\\
t_j/\epsilon^2&1/\epsilon^2\end{pmatrix}.
$$

Its determinant is $1/\epsilon^2>0$. The metric satisfies $\Sigma_j^{-1}=B_j^{\mathsf T}B_j$, so this choice of whitening gives exactly the declared squared correction cost. Other whitenings give the same norm. The two correlation coefficients are positive and close to one. The covariances are ill-conditioned in the original coordinates. All inequalities below use their exact values. Whitened errors have uniform direction in four dimensions.

Give both readings physical means $(3L,L)$. Conditional on stacked error radius $R=100$, write the errors as $(X_1,V_1,X_2,V_2)$. The whitened observations and the physical residual cost at mass $m$ are

$$
Y_j=\big((3-t_j)L+X_j,L\epsilon+V_j\big),\qquad
K_j(m)=\frac{[(m-t_j)V_j+\epsilon\{L(m-3)-X_j\}]^2}
{(m-t_j)^2+\epsilon^2}.
$$

This is squared Euclidean distance from $Y_j$ to the line through $(m-t_j,\epsilon)$. Set $K=K_1+K_2$, $k=\min_{m\in[0,\infty]}K(m)$, $k_{\max}=\max K$, and $\gamma=k_{\max}/k$. A nonzero denominator holds almost surely. Simultaneous exact fits require equality of the two measured ratios, a nonconstant polynomial equality on the error sphere.

## A positive-measure event with a rigorous rejection

Write $U=\max(|V_1|,|V_2|)$, $W=\min(|V_1|,|V_2|)$. Consider the event

$$
D=\{V_1^2+V_2^2\ge 1000,\ U>16W\}.
$$

The fraction $(V_1^2+V_2^2)/R^2$ is uniform on $[0,1]$ by the two-plus-two spherical projection law. Its polar angle is independently uniform. Therefore

$$
\Pr(D\mid R=100)=0.9\,\frac4\pi\arctan(1/16)=0.07152668749\ldots
$$

On $D$, $22<U\le100$. The following deterministic inequalities apply to every such direction with $k>0$.

1. **The effective count is close to two.** Each first coordinate of $Y_j$ is at least 9900. Each scalar reading contributes $1-e^{-\|Y_j\|^2/2}$, so $0.99\le\nu=M_{\rm eff}-1\le1$.
2. **The true cost is large.** In the row with $|V_j|=U$, the true-mass residual length is at least $(U-100\epsilon)/\sqrt{1+\epsilon^2}>U-0.001$. Thus $K(3)>(U-0.001)^2$.
3. **One physical candidate fits the larger residual exactly.** For that same row take $m_j=t_j+\epsilon Y_{j1}/Y_{j2}$. Here $|Y_{j2}|\ge U-0.01>21.99$ and $|Y_{j1}|\le20100$, so $|m_j-t_j|<0.001$. This is a positive mass. Its residual in the other row has length at most $W+\epsilon(2.001L+100)/0.999<W+0.021$. Hence $k\le(U/16+0.021)^2<40$.
4. **A third physical candidate is extremely costly.** At $m=t_1$ the first residual length is $|Y_{11}|\ge19900$. Consequently $k_{\max}\ge19900^2$ and $\gamma-1>9.8\times10^6$.

For completeness the *mathematical* E21 calibration constants admit simple upper bounds throughout this count range, independently of quadrature or rounding.

- $q=F_{1,\nu}(0.95)<200$. Its upper tail at 200 is $I_z(p,1/2)$ with $p=\nu/2\ge0.495$, $z=\nu/(\nu+200)<1/200$. Since $B(p,1/2)\ge B(1/2,1/2)=\pi$, this tail is bounded by $(1/200)^{0.495}/[0.495\pi\sqrt{1-1/200}]<0.047$.
- $A=A(M_{\rm eff},0.05)\le4\times10^6$. In E21's calibration integral use its uniform variable $s\in(0,1)$, $u=s^{2/\nu}$ and $g=2\sqrt{1-u}/(1-\sqrt{1-u})\le4/u$. Rejection in that integral requires $\nu g^2>A$. At $A=4\times10^6$ this implies $s<(16/A)^{\nu/4}\le(16/A)^{0.99/4}<0.047$. Increasing $A$ only decreases the tail.

It follows that $A/(\gamma-1)<0.41$. E21's cutoff is at most

$$
\max\{k+3.842,\  k[1+(200+0.41)/0.99]\}<\max\{44,204k\}.
$$

Both terms are less than $K(3)$. For the second, $204(U/16+0.021)^2/(U-0.001)^2<0.822$ for $U\ge22$. Therefore the true mass is rejected throughout $D$. This proves the coverage bound for the ideal procedure with exact optimization, its mathematical calibration integral, and its adaptive count.

## A failure at radius four

Keep the same masses and whitening charts and now set $R=4$, $L=100$, $\epsilon=10^{-5}$. On the event $V_1^2+V_2^2\ge4$ and $U>16W$, one has $U>\sqrt{4\cdot256/257}>1.996$. This event has shell probability $0.75(4/\pi)\arctan(1/16)=0.05960557\ldots$. Each whitened along coordinate is at least 96, so the same bounds $\nu\ge0.99$, $q<200$, $A\le4\times10^6$ apply.

At the true mass, $K(3)>(U-0.001)^2$. The candidate fitting the larger residual lies within $204\epsilon/(1.996-L\epsilon)<0.0011$ of its instrument center. Its other residual length is at most $W+\epsilon(2.0011L+4)/0.9989<W+0.0021$. Thus $k\le(U/16+0.0021)^2<0.064$, whereas $k_{\max}\ge196^2$. Hence $A/(\gamma-1)<6.67$. The Gaussian cutoff is less than $0.064+3.842<(1.996-0.001)^2$. The Student cutoff is less than $210k$, and $210(U/16+0.0021)^2/(U-0.001)^2<0.85$ for $U\ge1.996$. Both allowances reject the truth throughout the event. Conditional coverage in this second finite experiment is at most **94.0395%**.

## The size of the missing adjustment

There is a selection between fits near two different masses. One can absorb the first row's residual near $t_1$, or the second's near $t_2$. At an ordinary mass such as 3 both residuals remain. The large maximum which switches off E21's correction can coexist with this choice between fits.

To quantify the cost, now take a sequence with $\epsilon=L^{-2}$ and let $L\to\infty$ at fixed $R>0$. Couple experiments by the same error direction. Almost surely both $V_j\ne0$. The two exact row fits constructed above converge to their respective $t_j$, and the other row's cost there tends to $V_{3-j}^2$. Away from both $t_j$, both residual lengths converge to their corresponding $|V_j|$, also at infinity. More formally, along any convergent subsequence of minimizers on the compactified ray, at least the other cost tends to $V_{3-j}^2$ if the limit is $t_j$, and both costs converge otherwise. Thus

$$
K(3)\to V_1^2+V_2^2,\qquad k\to W^2,\qquad
\gamma\to\infty,\qquad M_{\rm eff}\to2.
$$

Consider any rule using E21's same Gaussian floor and a Student threshold tending to $h\ge1$ along these experiments. The limiting rejection event at fixed radius is $U^2>\chi^2_1(0.95)$ and $U^2>hW^2$. Equality has shell probability zero. Letting $R\to\infty$ removes the first restriction almost surely. The squared ratio $V_1^2/V_2^2$ has the $F_{1,1}$ distribution. The upper and lower rejection tails are disjoint, giving exact iterated limiting rejection probability $2\Pr(F_{1,1}>h)$.

E21 uses $h=161.44764\ldots=F_{1,1}(0.95)$, giving 10% rejection. A 95% rule of this form requires **at least $h=647.78901\ldots=F_{1,1}(0.975)$** in this limit. This bound is sharp for this family of experiments. It gives no finite-sample coverage proof for that substitution on other inputs. A correction depending on the number or geometry of competitive fits could behave differently in an ordinary fixed-instrument strong-signal limit.

## The repaired test on the experiment that broke ours37

The conditional repair [re-fits both possible masses](e22_conditional_repair.md). Its limiting reference test at the true mass can be computed here. In the sequence just considered, the fitted vector at truth has an along component of order \(L\) in both rows, and its residual length tends to \(v=(V_1^2+V_2^2)^{1/2}\). A conditional draw replaces the residual by direction \((\cos\theta,\sin\theta)\) times \(v\). In the two whitening charts the true-mass lines tend to horizontal. The same exact-row-fit and compactness argument above now gives the conditional best cost tending to \(v^2\min(\cos^2\theta,\sin^2\theta)\) for almost every \(\theta\). The observed best tends to \(W^2\). The limiting draw has a continuous distribution, so bounded convergence gives
\[
  p_{\rm truth}\ \longrightarrow\ \frac{4}{\pi}\arctan(W/U).
\]
The favorable radial test applies because the fitted energy diverges and the truth's residual cost stays bounded. At 95% the conditional comparison therefore accepts \(U/W<\cot(\pi\cdot0.05/4)\); the corresponding squared threshold is exactly \(647.78901\ldots\). For example, take \(V_1=32,V_2=2\). The original limiting rule excludes the truth. Its squared ratio is 256 and the Gaussian floor is exceeded. The repaired reference probability is \(0.07947\ldots\), which retains the truth before any cost enlargement. Final physical-cost ordering can retain additional masses. This calculation explains how fitting all physical alternatives automatically pays the selection cost in this experiment.

[Executable certificate and public-probe controls](../tests/test_e22_heterogeneous_certificate.py) · [E21 calibration and rule](e21-positive-sublevel.md)
