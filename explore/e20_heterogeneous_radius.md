# A computable radial allowance for two different scalar instruments

Take two scalar force–acceleration readings with independently declared positive-definite channel covariances $C_1,C_2$. At each fixed error radius assume the four whitened error coordinates have a uniform joint direction. Let $K(m)$ be the squared whitened residual, $k_0$ its minimum on the closed physical ray, and $s$ its minimum over the whole projective mass line. At every true physical mass, signal and radius, the procedure below gives

$$\Pr\{K(m)-k_0\le t s\}\ge1-\alpha.$$

At 95% the bound valid on **every** such instrument is $t=646{,}476{,}000.05$ rounded upward. This large value certifies eventual contraction on strong coherent measurements. The useful numerical improvement is local in instrument geometry. For $C_1=I$, $C_2=\operatorname{diag}(1.001,1)$ the bound is 831.69 rounded upward. For proportional covariances the code uses the sharp common-profile reference, 646.46 rounded upward. These numbers are upper bounds on the required multiplier. [Implementation](e20_heterogeneous_radius.py), [common reference](e20_fractional_rise.md), and [earlier existence theorem and heterogeneous counterexample](e20_heterogeneous_rise.md).

## A determinant bound uniform over the instruments and true pushes

Scale the shared radius to one. Write the uniform error as $e=(x,y)$ with each block in $\mathbb R^2$, and write the true whitened signal as $\mu$. For $0<\epsilon<1$ it suffices to bound the probability of $s<\epsilon^2 K(m)$. Taking $t=\epsilon^{-2}-1$ then gives $K(m)-k_0\le K(m)-s\le t s$ on the complement. When $K(m)=0$ the physical rise is zero.

The determinant of the two **unwhitened** rows vanishes at every exact common-slope fit. After the two separate inverse whitening maps it has the form $z_1^TBz_2$ for an invertible $2\times2$ matrix $B$. Translate by $\mu$, using $\mu_1^TB\mu_2=0$, and divide by a positive constant to obtain

$$g(x,y)=x^TBy+b^Tx+a^Ty,\qquad \max(\|B\|_{\rm op},\|a\|,\|b\|)=1.$$

On the ball of radius 2 the gradient norm is at most $2+\sqrt2$ by the triangle inequality on $(By,B^Tx)+(b,a)$. The true residual satisfies $K(m)\le1$. If $s<\epsilon^2K(m)$, some exact common-slope fit lies within distance $\epsilon$ of the measured rows. The translated determinant vanishes there, so

$$|g(e)|\le (2+\sqrt2)\epsilon.$$

The projection $x$ is uniform in the unit disk. Conditional on $x$, write $y=\sqrt{1-\|x\|^2}V$ with $V$ uniform on the unit circle. For any real offset $c$ and amplitude $A>0$,

$$\Pr(|c+A\cos\phi|\le\delta)\le \min(1,\sqrt{\delta/A}),\qquad \phi\sim U[0,2\pi].$$

Indeed the arcsine law assigns the greatest mass for a given interval length to an interval abutting an endpoint. Its density decreases to zero's neighborhood from either side and is symmetric. For an interval of length $2h\le2$ this endpoint mass is $(2/\pi)\arcsin\sqrt h\le\sqrt h$. Therefore the conditional probability of $|g(e)|\le\delta$ is at most $\sqrt\delta$ times $[\sqrt{1-\|x\|^2}\,\|B^Tx+a\|]^{-1/2}$.

If $\|B\|_{\rm op}<1/2$, exchange the two row labels if necessary to give $\|a\|=1$. Then $\|B^Tx+a\|\ge1/2$. The expectation of the displayed factor is at most $4\sqrt2/3$ because $\|x\|^2$ is uniform. Otherwise project $B^Tx+a$ onto a top right singular vector of $B$. After rotating $x$, its length is at least $\|B\|_{\rm op}|x_1+h|$ for some real $h$. Write $\mathrm B$ for the beta function. Integrating over $x_2$ first gives the common upper bound

$$
\frac{\sqrt2\,\mathrm B(1/2,3/4)}{\pi}
\int_{-1}^{1}(1-x_1^2)^{1/4}|x_1+h|^{-1/2}\,dx_1
\le \frac{4\sqrt2\,\mathrm B(1/2,3/4)}{\pi}.
$$

The last integral after dropping $(1-x_1^2)^{1/4}$ is largest at $h=0$. The resulting constant dominates the small-$\|B\|$ bound. With $A_0=4\sqrt{2}\,\mathrm B(1/2,3/4)\sqrt{2+\sqrt2}/\pi=7.9727493\ldots$, the final probability is at most $A_0\sqrt\epsilon$. Thus $t=(A_0/\alpha)^4-1$ suffices at every positive radius. At zero radius the true rise is zero.

## Transfer from a nearby common profile

Suppose an invertible $L$ sends every heterogeneous model subspace to its common-profile counterpart. Put $\eta=\|L-I\|_{\rm op}$ and $\kappa=\|L\|_{\rm op}\|L^{-1}\|_{\rm op}$. Couple the common experiment at the same radius to the heterogeneous experiment by using **the same spherical error** $e$. Its observation $x=L\mu+e$ is within $\eta$ of the pulled-back observation $L(\mu+e)$. This bound is uniform in signal strength. Write $S$ for the distance of $x$ to the common true subspace. Then $S^2\sim U[0,1]$ by the two-dimensional orthogonal projection of the unit sphere in four dimensions.

Distances to a fixed closed set are 1-Lipschitz. At the true subspace this yields $\sqrt{K_{\rm het}}\le\|L^{-1}\|(S+\eta)$. At the union of all slope subspaces the pulled-back distance is at most $\|L\|\sqrt{s_{\rm het}}$. Thus heterogeneous rejection at $s_{\rm het}<\epsilon^2 K_{\rm het}$ implies

$$\sqrt{s_{\rm common}(x)}<\kappa\epsilon(S+\eta)+\eta.$$

For any fixed $0<\delta<\alpha$ put $b=\sqrt\delta$ and let $e_0=1/\sqrt{1+t_{2,\alpha-\delta}}$ from the common reference. If $be_0>\eta$, use

$$\epsilon=\frac{be_0-\eta}{\kappa(b+\eta)}.$$

On $S\ge b$, a heterogeneous rejection then implies common rejection at size $\alpha-\delta$. The remaining event has probability $\delta$. This proves the claimed coverage with the transferred multiplier. Any deterministic choice of these bounds is valid. We use the largest permissible $\epsilon$ among the universal reference and several choices of $\delta$.

## Computing the distortion from the covariances

Let $\lambda_+,\lambda_-$ be the larger and smaller generalized eigenvalues of $(C_2,C_1)$, and let $d=\tfrac12\log(\lambda_+/\lambda_-)$. Scaling either covariance by a positive constant, interchanging the rows or changing units by a common invertible channel transformation preserves $d$.

Normalize each covariance to determinant one, $S_i=C_i/\sqrt{\det C_i}$. Choose their positive-definite geometric midpoint $G=S_1^{1/2}(S_1^{-1/2} S_2 S_1^{-1/2})^{1/2}S_1^{1/2}$. In the coordinates that send $S_1$ to $I$ and $S_2$ to $\operatorname{diag}(e^d,e^{-d})$, the midpoint becomes $\operatorname{diag}(e^{d/2},e^{-d/2})$. Therefore both maps $L_i=G^{-1/2} S_i^{1/2}$ have largest and smallest singular values $e^{d/4},e^{-d/4}$. Each sends its original whitened lines to the common lines up to immaterial scalar row factors.

For each $L_i$ remove its orthogonal polar factor by rotating the common reference coordinates on that row. A separate fixed rotation on each row preserves both the common model's spherical calculation and its costs. Multiply both blocks by $2/(e^{d/4}+e^{-d/4})$. The resulting positive-definite block map satisfies

$$\kappa=e^{d/2},\qquad \eta=\tanh(d/4).$$

The implementation obtains $\sinh^2 d$ from the exact two-dimensional trace/discriminant identity on the supplied floating-point inputs. This preserves exact proportionality and genuinely small differences. One of its choices of tail share uses $u=\eta/(\sqrt\alpha\,e_\alpha)$, $e_\alpha=1/\sqrt{1+t_{2,\alpha}}$, and $\delta=\alpha u^{2/3}/(1+u^{2/3})$. As $d\to0$, both $\delta$ and $\eta/\sqrt\delta$ tend to zero. The multiplier consequently approaches the common cutoff continuously. The fallback at $u\ge1$ is continuous since no positive transfer is feasible at $u=1$. Floating-point outputs beyond the largest representable multiplier are reported as infinity.
