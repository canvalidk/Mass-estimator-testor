# E22. Single-body coverage at intermediate signal on a common instrument

The E21 sublevel rule has a finite-sample coverage proof on a common instrument when its calibration uses the physical dimension. The proof works at every signal and every shared error radius. An upper envelope transfers the result to a data-dependent effective count. Whether the unmodified E21 coefficient already equals or exceeds the required envelope is a separate question.

## Model and statement

Whiten the measured pairs using their declared covariances. Assume that one angle rotates all candidate lines together in an orthogonal two-channel coordinate system. This includes scalar readings with a common positive-definite two-channel covariance up to a positive scale per reading. It includes a vector measurement when its whitened measurement space decomposes into such pairs with the same angle. The map from physical mass to this angle can be nonlinear. This hypothesis does not cover general heterogeneous instruments, or every full vector covariance.

At the true physical mass the whitened coordinates are $U=\mu+X$ along the true lines and $V$ perpendicular to them, with $U,V\in\mathbb R^M$. The push vector $\mu$ is arbitrary and fixed. Conditional on radius $R>0$, $(X,V)$ is uniform on the sphere of radius $R$ in $2M$ dimensions. Put $d=M-1$, $M\ge2$. Let $q=F_{1,d}^{-1}(1-\alpha)$ and let $A$ solve E21's **mathematical** central calibration integral. For a common instrument the exact E21 sublevel with these physical-dimension coefficients keeps the true mass with probability at least $1-\alpha$ at **every** $R,\mu$. This includes true endpoints. For $R=0$ the true cost is zero. For $M=1$ the probe returns the whole ray.

## Reduction to the whole projective line

Extend the physical interval only for the proof. Write $H=\|U\|^2$, $K=\|V\|^2$, $S=U^\top V$. The unrestricted minimum and maximum residuals are the eigenvalues $l,L$ of the Gram matrix with diagonal $(H,K)$ and off-diagonal $S$. Set $g=L/l$. The full-line rejection rule to be bounded is

$$
  (d(K/l-1)-q)(g-1)> A .
$$

Restricting to the physical arc raises the minimum, lowers the maximum, and thus shrinks the rejection event. E21's Gaussian allowance can only shrink it further. Interior and endpoint truths use the same argument. Degenerate Gram matrices have probability zero at positive radius. Outputs there can be defined by the original cost-sublevel rule.

Under zero signal, the direction is uniform and the whole-line statistic depends only on that direction. Normalizing a standard Gaussian vector gives the same direction. The central Wishart law in E21 therefore applies on every sphere and the full-line miss probability is exactly $\alpha$ there. An equivalent one-dimensional calibration, convenient for independent numerical checks, is

$$
 \frac2\pi\int_0^{\pi/2}
 \left[\frac{4(1+y)}{(2+y)^2}\right]^{d/2}d\theta=\alpha,
 \qquad
 y=\frac{q+\sqrt{q^2+4dA\sin^2\theta}}{2d\sin^2\theta}.
$$

Here $y$ is the threshold on $g-1$ at a fixed central eigenvector angle. The integrand tends to zero at $\theta=0$.

## The conditional miss probability crosses the nominal level once

Set $h=H/K$ and $z=S^2/(HK)$. Given $U,K$, the direction of $V$ is uniform, so $z\sim\mathrm{Beta}(1/2,d/2)$ for every signal and radius. Let $f(h)$ be the resulting conditional probability of full-line rejection. Holding $h$ fixed, both $x=d(K/l-1)$ and $g$ increase with $z$. Once $x>q$, their rejection product is increasing. The upper $\alpha$ quantile of $z$ is $z_\alpha=q/(d+q)$.

To evaluate the product there, scale $K$ to one and put $l=d/(d+x)$. The determinant identity gives $z=(1-l)(1-l/h)$. Substitution of $z=z_\alpha$ gives

$$
 h=\frac{x(d+q)}{(d+x)(x-q)},\qquad
 (x-q)(g-1)=\frac{x^2+dq}{d}.
$$

On this curve $x>q$ and $h$ decreases strictly from infinity to zero as $x$ increases from $q$ to infinity. If $A\le q+q^2/d$, then $f(h)>\alpha$ for every finite positive $h$, contradicting central calibration. Thus $A>q+q^2/d$. Set $x_* = \sqrt{d(A-q)}$ and $h_*=x_*(d+q)/[(d+x_*)(x_*-q)]$. The sign of $f(h)-\alpha$ is positive below $h_*$, zero there, and negative above. The calculation does not assume that $f$ itself is monotone.

## A translated sphere favors larger fitted-to-residual ratios

Rescale to $R=1$ and let $v=\|\mu\|$. Relative to uniform directions, the directional density of the observation $(\mu+X,V)$ along a unit ray $w$ is proportional to

$$
 \sum_{r>0:\ |rw-(\mu,0)|=1}\frac{r^{2M-1}}{|r-b|},
 \qquad b=(\mu,0)^\top w.
$$

This follows by integrating radial volume against the spherical surface delta function. The roots are $r=b\pm\sqrt{1-v^2+b^2}$. Under the central law, conditional on $h$, the direction along the fitted $M$-space is uniform and its squared first coordinate $W$ has law $\mathrm{Beta}(1/2,(M-1)/2)$. Consequently $b$ has a symmetric sign and $b^2=sW$, $s=v^2h/(1+h)$. The conditional mean of the displayed directional density is the likelihood ratio of the shifted $h$ law relative to its central law, up to a positive constant independent of $h$. We show that it is nondecreasing.

For $v<1$, average the single positive-root contribution over the sign of $b$. With $z=b^2$, $c=1-v^2$, the result is

$$
 \sum_{j=0}^{M-1}{2M-1\choose 2j}z^j(c+z)^{M-1-j}.
$$

All terms increase weakly with $s$ at fixed $W$. At $v=1$ direct use of the positive root gives a constant times $z^{M-1}$, also nondecreasing.

For $v>1$ put $a=v^2-1>0$. The density vanishes if $s<a$. For $z>a$, symmetrizing and summing the two positive roots gives, up to a constant,

$$
 \sqrt{z/(z-a)}
 \sum_{j=0}^{M-1}{2M-1\choose 2j} z^{M-1-j}(z-a)^j .
$$

The tangent singularity precludes a pointwise monotonicity argument here. Average with respect to $z=sW$ first. Substituting $z=a+(s-a)u$ in the beta integral gives each summand, up to a positive constant, as

$$
 (1-a/s)^{(M-2)/2}(s-a)^j
 \int_0^1 u^{j-1/2}(1-u)^{(M-3)/2}
         [a+(s-a)u]^{M-1-j}\,du .
$$

Every factor is nonnegative and nondecreasing in $s>a$, including at $M=2$. This proves the required likelihood-ratio ordering. A possible jump at $s=a$ when $M=2$ is upward.

## Coverage and a count repair

Let $D_v(h)$ be that likelihood ratio. Subtract $D_v(h_*)$ inside the central expectation of $(f(h)-\alpha)D_v(h)$. The subtracted term integrates to zero by central calibration. The surviving integrand is everywhere nonpositive by the single crossing and monotonicity. Thus the shifted full-line miss probability is at most $\alpha$. At a discontinuity one can take any value of $D_v$ between its left and right limits. This proves the fixed-dimension statement.

When the observed effective count is $c\le M$, its dependence on the readings precludes simply conditioning on $c$. A sufficient condition is pointwise inclusion of the fixed-$M$ rule. In cost-rise units the Student branch coefficient is

$$
 u(c)+\frac{a(c)}{\gamma_+-1},\qquad
 u(c)=\frac{F_{1,c-1}^{-1}(1-\alpha)}{c-1},\qquad a(c)=\frac{A(c,\alpha)}{c-1}.
$$

$u(c)$ decreases: it is the odds of an upper quantile of a beta law with fixed first shape $1/2$ and increasing second shape. For the exact unrepaired E21 algorithm the remaining sufficient condition is $a(c)\ge a(M)$ over every attainable $c\le M$. The branch's finite table of monotonicity checks does not prove this inequality. One repair for $c>1$ keeps $u(c)$ and uses

$$
 \bar a(c)=\max\left(a(c),\ \sup_{j\in\mathbb N,\ j\ge\max(2,\lceil c\rceil)} a(j)\right).
$$

At $c\le1$ keep the full ray. This enlarges original E21 pointwise and contains the fixed-dimension procedure for every dataset, proving shell coverage with the adaptive count on this model. The supremum is finite and can be bounded without a monotonicity conjecture. A central rejection requires $d(g-1)^2>A$. Calibration therefore implies $a(j)\le B(j)$, where

$$
 B(c)=\left(\frac{2p}{1-p}\right)^2,\quad p=\sqrt{1-\alpha^{2/(c-1)}}.
$$

$B(c)$ is the upper $\alpha$ critical value of $(g-1)^2$ and decreases to zero. Once $B(j+1)$ falls below the maximum attained so far, larger indices cannot raise it. The explicit conservative choice $B(c)$ also suffices for the adaptive proof and avoids computing $A$. Neither construction fixes the rank-one count transition or selects a unique coefficient. All statements use mathematical curves and calibration integrals; certifying a floating-point export is a separate obligation.

## Original coefficients at a fixed fractional count

An unrepaired part of E21 also has a proof. Fix any real count $1<c<M$ before drawing the data, and use E21's exact $q_c=F^{-1}_{1,c-1}(1-\alpha)$ and $A_c=A(c,\alpha)$. This rule covers at every fixed push and radius in the common rotating geometry. The argument does not require $A_c/(c-1)$ to be monotone.

First consider zero signal. Under central calibration the squared eigenvector sine and eigenvalue spread are independent. With a common uniform $T$, couple the spreads at $M$ and $c$ by $p_j=\sqrt{1-T^{2/(j-1)}}$, $g_j-1=2p_j/(1-p_j)$. This gives $g_M\le g_c$. At a fixed eigenvector angle and fixed coefficients for $c$, rejection increases with the spread: where $(c-1)(g-1)\sin^2\theta-q_c$ is positive, its product with $g-1$ increases. The full-line central miss probability in physical dimension $M$ is consequently at most the calibrated $\alpha$ at $c$. The comparison with fractional $c$ uses the beta formula defining $A_c$ and requires no fractional-dimensional measurement.

For nonzero signal, retain the physical $d=M-1$, $q=q_M$ and rescale the fixed-count coefficients to $q'=d q_c/(c-1)$ and $A'=d A_c/(c-1)$. The beta-odds ordering above gives $q'>q$. At the physical upper angular quantile $z_\alpha$, the earlier determinant identity gives

$$
 (x-q')(g-1)=\frac{x^2+dq}{d}\frac{x-q'}{x-q}.
$$

For $q<x\le q'$ the product is nonpositive. For $x>q'$ both positive factors increase with $x$, taking their product from zero to infinity. Since $x$ decreases with $h$, the fixed-count conditional miss minus $\alpha$ again crosses from positive to negative exactly once. Under the central law its mean is now nonpositive. The likelihood-ratio argument applies: the subtracted term is that mean times the nonnegative likelihood ratio at the crossing. This proves the assertion, with physical restriction and the Gaussian floor preserving it.

**An exact null result for the unmodified effective count.** With one vector block of retained signal dimension $k=M$ and zero true signal, conditional on the retained error radius $R$, the measured energy is exactly $R^2$. Thus its literal E21 count $c=M F_{\chi^2_{2M}}(R^2)$ is deterministic on this sphere. The full ray covers for $c\le1$ and the corollary applies for $1<c\le M$. If a larger ambient radius is held fixed, average the result over the retained radius. Several measured blocks can receive random shares of the radius; this argument for E21's original count does not extend to them by conditioning on their observed count.

[Independent shell, calibration and likelihood-ratio checks](../tests/test_e22_common_signal.py).
