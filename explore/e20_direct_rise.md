# The extra fluke on the positive ray in direct location

Two direct measurements of 5 and 6, each with declared SD 0.1, illustrate a
consequence of comparing a mass with the other admissible masses. Conditional
on the realized common fluke size, the 95% set extends from **2.34312 to
11.85310**. Intersecting the usual two-sided Student interval with the positive
ray gives a lower endpoint of zero. The difference comes from ranking the same
observation against the alternatives that actually exist.

## Scope and ordering

The experiment here is $X_i=m+\sigma_i e_i$ with $m\ge0$, $n\ge2$ and known
$\sigma_i>0$. The standardized errors are jointly spherical. Conditional on
every positive radius their direction is uniform. This is a direct-location
reference for the project's near/far scenes. In the vector errors-in-variables
experiment the family of candidate mean spaces has different geometry.

Compare a candidate with the best admissible mass using
$D=K(m)-K_*$, where $K(m)=\sum_i(X_i-m)^2/\sigma_i^2$ and
$K_*=\min_{s\ge0}K(s)$. The associated Gaussian likelihood-ratio ordering for
a bounded mean is the Feldman–Cousins construction. In the shell calculation
below the radial law and the signal size drop out. [Feldman and Cousins
(1998)](https://doi.org/10.1103/PhysRevD.57.3873).

Let $v=(1/\sigma_i)_i$, $\lambda=\|v\|$, $\bar x$ be the inverse-variance
weighted mean, and $W^2=\sum_i(X_i-\bar x)^2/\sigma_i^2$. At the candidate
$m$, put $Z=\lambda(\bar x-m)$ and $r=\sqrt{Z^2+W^2}$. If the candidate is
true, $r$ is the radius of the standardized error. For $r>0$, write
$u=Z/r$ and $a=\lambda m/r$. The residual coordinate along $v$ can move by
any amount down to $-a$ in units of $r$. Its best admissible shift is
$\max(u,-a)$. The resulting relative rise is

$$
d=D/r^2=
\begin{cases}
 u^2,&u\ge-a,\\
 -2au-a^2,&u<-a .
\end{cases}
$$

Conditioning on $r$ also ranks $D$, $D/K(m)$, and $D/K_*$ identically, with the
last interpreted at $K_*=0$ by its increasing limit. On that shell all three
are increasing functions of $d$. This resolves the choice of presentation
once the statistic and conditional experiment are specified.

## Fixed-radius rank and Gaussian floor

Let $Q_n(t)$ be the upper tail at $t\ge0$ of the first coordinate of a uniform
unit vector in $n$ dimensions. For $0\le t<1$ it is
$\tfrac12 I_{1-t^2}((n-1)/2,1/2)$, and it vanishes at and beyond one. If
$d=0$ or $r=0$, assign the inclusive tail one. For $d>0$ the shell p-value is

$$
p=
\begin{cases}
 Q_n(\sqrt d), &a=0,\\
 2Q_n(\sqrt d), &0<d\le a^2,\ a>0,\\
 Q_n(\sqrt d)+Q_n((d+a^2)/(2a)), &d>a^2,\ a>0 .
\end{cases}
$$

Indeed, the positive coordinate must exceed $\sqrt d$. The magnitude of the
negative coordinate must exceed $\sqrt d$ while that competitor exists, and
$(d+a^2)/(2a)$ once it hits the boundary. On the boundary only the positive
tail can give a strictly positive rise. For $0<\alpha<1/2$ and $r>0$ the
upper tail at the cutoff is continuous and the nonrandomized upper-rise test
has rejection probability $\alpha$ on every shell, including at $m=0$. The
atom at zero rise on that boundary is accepted. Conditional coverage *at
least* $1-\alpha$ allows larger sets. Requiring the exact level and this
ordering fixes the cutoff up to null events.

The same algebra gives the known-Gaussian reference. Replace $u,a,d$ by
$Z,\lambda m,D$, and $Q_n$ by the standard normal upper tail $\bar\Phi$. With
the declared-Gaussian region as a floor, keep a candidate when either
calibration keeps it. This is the smallest enlargement that contains both
regions. It retains the conditional lower coverage bound and the Gaussian
floor can give strict overcoverage. It introduces no extra split or multiplier.

## Inversion and edge cases

For $\bar x\ge0$ and $m<\bar x$, $u\ge0$ decreases and $a$ increases as $m$
moves toward the mean. In the truncated sector $a<u$, the opposite cutoff
$u^2/(2a)+a/2$ decreases in $a$ and increases in $u$. The two tails therefore
increase toward the best fit. Above the mean $|u|\le a$, and $2Q_n(|u|)$
decreases. For $\bar x<0$, write $s=|u|>a$. Both $s$ and $a$ increase (weakly)
on the positive ray, and $2as-a^2$ increases with either argument there. The
two tails $Q_n(\sqrt{2as-a^2})+Q_n(s)$ decrease. The same argument applies to
the unscaled Gaussian coordinates. Consequently the individual regions and
their union are intervals, with $\max(0,\bar x)$ in each. The reference routine
returns the closure of the region $p>\alpha$.

- When $\bar x<0$, $p(0)=1$. The limit from positive masses is
  $\tfrac12+Q_n(|Z(0)|/r(0))\ge\tfrac12$. Thus a surviving boundary best fit
  has finite neighbors at all the levels under discussion.
- When $W=0$ and $\bar x\ge0$, every strict displacement from the best fit has
  $|u|=1$, so the shell alone keeps just $\bar x$. The known-Gaussian floor
  supplies a neighborhood. At $r=0$ the observed best fit survives by the
  inclusive-tail convention.

| Direct readings (SD 0.1) | Best mass | 95% shell region, also the joined region here | 95% Gaussian region |
| --- | ---: | ---: | ---: |
| 5.5, 5.6 | 5.55 | [4.91469, 6.18531] | [5.41141, 5.68859] |
| 5, 6 | 5.50 | [2.34312, 11.85310] | [5.36141, 5.63859] |

For $n=2$, $Q_2(t)=\arccos(t)/\pi$ on $[0,1]$. At the lower root of the far
pair the negative cutoff $(d+a^2)/(2a)$ exceeds one. The surviving upper tail
alone sets the lower root at $5.5-0.5\cot(0.05\pi)$. The upper root is
$5.5+0.5\cot(0.025\pi)$. The lower endpoint of the near pair stays far enough
from zero for both competing directions to qualify.

The [reference implementation](e20_direct_rise.py) and its
[independent integration checks](../tests/test_e20_direct_rise.py) use the direct
measurement type. The derivation supplies a nonarbitrary calibration conditional
on a particular discrepancy ordering. It leaves open what forces that ordering
and what happens when a change in mass rotates each reading's fitted subspace.
