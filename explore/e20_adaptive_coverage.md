# The default adaptive split keeps its level in the continuous rule

E20 exploration, 29 November 2026. This addresses the coverage question in
[T82 (17)](../definition/theorems/T82.md). It applies to the two checks at
the true mass, evaluated from the exact curves. The numerical probe samples
the curves on an angle grid and reports runs of retained nodes.

## Statement

Let the reading blocks have declared signal dimensions $k_i$, and put
$M=\sum_i k_i$. Use the declared block-diagonal noise metric. The
probabilistic hypothesis is spherical symmetry of the **stacked** whitened
errors, as in T82 (9), which permits a shared random error size.
The signal of each reading may be any fixed vector in its declared space.
In the exact rule use any statistic $c$ of the data with $0\le c\le M$.
The default $M_{\rm eff}$ has this bound because each chi-square CDF is at
most one. No independence between $c$ and either check is required.

For $0<\alpha\le0.05$, the continuous single-body default rule keeps the
true mass with probability at least $1-\alpha$, conditional on every
spherical error radius in the model. Its coverage includes both finite
positive masses and the one-sided tests if a boundary is taken as true.
The sufficient range of the proof extends to
$\alpha\le\min\{1-\sqrt{1-e^{-2}},\,4\Phi(-2)\}\simeq0.07013$.
The argument does not determine the largest possible range.

The distribution identities used below are the standard beta representation of the F distribution and the regularized incomplete beta integral. [NIST F distribution](https://itl.nist.gov/div898/handbook/eda/section3/eda3665.htm) and [DLMF §8.17](https://dlmf.nist.gov/8.17).

## Compare each outcome with the fixed head count

For $c\le1$ the probe keeps every mass. For $c>1$ its two cutoffs are

$$h(c)=\min(\alpha/2,\alpha/c^2),\qquad
w(c)=1-(1-\alpha)/(1-h(c)).$$

Write $K$ for the unresolved energy, $H=E-K$ for the explained energy, and
$S,C$ for the score and its conditional variance. The rule keeps a mass
when its score check and its hill check both pass. The score check takes
the larger of the Gaussian and the Student p-values. The hill check keeps
$K/H<q_c$, where $q_c$ is the upper $h(c)$ quantile of $F_{c,c}$.
We will show, for the very same data, that **every mass retained by the
fixed $M$ rule is retained by the adaptive $c$ rule**. The fixed rule
uses $h(M)$ and $w(M)$.

For the two-sided Student check, the p-value at
$b=S^2/(CK)$ is the upper tail of $\mathrm{Beta}(1/2,(c-1)/2)$ at $b$.
It decreases as $c$ increases: the ratio of the larger-$c$ density to
the smaller-$c$ density is proportional to a decreasing power function
$(1-b)^{(c_2-c_1)/2}$. At a boundary the code uses one or half this tail
according to the sign. The same ordering holds there, when the Gaussian
p-value is included by a maximum, and under the prescribed value 1 for
a degenerate score. Also $w(c)\le w(M)$. Passing the score check at $M$
therefore implies passing at $c$.

## The hill cutoff decreases with the count

For $F\sim F_{c,c}$ write $L=(\log F)/2$ and $T=\log\cosh L$.
The density of $L$ is proportional to $(\cosh L)^{-c}$, is even, and
on the positive half-line the map from $L$ to $T$ is increasing.
The density of $T$ on $t>0$ is

$$f_c(t)\ \,\propto\ \, e^{-ct}g(t),\qquad
g(t)=(1-e^{-2t})^{-1/2}.$$

Write $p(c,t)=\tfrac12\Pr_c(T\ge t)$. This is the right tail of $F$
at the corresponding threshold $F\ge1$. At fixed $t>0$,

$$\partial_c\log p(c,t)=\mathbb E_c T-
\mathbb E_c[T\mid T\ge t]\ \le -t. \tag{1}$$

Indeed, the density of $T-t$ given $T\ge t$, divided by the unconditional
density at $x>0$, is proportional to $g(x+t)/g(x)$. This ratio increases
in $x$ because $(\log g)'(x)=-1/(e^{2x}-1)$ increases. Thus the
conditional excess stochastically dominates $T$. Differentiation under
the integral is justified locally in $c>0$ by the exponential tail and
the integrable $t^{-1/2}$ singularity at zero.

Let $t_c$ solve $p(c,t_c)=h(c)$. For $c\le\sqrt2$ the prescribed tail is
constant, so (1) and strict decrease in $t$ give a decreasing cutoff.
For $c\ge\sqrt2$ it is enough to prove $ct_c\ge2$. Indeed

$$\partial_c\log[c^2p(c,t)]\big|_{t=t_c}\le 2/c-t_c\le0.$$

Along the level $c^2p(c,t_c)=\alpha$, implicit differentiation then
gives $t_c'\le0$, since $\partial_t\log p<0$. Both sides agree at
$\sqrt2$.

To prove $ct_c\ge2$, set $X_c=cT$, with density proportional to
$e^{-x}g(x/c)$. As $c$ grows, $X_c$ becomes stochastically smaller:
for $c_1<c_2$ the ratio of the $c_1$ density to the $c_2$ density is
proportional to

$$\sqrt{\frac{1-e^{-2x/c_2}}{1-e^{-2x/c_1}}},$$

which increases in $x$ because $a/(e^{ax}-1)$ decreases in $a>0$.
Also $X_c$ stochastically dominates $G\sim\mathrm{Gamma}(1/2,1)$
(unit rate), since its density relative to that of $G$ is proportional
to $\sqrt{x/(1-e^{-2x/c})}$, increasing in $x$.

- For $\sqrt2\le c\le2$, $p(c,2/c)\ge\tfrac12\Pr(X_2\ge2)
  =(1-\sqrt{1-e^{-2}})/2$. The equality follows from the
  $F_{2,2}$ upper tail $1/(1+q)$. This bound is at least $\alpha/2$.
- For $c\ge2$, $p(c,2/c)\ge\tfrac12\Pr(G\ge2)=\Phi(-2)$,
  which is at least $\alpha/4$.

The respective bounds dominate $h(c)$. Since $p$ decreases in $t$,
$t_c\ge2/c$ follows. Transforming back to $F$ preserves the threshold
ordering. Thus $q_c\ge q_M$, which proves the claimed hill-check inclusion,
including $H=0<K$ by its limiting value and the all-zero case by its
separate rule.

## Coverage and its scope

At the true mass, after whitening and splitting the $2M$-dimensional span
into fitted and residual directions, write the data as $(\mu+X,V)$. Given
the projected noise radius $r$, $(X,V)$ is uniform on its sphere. For
$M\ge2$, the fixed-$M$ hill check has rejection probability at most $h(M)$
even at nonzero $\mu$ and fixed $r$. The proof by shifting a ball inside
the distribution of $X$ is in [the shared-radius argument](e20_shared_radius.md).
Given $X,r$, the residual direction is uniform, so the fixed-$M$ Student
test has rejection probability at most $w(M)$, also for a one-sided or
degenerate score. The hill decision is determined by $X,r$. Hence the
probability of keeping the true mass under both fixed checks is at least
$(1-w(M))(1-h(M))=1-\alpha$. Including the Gaussian by a maximum
can only enlarge that set. The deterministic inclusion above transfers
the bound to $c$ without conditioning on the observed $c$.
At $r=0$ the true residual is zero. When the candidate span is a proper
projection of the raw whitened space, average over its radius conditional
on the raw radius. For $M\le1$ the adaptive rule always keeps the true mass.

Coverage quantifies a probability over directions at a fixed true mass.
It permits an empty set on some observations. It also permits many choices
of $c$, so it cannot force the chi-square CDF count. The guarantee here
uses exact pointwise curves; interpolation, probability cutoffs at machine
precision, and endpoints read off a finite grid require their own error
analysis. Independent heavy tails with a separate size per reading do
not in general give the spherical model used in this proof.

Deterministic checks against the probe and independent SciPy distribution
functions are in [the tests](../tests/test_e20_adaptive_coverage.py).
