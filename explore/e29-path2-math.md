# E29 · What forces the Layer 1 cost?

**Path 2 · Stage A · 15 December 2026, reviewed 16 December**

This is the mathematical specification for the original [Path 2 plan](e29-antigravity/README.md). The [Stage B section](#what-stage-b-has-to-preserve) lists the proof dependencies and the contracts to carry over from the [Lean baseline](https://github.com/canvalidk/VD-mass-estimator-lean/tree/1a981059a5cf3c6337d80931d13c17aaafee7cfd). The general refactor and its kernel audit are still to come.

On Monday two carts share acceleration $1$ and their measured net forces are $1,2$. On Tuesday the acceleration is again $1$ and the forces are $2,1$. In consistent units the unique exact mass splits are $(1,2)$ and $(2,1)$. Both days admit the total $3$ without correction. **Can the two fits belong to the same pair of carts?** The exact splits disagree. At unit precisions it costs exactly one unit to retain the labels and fit that total on both days (§9.2). One body presents the same problem. Its true acceleration can change between pushes. Its mass must agree.

For each trial $i$, declare the reading $z_i$, a precision $M_i$, the allowed signal space $W_i$ and the compatible subspace $S_i(\theta)\subseteq W_i$ at a persistent candidate $\theta$. Write $d_M$ for **squared** distance. The two results to derive are

$$
H(\theta)=\sum_i\big[d_{M_i}(z_i,S_i(\theta))-d_{M_i}(z_i,W_i)\big],
\qquad
L(y)=\min_{\theta:\ g(\theta)=y} H(\theta).
$$

**What can we minimise now?** At fixed $\theta$, each trial can choose its own signal. Fit those signals separately. Keep $\theta$ fixed when adding the costs. If every remaining cost depends only on $y=g(\theta)$, we can forget which $\theta$ achieved the minimum at $y$. A further labelled observation may need the full surface.

**What must survive?** A correction budget needs the absolute cost. Under the tests of §5, the winners of future experiments determine the cost up to one additive constant. The active count is separate information in either case.

**What is forced?** Section 2 assigns the last display its conditional charge in the declared metric, requires zero cost on compatible readings and uses one compatible proposal across all choices of last display. The proof determines both the proposal and the completed cost, even with unknown earlier charges. Applying the same requirements to each increment fixes the history. Newton supplies the compatible proposals and the physical meaning of the query in §§7–11.

**Read in order** · [Projection](#1-precision-and-compatible-corrections) · [One display](#2-changing-one-display) · [Uniqueness](#3-why-the-comparison-forces-the-cost) · [Pooling](#4-histories-and-correction-budgets) · [Reuse](#5-what-future-winners-determine) · [Assumptions](#6-assumption-audit) · [One body](#7-one-body) · [Independent bodies](#8-two-independent-bodies) · [Shared acceleration](#9-shared-acceleration) · [Opposite forces](#10-opposite-net-forces) · [Collision](#11-isolated-collision)

### Where the premises enter

- **Inputs** supply the apparatus, independent access to its displays, observed values, allowed directions, known error metrics, which signals are shared and which later experiments are available. Statistical independence of errors is a separate property. The declared quadratic charges can include correlations.
- **Newton** supplies the physical constraints given those declarations. We use positive, constant inertial masses for labelled bodies, net forces in a specified inertial frame and the composition law appropriate to the question. These physical commitments have to be stated even when a subspace calculation would work without them.
- **Measurement** specifies the meaning of a correction, the tests of a completed cost, the extension of a history and the answers a summary must preserve. Theorems below name the requirements they use. Mathematical tools such as compactness carry no additional mechanical content.

The [VD counterfactuals](https://github.com/canvalidk/VD-docs/blob/74034fca7ded397e03772944a4966674bf3c58d5/Newton-analysis/_note_why_mass_estimation/why_the_mass_entry_must_be_long_joint_measurement_d3.md#L277-L305) distinguish an independently measured display from its jointly corrected value. Changing one observation can move **both** fitted values. This motivates §2. It leaves the last charge and the requirement of a common proposal to be justified as measurement commitments.

For orientation, the standard calculations are [equality-constrained quadratic minimisation and one-dimensional convexity](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf) (Boyd and Vandenberghe, §§10.1.1 and 3.1), [total least squares](https://doi.org/10.1137/0717073) in the isotropic errors-in-variables example, and partial minimisation (infimal convolution for independent addition). For independent Gaussian trials with fixed, known covariances the resulting raw cost agrees with twice the negative log likelihood profiled over the trial signals, up to data-only terms. The extra question here is why *any* completed rule satisfying the comparisons has to give this answer. No distribution on the true signals, coverage level or choice among tied winners enters the proof.

## Part I · Measurement with linear constraints

## 1. Precision and compatible corrections

### 1.1 Projection and the two spaces

**Inputs.** Take a finite-dimensional real vector space $V$ and a symmetric positive-definite bilinear form $M$. Put $q_M(v)=M(v,v)$. For a linear subspace $S$, let

$$
b=\pi^M_S z,\qquad d_M(z,S)=q_M(z-b),\qquad b\in S,\quad M(z-b,S)=0.
$$

**Existence and uniqueness.** In any basis of $S$ with column map $J$, the Gram matrix $G=J^\top M J$ is positive definite since $J$ is injective. Thus $b=JG^{-1}J^\top Mz$ solves the normal equations. For $S=0$ take $b=0$. Expanding the square gives, for every $h\in S$,

$$
q_M(z-h)=d_M(z,S)+q_M(h-b).
\tag{1}
$$

This proves the unique fit, $0\le d_M(z,S)\le q_M(z)$, and $d_M(z,S)=0$ exactly on $S$. Adding an element of $S$ shifts the fit by that element and leaves the cost fixed. The displayed matrix formula also proves linearity of the fit.

**Parametric continuity.** In fixed bases, suppose $J_x$ has continuous entries and stays injective at every $x$. The entries of $G^{-1}$ are cofactors divided by the nonzero determinant. Thus the fit and cost vary continuously, including at an endpoint where the embedding still has full column rank. For example, the image of $u\mapsto xu$ on $\mathbb R$ collapses at zero, and the squared distance of $1$ to that image jumps from zero to one in unit precision.

**Measurement.** Suppose $S\subseteq W$ with $W$ fixed across candidates. Put $w=\pi_W^M z$. For $h\in S$, applying (1) in $W$ and then minimising over $S$ gives

$$
q_M(z-h)-d_M(z,W)=q_M(w-h),\qquad
d_M(z,S)-d_M(z,W)=d_M(w,S).
\tag{2}
$$

In particular the fit in $S$ is unchanged. Subtracting this floor is the declared convention for charging only within $W$. The reveal test concerns the full correction, so a reported increment must have this floor added back before testing it. Subtracting the minimum across candidates is a different operation (§5).

### 1.2 Residual coordinates and transport

**Covariance formula.** In coordinates let $M=\Sigma^{-1}$ for $\Sigma$ positive definite and $S=\ker N$ with $N$ of full row rank. For $v\ne0$, $N^\top v\ne0$, whence $R=N\Sigma N^\top$ is positive definite. Put $e=\Sigma N^\top R^{-1}Nz$. Then $Ne=Nz$ and $M(e,h)=(R^{-1}Nz)^\top Nh=0$ for $h\in S$. Therefore

$$
\pi^M_S z=z-e,\qquad d_M(z,S)=q_M(e)=(Nz)^\top R^{-1}(Nz).
\tag{3}
$$

For additional direction restrictions the kernel must represent the *whole* constraint. One may remove redundant equations first. The projection definition always applies.

**Transport.** Let $B:V\to V'$ be an invertible linear map, send $S,W$ to $BS,BW$, and take $q_{M'}(Bv)=\lambda q_M(v)$ with $\lambda>0$. Every candidate correction has exactly one counterpart, costing $\lambda$ times as much. Thus the fit maps to $Bb$ and both costs in (2) scale by $\lambda$. For $\lambda=1$ the covariance is $B\Sigma B^\top$. Multiplying the covariance by $s>0$ with no change of coordinates gives $\lambda=1/s$. Multiplying the reading by $r$ at fixed metric multiplies the fit by $r$ and the cost by $r^2$, by linearity. Invertibility gives a sufficient test for lossless changes of coordinates. Any proposed compression that discards a coordinate needs its own sufficiency proof.

## 2. Changing one display

### 2.1 What each opening order promises

**Inputs.** Fix $S,M$ for one candidate and one instrument. A block $A_i\le V$ consists of all changes of display $i$ that leave the other observed information fixed. Use a finite family $i=1,\ldots,k$. The comparison theorem will require that every $v$ has a decomposition $\sum_i v_i$ with $v_i\in A_i$. Neither orthogonality nor uniqueness of the decomposition is used.

**Measurement.** With $A$ revealed last, the declared final charge for residual $r$ is

$$
J_A(r)=q_M(r)-d_M(r,A)=q_M(\pi^M_A r).
$$

The second equality follows from (1) with $h=0$. Allowing the last block to vary freely leaves the earlier marginal cost $d_M(r,A)$. This depends only on the coset $r+A$. The final charge measures the remaining correction conditional on what was seen. Using a separate marginal squared error for the last sensor can give the wrong answer under correlation.

A completed rule $P:V\to\mathbb R$ and proposed fit $U:V\to S$ admit a **route** for $A$ if there is a real schedule $f_A(z,h)$, $h\in S$, satisfying

$$
\begin{aligned}
f_A(z+d,h)&=f_A(z,h) &&(d\in A),\\
P(z)&=f_A(z,U(z))+J_A(z-U(z))\\
&\le f_A(z,h)+J_A(z-h) &&(h\in S).
\end{aligned}
$$

For **BlockReveals**, require $P|_S=0$ and the existence of **one** $U$ admitting a route for every $A_i$. Schedules may differ, may depend on the fixed past, and have no sign, regularity or additive restrictions. The same $U(z)$ must work for every last display at that observation. Its value is unknown.

For raw displays, blindness says exactly that the schedule is a function of the visible readings and $h$. Set the last coordinate to zero to obtain this function. Conversely any such function is blind to changes of that coordinate. The order of quantifiers matters. Fix the instrument, candidate and past, choose the schedules once, then for each reading choose one proposal that works in **all** orders. Selecting one such proposal per reading gives the function $U$. Conversely evaluate $U$ at that reading. This is the bridge to the two- and three-display contracts in raw coordinates.

### 2.2 The entire comparison used below

**Route step.** At $z+d$ try the old $U(z)$. Subtract the equality at $z$. The earlier schedule cancels by blindness and the marginal term cancels by shift invariance. What remains is **BlockStep**

$$
P(z+d)-P(z)\le q_M(z+d-U(z))-q_M(z-U(z))
\quad (z\in V,\ d\in A_i,\ \text{every }i).
\tag{4}
$$

No minimum over the new mass or any other persistent parameter occurs here. Both the comparison and the route transport under §1.2 by sending each block to $BA_i$, taking $U'(Bz)=BU(z)$ and multiplying $P,f_A$ by $\lambda$ at corresponding arguments. The inverse transports them back.

**Why one proposal matters.** In two scalar channels with $S=\{(u,u)\}$ and unit precision, $P\equiv0$ satisfies the two separate comparisons by choosing $u$ equal to whichever old channel will change. Even the original routes can agree on a wrong cost if their fits may differ. Give the earlier squared correction weight $1/3$ and the last weight $1$. Completing the square in $(x-u)^2/3+(y-u)^2$ gives fit $(x+3y)/4$ and value $(x-y)^2/4$. Reversing the order gives the same value and fit $(3x+y)/4$. At $(1,0)$ the fits are $1/4,3/4$ and the usual cost is $1/2$. The shared fit rules out both failures. Blindness also matters. Without it, $f_A(z,h)=q_M(h)-J_A(z-h)$ makes every completed bill $q_M(h)$, so $U=0$ and $P=0$ work even on incompatible data. If the last charge itself were left free, all charges could be zero.

This is the fixed-instrument obstruction. Varying the instrument to remove the common-fit requirement is a separate question.

## 3. Why the comparison forces the cost

### 3.1 Zero-sum supports

**Lemma.** Suppose $F:\mathbb R^k\to\mathbb R$ has at every $x$ a choice of slopes $a_i$ with $\sum_i a_i=0$ and

$$
F(x+h e_i)\ge F(x)+h a_i\quad\text{for every }i\text{ and every real }h.
$$

Then $F(a\mathbf1)=F(b\mathbf1)$ for all real $a,b$. In dimension zero there is one point. In dimension one the slope is zero and the two directions give equality. Let $k\ge2$.

**A finite upper bound.** Each coordinate slice lies below its chords. Apply the two support inequalities at an interior point and average with the weights giving that point. The linear terms cancel.

Fix $a,b$, set $L=1+(k-1)|b-a|$ and $f(s)=F(b\mathbf1+s)$. Let $D$ be the maximum of $f$ on $\{-L,0,L\}^k$ and $C=(D-f(0))/L\ge0$. Then

$$
f(s)\le f(0)+C\sum_i|s_i|\qquad (|s_i|\le L).
$$

At the origin this is equality. At every other grid point the sum is at least $L$, so the right side is at least $D$. For a nongrid coordinate interpolate between $-L$ and $0$ or between $0$ and $L$, whichever contains that coordinate. The right side is affine on this interval and the left side lies below its chord. Induction on the number of nongrid coordinates proves the bound on the entire box.

For $\varepsilon>0$, completing the square yields $C|u|\le\varepsilon/k+Bu^2$ with $B=kC^2/(4\varepsilon)$. Hence throughout the box

$$
F(b\mathbf1+s)\le F(b\mathbf1)+\varepsilon+B\|s\|_2^2.
\tag{5}
$$

This uses only finitely many actual values of $F$. There is no global bound.

**Propagation.** For an integer $n>0$ put $r=(b-a)/n$. At each step average over the $k$ possible moves $x\mapsto x+kr e_j$. The average next value is at least the current value since the slopes sum to zero. Starting at $a\mathbf1$, after $\ell$ moves write the point as $(a+\ell r)\mathbf1+s$. The next offset is

$$
s^{(j)}=s+r(k e_j-\mathbf1),\qquad
\frac1k\sum_j\|s^{(j)}\|_2^2=\|s\|_2^2+k(k-1)r^2.
$$

The mean increment of the offset is zero, so the cross term vanishes for **any** $s$. Every increment has squared length $[(k-1)^2+k-1]r^2$. Starting at zero, each coordinate of the offset has magnitude at most $\ell(k-1)|r|$ after $\ell$ moves. At depth $n$ this bound is $(k-1)|b-a|<L$, exactly why we chose the box before varying $n$.

For a proof by finite induction, at depth $\ell$ bound the current value above by

$$
F(b\mathbf1)+\varepsilon+B\big(\|s\|_2^2+(n-\ell)k(k-1)r^2\big).
$$

The terminal case is (5). The induction step averages the $k$ child bounds and uses the second-moment identity. At the root this gives

$$
F(a\mathbf1)\le F(b\mathbf1)+\varepsilon+B k(k-1)(b-a)^2/n.
$$

First send $n$ to infinity with $\varepsilon$ fixed. The box and $B$ are independent of $n$. Then send $\varepsilon$ to zero and exchange $a,b$ for the reverse inequality. This proves the lemma with only finite averaging and no continuity assumption on $F$.

### 3.2 Block theorem

**Measurement.** Assume the blocks span $V$, $P|_S=0$ and (4) for one $U:V\to S$. Then

$$
P(z)=d_M(z,S),\qquad U(z)=\pi^M_S z\quad\text{at every }z.
\tag{6}
$$

**Cost.** Fix $z$, set $b=\pi^M_S z$ and decompose the residual $z-b=\sum_i p_i$ with $p_i\in A_i$. Hold $b$ fixed while varying the amounts of each residual. Define

$$
w(x)=b+\sum_i x_i p_i,\qquad F(x)=q_M(w(x)-b)-P(w(x)).
$$

In the difference $F(x+h e_i)-F(x)$, (4) cancels the quadratic step and leaves the lower bound $2h M(U(w(x))-b,p_i)$. At each $x$ the associated slopes sum to $2M(U(w(x))-b,z-b)=0$ by normality. Thus §3.1 gives $F(\mathbf1)=F(0)=0$. This proves the cost identity without assuming that the proposal minimises the full square.

**Proposal (PrecisionSlope).** Now fix any proposal $u\in S$ passing (4) at $z$. For any $d$ and real $h$, (1) or direct expansion against any $v\in S$ gives

$$
d_M(z+hd,S)\ge d_M(z,S)+2hM(z-b,d).
$$

Indeed the remaining term for $v$ is $q_M(b+hd-v)\ge0$. Combine with (4) for $d\in A_i$ to obtain $2h M(u-b,d)\le h^2 q_M(d)$. For $d\ne0$ substitute $h=M(u-b,d)/q_M(d)$ to force $M(u-b,d)=0$. The zero direction is automatic. The blocks span, so in particular $q_M(u-b)=0$, giving $u=b$. This argument works pointwise even if the touching proposal comes from a different witnessing schedule.

**Converse and reached schedules.** For any block take $f_A(z,h)=d_M(z-h,A)$. Shift invariance gives blindness and adding $J_A$ restores exactly $q_M(z-h)$. Equation (1) supplies the common minimum and (6) supplies (4) by trying the old minimiser. Therefore, under span,

$$
\text{BlockReveals}(P)\iff
[P|_S=0\ \land\ \exists U:V\to S,\ \text{BlockStep}(P,U)]
\iff P=d_M(\,\cdot\,,S).
$$

**Recovery at a single reading.** Once the cost is known, take any $z$, one $u\in S$ and numbers $c_i$ such that, for every $i$,

$$
P(z)=c_i+J_{A_i}(z-u),\qquad
P(z+d)\le c_i+J_{A_i}(z+d-u)\quad(d\in A_i).
$$

Subtract to obtain (4) at this $z$ for the same $u$ in every direction tested. The proposal argument gives $u=\pi_S^M z$. The equalities then give $c_i=d_M(z-u,A_i)$ for every $i$. This includes every set of earlier charges reached by the joint fit, even if the witness was chosen only at this reading. Raising a canonical schedule at an unreached pair $(z+A_i,h)$ preserves blindness, dominance and attainment, so the claim concerns reached values.

**Nonnegativity follows even off the fitted proposals.** Fix any $z,h$ and take $d=-\pi_A^M(z-h)$. Now $J_A(z+d-h)=0$. Blindness and the upper bound on the completed charge give

$$
f_A(z,h)=f_A(z+d,h)\ge P(z+d)=d_M(z+d,S)\ge0.
$$

For a single route the same argument proves that $P\ge0$ implies $f_A\ge0$. The converse follows from attainment and $J_A\ge0$. Neither sign follows from a route alone. For example, take $S=\{0\}$, $A=V$ and $f_A=-1$. Then $P(z)=q_M(z)-1$. The anchored spanning family establishes (6) first and thereby recovers both signs.

**Which part needs span?** The cost proof needs only $S^{\perp_M}\subseteq\sum_i A_i$, since only residuals are decomposed. Once the cost is known, fit recovery needs $S\cap(\sum_i A_i)^{\perp_M}=\{0\}$. Together these two conditions are equivalent to full span. Indeed any vector perpendicular to all blocks then belongs to $S$ and hence is zero. This separates the two uses of the hypothesis.

**An invisible direction.** For a converse, let $B$ be any subspace perpendicular to all tested blocks. Use $f_A(z,h)=d_M(z-h,A+B)$, which is blind to $A$. Orthogonality of $A,B$ makes the completed bill for $h$ equal to $d_M(z-h,B)$, since adding $J_A$ restores the squared $A$ component. Minimising over $h\in S$ gives $P(z)=d_M(z,S+B)$. Choose as $U(z)$ any $S$ component of a decomposition of $\pi^M_{S+B}z$ into $S+B$. This attains every route and $P$ vanishes on $S$. If a missed direction lies outside $S$, take $B$ its span and the cost is wrong on that direction. If a missed nonzero direction lies in $S$, take its span instead. The cost is right but adding that direction to $U(z)$ gives another common proposal. Thus the two uses of span are genuine.

### 3.3 Independent products

**Inputs and measurement.** In $V_1\times V_2$ suppose the compatible choices form $S_1\times S_2$ and the precision is the direct sum, so $q(z_1,z_2)=q_1(z_1)+q_2(z_2)$. Applying (1) in each factor gives the pair of fits and the sum of costs. The same identity holds for product signal spaces and their floors. With two displays on each side, grouping like displays into two blocks or opening all four individually gives spanning families. By (6) both route specifications force that same sum. No grouping invariance axiom is needed. A shared latent signal can destroy the product of choices even under diagonal precision. Correlation between the two instruments can destroy the direct sum even when the choices factor.

## 4. Histories and correction budgets

### 4.1 Why the charges add

**Measurement.** Write $I$ for a trial design, $z$ for its observation and $\theta$ for what persists. Suppose a row test $\mathcal R_{I,\theta}(P)$ holds exactly for the function $z\mapsto k_I(z,\theta)$. A history rule $C$ is admissible if

1. $C(\varnothing,\theta)=0$ for every $\theta$.
2. For **each** past list $A$, design $I$ and candidate $\theta$, the test holds for the whole function $z\mapsto C(A\mathbin{+\!\!+}[(I,z)],\theta)-C(A,\theta)$. Here $+\!\!+$ denotes concatenation.

In our application test $P+d_{M_I}(\,\cdot\,,W_I)$ by BlockReveals at $S_I(\theta)$. Sections 1–3 give exactly $k_I(z,\theta)=d_{M_I}(z,S_I(\theta))-d_{M_I}(z,W_I)$. A schedule can use the entire past, yet its completed increment is already determined.

**History lemma.** Admissibility is equivalent to
$C(A,\theta)=H_A(\theta)=\sum_{(I,z)\in A} k_I(z,\theta)$, counting occurrences. Indeed the empty value agrees, and appending the last reading adds precisely its tested value. Induction by removing the last reading proves uniqueness. The sum has exactly these increments and empty value, proving existence. Thus concatenation adds functions, permutation preserves them and a row with identically zero cost is neutral. In particular the all-zero reading is neutral. The premise here concerns the *increment after every past*. Requiring the test only on singleton lists leaves longer lists undetermined.

### 4.2 The cost of persistence

**Measurement.** Write $\ell(H)=\min H$ and $\mathcal M(H)=\operatorname{argmin}H$ whenever the minimum exists. On a nonempty compact domain with continuous costs $H_A,H_B$,

$$
\ell(H_A+H_B)\ge\ell(H_A)+\ell(H_B),
\qquad
\text{equality}\iff\mathcal M(H_A)\cap\mathcal M(H_B)\ne\varnothing.
\tag{7}
$$

At a minimiser of the sum, its excess over the right side is the sum of two nonnegative excesses. It vanishes exactly when both vanish. Conversely any common minimiser attains the lower bound. Only attainment of the three minima is needed. Apply the same proof on a fibre of a query to test whether minimising separately loses the requirement of one common split.

### 4.3 From trial choices to a budget

**Inputs and measurement.** A row occurrence $i$ at $\theta$ permits choices $u_i$ with charge $c_i(\theta,u_i)$ attaining least value $k_i(\theta)$. The permitted set can depend on the row and candidate. In (2) choose $h_i\in S_i(\theta)$ and use $q_{M_i}(\pi^{M_i}_{W_i}z_i-h_i)$. Use the full product of the trial choices at fixed $\theta$. If trials share another unknown, retain it in $\theta$ or model the trials as one block before applying this assertion.

Let $\mathcal A_A(\theta)$ be the attainable charges. For the empty history it is $\{0\}$. Appending row $i$ gives the set of all $a+c_i(\theta,u)$ with $a\in\mathcal A_A(\theta)$ and $u$ permitted. Its least element is $H_{A+i}(\theta)$ by induction. Every term is bounded below by its row minimum, and choosing all minimisers attains the bound. Repeated readings still have separate choices.

Fix a query $g:X\to Y$ of the persistent candidate. Suppose each fibre $X_y=g^{-1}\{y\}$ is nonempty and $H=H_A$ attains a minimum on it. Write $L(y)=\min_{X_y}H$, the **profile**. The budget theorem says that a real function $P$ equals $L$ exactly when, for every $y$ and every real $b$,

$$
P(y)\le b
\iff
\exists\theta\in X_y,\ \exists a\in\mathcal A_A(\theta),\quad a\le b.
\tag{8}
$$

Indeed any witness bounds $L(y)$ from above by $b$. A minimising candidate and its row fits realise the charge $L(y)$ itself. Thus (8) says $P(y)$ and $L(y)$ give identical comparisons with every real threshold. Trying both thresholds proves equality. Even before introducing $L$, (8) at $b=P(y)$ yields an actual charge at most $P(y)$, and using that charge as the next threshold forces equality. This is why attainment matters. A bare infimum can be below every attainable cost.

Fibre attainment alone gives $\mathcal M(L)=g(\mathcal M(H))$, even when both sets are empty. A minimiser upstairs wins on its fibre and against every other fibre. Conversely lift a winning query to any minimiser on its fibre. That candidate beats or ties every candidate upstairs. When a global minimum exists, $\ell(L)=\ell(H)$.

For any further cost $R$ depending only on the query, every candidate on a given fibre pays the same extra amount. Consequently

$$
\operatorname{profile}_g(H+R\circ g)=\operatorname{profile}_g(H)+R.
$$

This is the reason a profile can be reused. In §9.2 a new labelled trial gives different charges to two splits on the same fibre, and even the old absolute profile is insufficient.

### 4.4 Regrouping independent queries

Let $\star$ be an associative, surjective binary operation on a set. For real bounded-below costs define $(A\Box B)(y)=\inf_{u\star v=y}(A(u)+B(v))$. Surjectivity ensures nonempty fibres and the lower bounds ensure finite infima. For any $y$, each bracketing of $A\Box B\Box C$ is the infimum of $A(u)+B(v)+C(w)$ over the same triples with $(u\star v)\star w=y$. Indeed a lower bound for all triple values bounds each inner infimum after adding the outer cost, and conversely a lower bound for the outer infimum bounds every triple. Associativity identifies the two triple constraints. If $\star$ is commutative, swapping the coordinates proves commutativity of $\Box$. No convexity is required. With attained minima this is the profile of an independent sum.

## 5. What future winners determine

### 5.1 A winner test that allows ties

**Inputs.** Take a nonempty compact space $X$, a continuous surjection $g:X\to Y$ and a family $\mathcal R$ of permitted continuous future costs on $Y$. For every target $y$ it contains $\lambda q_y$ for all real $\lambda\ge0$, where $q_y\ge0$ is continuous and vanishes exactly at $y$. Section 7.3 constructs these costs from scalar readings.

The target is compact as a continuous image. It is Hausdorff here because for $y\ne z$, the function $q_y$ separates the two points by the open sets where its value is below or above $q_y(z)/2$. A standalone profile lemma without probes can take Hausdorff separation as a hypothesis.

**Measurement.** Let $H:X\to\mathbb R$ and the proposed summary $P:Y\to\mathbb R$ have closed sublevels (lower semicontinuity). The histories below are continuous. Each fibre is nonempty and compact. Such costs attain minima on nonempty compact sets, by intersecting nested nonempty closed sublevels approaching the infimum. Unboundedness below would similarly give a point below every negative integer. Adding a continuous test preserves lower semicontinuity. The profile $L$ has closed sublevels because $\{L\le b\}=g(\{H\le b\})$ is compact in a Hausdorff space.

**SharesWinner** asks that for every $R\in\mathcal R$ some $\theta$ minimising $H+R\circ g$ have $g(\theta)$ minimising $P+R$. By §4.3 this asks for just one common minimiser of $L+R$ and $P+R$ each time. The common choice can change with $R$.

**Winner theorem.** Under these hypotheses,

$$
\begin{aligned}
\text{SharesWinner}
&\iff P-\ell(P)=L-\ell(H),\\
P=L
&\iff \text{SharesWinner and }\ell(P)=\ell(H).
\end{aligned}
\tag{9}
$$

In the second equivalence the closed-sublevel condition can be included on the right for an arbitrary proposed $P$, since the true profile has it. The reverse direction of the first line follows because a constant shift preserves the entire set of minimisers. We prove the forward direction in two steps.

### 5.2 Common supports fix the increase in the minimum

For a fixed target write $q=q_y$ and $D_A(t)=\min_v[A(v)+tq(v)]$ for $A=P,L$. At each $t\ge0$ take a common winner $v_t$ and put $s_t=q(v_t)$. Trying it at $u$ gives both functions the same supporting line slope,

$$
D_A(u)\le D_A(t)+(u-t)s_t.
$$

For $u>t$ the increment lies between $(u-t)s_u$ and $(u-t)s_t$, by reversing the trial. Thus $s_t\ge s_u$. Subdivide $[0,T]$ into $n$ equal pieces, keeping the two endpoint choices fixed. On each piece the difference of the two increments in absolute value is at most the width of this common interval. Summing, the widths telescope to $T(s_0-s_T)/n$. Letting $n$ grow proves

$$
D_P(T)-D_P(0)=D_L(T)-D_L(0).
$$

This is the common-support lemma. Ties and jumps of the selected winner require no differentiation.

### 5.3 Amplification reads a target value

**Probe bound.** On a compact domain take a real lower semicontinuous $A$ and a continuous $q\ge0$ with nonempty zero set $Z$. Then

$$
\sup_{t\ge0}\min(A+tq)=\lim_{t\to\infty}\min(A+tq)=\min_{Z} A .
\tag{10}
$$

Trying a cheapest point of $Z$ gives the upper bound. For any $b<\min_Z A$, the compact set $\{A\le b\}$ misses $Z$. If nonempty, $q$ has a strictly positive minimum $\eta$ there. Choose $t$ with $\ell(A)+t\eta>b$. Elsewhere $A>b$ already. The attained minimum is then above $b$. Since $q\ge0$, the minimum can only increase with $t$. This proves both equalities in (10). The supremum formulation needs only one finite strength for each strict lower threshold.

Apply (10) with $Z=\{y\}$ to both sides of §5.2. The equality becomes $P(y)-\ell(P)=L(y)-\ell(L)$, proving (9). Equivalently apply (10) upstairs with $q_y\circ g$ vanishing on the whole fibre. For the identity query it directly recovers the original curve up to a constant. Matching the level or preserving all budgets gives absolute equality. The level is always the **joint** minimum.

**Reparametrisation.** For a homeomorphism $e:Y\to Y'$ take $g'=e\circ g$, $P'=P\circ e^{-1}$ and $R'=R\circ e^{-1}$. Every split cost is unchanged, winners downstairs are carried by $e$, and $L'=L\circ e^{-1}$ because the fibres agree. Closed sublevels, absolute levels and budget answers transport. If the change of readings gives exactly the new probe family in both directions, the universal winner tests are equivalent as well. For comparing two histories after labelled updates, also require a bijection of those extra readings preserving their costs at corresponding splits. Apply the same argument after each update. In §§8 and 10 inversion and a swap of both scalar channels and their variances implement the involution.

### 5.4 Exact histories and moving competitors

A sequence $H_n$ **sharpens** at $\theta_*$ if each cost is nonnegative, $H_n(\theta_*)=0$, and for every neighbourhood $U$ of $\theta_*$ and every finite $b$, eventually $H_n(\theta)>b$ for **all** $\theta\notin U$. This includes competitors depending on $n$. Replacing $>$ by $\ge$ gives the same condition by increasing $b$. The proofs work with “eventually” along any filter.

If $H_n\ge t_n D$ with $t_n\to+\infty$ and continuous $D$ strictly positive away from $\theta_*$ on a compact domain, the away condition follows by minimising $D$ outside an open neighbourhood contained in $U$. The empty complement is immediate. On a space with closed singletons, sharpening implies divergence at each fixed wrong point by taking its complement as a neighbourhood.

For a continuous surjection $g$, sharpening passes to the profile at $g(\theta_*)$. Pull a neighbourhood back along $g$. Every point on any excluded fibre is then excluded upstairs. For an infimum use a bound $b+1$ upstairs to conclude $>b$ downstairs. Nonnegativity and zero follow at once by trying the truth. If two independent costs sharpen separately, their sum sharpens on the product since any neighbourhood of the true pair contains a product of neighbourhoods and leaving that product costs at least one diverging term. This proves sharpening under composition. Converses below need specific wrong candidates detectable by the query. None of these implications turns a sequence of noisy observations into exact ones.

## 6. Assumption audit

The table identifies which step uses each requirement and where a weaker premise suffices. **Inputs** and **measurement** account for Part I. **Newton** first enters the actual constraint and query choices in Part II. We work throughout with ordinary finite sums, real charges and classical real analysis.

| Source and premise | Use in the proof | Boundary of the claim |
| --- | --- | --- |
| Inputs · finite-dimensional real coordinates and positive-definite quadratic precision | §1 normal equations, orthogonality, strict fit, §3 cancellation of squared steps | Finite dimension is the chosen scope for existence and continuity. The support lemma itself only needs finitely many directions. A null direction can make the fit nonunique. |
| Inputs · $S$ linear, $W$ fixed and containing it | §1 normality, translation in a subspace, projection through $W$ | $W$ is needed only for the declared floor. A varying floor can change winners. The fixed-cost theorem takes $S$ alone. |
| Inputs · full row rank of $N$ or injective columns of $J_x$ | §1.2 inverse of residual covariance or §1.1 continuous inverse of the Gram matrix | Alternative representations. Neither representation is a separate premise of (6). Continuity needs continuous entries in the chosen embedding. |
| Inputs · invertible change of readings, corresponding spaces and metric up to positive scale | §1.2 and §2 transport in both directions | The definition of transport fixes the new metric. Preserving the per-channel variances alone can lose correlations. |
| Inputs · finitely many blocks spanning the observation space | §3.1 finite averaging, §3.2 decomposition and identification of the fit | A block can overlap another. §3.2 constructs the two failures of incomplete span. |
| Measurement · $P$ finite, zero on compatible data | §3 finite chords and the starting value $F(0)=0$ | Adding a common constant to $P$ and each schedule passes the unanchored routes. |
| Measurement · a compatible proposal at each reading, shared by all blocks and all replacement comparisons | §3 cancellation by normality | §2.2 gives separate-proposal failures. The **existence** of a common proposal is assumed. Its value and uniqueness are derived. |
| Measurement · blind earlier schedule, declared conditional last charge, attainment and comparison against all proposals | §2.2 gives (4) by trying the old proposal for every changed reading | These are the route interpretation. For the direct theorem take (4) alone with its anchor and common proposal. Imposing both formulations would duplicate a premise. |
| Inputs · product choices and direct-sum precision between independent blocks | §3.3 separates one simultaneous observation | With a shared coordinate the product fails. With cross terms, minimising two separate bills need not minimise the joint bill. |
| Measurement · zero empty cost and a valid increment after every past | §4.1 fixes the sum in a common unit | Without the empty value any fixed function of the candidate can be added. Permutation invariance, zero neutrality and additivity are consequences. |
| Inputs and measurement · independent choice per occurrence at fixed candidate, attained row minima | §4.3 constructs a correction at the threshold | Shared unknowns must be retained. With possible charges $(0,1]$ the infimum zero is infeasible. |
| Measurement · a fixed query and answers at every budget | §4.3 identifies the absolute profile, including equality at the threshold | Nonempty fibres with attained minima suffice. Compact fibres and continuous cost provide one proof of attainment. No winner agreement is needed here. |
| Mathematical domain · actual minima for (7), associative onto operation and bounded-below inputs for §4.4 | Equality witness and finite nested infima respectively | Compactness and continuity suffice for (7). Associativity concerns only operations with the same triple constraint. |
| Mathematical domain · nonempty compact source, continuous onto query and closed sublevels of the full cost | §§5.1–5.3 give minima, closed profile sublevels and the amplification bound | The probes separate points of the target. In the physical instances the full cost is continuous. Section 4.3 only needs attained minima on nonempty fibres. |
| Measurement · closed sublevels of the proposed summary | §5.3 excludes a low-cost sequence approaching the target without the target itself | See the missing-point example below. Continuity of $P$ is stronger than needed for (9). |
| Inputs and measurement · a common winner for each test, continuous probes with a unique zero at each target, all nonnegative strengths | §5.2 controls increments over every subdivision, §5.3 recovers the value at each target | The strength range and separation are properties to check for an apparatus. Equality of whole winner sets need never be assumed. |
| Measurement · one absolute anchor for winner reuse | §5.1 removes the remaining constant | Alternatively require (8). A winner cannot detect a constant. |
| Inputs · homeomorphism of query coordinates and matching future test families | §5.3 transports the universal quantifier in both directions | A single matched test establishes only the corresponding implication. |
| Measurement · nonnegative exact costs, zero at truth and uniform exclusion away from it | §5.4 preserves the exact-data property under independent sums and continuous queries | Nonnegativity prevents cancellation. A moving split can evade a merely pointwise bound. The converse tests in Part II depend on the physical map and the stated row class. |

**Two checks on (9).** On $[0,1]$ take $H(x)=1-|x-1/2|$, the identity query and probes $\lambda(x-y)^2$. No probe makes $1/2$ a minimum. At two sufficiently close symmetric neighbours the average cost changes by $-h+\lambda h^2<0$. Raising $H(1/2)$ alone therefore preserves every winner and level, while violating closed sublevels. To see the role of strength, restrict the same probe family to $0\le\lambda\le B$. The two costs $(2B+1)x$ and $(2B+2)x$ always have the unique winner zero after a probe, since its derivative is bounded below by $-2B$. Their rises differ. These examples delimit the general theorem. A particular physical family may permit more economical tests.

**No double counting.** The earlier schedule has no imposed sign (§3.2). The absolute floor, the absolute level of a profile and the count of active components are three different quantities. The first is a directional reporting convention, the second is fixed by a budget or a level anchor, and the third is extra information for downstream calibration. The single-trial rule makes no assertion about which of the compatible physical models should be used.

## Part II · Newtonian experiments

Take $E$ to be a finite-dimensional real inner-product space, with physical readings in consistent numerical units. The table and proofs below treat $0,\infty$ as boundary candidates of the closed positive parameter arc. They do not assert the existence of a physical body of zero or infinite mass. In Gram recovery by probing one direction, take $\dim E\ge1$ or permit an added scalar trial. In dimension zero all historical Gram entries are zero.

| Experiment | Fixed over the history | Free in a trial | Scalar question |
| --- | --- | --- | --- |
| One body | $m$ | Acceleration in $D_i$ | $m$ |
| Independent histories | $x,y$ | Separate accelerations | Total or reduced mass |
| Shared acceleration | $x,y$ | One common acceleration | $x+y$ |
| Opposite net forces | $p=1/m_1,q=1/m_2$ | One true force | $(p+q)^{-1}$ |
| Isolated collision | Identifiable ratio $r=m_1/m_2$ | First acceleration | $r$ |

The graph and the next observation together decide what must be kept. Counting bodies alone cannot select a rule.

## 7. One body

### 7.1 Row cost at a specified mass

**Newton and inputs.** The body has a finite positive mass $m$. The two displays give net force $F$ and acceleration $a$ in a common inertial frame. A true acceleration $u$ belongs to the declared subspace $D\le E$ and supplies **both** entries of a compatible pair. Set

$$
z=(F,a),\qquad S(m)=\{(mu,u):u\in D\},\qquad W=D\times D.
$$

For exact inversion first check $a\in D$. If $a=0$, the force must vanish and then every positive mass works. If $a\ne0$, a solution exists exactly when $F$ is a positive multiple of $a$. Two solutions would give $(m-m')a=0$, hence coincide. Every remaining case has no solution. With unrestricted motion in dimension $d$, once a nonzero $a$ is fixed, the $d-1$ transverse components of $F$ must vanish before the longitudinal component can give a positive mass.

**What requires reconciliation.** Two independently obtained observations can miss that ray. Applying exact inversion to the measured values would then give no mass. Replacing both displays upstream by a compatible pair would also change the meaning of a [predictive use](../docs/motivation/why_reconciliation_cannot_be_upstream_of_E10.md) that needs the force before observing the trajectory, or the acceleration before observing the force. Keep the measurements available and form the joint fit inside the mass calculation. This argument specifies the problem. It does not select a charge.

**Measurement.** Let $M$ be the declared positive-definite precision on $E^2$. At fixed mass the unique cheapest corrected pair is $\pi^M_{S(m)}z$. For $D=E$, the map $N=[I,-mI]$ is onto and has kernel $S(m)$. With $\Sigma=M^{-1}$ in coordinates, the residual formula for the full cost gives

$$
d_M(z,S(m))=(F-ma)^\top
  \big(\Sigma_{FF}-m\Sigma_{Fa}-m\Sigma_{aF}+m^2\Sigma_{aa}\big)^{-1}(F-ma).
$$

In the unrestricted case with independent isotropic errors of positive component variances $v_F,v_a$, write $V_m=v_F+m^2v_a$ and $b=(m v_a F+v_Fa)/V_m$. Matching the quadratic, linear and constant terms in $u$ gives

$$
\frac{\lVert F-mu\rVert^2}{v_F}+\frac{\lVert a-u\rVert^2}{v_a}
=\frac{\lVert F-ma\rVert^2}{V_m}
+\frac{V_m}{v_Fv_a}\lVert u-b\rVert^2.
$$

Thus $(mb,b)$ is the unique fitted pair. For $(4,2)$ at $m=1$ with unit variances, it is $(3,3)$ and the cost is $2$. Change the force alone to $3$. Keeping the fitted pair would cost $1$, whereas refitting costs $1/2$.

**Why must a rule charge the minimum?** Use the two spanning blocks $E\times\{0\}$ and $\{0\}\times E$. Revealing the changed display last and keeping the old proposal gives the block comparison for that display. Given zero on compatible data and a common proposal, the block theorem forces the full cost above, the projected pair, and the earlier charges at reached fits. A schedule blind to $E\times\{0\}$ can depend on the reading only through $a$, since any two forces at fixed $a$ differ in this block. The other route interchanges the displays. Conversely the marginal and conditional charges realise both routes. This applies to arbitrary $D,M$ and requires no assumption on the sign of the earlier schedules (§3.2).

**Inputs and measurement.** Declare the direction convention separately. Set $p=\pi^M_W z$ and $f(z)=d_M(z,W)$. For any $h\in S(m)\subseteq W$, orthogonality gives $q_M(z-h)=f(z)+q_M(p-h)$. Hence the reported row is

$$
k(m)=d_M(z,S(m))-f(z)=d_M(p,S(m)).
$$

It vanishes precisely when $p\in S(m)$. A measurement outside the allowed plane can therefore have zero reported cost. The full cost still records the discrepancy.

### 7.2 One history, one mass

**Newton and measurement.** Allow a fresh acceleration, precision and direction space on each trial. At every fixed past, require the two routes for the next increment **with the new row's floor restored**. The row result then forces the increment to equal $k_i(m)$ for that instrument. The history lemma, starting at zero, yields exactly

$$
K(m)=\sum_i k_i(m).
$$

The mass is the same in every summand. Permutations preserve the sum and a measured $(0,0)$ adds zero since every graph contains the origin.

This also resolves the [stationary book example](../docs/motivation/why_mass_cannot_be_undefined_2026-09-29.md) at the level of evidence. If a density experiment already supplies a cost $B(m)$ for this body and the two routes admit additive pooling, a measured zero pair leaves $B(m)+0=B(m)$. An absorbing failure value would erase the density result. An identity value has exactly the effect of this zero curve. Exact inversion at the zero pair still admits every positive mass. No preferred mass or new calibration rule follows from the null observation.

**Endpoints.** In fixed numerical units put $c(x)=1/(1+x)$ on $\mathrm{Arc}=[0,\infty]$, with $c(\infty)=0$. This coordinate identifies the arc with a closed interval. Replace the graph by the range of

$$
J_x:D\longrightarrow E^2,\qquad v\longmapsto ((1-c(x))v,c(x)v).
$$

The components sum to $v$, proving injectivity everywhere. At finite $x$ take $u=c(x)v$ to recover the original graph. At $0$ the range is $\{0\}\times D$, at $\infty$ it is $D\times\{0\}$. Thus in the unrestricted isotropic case we pay $\lVert F\rVert^2/v_F$ at zero and $\lVert a\rVert^2/v_a$ at infinity. In general the continuous injective family lemma gives continuity of the cost, including both endpoints. Take a finite sum and use density of $(0,\infty)$ to obtain the unique continuous extension. Trying $h=0$ bounds each row above by $q_M(p)$ and below we have zero. Compactness gives a minimum. The endpoints are limiting candidates. For unit variances $(0,1)$ favours zero, $(1,0)$ favours infinity, and together they tie every candidate.

**Persistence (I15).** With unit variances $(4,2)$ and $(2,4)$ each cost zero at their respective best masses $2$ and $1/2$. For one body we obtain

$$
K(m)=\frac{(4-2m)^2+(2-4m)^2}{1+m^2}
=4+\frac{16(m-1)^2}{1+m^2}.
$$

The joint minimum is $4$ at $1$. More generally the persistence lemma gives $\min(K_1+K_2)=\min K_1+\min K_2$ exactly when there is a common winning mass, since at a joint minimiser both individual excesses must vanish for equality. This includes ties. Put the two trials on a horizontal track with unit isotropic errors and add a vertical force component $1$ to the first. At mass $1$ the full correction is $5$, the reported cost is $5-1=4$, and the rise is $4-\min K=0$. A reported budget of $3$ still fails.

**Changes of coordinates.** Transport $z$, the graph, $W$, the blocks and the full covariance together, sending $\Sigma$ to $T\Sigma T^\top$ under the invertible map $T$. The projection and transport results apply to both terms of $k$. The following maps carry one graph onto the other by substitution.

- $(F,a)\mapsto (sF,ra)$ with $s,r>0$ sends $m$ to $sm/r$ and $u$ to $ru$.
- $(F,a)\mapsto (BF,Ba)$ with a linear isomorphism $B$ sends $D$ to $BD$
  and leaves $m$ unchanged. Each row may have its own frame change.
- $(F,a)\mapsto(a,F)$ sends $m$ to $1/m$ and $u$ to $mu$, exchanging the
  two limiting subspaces.

The row equalities sum and extend by continuity. Independently, multiplying all covariances by $s>0$ divides all costs, including floors, by $s$ and preserves the fits.

### 7.3 Reusing the curve and excluding wrong masses

**Measurement (I7).** The query is $g=\mathrm{id}$, so every fibre is a singleton and the profile of $K$ is $K$. Ask that a real summary $P$ with closed sublevel sets share at least one winner with $K$ after adding the same arbitrary scalar row to both. The test includes, for each $y$ on the arc, the unit-variance readings $\sqrt{\lambda}(1-c(y),c(y))$ of all strengths $\lambda\ge0$. Their costs at $x$ are

$$
\lambda\frac{(c(x)-c(y))^2}{c(x)^2+(1-c(x))^2}.
$$

Substitute into the row formula and extend to infinity. The coefficient of $\lambda$ is continuous, nonnegative and vanishes only at $y$, since $c$ is injective. Thus these physical rows realise the probes of the winner theorem. Every other scalar row with positive variances is continuous by §7.2. Consequently the test is equivalent to $P-\min P=K-\min K$. The converse also follows by dropping the common constant before minimising. Requiring $\min P=\min K$ as well gives exactly $P=K$. By the budget theorem this is equivalent to preserving, for every $x$ and every budget, existence of trial fits $h_i\in\operatorname{range} J_{i,x}$ with $\sum_i q_{M_i}(p_i-h_i)$ within that budget. Each projection attains its part, also at endpoints.

**Newton, inputs and measurement (I11).** Suppose every row in every finite history indexed by $n$ satisfies $F_i=m a_i$ exactly at the same true $m>0$. Use unrestricted independent isotropic errors within each row. Pushes, counts and positive variances may all vary with $n$. Then

$$
K_n\text{ sharpens at }m
\quad\Longleftrightarrow\quad K_n(2m)\longrightarrow+\infty.
$$

Necessity follows by testing the fixed wrong mass $2m$. For sufficiency there is one lower bound valid for all the instruments and both endpoints. Use the closed arc coordinates $c=c(x)$ and $b=1-c$. For an exact row $F=ma$ set

$$
D_m(x)=\frac{(mc-b)^2}{\max\{m^2c^2,b^2/4\}},\qquad
k_i(x)=\frac{(mc-b)^2\lVert a_i\rVert^2}{v_{F,i}c^2+v_{a,i}b^2}.
$$

The denominators are positive since $b+c=1$. At $x=2m$ the row cost is $m^2\lVert a_i\rVert^2/(v_{F,i}+4m^2v_{a,i})$. Comparing denominators gives

$$
m^2(v_{F,i}c^2+v_{a,i}b^2)
\le (v_{F,i}+4m^2v_{a,i})\max\{m^2c^2,b^2/4\}.
$$

Thus $k_i(x)\ge D_m(x)k_i(2m)$ and $K_n(x)\ge D_m(x)K_n(2m)$. The same continuous $D_m$ works for every $n$. It vanishes only at $m$, with $D_m(0)=1$ and $D_m(\infty)=4$. Apply §5.4 to exclude all moving alternatives outside any neighbourhood at once.

In relative coordinates $D_m(sm)=(s-1)^2/\max\{1,s^2/4\}$. For $0<\delta<1$ and $|s-1|\ge\delta$ this is at least $\delta^2$ when $0\le s\le2$ and at least $1$ when $s\ge2$. Consequently

$$
|s-1|\ge\delta\quad\Longrightarrow\quad K_n(sm)\ge\delta^2 K_n(2m).
$$

A fixed nonzero acceleration retained while both sensor deviations vanish suffices, since its term at $2m$ diverges. Repeating a single nonzero exact row at fixed precision also suffices. For $n$ copies of $(4,2)$ with unit variances, $K_n(4)=16n/17$. Both statements require exact compatibility throughout.

### 7.4 Three entries for cost, two for future winners

**Inputs and measurement (I14).** For unrestricted histories with independent isotropic channels let $\rho=\sigma_{F,i}/\sigma_{a,i}>0$ be common and known. The absolute scales may vary. In noise units $f_i=F_i/\sigma_{F,i}$, $\alpha_i=a_i/\sigma_{a,i}$ put

$$
A=\sum_i\lVert f_i\rVert^2,\quad B=\sum_i\lVert\alpha_i\rVert^2,\quad
C=\sum_i f_i\cdot\alpha_i,\quad \Delta=A-B.
$$

The Gram matrix has diagonal $A,B$ and off-diagonal $C$. At slope $t=m/\rho$ the row formula gives

$$
K(\rho t)=\frac{A-2Ct+Bt^2}{1+t^2}
=B+\frac{\Delta-2Ct}{1+t^2}.
$$

Thus $K(0)=A$, $K(\infty)=B$ and $K(\rho)=(A+B)/2-C$. Any three distinct finite slopes suffice too, since the quadratic obtained by multiplying by $1+t^2$ is determined by those samples. Differences at three slopes determine the matrix up to adding a scalar times the identity. Indeed align one sample by such a shift, which adds the same constant at all slopes, then apply three-point recovery. This proves that equality of $(\Delta,C)$ is equivalent to equality of rises and suffices to preserve all future winners.

**Why two continuations suffice.** Write

$$
v(t)=\left(\frac{t^2-1}{1+t^2},\frac{2t}{1+t^2}\right),\qquad
2K(\rho t)=A+B-(\Delta,2C)\cdot v(t).
$$
The point $v(t)$ runs along the upper unit semicircle from $(-1,0)$ to $(1,0)$. Only the vector $(\Delta,2C)$ affects the winning direction. If it points into the open upper half-plane, the unique winner points along it. In that case a single winner tells us the direction. Two known shifts of the vector can also reveal its length.

**Recovering the two entries from winners alone.** In two separate continuations of the original history append $(2r,r)$ and $(r,2r)$ in noise units along one unit direction with the same ratio. These shift the vector by $(\pm3r^2,4r^2)$. Pick $r>0$ so $e=C+2r^2>0$ and put $d_\pm=\Delta\pm3r^2$. In either continuation the equation $t-1/t=d_\pm/e$ has exactly one positive solution $t=(d_\pm+\sqrt{d_\pm^2+4e^2})/(2e)$. The other root is negative. Direct substitution into the updated cost $U$ gives

$$
U(s)-U(t)=\frac{e}{t}\frac{(s-t)^2}{1+s^2}.
$$

This is positive at every other slope, with limit $e/t$ at infinity. Write $t_\pm$ for the two unique winners and $w_\pm=t_\pm-1/t_\pm$. Subtracting and adding the equations $e w_\pm=d_\pm$ gives

$$
e=\frac{6r^2}{w_+-w_-},\qquad
C=e-2r^2,\qquad \Delta=\frac{e}{2}(w_++w_-).
$$

For $(4,2)$ and $r=2$ the winners are $2$ and $1$, recovering $C=8,\Delta=12$. If two histories share any winner after **every** single extra reading, choose $r$ large enough for both. They yield the same $(\Delta,C)$. This proves the converse directly for actual histories on this common scale. Section 7.3 handles arbitrary proposed summaries.

For $A+B\le R$, taking $r^2>R/4$ suffices by $2|C|\le A+B$. No fixed strength serves all histories. For any fixed $r$ take a past $(h,-h)$ with $h^2>2r^2$. Both updated sums of products are negative, so at an interior slope the cost exceeds the weighted average of the two endpoint costs. The winners are always $\infty$ for the first continuation and $0$ for the second, for every such $h$. Increasing $r$ until both winners are uniquely interior works because for $e\le0$ no interior point can strictly beat both endpoints.

**What is lost.** The fitted energy is $A+B-K(\rho t)$, by projection or by adding the complementary squares $\lVert t f_i+\alpha_i\rVert^2/(1+t^2)$. The pair of rows $(4,2),(2,-4)$ adds $20I$ to the Gram matrix, raising both cost and fitted energy by $20$ everywhere. The two scalar histories $(h,0),(0,h)$ for $h=1,2$ have identical rises and counts, yet their respective constant costs and fitted energies are $1$ and $4$.

The separate active count convention adds the declared dimension for a nonzero pair and zero for a zero pair. Gram entries and counts merge by addition, hence associatively and independently of order. The matrix plus count and the curve plus count determine one another. A single $(4,2)$ and four copies of $(2,1)$ have identical Gram matrices and distinct counts. The count is an input to later calibration. With mixed ratios, one may sum curves by ratio group. Pooling all whitened pairs into one matrix can fail. For rows with distinct ratios $\rho_1,\rho_2$, give one the noise pair $(1,0)$ and the other $(0,0)$. Exchanging these pairs preserves the pooled matrix and count, yet changes the curve from $1/(1+(m/\rho_1)^2)$ to $1/(1+(m/\rho_2)^2)$.

## 8. Two independent bodies

### 8.1 The row at a specified split

**Inputs and Newton.** Label the bodies and let their masses be $x,y>0$. Each has a separate force and acceleration pair as in §7. At a given split, a simultaneous observation has compatible space $S_1(x)\times S_2(y)$ and allowed plane $W_1\times W_2$. Each true acceleration can vary without constraining the other. Exact solutions are the product of the individual solution sets, since each pair tests only its own mass. In particular an incompatible pair rules out an exact split, and two informative compatible pairs identify it. Assume block-diagonal precision $Q_1\oplus Q_2$ between bodies, allowing correlations within each pair.

**Measurement.** Group the displays into the two forces and the two accelerations, or use all four separately. Either family spans. In either experiment the routes with one common fit and zero on compatible data force the product-space distance. For any proposals $h_1,h_2$ the full charge is $q_{Q_1}(z_1-h_1)+q_{Q_2}(z_2-h_2)$. Each term is at least its own minimum, and the two projections together attain equality. The same argument splits the floor. Thus the reported cost is $k_1(x)+k_2(y)$ and the joint fit consists of the two separate fits. There is no separability requirement on an earlier schedule. Both product compatibility and absence of cross-body error terms enter this deduction.

### 8.2 Independent histories and physical queries

**Measurement.** Retain the same labelled pair throughout. With finite histories of either length, let $K_1,K_2$ be their curves. The history lemma gives the continuous joint cost on $\mathrm{Arc}^2$

$$
H(x,y)=K_1(x)+K_2(y).
$$

Rows need no matching between lists. A row on only the first body has its §7 increment at $x$ for any fixed $y$, and conversely. Null rows remain neutral. At a corner the two endpoint graphs are independently determined. The transformations in §7 apply to each labelled history with its candidate transformed consistently. Express the masses in common units before composition.

**Newton and inputs.** The next physical question selects a map $g$. If the bodies move together with acceleration $u$, their net forces add to $(x+y)u$. If their net forces are $\phi,-\phi$, their relative acceleration is $(1/x+1/y)\phi$. These give total mass and reduced mass respectively,

$$
g_+(x,y)=x+y,\qquad g_R(x,y)=(x^{-1}+y^{-1})^{-1}.
$$

These are possible queries of the independent histories. Sections 9 and 10 deal with taking coupled readings in the histories themselves. With $0^{-1}=\infty$ and $\infty^{-1}=0$, inversion is a homeomorphism of the arc, sending $c$ to $1-c$. Extended nonnegative addition is continuous, since it is ordinary addition at finite entries and bounded below by either entry as it tends to infinity. Both queries are continuous and onto, witnessed at $M$ by $(M,0)$ and $(M,\infty)$ respectively.

### 8.3 Reuse under a composite measurement

**Measurement.** For any specified continuous surjection $g:\mathrm{Arc}^2\to\mathrm{Arc}$, retain a single split while fitting all rows. If subsequent costs depend only on $M=g(x,y)$, the profile is

$$
L_g(M)=\min_{g(x,y)=M}\big(K_1(x)+K_2(y)\big).
$$

Every fibre is nonempty and compact. A split and trial corrections within budget $b$ imply $L_g(M)\le b$. Conversely choose a minimising split and the projected pairs for every occurrence of every reading. They cost exactly $L_g(M)$, so even the threshold budget works. Hence preserving all these budgets is equivalent to equality with $L_g$.

For a summary $P$ with closed sublevels, require that for every scalar composite reading of cost $R$, some minimiser of $H+R\circ g$ maps to a minimiser of $P+R$. Section 7.3 supplies the separating probes. The winner theorem gives $P-\min P=L_g-\min L_g$, and any constant shift indeed passes. Since the masses vary independently, a joint minimum requires an individual minimum in each coordinate by holding the other fixed, and any two individual minima attain it. The profile theorem gives

$$
\min L_g=\min K_1+\min K_2,\qquad
\operatorname*{argmin} L_g
=g\big(\operatorname*{argmin} K_1\times\operatorname*{argmin} K_2\big).
$$

Consequently the closed-sublevel and winner test together with $\min P=\min K_1+\min K_2$ is equivalent to preserving all budgets. In a coupled experiment we can still take the image of the joint minimisers. Factoring them into a product needs a separate proof.

**Composition laws.** Both $g_+$ and $g_R$ are commutative and associative, the second by conjugating addition with inversion $\iota$. For bounded-below real inputs use infima when minima need not exist. Swapping the two coordinates proves commutativity of the corresponding cost operation. The associative profiling lemma applies since both groupings have precisely the same three-body splits and add the same three costs. Writing the input curves explicitly, the substitution $(u,v)=(\iota x,\iota y)$ gives

$$
L_{g_R}[K_1,K_2](M)
=L_{g_+}[K_1\circ\iota,K_2\circ\iota](\iota M).
$$

If $K_2=0$ the total cost is $\inf_{x\le M}K_1(x)$, attained for continuous $K_1$. Indeed $x+y=M$ is solvable exactly for $x\le M$, also at infinity where $y=\infty$ works.

**Boundary calculation.** Only for this calculation suppose the two costs on $[0,M]$, $M$ finite, are $(x-\mu)^2/v$ and $(y-\nu)^2/w$ with $v,w>0$. This is an additional quadratic assumption in the masses. The independent isotropic instrument model in §7 gives a rational cost in mass even for Gaussian errors. Set $u=(w\mu+v(M-\nu))/(v+w)$. Substituting $y=M-x$ and completing the square gives

$$
H(x,M-x)=\frac{(M-\mu-\nu)^2}{v+w}
 +\frac{v+w}{vw}(x-u)^2.
$$

The closest feasible $x$ is $\max(0,\min(u,M))$ by considering $u<0$, $0\le u\le M$, and $u>M$. Hence the first term alone gives the total cost exactly when $u\in[0,M]$. For $\mu=1,\nu=3,v=w=M=1$ we have $u=-1/2$. The free cost $9/2$ becomes $5$ at $(0,1)$.

**Exact-data limit (I11).** Take the exact histories of §7.3 independently at truths $m_1,m_2>0$. For $g_+$ or $g_R$, the composite sharpens at $M_*=g(m_1,m_2)$ exactly when **both** $K_{j,n}(2m_j)\to+\infty$. Sufficiency follows from sharpening under composition, with the explicit bound below. Both maps are increasing and homogeneous of degree one on positive masses. Thus if both coordinates lie strictly within relative tolerance $\delta\in(0,1)$, so does the composite. For a composite outside the tolerance, each split has a coordinate outside. By §7.3 and nonnegativity,

$$
L_{g,n}(M)\ge\delta^2\min\{K_{1,n}(2m_1), K_{2,n}(2m_2)\}.
$$

The true split costs zero. For necessity, strict increase in each positive coordinate makes $g(2m_1,m_2)$ a fixed wrong value. Its profile cost is bounded above by $K_{1,n}(2m_1)$ by keeping the second mass true. Sharpening forces that upper bound to diverge. Exchange the bodies for the other bound. The converse needs the two changed composites to differ from truth. For the projection $g(x,y)=x$ the second body can be entirely uninformative.

### 8.4 Compression depends on which labels remain observable

**Measurement.** Under the common-ratio condition separately for each body, two §7.4 matrices suffice for all split costs. In fact the two pairs $(\Delta_j,C_j)$ and the sum $B_1+B_2$ suffice for $H$. They are recoverable from $H$ by taking differences along each coordinate and evaluating $H(\infty,\infty)$. Shifting the matrices by $cI,-cI$ preserves every joint cost while shifting their fitted energies by $c,-c$. This can occur for actual histories by exchanging the constant-cost examples of §7.4. For future composite costs alone the profile suffices, and its rise suffices for winners.

For example take one unit-variance row $(1,1)$ on the first body and $(2,1)$ on the second. Exchange the labels to get a second history. Both profiles agree identically for each symmetric query by swapping splits. Append $(1,1)$ to the first body in both histories. In the original order the best split stays $(1,2)$. In the exchanged order the first body now has $\Delta=C=3$, so its unique winner $t$ solves $t-1/t=1$, giving $1<t<2$. The second body favours $1$. Both queries strictly distinguish $(t,1)$ from $(2,1)$, which has the original winning composite. Even the absolute profile has lost information needed by a later labelled push.

## 9. Shared acceleration

### 9.1 Row cost and the common fit

**Inputs.** The apparatus constrains the bodies to have the same acceleration over the same measurement window. This physical premise permits one accelerometer to serve both bodies. Two further instruments measure the labelled net forces. The observation is $z=(a,F,G)\in E^3$ in a common frame. Motion is unrestricted, $W=E^3$, and the three sensor blocks are the three coordinate axes (each a copy of $E$). Write $Q$ for the positive-definite precision since $M$ denotes total mass.

**Newton.** A single true acceleration $u$ gives

$$
S(x,y)=\{(u,xu,yu):u\in E\},\qquad M=x+y.
$$

For exact data with $a\ne0$ the two proportionality equations determine at most one labelled pair. It is physically admissible if both hold with positive coefficients. At $a=0$ all positive pairs work if both forces vanish, and none work otherwise. We use nonnegative finite masses for the closed split problem, including boundary fits.

**Measurement.** At a fixed split require zero on $S(x,y)$ and, for each choice of last display, a blind earlier schedule with the prescribed conditional last charge and the same fitted $u$ across all three choices. The proposal $u$ parametrises $S(x,y)$ bijectively. The three axes span by coordinate decomposition, so the block theorem forces $K=d_Q(z,S(x,y))$ and fitted triple $\pi^Q_{S(x,y)}z$. The projection and the canonical earlier charges realise all routes. This part allows correlations.

For the explicit formulas take isotropic, block-diagonal precisions $w=(\alpha,\beta,\gamma)>0$ in the displayed order. Freeing the last block sets its residual to zero independently, so the conditional charge is just its weighted square. Set

$$
\begin{aligned}
J&=\alpha\|a\|^2+\beta\|F\|^2+\gamma\|G\|^2,\\
d&=\alpha+\beta x^2+\gamma y^2,\qquad b=\alpha a+\beta xF+\gamma yG.
\end{aligned}
$$

Expanding the squares and collecting terms in $u$ gives

$$
\begin{aligned}
\alpha\|a-u\|^2+\beta\|F-xu\|^2+\gamma\|G-yu\|^2
&=J-2\langle b,u\rangle+d\|u\|^2\\
&=K+d\|u-u_*\|^2,\qquad u_*=b/d,\\
K&=J-\|b\|^2/d.
\end{aligned}
$$

Expanding $dJ-\|b\|^2$ by pairs of channels now gives

$$
K(x,y)=
\frac{\alpha\beta\|F-xa\|^2+\alpha\gamma\|G-ya\|^2+
\beta\gamma\|yF-xG\|^2}{d}.
$$

Thus $K=0$ exactly when $F=xa$ and $G=ya$. The three terms in the support cancellation in the block proof are visible here. For any change $v$ of proposed acceleration, the sum of the three residual pairings with $(v,xv,yv)$ is

$$
\langle\alpha(a-u_*)+\beta x(F-xu_*)+\gamma y(G-yu_*),v\rangle=0
$$

by $du_*=b$. Two separate one-body fits would charge the acceleration display twice and could choose different true accelerations.

### 9.2 History, the split and the infinite edge

**Newton and measurement.** The same labelled pair must work on every trial. Each trial has its own $u_i$ and may have its own instrument. The history theorem applied after every past forces

$$
H(x,y)=\sum_i K_i(x,y).
$$

The empty surface is zero. Concatenation adds surfaces at the same split, permutations do nothing, and an all-zero triple contributes zero.

For $M<\infty$ write $(x,y)=(Mt,M(1-t))$, $t\in T=[0,1]$. This covers every nonnegative split. The fraction is unique for $M>0$ and arbitrary at $M=0$, where the only pair is $(0,0)$. For a compact description put $X=[0,\infty]\times T$, $c=(1+M)^{-1}$ with $c(\infty)=0$, and

$$
(r_0,r_1,r_2)=(c,(1-c)t,(1-c)(1-t)).
$$

Use the image of $v\mapsto(r_0v,r_1v,r_2v)$ as compatible space. For finite $M$ take $u=cv$ to recover the original space. The three coefficients sum to one, so the map stays injective everywhere. Continuity of cost for injective families gives a continuous extension $\overline H(M,t)$, unique by density of finite positive totals and interior fractions. At zero it is independent of $t$. At infinity the compatible triples are $(0,tv,(1-t)v)$. For the diagonal instrument the row cost there is

$$
J-\frac{\|\beta tF+\gamma(1-t)G\|^2}{\beta t^2+\gamma(1-t)^2}.
$$

This follows by the same completion of squares with coefficients $r_j$. For unit precisions and $z=(0,1,0)$ it equals $(1-t)^2/(t^2+(1-t)^2)$. The values at $t=1/2,1/3$ are $1/2,4/5$. Both paths send both individual masses to infinity. A single value at the corner $(\infty,\infty)$ in individual mass coordinates cannot give a continuous extension.

Define the closed total curve

$$
L(M)=\min_{t\in T}\overline H(M,t).
$$

Compactness gives attainment. The change in $L$ between two totals is bounded in absolute value by the maximum over $t$ of the absolute change in $\overline H$ at that same $t$, by trying each minimiser at the other total. Uniform continuity on $X$ in coordinates $(c,t)$ proves continuity of $L$.

At any fixed total the persistence lemma gives $L_{AB}(M)\ge L_A(M)+L_B(M)$ with equality exactly when there is a common minimising fraction. For finite totals this means a shared optimal split. At unit precisions let $A=(1,1,2)$ and $B=(1,2,1)$. Swapping the labels sends $t$ to $1-t$, giving identical total curves. At $M=3$ the only zero-cost splits are $(1,2)$ and $(2,1)$ respectively. Hence $L_{AA}(3)=0<L_{AB}(3)$. The two input curves are identical in both pooling problems, ruling out any universal pooling rule on them.

The opening example can be solved exactly. At total $3$ put $s=x-y$. The denominator in §9.1 is $(11+s^2)/2$ and the two fitted moments are $(11-s)/2$ and $(11+s)/2$. Consequently

$$
H_{AB}(x,y)=12-\frac{121+s^2}{11+s^2}
=1+\frac{10s^2}{11+s^2}.
$$

The unique best split at this total is $(3/2,3/2)$. Each day pays $1/2$ for the common split. Profiling each day first would give zero for the two days together.

### 9.3 Reuse and limits

**Measurement.** Fix the future observation before deciding whether to discard the split.

**Only a total will be measured.** At finite $M$, $L(M)\le b_0$ exactly when one split and one acceleration per row have summed correction at most $b_0$. Indeed every such choice bounds the minimum from above, and a minimising fraction and all the fitted accelerations attain it. In particular zero cost means simultaneous exact compatibility. These budget answers fix every finite value, and continuity fixes infinity. The endpoint is a limit of costs.

For the winner test take $g(M,t)=M$, a continuous surjection on the compact domain $X$. By the winner theorem a real summary with closed sublevels shares at least one winning total with the full calculation after every scalar composite reading exactly when it equals $L$ plus a constant. Matching the minimum of $\overline H$ fixes that constant at zero. This gives the same rule as continuity plus all finite-total budgets. Every optimal fraction at a winning total then supplies a winning joint configuration, and every joint winner projects to a winning total.

**A further labelled trial is possible.** Fix any one positive test precision triple, independent of the historical precisions. For a new reading $z$ write $L_{H,z}$ for the total profile after adding its cost $K_z$ to $H$. For every finite split $p=(x,y)$,

$$
H(p)=\sup_{z:\ K_z(p)=0}L_{H,z}(x+y).
$$

Trying $p$ gives the upper bound. For the converse take a nonzero $e\in E$ and $z=(e,xe,ye)$. Its cost vanishes only at $p$, and scaling the reading by $\sqrt{\lambda}$ multiplies the cost by $\lambda\ge0$. On the compact set of splits of $x+y$, amplification therefore sends the updated minimum to $H(p)$. In detail, for any $b_0<H(p)$ the closed set where $H\le b_0$ excludes $p$. If nonempty it has a strictly positive minimum of $K_z$, so sufficiently large $\lambda$ raises every point there above $b_0$. Outside the set the original cost already exceeds $b_0$. If $E=\{0\}$ all surfaces vanish and the identity is immediate.

Consequently equality of all single-trial updated total curves is equivalent to equality of surfaces. Even an offset allowed to depend on $z$ must be a single constant. Evaluate the two updated profiles at total zero, where only $(0,0)$ is available. Their difference is $H_A(0,0)-H_B(0,0)$ because the new charge cancels. Taking the supremum above transfers this constant to every split. Conversely a constant difference survives addition and minimisation, including at infinity by continuity.

Apply the winner theorem with the identity query to the two continuous updated curves for each $z$. We have proved the following equivalence.

- After every shared reading at the fixed test precisions followed by every scalar reading of the total, there is at least one common winning total.
- The original labelled surfaces differ by one constant.

In particular the complete sets of winning totals then coincide after any further shared history and any common added function of the total. This test allows unbounded amplitudes and requires no access to a winning fraction.

**What force summation loses.** For diagonal precisions and a finite split set $r=F-xu$, $s=G-yu$. Direct expansion gives

$$
\beta\|r\|^2+\gamma\|s\|^2
=\frac{\beta\gamma}{\beta+\gamma}\|r+s\|^2+
\frac{\|\beta r-\gamma s\|^2}{\beta+\gamma}.
$$

The first term uses the summed force and variance $\beta^{-1}+\gamma^{-1}$. Retain the acceleration term in both calculations. Dropping the last square, fitting each row and then minimising over splits gives a lower bound on $L(M)$. Equality holds exactly when one split of $M$ satisfies

$$
\beta_i(F_i-x\hat u_i)=\gamma_i(G_i-y\hat u_i)
\quad\text{for every row},
$$

where $\hat u_i$ is the unique summed-force fit at $M$. For necessity take joint minimisers. Every excess over the summed minimum and every discarded square must vanish separately. For sufficiency try the $\hat u_i$ at that split. The unit row $(0,1,-1)$ reduces to $(0,0)$ and costs zero after summation, yet no finite split fits the triple exactly. Attainment gives strictly positive joint cost at every finite total.

At the infinite edge the summed instrument pays $\alpha\|a\|^2$. Subtracting it from the edge cost of §9.2 and expanding gives

$$
\frac{\beta\gamma\|(1-t)F-tG\|^2}{\beta t^2+\gamma(1-t)^2}.
$$

Hence equality there requires one fraction making every numerator zero, and that condition suffices. For the same witness the difference remains strict since $(1-t)F-tG=1$.

**What two separate curves lose.** With unit precisions use $(1,1,1)$ followed by $(0,1,s)$ for $s=\pm1$. Both individual one-body curves are independent of the sign because the second acceleration is zero. The joint surface is

$$
H_s(x,y)=5-\frac{(1+M)^2+(x+sy)^2}{1+x^2+y^2}.
$$

Put $h=(x-y)^2$ so the denominator is $1+(M^2+h)/2$. For $s=1$ the numerator is constant at fixed $M$. For $s=-1$ it is $(1+M)^2+h$, and its ratio to the denominator decreases with $h$ at $M=1,2$ since $(1+M)^2>2+M^2$. Thus the equal split wins in all four cases. The two costs are $5/3,7/3$ at $M=1$ and $2/3,2$ at $M=2$ in sign order $+,-$. The change in the gap rules out recovery even up to a constant.

### 9.4 Compression at a fixed instrument

**Inputs and measurement.** Use one known triple $(\alpha,\beta,\gamma)$ across both histories. Write $UV=\sum_i\langle U_i,V_i\rangle$ for any two columns and put $A=\alpha\,aa$, $B=\beta\,FF$, $C=\gamma\,GG$. These sums and the three mixed entries add over histories.

**Why winners need five entries.** The same calculation explains the count of entries in §7.4. Form the Gram matrix $G_*$ of the three columns $\sqrt\alpha\,a,\sqrt\beta\,F,\sqrt\gamma\,G$ stacked over the trials. Its diagonal is $(A,B,C)$. With $v=(\sqrt\alpha,\sqrt\beta\,x,\sqrt\gamma\,y)/\sqrt d$, §9.1 gives

$$
H(x,y)=\operatorname{tr}(G_*)-v^\top G_* v.
$$

The trace is the total squared length in noise units. The second term is the squared length explained by the common acceleration, fitted afresh in each trial. For one body the same identity uses the two columns of §7.4 and the unit vector $(t,1)/\sqrt{1+t^2}$. Adding $sI$ increases the trace by $3s$ here and by $2s$ there. In both cases the explained part increases by $s$. The resulting constant disappears from every comparison of winners. We still need to prove that **only** such shifts disappear on the physically available directions.

For three channels the residual formula gives

$$
\begin{aligned}
dH(x,y)={}&\alpha(B+C)+\beta(A+C)x^2+\gamma(A+B)y^2\\
&-2\alpha\beta\,aF\,x-2\alpha\gamma\,aG\,y-2\beta\gamma\,FG\,xy.
\end{aligned}
$$

**Absolute costs.** Six evaluations at $(1,1),(2,1),(3,1),(1,2),(1,3),(2,2)$ determine this quadratic. Indeed a difference vanishing there vanishes identically along $x=1$ and $y=1$ by the three roots on each line. It is then a multiple of $(x-1)(y-1)$ and evaluation at $(2,2)$ forces the multiplier to vanish. The linear and mixed coefficients give the three cross terms. Dividing the constant and pure square coefficients by their known weights gives $B+C,A+C,A+B$, which recover each diagonal by adding two sums, subtracting the third and halving. Hence equality of absolute surfaces, or equivalently of every absolute updated profile, is exactly equality of the six Gram entries.

**Winning totals after labelled updates.** Adding $b$ to each of $A,B,C$ with the mixed entries fixed adds $2bd$ to the numerator and $2b$ to the surface. Conversely, if two surfaces differ by a constant $c_0$, shift the second triple algebraically by $c_0/2$ and apply the same coefficient recovery. It needs no realisability hypothesis on the shifted entries. By §9.3 the exact invariants for this winner test are therefore

$$
B-A,\qquad C-A,\qquad aF,\qquad aG,\qquad FG.
$$

This classifies histories by their future behaviour. Counts remain separate. For example, replacing a nonzero triple by four copies at half amplitude preserves all six sums.

**One missing cross term.** The two individual absolute curves have numerators $FF-2x\,aF+x^2aa$ and $GG-2y\,aG+y^2aa$ over the respective known denominators $\beta^{-1}+x^2/\alpha$ and $\gamma^{-1}+y^2/\alpha$. Each quadratic is determined by three distinct positive slopes. If both curves agree between histories, subtracting their joint surfaces leaves precisely

$$
\Delta H(x,y)=-\frac{2\beta\gamma xy}{d}\,\Delta(FG).
$$

It follows that a single joint value at any strictly positive split recovers the missing information. The five invariants also show that the labelled winner test now reduces exactly to equality of $FG$.

## 10. Opposite net forces

### 10.1 Row cost and the sign of the third channel

**Inputs.** One row gives $(F,a_1,a_2)\in E^3$ in a common inertial frame, with a force display for body 1 and two acceleration displays. The apparatus must justify opposite **net** forces. Newton III pairs the mutual forces. Other forces must be accounted for before applying this model to the net forces. Use unrestricted signals and a declared positive-definite joint precision. Formulas with weights $(\alpha,\beta,\gamma)$ assume independent isotropic errors with these positive precisions in raw channel order. Weights may vary by row until §10.4.

**Newton.** Put $p=1/m_1$, $q=1/m_2$. The true net force $\phi$ may change from trial to trial. The labelled masses persist. At positive finite masses,

$$
S(p,q)=\{(\phi,p\phi,-q\phi):\phi\in E\},
\qquad
z\in S(p,q)\iff F=m_1a_1,\quad -F=m_2a_2.
$$

If $F\ne0$, exact compatibility requires $a_1$ and $-a_2$ to be positive multiples of $F$, and each multiplier is unique. If $F=0$, both accelerations must vanish and then every positive pair works. The relative acceleration is $(p+q)\phi$. Thus the mass in the relation between force and relative acceleration is

$$
\mu=(p+q)^{-1}=\frac{m_1m_2}{m_1+m_2}.
$$

**Measurement.** The involution $R(F,a_1,a_2)=(F,a_1,-a_2)$ sends $S=S(p,q)$ onto the graph of §9 at $(x,y)=(p,q)$. Transport precision $Q$ to $Q'=R^{-\top}QR^{-1}$, reversing the signs of the off-diagonal blocks coupling the third channel to either other channel. Every candidate bill is preserved, so

$$
d_{Q'}(Rz,RS)=d_Q(z,S),\qquad \pi^{Q'}_{RS}(Rz)=R\pi^Q_S(z).
$$

The three raw sensor axes span $E^3$ and $R$ preserves each. Zero on the graph and the three last-sensor routes with a common proposal therefore force the projected cost and fit by the block theorem, using conditional last charges for correlated errors. Conversely the projection and marginal schedules realise the routes. The first component of the fitted triple recovers the proposal $\phi$. Write $\ell(\phi)=q_Q(z-(\phi,p\phi,-q\phi))$ for the raw charge at that split.

For the independent instrument define $d=\alpha+\beta p^2+\gamma q^2$ and $J=\alpha\|F\|^2+\beta\|a_1\|^2+\gamma\|a_2\|^2$. For finite $p,q\ge0$ completion of the square gives

$$
\begin{aligned}
\phi_* &= (\alpha F+\beta p a_1-\gamma q a_2)/d,\\
\ell(\phi)&=\alpha\|F-\phi\|^2+\beta\|a_1-p\phi\|^2+\gamma\|a_2+q\phi\|^2\\
&=K(p,q)+d\|\phi-\phi_*\|^2,\\
K(p,q)&=J-d\|\phi_*\|^2\\
&=\frac{\alpha\beta\|a_1-pF\|^2+\alpha\gamma\|a_2+qF\|^2+
\beta\gamma\|q a_1+p a_2\|^2}{d}.
\end{aligned}
$$

The last identity follows by expanding $dJ-\|\alpha F+\beta p a_1-\gamma q a_2\|^2$. Positivity of $d$ gives the unique fit. The original three squares show $K=0$ exactly on the graph.

### 10.2 History, inverse splits and the zero-mass corner

**Newton and measurement.** The history lemma from empty cost zero forces $H(p,q)=\sum_i K_i(p,q)$ by applying the raw sensor test to each increment. The signed change of channels commutes with concatenation. Order is immaterial, zero rows are neutral, and exactly one inverse split is used throughout.

Write $h=p+q=\mu^{-1}$, with $0$ and $\infty$ interchanged by inversion. For $0<h<\infty$ put $t=p/h$. With positive finite physical masses this equals $m_2/(m_1+m_2)$. Pull back the closed surface of §9 by $(\mu,t)\mapsto(\mu^{-1},t)$ on $\mathrm{Arc}\times T$. Denote the result by $\bar H(\mu,t)$ and set

$$
L(\mu)=\min_{t\in T}\bar H(\mu,t).
$$

For finite $h$ use $(p,q)=(ht,h(1-t))$. At $\mu=\infty$ all fractions give $(0,0)$. At $\mu=0$ divide the signed moment by $h$ and $d$ by $h^2$ before taking the limit. For the independent instrument the row becomes

$$
J-\frac{\|\beta t a_1-\gamma(1-t)a_2\|^2}{\beta t^2+\gamma(1-t)^2}.
$$

For the unit-precision row $(0,1,0)$ this is $1/2$ at $t=1/2$ and $4/5$ at $t=1/3$. Both paths take the physical pair to $(0,0)$, precluding a continuous single value there. The retained fraction resolves the ambiguity. Compactness and continuity as in §9 give attainment and continuity of $L$.

At each $\mu$, including both endpoints, the persistence lemma on $T$ gives $L_{AB}\ge L_A+L_B$ with equality exactly when the two histories admit one common optimal fraction. For unit precisions take single rows $A=(1,1,-2)$ and $B=(1,2,-1)$. Exchanging $p,q$ after applying $R$ proves $L_A=L_B$ everywhere. At $\mu=1/3$ the unique zero splits are $(1,2)$ and $(2,1)$. Hence $L_{AA}(1/3)=0<L_{AB}(1/3)$. No function of the two reduced curves alone can perform this pooling.

### 10.3 Reuse and the acceleration difference

**Measurement.** At finite $h\ge0$, the budget theorem gives

$$
L(h^{-1})\le b\iff
\exists p,q\ge0,\ p+q=h,\ \exists(\phi_i)_i,\quad
\sum_i\ell_i(\phi_i)\le b.
$$

One minimising split and the row fits witness the threshold itself. At budget zero this requires $a_{1i}=pF_i$ and $a_{2i}=-qF_i$ for every row. Continuity fixes the remaining value $L(0)$. Winning reduced masses are exactly the first coordinates of minimisers of $\bar H$.

For a real summary $P$ with closed sublevels, sharing a winning $\mu$ with the full calculation after **every** scalar reading of $\mu$ is equivalent to $P-\min P=L-\min\bar H$. This is the winner theorem for the first projection. Equivalently swap both observations and both variances of each scalar probe to test $h$ instead. Inversion is a homeomorphism of the closed arc and swapping twice returns the probe, so the test transfers both ways. Fixing $\min P=\min\bar H$ gives $P=L$, equivalently continuity plus all finite-$h$ budget answers.

Now allow a further labelled triple at any one fixed positive precision triple, with unrestricted readings. Applying $R$ bijectively to this trial, then swapping scalar probes as above, gives exactly the two tests of §9.3. Thus two histories give the same updated reduced curve for every additional triple if and only if their joint surfaces agree. Allowing an offset per updated curve is equivalent to the original surfaces differing by **one** constant. Indeed evaluate the difference at $\mu=\infty$, where $h=0$ leaves just $(p,q)=(0,0)$, so the cost of the added trial cancels. The endpoint $\mu=0$ still allows different fractions. By the scalar winner test this second condition is equivalent to sharing one winning $\mu$ after every such triple followed by every scalar probe. The constant survives addition of any common further history and minimisation over $t$, hence all winner sets agree after any additional cost of $\mu$ alone.

**What differencing discards.** For independent isotropic channels let $a_-=a_1-a_2$ and $\eta=\beta\gamma/(\beta+\gamma)$. The projected reading $(F,a_-)$ has variances $\alpha^{-1}$ and $\eta^{-1}=\beta^{-1}+\gamma^{-1}$. At finite $h$, write $e_1=a_1-p\phi$ and $e_2=a_2+q\phi$. Expansion gives

$$
\ell(\phi)=\alpha\|F-\phi\|^2+\eta\|a_--h\phi\|^2+
\frac{\|\beta e_1+\gamma e_2\|^2}{\beta+\gamma}.
$$

The first two terms have unique minimiser $\hat\phi=(\alpha F+\eta h a_-)/(\alpha+\eta h^2)$ and minimum $\|a_--hF\|^2/(\eta^{-1}+h^2\alpha^{-1})$, the one-body cost at reciprocal slope $\mu$. Summing the minima gives a lower bound on $L(\mu)$. Since the joint minimum is attained, equality requires and suffices that one feasible split make $\beta e_1+\gamma e_2=0$ at every row's $\hat\phi$. This includes $h=0$.

At $\mu=0$ subtract the projected minimum $\alpha\|F\|^2$ from the edge formula. Expansion leaves

$$
\frac{\beta\gamma\|(1-t)a_1+t a_2\|^2}{\beta t^2+\gamma(1-t)^2}.
$$

Equality now requires and suffices that one fraction annul all these numerators. For $(0,c,c)$ with $c\ne0$, differencing always costs zero. At finite $h$, $\hat\phi=0$ leaves $(\beta+\gamma)c\ne0$, and at the edge every fraction leaves $c$. The gap is strict everywhere.

### 10.4 Compression in raw coordinates

**Inputs and measurement.** Fix the same weights across both histories. Write $UV=\sum_i\langle U_i,V_i\rangle$. Applying $R$ to the scatter matrix changes the signs of $Fa_2$ and $a_1a_2$ and preserves the other four entries. This is invertible. By §9.4, the six raw entries classify absolute surfaces and are recovered from evaluations at $(1,1),(2,1),(3,1),(1,2),(1,3),(2,2)$. The labelled winner test classifies the three cross entries together with

$$
\beta a_1a_1-\alpha FF,\qquad \gamma a_2a_2-\alpha FF.
$$

Indeed adding the same $s$ to all three weighted diagonal entries adds $2s$ to the cost. The one-body absolute curves for $(F,a_1)$ and $(-F,a_2)$ determine five raw entries by the one-body Gram theorem. In inverse coordinates swap each pair and its variances, reversing both signs of the second swapped pair to get $(-a_2,F)$. If those two curves match between histories, §10.1 leaves exactly

$$
\Delta H(p,q)=\frac{2\beta\gamma pq}{d}\,\Delta(a_1a_2).
$$

The positive coefficient comes from subtracting a square with opposite signs inside. At any one strictly positive split this recovers the missing entry relative to the other history. Matching it is equivalent both to matching the full surface and to passing the labelled winner test.

For a concrete failure take the unit rows $(1,1,-1),(0,1,-s)$ with $s=\pm1$. Separate absolute curves coincide since only the sign of an acceleration paired with zero force changes. After $R$ these are the §9 examples. The surface is $5-[(1+h)^2+(p+sq)^2]/(1+p^2+q^2)$. At $h=1,2$ the equal split minimises it for either sign, as follows by putting $p^2+q^2=(h^2+(p-q)^2)/2$. At $\mu=1$ the minima for $s=1,-1$ are $5/3,7/3$ and at $\mu=1/2$ they are $2/3,2$. Even allowing an additive constant fails.

## 11. Isolated collision

### 11.1 Row cost and the identifiable quantity

**Inputs and Newton.** The pair is isolated over the measurement interval. The two labelled accelerations refer to the same frame and time window. There is no force reading. The masses are positive and finite. Dividing $m_1a_1+m_2a_2=0$ by $m_2$ gives

$$
-a_2=r a_1,\qquad r=m_1/m_2,\qquad S(r)=\{(u,-ru):u\in E\}.
$$

If $a_1\ne0$, two compatible ratios satisfy $(r-s)a_1=0$ and thus coincide. A ratio exists exactly when $-a_2$ is a positive multiple of $a_1$. With $a_1=0$ the zero pair admits all ratios and every other pair admits none. Scaling both masses by any positive factor preserves all predictions. Swapping labels inverts $r$.

**Measurement.** With unrestricted signals and any positive-definite precision use the two original acceleration blocks. Zero on $S(r)$ and both last-sensor routes with a common fit force the projection by the block theorem. The signed permutation $R(a_1,a_2)=(-a_2,a_1)$ has inverse $(v,w)\mapsto(w,-v)$ and sends $(u,-ru)$ to $(ru,u)$. Transport of the full precision gives the one-body cost at slope $r$ and sends the original fit to the one-body fit. Thus the original fit is recovered exactly. The general reveal schedules transfer by the same map.

In raw order, for covariance $\Sigma>0$, take $N=[rI\ \ I]$ and $b=Nz=a_2+ra_1$. Its kernel is $S(r)$ and its identity block gives full row rank. The covariance lemma yields

$$
V=N\Sigma N^\top=\Sigma_{22}+r^2\Sigma_{11}+r(\Sigma_{12}+\Sigma_{21}),
\qquad K(r)=b^\top V^{-1}b.
$$

Both cross blocks enter with a plus sign. For $v\ne0$, $N^\top v=(rv,v)\ne0$, hence $v^\top Vv>0$. The fitted pair is $z-\Sigma N^\top V^{-1}b$ and the cost vanishes precisely at balance.

### 11.2 History and arc

**Newton and measurement.** Allow each trial its own corrected acceleration and declared covariance. Keep one ratio. Starting from zero and testing every increment forces $\sum_i K_i(r)$, exactly the one-body history after the signed permutation. Concatenation, order invariance and zero neutrality follow. Label exchange with the covariance blocks exchanged carries the curve to its reciprocal by transport. The continuous one-body extension gives the unique endpoint costs. At zero the graph imposes $a_2=0$, at infinity it imposes $a_1=0$, with residual costs using $\Sigma_{22}^{-1}$ and $\Sigma_{11}^{-1}$ respectively. For the latter divide $b$ by $r$ and $V$ by $r^2$ before passing to the limit.

### 11.3 Reuse and exact identification

**Measurement.** Take the identity query on ratios. The budget theorem gives one compatible corrected pair per row at the same ratio. The winner theorem recovers the rise among summaries with closed sublevels from all scalar ratio probes. Such probes are realised by inverse signed permutation of the two readings and their instrument. Matching the joint minimum recovers absolute cost. For all rows with independent isotropic channels of variances $v_1,v_2>0$,

$$
K(r)=\frac{\|a_2+r a_1\|^2}{v_2+r^2v_1}.
$$

For exactly balanced histories at true ratio $r_0$ the one-body bound applies verbatim to $(-a_2,a_1)$ with variances $(v_2,v_1)$. Uniform exclusion outside every neighbourhood holds if and only if the history cost at $2r_0$ diverges. Even in this limit the common mass scale is undetermined.

### 11.4 Compression

**Inputs and measurement.** For arbitrary readings with independent isotropic channels assume a common known $\rho=\sqrt{v_2/v_1}$. Use $f=-a_2/\sqrt{v_2}$ and $u=a_1/\sqrt{v_1}$ row by row. At $t=r/\rho$ the curve is $(A-2Ct+Bt^2)/(1+t^2)$ for $A=\sum\|f\|^2$, $B=\sum\|u\|^2$, $C=\sum\langle f,u\rangle$. The one-body proof recovers all three for absolute costs and exactly $(A-B,C)$ for future winners. In particular the two swapped continuations in noise units are realised by $(u,-f)$ in the original normalised channel order. Neither active count nor absolute mass scale follows from those coefficients.

## What Stage B has to preserve

The common proof runs from the route comparison (4) through the diagonal lemma to (6), then through the history rule to (7). From there, budget preservation (8) and future-winner agreement (9) are **separate tests** of a proposed summary. Formula (10) also explains how a labelled trial recovers a split that a scalar measurement cannot see. This order lets the general proof stop at a family of separating probes. The physical proof must exhibit the probes (§7.3) and the query (§§8–11).

### Original scope

The [idea inventory](e29-antigravity/02_complete_idea_inventory_I1_to_I21.md) and [52-file migration map](e29-antigravity/03_path2_lean_blueprint_and_migration_map.md) give the identifiers. These are the acceptance conditions for the original refactor. File and theorem names below refer to [the baseline](https://github.com/canvalidk/VD-mass-estimator-lean/tree/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass).

| Result | What a successful formalisation must show |
| --- | --- |
| I1–I3 · One display at a time | For spanning blocks and fixed $P,U$, the anchored routes are equivalent to $P=d_M(\cdot,S)$ and $U=\pi_S^M$. Keep the pointwise recovery of §3.2. Only then quantify out $U$ to obtain the cost-only statement. Instantiate two blocks, three blocks, and both groupings of the independent pair. |
| I5, I6, I8 · Histories and budgets | One induction on lists for the cost, another for attainable charges. At a given candidate each occurrence may choose its own signal. Specialise the finite-dimensional precision theorem to the isotropic formulas and prove both directions of every budget test, including attainment at the threshold. |
| I7 · One body | With $g=\mathrm{id}$, every permitted future scalar reading has a shared winner iff the proposed closed-sublevel summary agrees up to a constant. The level anchor gives equality, equivalently all absolute budgets (§7.3). |
| I9 · Change of query | Transport future costs in both directions. At $M=0$ the map $t\mapsto(Mt,M(1-t))$ is onto the only split, with every $t$ a preimage. Retain $t$ at $M=\infty$, equivalently $\mu=0$ in §10. |
| I11 · Exact limits | For exactly compatible unrestricted rows with independent isotropic errors, prove the twice-mass test in both directions, then both independent composition converses. Recover the fixed nonzero push and fixed-precision repetition cases as corollaries (§§7.3, 8.3). |
| I14 · Common noise ratio | Three entries for absolute cost, two for winners. Recover $(\Delta,C)$ from two separate continuations of the same past with one sufficiently large $r$. Show the constant-shift and active-count witnesses (§7.4). |
| I15 · Persistence | Prove (7) with ties, both globally and on a fixed query fibre. The joint minimum is $4$ for the two one-body readings in §7.2. The two labelled days in §9.2 cost $1$ together at total $3$. |

### Baseline claims

Each row covers one list of fifteen claims. The numbered sections give their mathematical proofs. The Lean symbol map for the new code belongs to Stage B.

| Review list | Claims and proof locations |
| --- | --- |
| [Layer 1](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/Layer1Claims.md) | 1–4 → §§1–3, 7.1 · 5–7 → §§4.1, 7.2 · 8 → §7.4 · 9 → §§3.3, 8.1 · 10–13 → §§4–5, 8.2–8.3 · 14 → §§5.4, 7.3, 8.3 · 15 → §8.3 |
| [Shared acceleration](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/TwoBodyClaims.md) | 1–3 → §9.1 · 4, 6, 11 → §9.2 · 5, 7–8, 12–14 → §9.3 · 9–10, 15 → §9.4 |
| [Opposite forces and collision](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/CoupledBodyClaims.md) | 1–2 → §10.1 · 3 → §§10.1–2 · 4 → §§10.2–3 · 5 → §10.2 · 6 → §§10.2, 10.4 · 7–8, 11–12 → §10.3 · 9–10 → §10.4 · 13, 15 → §11.1 · 14 → §§11.1–2 |

### Proof order and imports

Keep the four questions of I12 in each experiment. In Lean the following order allows the shared statements to be proved once. It also resolves dependencies that would be circular if the old files were merged wholesale.

1. **Projection and display comparisons (§§1–3).** Start with `Precision` and `PrecisionSlope`. Replace the import of `Diagonal` in `Precision` with the Mathlib imports it uses. Prove §3.1 independently. Combine these in the block theorem. The linear transport of costs needs only projection, while transport of routes follows after the block theorem. In `Covariance` allow an arbitrary finite column index in (3). The stacking map and $[I,-mI]$ belong to the physical application.
2. **Histories, profiling and reuse (§§4–5).** The list induction takes a row test and its characterisation. The budget lemma uses attainment. The winner lemma takes a family of test costs with the separation property in §5.1. Keep `Supports` and `Future` independent of the physical tests. Put `coord` and its continuity before the closed graphs. The present `Probe` imports `Arc`, and `Composition.SharesWinner` in `Winners` quantifies over scalar readings. Realise those tests in §7.3 after proving the scalar row formula. This keeps the generic argument independent of Newton.
3. **One and two independent bodies (§§7–8).** Use the same closed graph for general and isotropic precision. In `Gram`, `ChartState.ratio` is $\sigma_a/\sigma_F$, so $t=m\cdot\mathrm{ratio}=m/\rho$. Include the endpoints when relating chart costs to the curve. Apply `sharpens_of_lower_bound` with $D_m$. Use `Sharpens.diverges` for necessity and `Sharpens.compose` to pass to independent queries. Keep the physical maps `sumMass` and `reducedMass` here, after the generic profile laws.
4. **Shared acceleration (§9).** Prove the surface and split formulas, then reuse, then the explicit Gram results (I10). Place `Scatter.eq_iff_future_profiles` from `SharedReuse` and the final `Scatter` lemmas from `SharedTests` with the Gram results. This removes the need for reuse to import `SharedGram` or `SharedShape`. The latter already needs the results on rises.
5. **Opposite forces and collision (§§10–11).** Transport the three-channel computation by $(F,a_1,-a_2)$ at $(p,q)$, or use raw channels at $(p,-q)$ in the algebraic identity. Apply the sign change once. Transport the scalar probes by swapping readings **and variances**. Keep `separate`, `separate_swap`, the private sample and `no_curve_rule` from `ActionPooling` beside the Gram results. Both `pooling_gap` and `no_curve_rule` use the private `encoded_value`. Expose that finite-profile identity in the earlier module or derive it locally from `closedLump_finite`. This lets `ActionGram` use the winner results without a reverse import. Collision uses the one-body theorem by signed permutation.

### Audit contracts (I13)

The baseline [audit](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/Audit.lean) (469 declarations) and all three claim lists are the comparison points. For each retired declaration identify its replacement, its specialisation or the reason the old statement needs a different hypothesis.

- **Display contracts.** Expose the visible readings, the common $u$ or $\phi$, the equality at that proposal, and the upper bounds obtained by trying every proposal. For a correlated instrument write out $q_M(r)-\min_{d\in A_i}q_M(r-d)$. Restore the directional floor before testing the increment. The quantified schedules in `Conditional`, `ThreeSensors` and `SharedReveal` may all take real values.
- **Sign of a charge.** The old `Precision.route_nonneg` used the sign of the earlier schedule on a single route. Preserve that implication with its hypothesis explicit. In the new common-family result derive nonnegativity after (6), as in §3.2. The pointwise `Precision.common_fit` conclusion in `Witness` must still hold for any jointly touching proposal.
- **Physical contracts.** State the raw formulas and quantifiers in the audit, including which split is held fixed across rows, the signs in §§10–11, the two alternatives for future observations and the endpoint conventions. Preserve the finite-dimensional applications in I6. Keep the explicit two- and three-channel Gram calculations separate.
- **Verification.** Check the original 45 claims and I7, I11, I14 and I15 against their actual Lean declarations. Build with warnings as errors, run the independent audit and replay each proof module with `leanchecker -v`. Check transitive axiom use against `propext`, `Classical.choice` and `Quot.sound`.

**Compatibility with the current checkout.** The [16 December checkout](https://github.com/canvalidk/VD-mass-estimator-lean/compare/1a981059a5cf3c6337d80931d13c17aaafee7cfd...1adf96dd78963e2449c104151aef0489c65805fe) has the same 52 proof modules and root audit as the pinned baseline. An independent target imports `VDMass.Measured`. Keep that import available by re-exporting the one-body definitions under their existing names, including `Instrument.variance`, `Instrument.fitted` and `Instrument.K`. This avoids duplicating the proofs or importing the independent target into the core.

**Examples.** Run `python -m pytest -q tests/test_e28_layer1.py tests/test_e29_path2.py` from the tester root. The [one-body examples](../tests/test_e28_layer1.py) and [Path 2 examples](../tests/test_e29_path2.py) check calculations. They do not establish the universal claims.

I4, the alternative argument using variable precision, remains deferred. I16 stays in the [one-body explanation](e28-layer1-one-body.md), I17 is (10) used again in §9.3, and the [clarifications](e28-clarifications.md) guide I18–I21 for the later English presentation. No coverage rule enters this stage.

---

## Supplement outside the original Stage B scope

The following two calculations appeared in the previous draft. Neither is a dependency of I11 or of the 45 baseline claims.

### Three tests for exact coupled data

**Inputs and measurement.** This is an additional Stage A corollary. Let $x_0,y_0>0$ and suppose every row in history $n$ has $F_i=x_0a_i$, $G_i=y_0a_i$. Counts, accelerations and positive isotropic precision triples $(\alpha_i,\beta_i,\gamma_i)$ for independent channels may vary freely. The true point of $X$ is $(x_0+y_0,x_0/(x_0+y_0))$. The labelled surface sharpens there exactly when the total profile sharpens at $x_0+y_0$, and both are equivalent to

$$
B_n=\min\{H_n(2x_0,y_0),\,H_n(x_0,2y_0),\,H_n(2x_0,2y_0)\}
\longrightarrow\infty.
$$

To prove this define $v$ by dividing $(r_0,r_1/x_0,r_2/y_0)$ by its largest component. The divisor is continuous and strictly positive on $X$, including the infinite edge, since the $r_j$ are nonnegative and sum to one. Thus $\max v_j=1$ and the range $R=1-\min v_j$ vanishes precisely at the truth. For a row set $(w_0,w_1,w_2)=(\alpha,\beta x_0^2,\gamma y_0^2)$. Factoring out the true scales in the three residuals reduces the correction to minimising $\sum_j w_j\|a-v_j u'\|^2$ over $u'$. The common normalisation merely rescales this free vector. Completing the square yields

$$
K=\|a\|^2
\frac{\sum_{j<k}w_jw_k(v_j-v_k)^2}{\sum_j w_jv_j^2}.
$$

Sort the three entries of $v$ and cut at the larger adjacent gap, at least $R/2$. This separates one index from the other two, with the same partition for every row. Since the quotient is invariant under common rescaling, we can represent the three test splits by $(1,2,1),(1,1,2),(1,2,2)$. One of them gives this partition. Its squared differences are one across the cut and zero within the groups. Its denominator is at least $\sum_j w_j$, whereas the candidate's normalised denominator is at most $\sum_j w_j$. Comparing rows and summing gives

$$
\overline H_n(M,t)\ \ge\ (R^2/4) B_n.
$$

Outside any open neighbourhood of the true point, compactness bounds $R$ away from zero if the complement is nonempty. Divergence of $B_n$ thus gives uniform exclusion there, and the truth costs zero. Projecting to the total preserves sharpening by taking the preimage of any total neighbourhood. Conversely each test split has a fixed wrong total. Its cost dominates the profile at that total, so sharpening of the profile forces all three test costs to diverge. This argument uses exact compatibility and the diagonal row formula throughout.

Each of the three checks matters when precisions vary freely. Take one exact scalar row with $a=x_0=y_0=1$. Give the index isolated by the omitted test weight one and the other two indices weight $n$. The omitted cost stays bounded because its numerator is $2n$ and its denominator is at least $2n$. Both other tests separate the two high-weight indices and cost at least $n^2/(4+8n)$.

### Opposite net forces

**Exact histories.** Let $p_0,q_0>0$ be the true inverse masses. Suppose each row is $(F_i,p_0F_i,-q_0F_i)$ with independent isotropic errors and arbitrary positive row precisions. Apply $R$ to every row. The three tests above are now

$$
H_n(2p_0,q_0),\qquad H_n(p_0,2q_0),\qquad H_n(2p_0,2q_0).
$$

Divergence of all three is equivalent both to uniform exclusion away from the true labelled inverse split and to uniform exclusion away from $\mu_0=(p_0+q_0)^{-1}$ by $L_n$. Indeed the transformed data satisfy the shared-acceleration hypotheses above exactly, and inversion carries neighbourhoods of $p_0+q_0$ to neighbourhoods of $\mu_0$. Each test changes the reduced mass, and its joint cost bounds that wrong reduced cost from above. The last test halves both physical masses. Repetition of one exact row at fixed precision with $F\ne0$ suffices since all three row costs are strictly positive.
