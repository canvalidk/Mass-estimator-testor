# One body, two instruments and a persistent mass

*Layer 1 · E28 · English proof draft · 15 December 2026*

A force sensor reads $4$ N. An accelerometer reads $2$ m/s². Both have a standard
deviation of one in their respective units. The readings agree exactly with a
mass of $2$ kg. How much do they count against $1$ kg?

Newton tells us which pairs would agree with $1$ kg. The instruments tell us
how expensive it is to change each reading. One question remains. **Why must
the cost of the pair be the least sum of the two corrections?**

We answer that question first. Then we ask what we have to remember when the
body is pushed again, and when the measurements eventually exclude every mass
outside a chosen tolerance.

We keep the declared Gaussian instruments. The arguments use their quadratic
correction costs. We make no probability or coverage claim. A *winner* is any
mass of least cost, including a limiting endpoint if it wins.

## 1. Change just one display

Fix a candidate mass $m>0$ and one trial. The net force $F$ and acceleration
$a$ can be vectors. We start with unrestricted motion and independent
isotropic errors, with positive variances $v_F$ and $v_a$ per component.
Hold the instrument and any earlier trials fixed.

A proposed true acceleration $u$ fixes the true force at $mu$. The two
squared corrections in noise units add up to

$$
L_{F,a}(u)=\frac{\lVert F-mu\rVert^2}{v_F}
          +\frac{\lVert a-u\rVert^2}{v_a}.
$$

Call the unknown cost of the completed trial $P(F,a)$, a finite real number.
We have yet to say how $P$ relates to $L$.

### What we require

Compatible readings cost zero, so $P(mu,u)=0$ for every $u$.

For **each** reading $(F,a)$ there must be **one** proposal $u$ that works in
both of the following comparisons, for **every** replacement $F'$ or $a'$.

$$
\begin{aligned}
P(F',a)-P(F,a)
&\le \frac{\lVert F'-mu\rVert^2-\lVert F-mu\rVert^2}{v_F},\\
P(F,a')-P(F,a)
&\le \frac{\lVert a'-u\rVert^2-\lVert a-u\rVert^2}{v_a}.
\end{aligned}
\tag{1}
$$

If keeping the proposal would save one unit, the completed calculation must
save at least one unit. In our example, at $m=1$, suppose the proposal is
$u=3$. Changing the force from $4$ to $3$ saves one unit. Changing the
acceleration from $2$ to $3$ instead also saves one unit. The same proposed
true pair $(3,3)$ has to justify both comparisons. We will prove that this is
the only proposal that works.

**Where does (1) come from?** In the [two orders of opening the sensors](../docs/Layer1Overview.md),
open the force sensor last. The earlier charge for the old proposal sees only
the acceleration and the proposal. It stays fixed when the force changes.
The old proposal attained the old minimum and remains available for the new
minimum. Subtract the two bills and the earlier charge cancels. This gives the
first inequality. Open the accelerometer last to get the second. The common
fit in the two orders supplies the same $u$.

This is the step the [three-sensor proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/ThreeSensors.lean#L62-L69)
makes particularly clear. We can start the uniqueness proof here. We have
assumed neither $P(F,a)=L_{F,a}(u)$ nor that $u$ minimises $L$.

The common proposal matters. If each comparison could choose its own, even
$P=0$ everywhere would pass. Take $u=F/m$ for the first comparison and $u=a$
for the second. Each old display then has zero correction.

### Find the answer we expect

For a moment set $P$ aside. Complete the square in the two corrections.
Write $b$ for the acceleration that makes their sum least.

$$
\begin{aligned}
b&=\frac{m v_a F+v_F a}{v_F+m^2v_a},\\
L_{F,a}(u)&=
\frac{\lVert F-ma\rVert^2}{v_F+m^2v_a}
+\left(\frac{m^2}{v_F}+\frac{1}{v_a}\right)\lVert u-b\rVert^2.
\end{aligned}
\tag{2}
$$

This is the fixed-mass calculation behind
[total least squares](https://doi.org/10.1137/0717073).
Taking $P(F,a)=L_{F,a}(b)$ works. It costs zero on compatible readings,
and after either change we can always try the old $b$ before minimising again.
Charging each display its own squared correction also realises both opening
orders.

**Could any other rule pass (1)?** This is the part that completing the square
alone leaves open.

### Why the two comparisons determine the cost

Let $p=F-mb$ and $q=a-b$ be the two discrepancies left at $b$. Equation (2)
gives the balance

$$
\frac{mp}{v_F}+\frac{q}{v_a}=0.
\tag{3}
$$

Start with the compatible pair $(mb,b)$. Put back a fraction $x$ of the force
discrepancy and a fraction $y$ of the acceleration discrepancy. We allow any
real $x,y$ so that all the comparisons below are available. Write

$$
F_x=mb+xp,\qquad a_y=b+yq,\qquad
H(x,y)=L_{F_x,a_y}(b)-P(F_x,a_y).
$$

In our example $(F_x,a_y)=(3+x,3-y)$. Raising $x$ puts the force
back towards $4$, and raising $y$ puts the acceleration back towards $2$.
Here $b$ stays fixed. At the start $H(0,0)=0$. At the actual reading we want
to show $H(1,1)=0$.

At $(F_x,a_y)$ take the proposal $u$ supplied by (1). Change the force by
$hp$. Subtract the change allowed by (1) from the change in the bill for $b$.
The squared step cancels, leaving $2hmp\cdot(u-b)/v_F$. For the acceleration
step $hq$ the same calculation gives $2hq\cdot(u-b)/v_a$. By (3) these are
opposites. Thus, for every real step $h$,

$$
H(x+h,y)\ge H(x,y)+ch,\qquad
H(x,y+h)\ge H(x,y)-ch,
\quad c=\frac{2mp\cdot(u-b)}{v_F}.
\tag{4}
$$

The number $c$ can change from point to point. **Averaging the two possible
moves cancels it at every step.** The average of the two new values of $H$
is at least the old value.

To go from $(0,0)$ to $(1,1)$ we would like to move both displays together.
Try two steps of size one, changing just one display at each step. The four
possibilities end at $(2,0)$, $(1,1)$, $(1,1)$ and $(0,2)$. Half have reached
the destination. Taking many smaller steps brings the endpoints close to
the destination on average. Here is the precise argument.

1. Choose a positive integer $n$. At each of $n$ steps, advance either $x$ or
   $y$ by $2/n$. Average equally over the two choices at every step. By (4)
   the final average of $H$ is at least $H(0,0)$.
2. Every path ends at $(1+s,1-s)$ with $|s|\le 1$. The half-difference
   $s=(x-y)/2$ starts at zero. At each step the average of its two possible
   new squares is $s^2+1/n^2$. The final mean square is therefore $1/n$,
   and the mean of $|s|$ is at most $1/\sqrt n$.
3. We need to bound $H$ near the destination. For either display separately,
   (4) puts a straight line below the graph through each point. Consequently
   the graph lies below the chord between any two points. To see this, take
   the line at the intermediate point and average its two endpoint values
   with the weights giving that point.

To apply this chord bound, let $M$ be the largest of the nine values of $H$ on
$\{0,1,2\}^2$. Interpolate first in one display and then in the other between
$1$ and the appropriate neighbour, $0$ or $2$. The central value has weight
$(1-|s|)^2$. All other values are at most $M$. Hence

$$
H(1+s,1-s)\le H(1,1)+2|s|\bigl(M-H(1,1)\bigr).
$$

Averaging gives

$$
H(0,0)\le H(1,1)+\frac{2(M-H(1,1))}{\sqrt n}.
$$

This holds for every $n$, so $H(0,0)\le H(1,1)$. Start at $(1,1)$ instead,
take steps of $-2/n$ and use the nine points $\{-1,0,1\}^2$ around the new
destination. We obtain the reverse inequality. No smoothness, continuity
or sign assumption on $P$ entered the argument.

Since the original reading was arbitrary, we have proved

$$
\boxed{P(F,a)=\min_u L_{F,a}(u)=
\frac{\lVert F-ma\rVert^2}{v_F+m^2v_a}.}
\tag{5}
$$

### Why the proposal itself is forced

Take any $u$ that passes (1) at $(F,a)$. Keep $F$ and choose the new acceleration
so that this particular $u$ becomes the least-cost fit. Solving (2) gives

$$
a'=u+\frac{m v_a}{v_F}(mu-F).
$$

We now know $P(F,a')=L_{F,a'}(u)$. The second inequality of (1) therefore
gives $P(F,a)\ge L_{F,a}(u)$. Equation (5) gives the reverse inequality.
The positive square in (2) forces $u=b$.

For the original displays $(4,2)$ at $m=1$ we get $b=3$ and $P=2$. Changing
the force to $3$ lowers the cost to $1/2$. Keeping $b=3$ would have lowered
it to $1$. Refitting saves the extra half unit.

This recovers the completed cost and fit of the original sensor argument.
At a reached fit the earlier charge is the completed cost less the last
correction, so its value is recovered too. The instrument charges and the
common proposal remain physical premises. Newton's law by itself supplies
only the compatible pairs.

### From one push to a history

Apply the same reasoning to the additional cost of each new trial for every
fixed past. The argument fixes that increment regardless of the past. Starting
from zero, we have to add (5) over the trials at the **same mass**. Each push
gets its own fitted acceleration. This distinction also explains why two bodies
that share a single acceleration in a trial must be fitted together.

## 2. What must we remember for the next push?

Suppose two histories give the same best mass today. Will they still agree
after the same new reading? One copy of $(4,2)$ and ten copies both favour
$2$ kg. Append $(2,4)$ to each. The first history now favours $1$ kg,
while the second still favours a mass above $1$ kg. We will see why below.

Assume in this section that the past trials have the same known ratio
$\rho=\sigma_{F,i}/\sigma_{a,i}$ of sensor standard deviations. Put each
reading in its own noise units and express mass in units of $\rho$. This gives

$$
f_i=F_i/\sigma_{F,i},\qquad \alpha_i=a_i/\sigma_{a,i},\qquad t=m/\rho.
$$

Write $K(t)$ for the history cost at mass $\rho t$. Define

$$
A=\sum_i\lVert f_i\rVert^2,\qquad B=\sum_i\lVert \alpha_i\rVert^2,\qquad
C=\sum_i f_i\cdot \alpha_i,\qquad D=A-B.
$$

Adding (5) gives

$$
\boxed{K(t)=\frac{A-2Ct+Bt^2}{1+t^2}
=B+\frac{D-2Ct}{1+t^2}.}
\tag{6}
$$

The first form shows that three numbers give the entire absolute curve. We
can get them back from $K(0)=A$, $K(\infty)=B$ and $K(1)=(A+B)/2-C$.
Equivalently, values at three distinct finite slopes determine the quadratic
$(1+t^2)K(t)$.

The second form shows that **two numbers suffice for all future winners**.
If two histories share $D$ and $C$, their costs differ by a constant.
Adding the same further costs to both leaves every tie and every winner the
same, including at $0$ and $\infty$.

The constant can matter. Append the two readings $(1,0)$ and $(0,1)$ in noise
units. Together they add exactly one to every cost. No future winner detects
this change, but a correction budget can.

### Can future winners tell us both numbers?

Yes. Imagine two separate continuations of the **same** history. In the first
append $(2r,r)$ and in the second append $(r,2r)$, in noise units with the
same ratio $\rho$. One spatial direction suffices. Swapping the readings
leaves their product unchanged and reverses the difference of their squares.

| Extra reading | New difference of squares | New product sum |
| --- | --- | --- |
| $(2r,r)$ | $D+3r^2$ | $C+2r^2$ |
| $(r,2r)$ | $D-3r^2$ | $C+2r^2$ |

Choose $r>0$ large enough that $E=C+2r^2>0$. For either updated curve $U$,
write $d$ for its new difference of squares. The equation

$$
t-\frac{1}{t}=\frac{d}{E}
$$

has exactly one positive solution, because the left side increases from
$-\infty$ to $+\infty$. To see why that solution wins, subtract its cost
from (6) at any other slope $s$ and substitute $d=E(t-1/t)$. The difference is

$$
U(s)-U(t)=\frac{E}{t}\,\frac{(s-t)^2}{1+s^2}.
\tag{7}
$$

This is strictly positive for every other slope, including the limit at infinity.

Let $t_+,t_-$ be the two winning slopes and set $w_\pm=t_\pm-1/t_\pm$.
Then $Ew_+=D+3r^2$ and $Ew_-=D-3r^2$. Subtract and add to obtain

$$
\boxed{E=\frac{6r^2}{w_+-w_-},\qquad C=E-2r^2,\qquad
D=\frac{E}{2}(w_++w_-).}
\tag{8}
$$

For the single original reading $(4,2)$, take $r=2$. Repeating it leaves
the winner at $2$. Appending $(2,4)$ instead gives a winner at $1$.
Thus $w_+=3/2$ and $w_-=0$. Equation (8) returns $C=8$ and $D=12$,
exactly $4\cdot2$ and $4^2-2^2$.
With ten original copies the swapped reading leaves $d=10\cdot12-12>0$.
The winning slope then exceeds $1$ since $t-1/t=d/E>0$.

**The converse follows.** If two histories have even one winner in common
after every possible extra reading, choose $r$ large enough for both histories.
Each continuation now has a unique winner, so (8) recovers the same $D,C$
for both. Together with (6) this proves equivalence.

There is no universal finite choice of $r$ for histories of unbounded size.
For any proposed $r$, a history consisting of $(r,-2r)$ makes the first
continuation flat. With a known bound $A+B\le R$, taking $r^2>R/4$ suffices since
$2|C|\le A+B$. Without a bound one can increase $r$ until both continuations
have unique interior winners. Indeed, if the updated product sum is nonpositive,
the cross term contributes a nonnegative amount to a weighted average of
the two endpoint costs in (6). An interior slope cannot then be the unique
winner. The two successful readings are
hypothetical alternatives, each added to the original history.

This is the one-body counterpart of the [six quantities for absolute cost
and five for winners](../docs/TwoBodyClaims.md) with a shared acceleration.
The conclusion here concerns actual histories with one common ratio. It
does not settle the problem for mixed ratios or arbitrary proposed summaries.
Even the absolute curve alone can lose the active count used in
[T91](../definition/theorems/T91.md). A single $(4,2)$ and four copies of
$(2,1)$ give identical curves and different counts.

## 3. When do exact readings exclude every wrong mass?

Let $m>0$ now denote the **true** mass. Consider a sequence of finite histories.
Every trial in every history satisfies $F_i=m a_i$ exactly. The pushes,
numbers of trials and positive variances may change freely. We no longer
require a common ratio of sensor deviations. Write $K_n(x)$ for the cost at
physical mass $x$ in history $n$.

The true mass always costs zero. We want something stronger. Given any
tolerance around $m$ and any finite correction budget, eventually **all**
candidates outside that tolerance should exceed the budget. This includes
candidates that change with $n$, as well as $0$ and $\infty$.

**It is necessary and sufficient that $K_n(2m)$ tend to infinity.**

Necessity is immediate. Twice the true mass is outside, for example, a
50% tolerance. For sufficiency, we can give an explicit bound.

### Compare each trial with twice the true mass

At the candidate $tm$, the cost of a single exact trial is

$$
k(tm)=\frac{(t-1)^2m^2\lVert a\rVert^2}{v_F+t^2m^2v_a}.
$$

- For $0\le t\le2$ the denominator is at most its value at $2$. Hence
  $k(tm)\ge(t-1)^2k(2m)$.
- For $t\ge2$ we have $1\le t-1$ and $t\le2(t-1)$. The denominator is
  therefore at most $(t-1)^2(v_F+4m^2v_a)$. Hence $k(tm)\ge k(2m)$.
  The same holds at infinity by taking the limit.

Add these inequalities over the trials. For every relative tolerance
$0<\delta<1$ we obtain

$$
\boxed{|t-1|\ge\delta\quad\Longrightarrow\quad
K_n(tm)\ge\delta^2 K_n(2m).}
\tag{9}
$$

The factor on the right is independent of the candidate and the instruments.
This proves uniform exclusion outside every fixed tolerance.

Consider our original reading $(4,2)$ once more. The true mass is $2$ kg.
At $4$ kg the cost of each copy is $16/17$. After $n$ exact copies, at the
same instrument precision throughout, the cost is $16n/17$. Even if the
candidate changes with $n$, every mass at least 10% away from $2$ kg costs
at least $16n/1700$.

The [earlier sufficient condition](../docs/Layer1Claims.md) follows at once.
Retain a fixed nonzero acceleration and send both sensor deviations to zero.
That one term in $K_n(2m)$ diverges. Repetition gives a second way to reach
the same conclusion. Nothing here assumes that noisy repetitions will
happen to be exact.

### Two independently measured bodies

Let the true masses be $m_1,m_2>0$. As in [T74](../definition/theorems/T74.md),
we can ask for the total mass or the reduced mass,

$$
g(x,y)=x+y\qquad\text{or}\qquad g(x,y)=\frac{xy}{x+y},
$$

using the continuous endpoint values. At a proposed composite mass $M$ we
minimise $K_{1,n}(x)+K_{2,n}(y)$ over **one split** satisfying $g(x,y)=M$.

For either composite the same uniform exclusion holds **if and only if each
body passes its own twice-mass test**.

Both formulas increase with either positive mass. Scaling both masses by
the same factor scales the answer by that factor. So if both proposed
masses lie strictly within a relative tolerance $\delta$ of their truths,
the composite lies strictly within that tolerance too. For a composite
outside it, every split must therefore pay at least

$$
\delta^2\min\{K_{1,n}(2m_1),K_{2,n}(2m_2)\}.
$$

Minimising over splits preserves that bound. Conversely, $g(2m_1,m_2)$ is
a fixed wrong composite. Its cost is at most $K_{1,n}(2m_1)$ because we can
leave the second body at its truth. If the composite excludes every fixed
wrong value, this upper bound must diverge too. Exchange the bodies to finish.

This last argument uses independent histories. Two carts measured with one
shared accelerometer require the [joint fit](../definition/theorems/T94.md).

## Note on correlated errors and restricted directions

The same comparison in §1 also works with the [full joint cost](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Conditional.lean#L61-L105).
Here are the details for readers using those instruments.

Use the squared length $\lVert\cdot\rVert_Q^2$ from the declared positive
definite precision matrix. Write $z=(F,a)$ and let $S$ be the linear space of
compatible pairs $(mu,u)$ with $u$ in the allowed direction space. In (1)
use one proposal $w\in S$ and, for either single display change $z\to z'$,
require

$$
P(z')-P(z)\le\lVert z'-w\rVert_Q^2-\lVert z-w\rVert_Q^2.
$$

With a conditional last charge this is still exactly what survives subtraction.
The marginal charge for the unchanged display cancels.

Let $b_0$ be the closest compatible pair to $z$. Split $z-b_0=p_0+q_0$
into its force and acceleration parts, each zero on the other display.
In the proof of (4) use $b_0+xp_0+yq_0$ and compare the bill for $b_0$
with $P$. The two slopes now sum to
$2\langle z-b_0,w-b_0\rangle_Q=0$ because the projection residual is
orthogonal to $S$. The same averaging argument gives
$P(z)=\lVert z-b_0\rVert_Q^2$.

To identify $w$, change one display by $hd$. The least cost at $z+hd$
is at least $P(z)+2h\langle z-b_0,d\rangle_Q$. Indeed, expanding the
square against any compatible pair leaves this expression plus a
nonnegative square. The comparison above now gives

$$
2h\langle w-b_0,d\rangle_Q\le h^2\lVert d\rVert_Q^2.
$$

Taking arbitrarily small steps of both signs forces the inner product to
vanish. The two displays together span the observation space, so $w=b_0$.
Conversely the usual marginal and conditional charges sum to the full bill
and attain it at that pair in either order. With restricted directions this
argument concerns the full correction, **before** the explicit subtraction
of the mass-independent term in [claim 4](../docs/Layer1Claims.md).

## Scope and sources

These are English arguments for [Layer 1 claims 3, 8 and 14](../docs/Layer1Claims.md).
The [joint measurement motivation](https://github.com/canvalidk/VD-docs/blob/98c620542c10f75b9b8befb9251a64b1591c30b2/Newton-analysis/_note_why_mass_estimation/why_the_mass_entry_must_be_long_joint_measurement_d3.md)
explains why one can contemplate changing one observation while keeping the
other fixed. The [fixed instrument argument in T109 §2](https://github.com/canvalidk/Mass-estimator-testor/blob/84416932381c5cf4bc010d3670f9a552ef829bf5/definition/theorems/T109.md)
and the existing [two-display proof](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Diagonal.lean)
supply the starting point for §1. The chord argument is ordinary
[convexity in one variable](https://stanford.edu/~boyd/cvxbook/)
as in Boyd and Vandenberghe, §3.1, applied separately to each display.

The [quadratic curve](../definition/theorems/T73.md) and the
[original exact-data theorem](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/ArcLimit.lean)
are existing results. Equations (1), (8) and (9) give the proposed restatement,
recovery and stronger limit criterion respectively. The
[example checks](../tests/test_e28_layer1.py) exercise the formulas against
the tester. The new statements have not been formalised in Lean.
