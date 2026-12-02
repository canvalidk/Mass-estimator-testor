# E24 · Exact common-instrument calibration on the physical arc

This calculation uses the Gaussian splitting of T75 and audits the common-instrument numerical inversion at commit `279dd8d`. The angle measures distance between whitened force–acceleration lines. Write its allowed range relative to the candidate as $[-L,R]$, with $L,R\ge0$ and $0<L+R\le\pi$. All computations below condition on the observed vector along the candidate, $T$.

## The one-dimensional integral

Set $t=\lVert T\rVert$. Resolve the independent standard Gaussian residual $S$ into its component $Z$ along $T$ and squared perpendicular length $W$. Then $Z\sim N(0,1)$, $W\sim\chi^2_{n-1}$, independently. For $n=1$, $W=0$. When $T=0$ choose any fixed direction for $Z$. Rotating the fitted line by $\delta$ gives the reduction in residual cost

$$
G(\delta)=(Z^2+W-t^2)\sin^2\delta+2tZ\sin\delta\cos\delta .
$$

The physical LR rise $D$ is the maximum of $G$ over the allowed arc. At threshold $c>0$, the candidate itself contributes zero, so any successful competitor has $\sin\delta\ne0$. Divide $G\ge c$ by $\sin^2\delta$ and set $u=\cot\delta$. The rejection tail conditional on $Z=z$ is the probability that

$$
W\ \ge\ \min_{u\in U}\{c(1+u^2)-2tzu+t^2-z^2\},\qquad
U=(-\infty,-\cot L]\ \cup\ [\cot R,\infty).
$$

Omit the left ray at $L=0$ and the right ray at $R=0$. A side of length $\pi$ covers the entire real line. The minimizing $u$ is the point of $U$ closest to $tz/c$. Thus the conditional probability uses the chi-square upper tail at this minimum and equals one whenever the threshold is nonpositive. Integrating against the standard normal density yields the exact mathematical p-value. This proves the piecewise-quadratic construction. An implementation may reflect $z$ because its law is symmetric. Direct endpoint distances avoid losing the shorter distance when subtracting nearly equal angles.

## A resolved interior candidate can fall inside the endpoint tolerance

Take unit noise, arc $[0,\pi/2]$, $L=5\times10^{-15}$, $t=10^{16}$, $c=1.8^2$. The physical arc contains both displacements $\pm\arctan(1.8/t)$. In one dimension the unconstrained rise is $z^2$. At $z=\pm1.8$, the corresponding allowed line fits exactly. For larger positive $z$ the same positive displacement yields at least $c$, since its gain increases with $z$. Reflection gives the negative case. Consequently $D\ge c$ exactly for $|Z|\ge1.8$, giving

$$
p_{\rm true}=2\Phi(-1.8)=0.0718606382258516 .
$$

In 3D, $W\sin^2\delta\ge0$ gives the same number as a **lower bound**. The observed data may still have zero perpendicular components. For example take $F=(51.8,0,0)$, $a=(10^{16},0,0)$, $m=5\times10^{-15}$. The observed pair fits a positive mass exactly. Its rise at the candidate is the squared residual $(51.8-m10^{16})^2/(1+m^2)$, within roundoff of $1.8^2$. Both trial lines still fit within the allowed angular arc. The lower bound exceeds 0.0718.

At the audit commit the numerical function classified $L\le10^{-14}$ as the lower endpoint. For both the scalar example and this unrestricted 3D example, the public p-value at the audit commit is 0.0359303191129260. The reported interval starts at $5.015514637305037\times10^{-15}$, excluding the candidate. Its exact conditional test includes it. The relevant resolution scale is $1/t$ radians. Here the lower endpoint is 50 such units away.

**Coverage consequence of snapping.** Fix any $0<L<10^{-14}$ in this right-angle geometry and let the true push grow. In exact arithmetic the fitted along-line length $t$ diverges in probability. At fixed $z,w$, the unlimited-line maximum tends to $z^2$ by diagonalizing the two-column scatter matrix. Equivalently, maximize its local limit $2zx-x^2$ with $x=t\delta$. The maximizing displacement tends to zero, hence is eventually available on either side of this fixed interior candidate. Snapping away one side instead gives a conditional simulated rise tending to $(Z_+)^2$, up to reflection. Its atom at zero has probability one half, and its tail at any $c>0$ is $\Phi(-\sqrt c)$. Dominated convergence, followed by continuity at the positive critical value, gives actual limiting rejection $P(\Phi(-|Z|)\le0.05)=0.10$. This limit concerns the angular snapping operation in otherwise exact arithmetic. The finite example above separately tests the actual executable.

## Zero along-line energy on an obtuse arc

At $t=0$, $D=\lVert S\rVert^2 h$, with $h=\max_{[-L,R]}\sin^2\delta$. Whenever the allowed rotations reach a right angle, $h=1$. Otherwise it is the larger of the two endpoint sine squares. At $L=0$, $R=2\pi/3$, $c=3.5$, $n=1$, the correct tail is $2\Phi(-\sqrt{3.5})=0.0613688291394022$. This is a positive-definite common instrument, with force–acceleration correlation $1/2$. The former branch for $t^2\le10^{-30}$ uses the far endpoint, where $h=3/4$, and returns 0.0307535612592746. The same discrepancy persists for sufficiently small positive energies by continuity of the ideal positive-threshold tail and of the endpoint approximation. Observing $T=0$ exactly has probability zero under nondegenerate Gaussian noise. Setting the true physical push to zero still leaves a random $T$.

## Repair and its scope

The exploration implementation now retains both admissible cotangent rays whenever both angular distances are positive and uses the zero-energy formula precisely at zero. It evaluates the shorter endpoint distance directly from channel geometry, using the reciprocal coordinate for very large masses. Reflection leaves the null law invariant. For the 3D strong-signal witness the revised p-value is 0.0718606382258521 and the reported interval begins at approximately $4.98400\times10^{-15}$. The scalar zero-energy obtuse-arc p-value is 0.0613688291394021.

## A finite rise above a large absolute cost

For one unit-noise scalar pair $F=-s$, $a=s$, both physical endpoints minimize the cost at $s^2$. The exact cost rise and along-line energy simplify to

$$
D(m)=\frac{2s^2m}{1+m^2},\qquad \tau(m)=\frac{s^2(1-m)^2}{1+m^2}.
$$

At $s=10^7$, $m=3\cdot10^{-14}$, the rise is approximately six. The scalar Gaussian strip calculation gives $p=0.0071529392$. At the audit commit a rise below $10^{-13}K(m)$ was treated as zero and the p-value was one. At $s=10^9$, $m=3\cdot10^{-18}$, subtracting the two squared costs can also erase the rise altogether in binary64. The corrected scalar test returns approximately 0.0071529392 in both examples.

More generally the common-instrument cost is $(A-2Bx+Cx^2)/(1-2\rho x+x^2)$ in slope $x$. If zero minimizes it, subtracting $A$ in the numerator gives $2(\rho A-B)x+(C-A)x^2$. If infinity minimizes it, subtracting $C$ gives $(A-C)+2(\rho C-B)x$. If the minimum $k$ is at an interior slope $v$, the numerator of $K-k$ has a double root and equals $(C-k)(x-v)^2$. Its coefficient can itself be recovered from the curvature as

$$
C-k=\frac{(C-A)+2(B-\rho C)v}{1-2\rho v+v^2}.
$$

The reciprocal chart supplies the symmetric expression near infinity. These identities let an implementation compare a small absolute rise with its reference law even when the observed residual is enormous. A proportional tolerance on the overall cost range could also treat a genuinely informative, almost-perpendicular 3D series as flat. The compact curve is constant precisely when $A=C$ and $B=\rho A$; the code now tests those coefficients.

The implementation still approximates the remaining one-dimensional quadrature and searches for numerical interval edges. This derivation supplies the continuous candidate test, and the regression cases demonstrate its evaluation at specific inputs. A certified error bound for every numerical decision would require additional work. Executable checks are in `tests/test_e24_arc_calibration.py`.
