# A fading third reading breaks E22, and a continuous full-block repair exists

Use [E22's conditional comparison](e22_conditional_repair.md) on one body. At 95%, take unit covariance in every scalar row and the three perfectly agreeing scalar readings \((4,4),(.8,.8),(\epsilon,\epsilon)\). For every \(\epsilon>0\) only mass 1 passes its angular test. At any other physical candidate the fitted vector and residual length are nonzero. A resampled perfect fit requires the residual direction to be one of the two directions parallel to the fitted row coefficients. These have zero sphere probability. The three-row cutoff is consequently \(q=\chi^2_{1,.95}=3.84146\ldots\). At exactly zero E22 deletes the third reading. Its repaired two-row floor gives the absolute cutoff
\[
 q/[(1-e^{-16})(1-e^{-.64})]=8.126\ldots.
\]
The pair's physical maximum is \(16.64\). At mass .35 its cost is \(16.64(1-.35)^2/(1+.35^2)=6.26316\ldots\). This mass is excluded for every positive third reading and lies strictly inside the recovered pair's set. With the repair below and \(\tau=1/2\), the cutoffs at \(\epsilon=.1,.01,.001,0\) are respectively \(8.079890,\ 8.126060,\ 8.126498,\ 8.126502\). The example concerns E22's conditional rule. Its separate common-instrument analytic rule already has a continuous cutoff.

## A continuous starting cutoff on each fixed instrument design

Write \(K_z(t)\) for the cost on the compact physical arc, \(k(z)=\min_t K_z(t)\), \(\ell(z)=\max_t K_z(t)\). The retained whitened coordinates have dimension \(2M\), grouped into blocks of dimension \(2d_i\), with \(M=\sum_i d_i\). Each candidate's signal space has dimension \(M\). The projectors and both extrema are continuous. Assume the single-body fixed-signal, conditional-spherical error model of E22, including positive-definite covariances on retained coordinates.

At confidence error \(a\) let \(U_a(z)\) denote E22's conditional absolute cutoff clipped to \(\ell(z)\). Keep all structural dimensions for this bulk calculation, even if some observed blocks are zero. For \(M=1\) use \(\ell\). For two scalar blocks retain E22's enlarged floor \(k+q_a/(p_1p_2)\), with \(p_i=1-\exp(-\|z_i\|^2/2)\), \(q_a=\chi^2_{1,1-a}\), and use \(\ell\) when a factor vanishes. E22's conditional proof supplies coverage on each error sphere. The zero-radius case contains the truth. The cutoff obeys \(0\le U_a(z)\le\|z\|^2\).

The transfer below needs continuous bulk and boundary cutoffs. E22 leaves the raw supremum's continuity open on unrestricted data. A continuous majorant resolves that dependency. Let \(d(z)=\sqrt{k(z)}\). For \(d(z)>0\), put
\[
 \lambda(z)=2+(1+\|z\|)^3+1/d(z),\qquad
 J_a(z)=\sup_{w\in\mathbb R^{2M}}
    \{\sqrt{U_a(w)}-\lambda(z)\|w-z\|\},\qquad
 A_a(z)=\min\{\ell(z),J_a(z)^2\}.
\]
At \(d(z)=0\) set \(A_a(z)=U_a(z)\). The particular growth and coefficients of \(\lambda\) are choices. Taking \(w=z\) shows \(J_a\ge0\) and \(A_a\ge U_a\). Since \(\sqrt{U_a(w)}\le\|w\|\), every nonnegative contribution has
\[
 \|w-z\|\le \|z\|/(\lambda(z)-1).
\]
On a neighborhood of any point with \(d>0\) the supremum can therefore be restricted to a common bounded ball. As functions of \(z\), its summands are equicontinuous there because only the penalty depends on \(z\). Their supremum is continuous, regardless of the regularity of \(U_a(w)\).

For \(M=1\) the raw bulk is the continuous maximum \(\ell\). For \(M\ge2\), at an exactly fitting observation \(z_*\) the raw bulk is continuous. To see this, take \(z_j\to z_*\). A sequence of reference passes with costs bounded away from zero would have a subsequence of candidate angles converging to \(t\), with residual length bounded below and fitted length bounded below by the E22 radial gate. Meanwhile \(k(z_j)\to0\). In the limit, a residual redraw has zero probability of an exact physical fit by E22's finite-root argument for arbitrary instrument blocks. Coupling the varying residual frames and applying bounded convergence gives ranks tending to zero, contradicting the reference pass. Thus the supremum of passing costs tends to zero. The clipped floor is continuous, including a vanishing two-scalar confirmation factor, where the full ray is retained in a neighborhood. The case \(z_*=0\) follows from \(U_a\le\|z\|^2\). As \(z\to z_*\) through \(d>0\), the displayed support radius tends to zero. Raw continuity at \(z_*\) now bounds \(J_a\) from above by \(\sqrt{U_a(z_*)}+o(1)\). The choice \(w=z\) gives the other bound. This proves full data continuity of \(A_a\) on each fixed design.

Use this majorant as the seed for a single vector block or for two scalar blocks. Assign zero cost on the empty observation. A single scalar has cutoff \(\ell\). A singleton vector block tends continuously to the empty cutoff as its data vanish. For two scalar rows, the enlarged floor keeps the whole ray in a neighborhood of one occupied row with the other zero. At a general noncollinear two-row input, the seed may enlarge E22's original conditional set. At perfect two-row fits it agrees exactly, as it does whenever E22 already retains the whole ray. The transfer also recovers other continuous covered lower-dimensional caps on their faces if they include the clipped floor \(\min(\ell,k+q_\alpha)\) and agree on intersections where several blocks vanish. These two conditions hold for the specified seeds.

## Vector blocks and the probability budget

Apply the following induction to the remaining designs with at least two blocks. Fix \(0<\tau<1\) before the data. Let \(C_{-i}\) be the already constructed, clipped cap on deleting block \(i\), at the target error \(\alpha\). Put \(E_i=\|z_i\|^2\). Choose \(b_i^2\) as the \(\tau/n\) **lower** quantile of \(\mathrm{Beta}(d_i,M-d_i)\), where \(n\) is the number of blocks, and let
\[
 F_i=\max\{C_{-i}+E_i,\ E_i/b_i^2\}.
\]
At the true mass \(K\le R^2\), where \(R\) is the fixed error radius. Failure of \(F_i\) implies both failure of \(C_{-i}\) and \(E_i<b_i^2R^2\). Conditional on the omitted block's error, the others have uniform direction at their remaining radius. The omitted \(2d_i\) coordinates have density proportional to \((1-\|x\|^2/R^2)^{M-d_i-1}\) on the radius-\(R\) ball. The exponent is nonnegative. A translated ball cannot have more mass than its centered copy, as follows by layering concentric density superlevel balls. The centered squared fraction has the stated beta law. Integrating the conditional failure probability bounds each face failure by \(\alpha\tau/n\). This extends the E20 scalar face bound to every finite positive block dimension.

The interior allocation can preserve the full-level strong limit. Choose \(\beta=\eta=\alpha(1-\tau)/2\). Write \(P=A_\alpha(z)\), \(S=\max(P,A_\beta(z))\). For the lower \(\eta\) quantile \(v\) of \(\mathrm{Beta}(M/2,M/2)\), set
\[
 T=(2+\max_i b_i)^2/v,\quad e=\min_i E_i,\quad
 h=\operatorname{clip}_{[0,1]}(e/(TS)-1),\quad B=(1-h)S+hP .
\]
Use \(B=0\) when \(S=0\). This is continuous since \(0\le B\le S\). Whenever \(h>0\), \(S<e/T\).

For fixed true block signals \(\mu_i\) and positive \(R\), split the proof into two cases. If all \(\|\mu_i\|\ge(1+b_i)R\), the triangle inequality gives \(E_i\ge b_i^2R^2\) for every outcome. No face can fail, and \(B\ge P\) gives failure probability at most \(\alpha\). Otherwise choose one susceptible block \(i\), determined by these fixed parameters. Its measured energy always obeys \(E_i\le(2+b_i)^2R^2\). A truth accepted by the strict cap \(S\) but rejected by \(B\) must have \(h>0\), so
\[
 K/R^2\le S/R^2<e/(TR^2)\le v.
\]
At truth \(K/R^2\) is the squared projection fraction onto the residual \(M\)-space and has the \(\mathrm{Beta}(M/2,M/2)\) law. The switch therefore adds at most \(\eta\) failure probability in this case. Strict-bulk failure costs at most \(\beta\), and all faces together cost at most \(\alpha\tau\). Their sum is exactly \(\alpha\). Thus \(\min(B,F_1,\ldots,F_n)\) is covered in both cases. No uncertain radius, latent signal, or estimated classification is used to compute the cap.

## Exact values on every padding face

For positive energies define \(w_i=(1/E_i)/\sum_j(1/E_j)\) and \(L=e^{-e}\sum_i w_i C_{-i}\). At a zero row assign \(L\) its inherited delete-block value. If several blocks vanish these values coincide by induction. For any approaching observation the total weight on blocks with nonvanishing limit tends to zero, while each cap indexed by a vanishing block tends to the same inherited value. This gives continuity of \(L\), including simultaneous padding at unequal rates. The final cap is
\[
 C=\min\{\ell,\ \max(k+q_\alpha,L,\min(B,F_1,\ldots,F_n))\}.
\]
It retains fixed-radius coverage, cost ordering, and a relative neighborhood of every physical minimizer. When \(E_i=0\), \(F_i=L=C_{-i}\); the surviving maximum and the clipped floor are compatible with \(C_{-i}\). Thus \(C=C_{-i}\) exactly and continuously. The numerical cutoff and every strict membership decision converge as a block fades. A tangency can still change the number of sublevel components.

## What contraction survives

Fix the design, an identifying true mass, a nonzero signal in **each** block scaled by \(s\to\infty\), and errors converging to a fixed vector. E22 gives \(U_a/s^2\to0\) for \(M\ge2\) at fixed \(a\) under these conditions. Its argument also applies to observations perturbed by \(o(1)\), since it passes to normalized vector and projector limits. The possible witnesses in the majorant have distance \(O(s^{-2})\) by the support inequality. It follows by subsequences that \(A_\alpha,A_\beta=o(s^2)\). Now every \(E_i\) grows as a positive constant times \(s^2\), so \(h=1\) eventually. Every \(F_i\) then exceeds the bulk cap. Since \(C_{-i}\le\|z\|^2\), the boundary lift vanishes exponentially. The floor is already in \(P\) after clipping. The transfer therefore equals \(A_\alpha\) eventually and the full physical set contracts.

The general conditional-width theorem gives a stronger conclusion on **every fixed positive-definite design with \(M\ge2\) and a nonzero leading signal in each block**. It proves convergence of the raw absolute cutoff for observations \(z_s=s\xi+\epsilon_s\) with \(\epsilon_s\to\epsilon\), at an interior or endpoint truth. Every contributing witness \(w_s\) has \(w_s=z_s+O(s^{-2})\), so it has the same limiting error and the same raw cutoff limit \(c_*\). This holds uniformly over those witnesses by the subsequence criterion. The nonnegative penalty bounds the limit superior of the majorant by \(\sqrt{c_*}\) before squaring, and \(w_s=z_s\) supplies the reverse inequality. Along exactly fitting observations the majorant already equals the raw cutoff. The two-scalar floor tends to \(q_\alpha\) since both energies diverge. Thus the final cutoff has limit \(c_*\) in every case. [Conditional-width theorem](e22_conditional_width.md).

In the theorem's local angle coordinate the interior half-width is
\[
 \max\{z_{1-\alpha/2},\,t_{M-1,1-\alpha/2}\sqrt{D/(M-1)}\},
\]
where \(D\) is the residual error energy orthogonal to the local tangent \(P'_{t_0}\xi\). The width is sharp in the specified normal-floor and linear-scatter family. At either endpoint the same cutoff limit gives the clipped interior interval for an inward error component \(Z\ge0\), and the unequal-tail endpoint cutoff for \(Z<0\). The local cost expansion is the same as in the conditional-width theorem. Its localization and strict crossings therefore give the same Hausdorff limits for the padded report. The raw conditional result also allows an individual block with zero leading signal. The padding proof above requires every block's signal to grow.

The calculator implements the vector transfer given its cap inputs and the entire repaired cutoff on exactly agreeing, mass-one data with independent, unequal diagonal channel variances. There each component costs \(x^2(1-m)^2/(v_F+m^2v_a)\). All components decrease up to mass 1 and increase thereafter, so the maximum is the larger endpoint cost. The raw bulk on these data is the clipped resolution floor by the zero-rank argument, including the stated two-scalar enlargement. On general data the majorant calls for optimization over a continuum of alternative observation vectors in \(2M\) dimensions. A verified numerical optimizer and a fixed-size carried state for it remain open. The tests check the strict decision reversal, two simultaneous vector/scalar fades, the two beta allocations and a noisy matched example where the switch recovers the full-level bulk. [Calculator](e22_padding.py), [checks](../tests/test_e22_padding.py).
