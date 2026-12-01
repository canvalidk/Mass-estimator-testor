# What the effective count forgets about repeat precision

Consider the E21 one-body scalar state consisting only of the physical cost curve \(K\) and \(c=\sum_i(1-\exp(-\|z_i\|^2/2))\). One common instrument has independent unit errors declared on both channels. On a nondegenerate physical arc the curve is exactly equivalent to the three entries of its whitened Gram matrix. We ask for a cost sublevel whose width both covers truth at every shared error radius and, on ordinary Gaussian repeats, measures the repeat motion of its own fitted mass. [Evidence and compatible dimensions](e22_dimension_from_evidence.md) · [Repeat-width theorem](e22_persistent_push.md)

**These two promises cannot both hold on this state.** One ordinary experiment and one legitimate mixture of the promised radii suffice. An interval with sharp repeat width in the ordinary experiment has limiting coverage **91.0375%** in the mixture at nominal 95%. Consequently some finite experiment at a fixed error radius undercovers. The argument permits arbitrary measurable functions of the pooled state, including discontinuous attempts to infer the hidden number of rows. For sharpness it uses convergence of the half-width to the point's repeat quantile in relative error. A claim of at least nominal coverage alone does not require that sharpness.

## Same body, different experiments

Use the same interior true line \(t=\pi/4\) (mass 1) throughout. Resolve each whitened reading into its parallel and residual coordinates \((U,V)\) at that line. Within a block take independent Gaussian pairs of common component variance \(\tau^2\), with fixed means \((\mu_i,0)\). Repeat the whole block independently \(n\) times, using the same fixed signals every time. Write \(s=\sum\mu_i^2/(M\tau^2)\) for a block of \(M\) rows.

* **A** has four rows, \(\tau^2=1\), and squared pushes \((32,0,0,0)\).
* **B** has three rows, \(\tau^2=4/3\), and three squared pushes summing to 32.

Each block has \(s=8\), and expected parallel energy, residual energy and cross term \((36,4,0)\). The Gaussian at scale \(\sqrt{4/3}\) is only a mixing distribution over the allowed radii on the full \(6n\)-dimensional error vector. An estimator that covers on every one of those spheres covers under the mixture. It receives exactly the same declared instrument in both experiments. No distribution of push sizes is an input.

We choose B's three fixed pushes to give exactly the same expected count as A. A row's expected contribution is
\[
 1-\frac{1}{1+\tau^2}\exp\!\left(-\frac{\mu_i^2}{2(1+\tau^2)}\right).
\]
In A the sum is \(5/2-e^{-8}/2\). In B the sums for energies \((32,0,0)\) and \((32/3,32/3,32/3)\) are \(3-(3/7)(2+e^{-48/7})\) and \(3-(9/7)e^{-16/7}\). These strictly bracket A's sum (approximately 2.1424, 2.4998 and 2.8692 respectively). Interpolate the three squared energies and apply continuity. Thus all four entries of the block's mean summary agree exactly.

## Why fluctuations in the summary cannot recover the missing row count

Matching means alone would be insufficient. In fact the two sequences of pooled-summary laws are *mutually contiguous*: every sequence of measurable summary events whose probability goes to zero in one experiment also has probability going to zero in the other.

To see this, write \(W=(\sum U^2,\sum V^2,\sum UV,c)\) for a block. In each experiment \(W\) has all moments and its distribution has a positive density component on an open ball. For the latter assertion place three rows at \((a,0),(b,0),(0,d_0)\) with \(0<a<b\) and \(d_0>0\). Vary the first parallel coordinate of each of the first two rows, the residual coordinate of the third, and the residual coordinate of the first row. The first two changes span parallel energy and count because the count derivatives divided by the energy derivatives are \(e^{-a^2/2}/2\) and \(e^{-b^2/2}/2\). The third change introduces residual energy and the fourth introduces the cross term. The Jacobian has rank four. Each Gaussian gives positive density near this configuration, for every choice of its finite means. Applying the inverse function theorem with the other coordinates as parameters gives the density component, and hence nonsingular covariance.

By the multivariate total-variation central limit theorem, each law of \((\sum_{j=1}^n W_j-n E W)/\sqrt n\) approaches its nonsingular normal law in total variation. The density component and moments above meet its hypotheses after a fixed whitening in each experiment. The common centering and normalization apply to the same observed statistic. The two limit normals have positive densities everywhere. Absolute continuity of one relative to the other takes vanishing probabilities of arbitrary varying sets to vanishing probabilities, and the two total-variation errors tend to zero. This proves contiguity, even though the limit covariance matrices may differ. [Bally and Caramellino, total-variation CLT](https://arxiv.org/abs/1407.0896)

## A forced precision loss if only the four numbers are carried

Let \(q=\chi^2_{1,.95}\) and write \(L_n\) for the report's absolute cost rise above its physical minimum, clipped to the physical cost range if necessary. In both experiments the physical fitted line is interior with probability tending to one and the observed eigenvalue gap is asymptotic to \(32n\). For a local sublevel, \(L_n\) is exactly this gap times its squared sine half-width. By the [repeat-width theorem](e22_persistent_push.md) sharp ordinary repeat width in A means \(L_n\to(9/8)q\) in probability. Both Gaussian floors are inactive at the relevant sharp quantiles. Contiguity transfers the same convergence to B, but the actual truth-cost rise in B tends in distribution to \((3/2)\chi^2_1\). The continuous limiting law gives
\[
 \lim_{n\to\infty}\Pr_B(t\text{ retained})
 =\Pr(\chi^2_1\le 3q/4)=0.91037489\ldots .
\]
More generally, any such quote with a deterministic limiting rise on A and coverage on every sphere must have that rise at least \(3q/2\). Its limiting angular half-width in A is at least \(\sqrt{4/3}\) times the ordinary repeat quantile. The shortfall cannot be repaired just by changing a function of gamma on this state. Retaining the row dimension separates the experiments immediately. The proof establishes a need for distinguishing information under the two promises, without claiming the dimension is the only way to supply it.

The distinction can approach a factor \(\sqrt 2\) across different pairs of experiments. Take block counts \(m\) and \(rm\) with rational \(1/2<r<1\), noise variances 1 and \(1/r\), and common total squared push \(ms\). For large \(s,m\) the expected count **per A slot** in A ranges continuously from near \(1/2\) (one concentrated push) to near 1 (equal pushes). In B it ranges from near \(r/(1+r)\) to near \(r\). These intervals overlap strictly for large finite \(m,s\), so the block expectations can again agree. Both block counts can exceed three. The same argument requires at least \(1/\sqrt r\) times A's ordinary half-width whenever it has a regular limiting value. This is a family of lower bounds, not a universal upper bound on the loss.

The hypothesis concerns an E21 sublevel computed from its mathematical carried pair. It does not apply when the caller supplies the actual series dimension, or an implementation keeps the individual readings behind the curve and uses them to quote. Exact-zero neutrality asks what happens upon adding an observed zero; the zero *true* pushes in A give noisy, almost surely nonzero observations. [Zero-neutral richer-state construction](e22_zero_neutral_repeat.md) · [Numerical identities and exact checks](../tests/test_e22_repeat_precision.py)
