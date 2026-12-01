# The count argument on the 3D-only input type

The 1 December clarification requires each reading to supply both full spatial vectors. A nominally one-direction measurement declares uncertainty on its transverse components. A deleted axis or an exact one-dimensional subspace cannot stand in for that information. The earlier scalar-row argument alone did not establish a result on this type.

For the common isotropic instrument used here, \(N\) readings give \(N\) pairs of 3D vectors, \(M=3N\) scalar component pairs, and \(6N\) measured scalar values. The dimension of physical space is three in both experiments. \(M\) counts the size of the stacked signal coordinates in this proof. The count computed by the default implementation is one energy contribution **per vector reading**,
\[
 c=\sum_{i=1}^N 3F_{\chi^2_6}(E_i),\qquad
 E_i=\|\tilde{\mathbf F}_i\|^2+\|\tilde{\mathbf a}_i\|^2
\]
in whitened coordinates. Replacing one such reading by three scalar declarations changes this quantity. The implementation inspected was [main at 61d0de8](https://github.com/canvalidk/Mass-estimator-testor/blob/61d0de8/met/ours37.py).

## Four 3D readings versus three 3D readings

Use a single body of true mass 1, interior to the unit instrument's physical arc. Every input declares the full \(6\times6\) identity covariance, with positive finite uncertainty on all six channels. In true-line coordinates each vector pair becomes parallel and residual triples \(U_i,V_i\) with mean \((\mu_i,0)\). Nonzero true pushes can point along \((1,1,1)/\sqrt3\); no direction information is supplied to the estimator. A block is repeated \(n\) times with the same fixed means.

* A block of experiment A has four vector readings, true squared push energies \((96,0,0,0)\), and ordinary independent unit Gaussian errors.
* A block of experiment B has three vector readings, total true squared push energy 96, and a Gaussian mixture of the allowed shared error radii with component variance \(4/3\). The instrument declaration is identical to A's. Mixing is justified by the promise of coverage at **every** radius.

Both blocks have the same expected Gram entries \((108,12,0)\) in truth coordinates. In both \(s=\sum_i\|\mu_i\|^2/(M\tau^2)=8\), where \(\tau^2\) is the variance in the chosen Gaussian mixture. To match the count as well, write \(p=\|\mu_i\|^2,\ v=\tau^2\). For one vector reading \(L(t)=E[e^{-tE_i}]=(1+2vt)^{-3}\exp[-pt/(1+2vt)]\). The expected count is
\[
 3[1-L(1/2)+L'(1/2)/2-L''(1/2)/8]
\]
by the six-degree chi-square survival formula. In A the block mean count lies between 7.49 and 7.50. In B it lies between 6.79 and 6.80 with pushes \((96,0,0)\), and between 8.98 and 8.99 with pushes \((32,32,32)\). Interpolating the three *fixed* squared energies therefore matches A's expected count exactly. These bounds only bracket the analytic expressions; no data or estimator coefficient was tuned.

The [earlier contiguity proof](e22_repeat_information.md) now applies to the four numbers carried per *block*. To verify its essential density hypothesis for vector counts, put the first spatial coordinate pair in each of three different readings at \((1,0),(2,0),(0,1)\), with their remaining coordinates zero at this Jacobian witness. The two parallel-coordinate derivatives have different count/energy ratios because \(3F'_{\chi^2_6}(1)\ne3F'_{\chi^2_6}(4)\). The residual coordinate of the third pair adds the residual-energy direction, and the residual coordinate of the first adds the cross direction. This gives rank four. The Gaussian data laws have positive density throughout a full-dimensional neighborhood of this point. No observed transverse component is constrained to vanish. The block laws have all moments, and their common-centered sums are mutually contiguous by the total-variation argument in the linked proof.

Applying the [repeat-score theorem](e22_persistent_push.md) with \(M=12n\) and \(M=9n\), the true-mass cost rise has respective limits \((9/8)\chi_1^2\) and \((3/2)\chi_1^2\). A regular sharp 95% repeat-width threshold in A converges to \((9/8)\chi^2_{1,.95}\). Contiguity transfers that same threshold to B, giving limiting coverage \(0.91037489\ldots\). Thus this obstruction survives the 3D restriction **if the reporting step is given only the curve and the vector effective count**. A step with access to the list length can calculate \(3N\) directly and is outside that impossibility theorem.

Knowing the submitted length is ordinary input. The [count and padding result](e22_known_reading_count.md) now treats that case directly, including what an additional requirement of exact zero neutrality would imply if only length, curve and effective count survived pooling.

## What changes in the quartic calculation

Adding fourth powers separately along spatial axes would depend on the choice of frame. For this isotropic 3D instrument the frame-invariant statistic is \(\sum_i\|V_i(t)\|^4\), the sum of squared residual energies over **whole readings**. At truth on each positive sphere the \(N\) residual-energy fractions have Dirichlet parameters \((3/2,\ldots,3/2)\). The normalized sum \(W=\sum_i\|V_i\|^4/K^2\) has mean \(5/(M+2)\) and variance \(40(M-3)/[(M+2)^2(M+4)(M+6)]\) by the Dirichlet moments. In particular the scalar-row constants \(3/(M+2)\) and \(24(M-1)\) from the earlier repair cannot be reused unchanged. This calculation describes what was lost in compression; it does not authorize adding the statistic to the permitted evidence. No general anisotropic 3D repair is claimed. [Numerical checks](../tests/test_e22_repeat_precision.py)
