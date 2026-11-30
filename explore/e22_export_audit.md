# Where the E21 single-body export loses the common-instrument guarantee

The [common-instrument coverage theorem](e22_effective_count.md) uses the exact positive-mass cost curve and exact calibration. Two separate steps in the E21 implementation can break the promised 95% coverage. A fixed angular tolerance can erase a finite mass even when the program's own cost test accepts it. Its stored calibration constants can also reject too often with the physical geometry and interval arithmetic evaluated exactly. All examples use a fixed true mass and a common instrument. [Published implementation](e21_positive_sublevel.py)

## Three ordinary agreeing readings and a change of units

Take three scalar readings \((F,a)=(10,8)\) with independent unit standard errors. Write \(s\) for the conversion factor applied to the force unit. The converted readings are \((10s,8)\), their standard errors are \((s,1)\), and the same physical mass has coordinate \(m=1.25s\). In the coordinate \(u=m/s\),
\[
                       K=3(10-8u)^2/(1+u^2).
\]
The minimum is zero and the effective count is \(3(1-e^{-82})>1\). E21's exact allowance at zero minimum is the chi-square floor \(q=\chi^2_{1,.95}\). Solving the quadratic \(3(10-8u)^2\le q(1+u^2)\) gives the same interval in either choice of units. The endpoints below are in \(u\).

| Force conversion \(s\) | Exact 95% interval, rounded | E21 default export, rounded |
| --- | --- | --- |
| 1 | \([1.04537347,1.50566671]\) | \([1.04537347,1.50566671]\) |
| \(2^{-47}\) | \([1.04537347,1.50566671]\) | \(\{1.21596008\}\) |

Every signal coordinate and conversion factor here is exactly representable in binary. In the second case even the program's direct evaluation gives \(K(1.25s)=0\); its calculated cutoff is about 3.9312. The reported interval excludes this exact fit. E21 searches and bisects in absolute physical-angle units, with a bisection stopping tolerance of \(10^{-13}\) radians. The genuine interval lies inside an angular distance of \(1.1\,10^{-14}\) from zero in the converted units. The omitted mass is the true mass at radius zero.

## Zero coverage at a positive radius on the literal exported interval

Use three scalar readings with independent unit channel covariances. Each has true acceleration 1 and true force \(F_0=2^{54}\). Take a single whitened error sphere of radius \(1/4\) in all six coordinates. Thus every true mass is the same finite \(m_0=2^{54}\). At that mass the exact projection cost is at most \(1/16\); the mathematical set includes it on every draw.

In the E21 binary64 export every observed force rounds to \(F_0\) and every observed acceleration \(a_i\) belongs to \([.75,1.25]\). Here are uniform bounds for all those data, using the sine and cosine values on the tested Python binary64 runtime. The margins below exceed its elementary-operation rounding errors.

* For an angle \(\phi\), write \(p=\sin\phi,\ v=\cos\phi\). With the identity instrument, E21's per-row fit has coefficient \(b=(pF_0+v a_i)/(p^2+v^2)\). It adds the squared residuals \((F_0-pb)^2+(a_i-vb)^2\).
* At the binary64 upper endpoint, \(p=1\) and \(1.10<F_0v<1.11\). The computed denominator rounds to one and \(b\) rounds to \(F_0\). Each force residual is zero and each acceleration residual has magnitude below .36. The total endpoint cost is below .4. At angle zero the cost is \(3F_0^2\). Endpoint inclusion in the extrema search gives \(0\le k_{\rm exported}<.4\) and \(\ell_{\rm exported}\ge3F_0^2\).
* The effective count rounds to 3. The published coefficients satisfy \(q_F<18.513,\ A<3332\). Given the preceding extrema, \(\gamma>10^{32}\), both candidate cutoff allowances including the minimum yield absolute cutoffs below 5, and the selected cutoff is at least \(3.84\). In particular the upper endpoint passes.
* Every angle *outside* E21's infinity-snap region satisfies \(v>10^{-15}\). The snap starts at the stored value of \(\pi/2-10^{-15}\), and the cosine at its preceding representable angle already exceeds \(10^{-15}\). For \(p\ge1/2\), the fitted coefficient exceeds \(.49F_0\), since \(p^2+v^2\) is one to binary64 precision. Therefore \(vb>.49F_0\,10^{-15}>8.8\), and the acceleration residual alone excludes that angle. For \(p<1/2\), \(b<.51F_0\) and the force residual exceeds \(.74 F_0\). These inequalities have ample room even allowing \(10^{-12}\) relative error in the denominator and in the products and sums.

Consequently every kept angular node and every kept bisection endpoint lies inside the infinity-snap region. E21 maps both ends of the resulting interval to infinity, returning \(\{+\infty\}\) for every direction of this **positive** error sphere. The coverage of the literal exported interval for this finite true mass is zero. This case uses a large numerical mass. The preceding example exhibits a loss at moderate whitened signal through units alone. [Regression checks](../tests/test_e22_export_audit.py)

## Finite undercoverage from the stored calibration alone

Take a single 3D vector block with force and acceleration covariance blocks \(I,I\) and cross covariance \(\rho I\), \(\rho=1-2^{-29}\). This matrix is positive definite. All three whitened channel pairs rotate together. Set the push to zero, fix any physical true mass (for example 1), and take the uniform sphere of radius \(R=1000\). This construction evaluates physical extrema and set membership exactly, inserting E21's tabulated coefficients. It isolates the calibration error from both floating-point geometry and endpoint extraction.

The effective count \(c=3F_{\chi^2_6}(R^2)\) is constant over this sphere. The six-degree survival is \(e^{-R^2/2}(1+R^2/2+R^4/8)\), so \(3-10^{-8}<c\le3\), and the table key rounds to 3. At 95%, E21's 128-node routine returns \(q_F=18.51282051\ldots,\ A=3331.93310396\ldots\). Use the larger coefficients \(q'=18.514,\ A'=3333\) at denominator \(d=2\). These dominate \(2q_F/(c-1),2A/(c-1)\), respectively. Any rejection with the larger coefficients is also a rejection for the stored ones before the floor.

On the whole projective line the zero-signal direction has the central two-channel Gram law, with uniform eigenvector angle. It is the same law on every sphere because the shape variables depend only on direction. For \(d=2\), write \(G=\ell/k-1\) for the eigenvalue ratio minus one. Given \(z=\sin^2\theta\), \(\theta\) uniform on \([0,\pi/2]\), rejection occurs when \(2G^2z-q'G>A'\). Its probability conditional on this angle is \(4(1+y)/(2+y)^2\) with \(y=(q'+\sqrt{q'^2+8A'z})/(4z)\). The monotone lower sum with 512 cells, rational enclosures and outward arithmetic gives whole-line rejection probability **above 0.050226**. [Central-law derivation](e22_common_signal.md) · [Directed numerical certificate](../tests/test_e22_export_audit.py)

Two finite bounds transfer this calculation to the stated physical experiment.

1. The whitened physical arc has length \(\arccos(-\rho)\), since the normalized columns of any whitening matrix have inner product \(-\rho\). The omitted projective angle is \(\delta=\arccos\rho=2\arcsin(2^{-15})<2^{-13}\). The unrestricted minimum and maximum each have uniform projective angle. The chance either is omitted is at most \(2\delta/\pi\). Otherwise the physical extrema equal both unrestricted extrema.
2. On the whole-line rejection event the rise exceeds \(q'k/2>9k\). The chi-square floor is below 4, so it could save the candidate only for \(k<1\). With \(\rho_W=(\ell-k)/R^2\), the central Gram law at \(d=2\) gives \(1-\rho_W^2\) uniform on \([0,1]\), and \(k=R^2(1-\rho_W)/2\). Hence \(\Pr(k<1)=1-(1-2/R^2)^2<4/R^2\).

Subtracting both possible losses gives physical miss probability greater than
\[
     0.050226-\frac{2}{3\cdot8192}-\frac{4}{1000^2}
     >0.05014 .
\]
Thus even a perfect physical interval solver with those stored coefficients can cover less than **94.986%** on one common instrument. Its significance is the strict violation at finite radius. The larger literal-export failure above comes from an independent geometric approximation.
