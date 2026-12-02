# A finite positive total for which plug-in calibration undercovers

The ideal two-body plug-in extension of ours37e can exclude a true total more than 5% of the time. This occurs with two independent, identical unit Gaussian instruments, one reading per body, total mass **1**, and strictly positive true component masses. The existence proof uses a sequence of increasingly strong pushes. Its limiting coverage at a boundary split is approximately **94.1405%**. A strict inequality establishes the failure independently of that numerical integration.

Here “ideal plug-in” means the following mathematical operation. Minimize the two-body residual cost over splits of the candidate total. At the fitted split hold both along-line observations fixed. Redraw independent Gaussian residuals in their orthogonal complements, refit both under the total constraint and freely, and compare the observed likelihood-ratio rise with this conditional distribution. Both the minimizations and the tail are evaluated exactly. This is the plug-in construction in the docstring of the branch's two-body evaluator. Its finite Monte Carlo, numerical searches and alternative shortcuts define further computational approximations. [Implementation](../met/ours37e.py) · [One-body calibration](e24_one_body.md)

## Realizing the limiting experiment

Take total \(M=1\), initially with true split \((0,1)\). Let the true accelerations be \(L e\) and \(\sqrt2 L^2e\) with \(e\) a fixed unit vector. Each force and acceleration error has independent standard normal components. One scalar component suffices. The same calculation below applies to a 3D vector reading per body. Couple the sequence by holding all standard normal errors fixed as \(L\) increases.

Use local coordinates \(x=L m_1\) and \(y=L^2(m_2-1)\). Write \(X=e^\top\epsilon_{F,1}\) and \(Y=e^\top(\epsilon_{F,2}-\epsilon_{a,2})/\sqrt2\). These are independent standard normals. The cost of a body at slope \(m\) is \(\|F-ma\|^2/(1+m^2)\). Substitution gives, uniformly over bounded \(x,y\),
\[
 K_1=(X-x)^2+c_1+o(1),\qquad K_2=(Y-y)^2+c_2+o(1),
\]
where \(c_i\) is the squared error perpendicular to \(e\) in the corresponding residual channel. These terms vanish in the scalar case and cancel from the rise in 3D.

All relevant minimizers have bounded local coordinates at each fixed realization. The true mass gives bounded cost. Any competing slope with cost no larger requires
\(\|a_i^{\rm true}\|\,|m-m_i^{\rm true}|/\sqrt{1+m^2}=O(1)\), by subtracting the observed errors, whose normalized contribution is uniformly bounded. Thus both independent best fits localize on the stated scales, including the compactified endpoints. For the constrained fit the true split also has bounded cost, so each individual cost is bounded there. This proves that the expansions control global minima.

The free parameter region tends to the half-plane \(x\ge0\), \(y\in\mathbb R\). Under the candidate total the exact relation is \(x=-y/L,\ -L^2\le y\le0\). In the limit the admissible splits lie along the downward vertical ray \(x=0,\ y\le0\). Every bounded point on that ray is approximated by feasible splits. The unique closest point of the ray to \((X,Y)\) is \((0,\min(Y,0))\). Compact localization and the uniform expansions therefore give convergence of every constrained minimizer to that point. Subtracting the unconstrained minimum gives the limiting observed rise
\[
 D=X_+^2+Y_+^2,\qquad z_+=\max(z,0).
\]

## The null used by the fitted split

The conditional redraw at the fitted split is a Gaussian observation with mean given by the projection of each observation onto its fitted line and fresh standard residual noise perpendicular to that line. On each bounded local set the fitted along-line signal divided by the true along-line signal length tends to \(e\) in direction and unit relative magnitude. In the first body's physical coordinates the fitted mean acceleration is \(Le+O(1)\); in the second it is \(\sqrt2 L^2e+O(1)\). Its force is the fitted slope times that acceleration. Consequently at a proposed local mass (\(x\) for body 1, \(y\) for body 2) the residual in direction \(e\) is
\[
 X^*+\hat x-x+o(1),\qquad Y^*+\hat y-y+o(1)
\]
after division by \(\sqrt{1+m_i^2}\), with \(X^*,Y^*\) independent standard normal. This uses that the fresh residual direction at the fitted slope and the direction at the proposed bounded local slope make an angle tending to zero. In 3D the other residual components contribute the same constants to both fits. The expansions are uniform on bounded local coordinates. The fitted split gives bounded simulated cost for each fixed draw, so the same localization argument applies to its refits. Conditionally on the observed data the limiting simulated rise is therefore
\[
 D^*=(X^*)_+^2+(Y^*+\min(Y,0))_+^2 .
\]

For a positive observed rise the simulated limit has no atom at that rise. Conditional convergence of its tail follows by dominated convergence on the fresh Gaussian draws. Where \(D=0\), the lower limit of the simulated p-value is at least \(P(D^*>0\mid X,Y)\ge1/2\), by applying the same argument first at any positive threshold and taking it down to zero. These data are kept at 95%. The limiting p-value equals 0.05 with probability zero. Indeed, for \(Y<0\) and \(X>0\) its tail is strictly decreasing in \(X\) at fixed \(Y\); for \(Y>0\) it is a strictly decreasing function of the positive rise. Thus the finite experiments' rejection probabilities converge to the limiting rejection probability.

## A strict comparison at 95%

If the true split were used for calibration, the limiting simulated rise would be \(D_0^*=(X^*)_+^2+(Y^*)_+^2\). For \(c>0\), its upper tail at \(c^2\) is
\[
 p_0(c^2)=\overline\Phi(c)+\tfrac14 e^{-c^2/2}.
\]
The independent signs give a zero atom of size \(1/4\), a half-weight one-dimensional chi-square tail and a quarter-weight two-dimensional chi-square tail. Its 5% cutoff is positive, and the oracle rejects exactly 5%.

Couple the plug-in and oracle redraws with the same \(X^*,Y^*\). For all observed \(Y\), \(D^*\le D_0^*\). Thus the plug-in rule rejects every oracle rejection. It rejects additional observations. On the rectangle
\[
 1.8<X<2.02,\qquad Y<-2.4
\]
the observed rise equals \(X^2\), and \(p_0(X^2)\ge p_0(2.02^2)>0.05\). For the fitted-split calibration, reaching \(X^2\) requires either \(X^*\ge X\) or \(Y^*>-Y\). Its upper tail is at most \(\overline\Phi(1.8)+\overline\Phi(2.4)<0.05\). Every point of that rectangle is an extra rejection. Its probability exceeds \(0.0001167\). This proves strict limiting undercoverage.

The full magnitude is available by one-dimensional integration. Write \(c_0>0\) for the oracle 5% critical radius. For \(y<0\) define \(c(y)>0\) by \(p_y(c(y)^2)=0.05\), where splitting the shifted positive normal at \(0,c\) gives
\[
 p_y(c^2)=\Phi(-y)\overline\Phi(c)+\overline\Phi(c-y)
           +\int_0^c\overline\Phi(\sqrt{c^2-b^2})\,\varphi(b-y)\,db .
\]
The extra rejection probability is
\[
 \int_{-\infty}^0 [\overline\Phi(c(y))-\overline\Phi(c_0)]\,\varphi(y)\,dy
 \simeq 0.00859462 .
\]
The expression gives \(c_0\simeq2.05684204\) and limiting coverage about \(0.94140538\). The deterministic check below evaluates the integral and the separate rectangle inequality. [Tests](../tests/test_e24_total_boundary.py)

## Strictly positive splits in finite experiments

Since the limiting rejection probability exceeds 0.05, it exceeds 0.05 for all sufficiently large **finite** \(L\) with true split \((0,1)\). Now fix one such instrument, signal amplitude and candidate total. The rejection event for the ideal plug-in test of total 1 is a fixed measurable subset of the readings. Moving the true split to \((\varepsilon,1-\varepsilon)\), leaving the two accelerations fixed, changes only the Gaussian mean continuously. The reading laws converge in total variation as \(\varepsilon\downarrow0\); hence the rejection probability stays above 0.05 for some strictly positive splits. This last step requires no continuity of the fitted split or of the code at a rejection boundary.

The identity of the instruments alone does not remove uncertainty about the split. Here the second body is measured on a much finer mass scale. A downward fluctuation moves the fitted split inward and makes the reference tail smaller precisely on observations where the oracle needs the larger tail. The failure concerns the total-only plug-in calibration; the optimal-split calculation of the evidence curve and the finite-sample calibration of a *fixed true split* are separate operations.
