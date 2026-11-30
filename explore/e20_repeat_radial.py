"""Conditional residual widths for an equal-push repeat protocol.

There are n scalar force/acceleration pairs with a common declared covariance.
Whiten both channels and take an orthogonal transform of the trial coordinates.
The first two error coordinates U are sqrt(n) times the whitened mean error.
The other 2(n-1) coordinates W are observable contrasts when the true pushes
are equal. We condition on W, writing c=||W||². The cutoff is for a single
unit projection of U, such as its normal to the candidate mass line.

The Gaussian, uniform solid ball, and Student comparisons all have covariance
I in 2n dimensions. The latter two are alternative radial laws illustrating
what the spherical geometry alone allows. The fixed-shell calculation is
conditional on a specified error radius and uses no radial mixing law.
"""

from dataclasses import dataclass
import math
from numbers import Integral

from scipy.special import betainccinv, betaincinv, ndtri_exp


@dataclass(frozen=True)
class MeanResidualCutoffs:
    gaussian: float
    uniform_ball: float | None
    student: float
    shell: float | None


def _contrast_dimension(rows):
    if isinstance(rows, bool) or not isinstance(rows, Integral) or rows < 2:
        raise ValueError("a repeat protocol needs at least two complete scalar rows")
    return 2*(int(rows)-1)


def conditional_mean_cutoffs(rows, contrast_energy, *, radius, student_df=5., alpha=.05):
    """Central 1-alpha absolute cutoffs given the measured contrast vector.

    Compact supports give None outside their possible contrast energies.
    At the boundary use the limit from within the support. For unequal
    undeclared true pushes the observed contrasts also contain unknown signal.
    """
    dimension = _contrast_dimension(rows)
    c = float(contrast_energy)
    if not math.isfinite(c) or c < 0:
        raise ValueError("contrast energy must be finite and nonnegative")
    if not math.isfinite(radius) or radius < 0:
        raise ValueError("radius must be finite and nonnegative")
    if not math.isfinite(student_df) or student_df <= 2:
        raise ValueError("Student degrees of freedom must exceed two for unit covariance")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0,1)")

    gaussian = -ndtri_exp(math.log(alpha)-math.log(2))
    # Conditional mean error under the uniform 2n-ball is uniform on a
    # two-disk. A single squared unit-disk coordinate is Beta(1/2,3/2).
    ball_left = dimension+4-c
    ball = math.sqrt(ball_left*betainccinv(.5, 1.5, alpha)) if ball_left >= 0 else None

    # The conditional Student df is d=nu+dim(W) and its scale squared is
    # (nu-2+c)/d. For a standard t_d, T²/(T²+d) is Beta(1/2,d/2).
    d = student_df+dimension
    num = betainccinv(.5, d/2, alpha)
    den = betaincinv(d/2, .5, alpha)
    student = math.sqrt(student_df-2+c)*math.sqrt(num)/math.sqrt(den) if den else math.inf

    squared_radius = radius*radius
    if math.isfinite(squared_radius):
        remaining = squared_radius-c
        mean_radius = math.sqrt(remaining) if remaining >= 0 else None
    else:
        mean_radius = radius*math.sqrt(1-(math.sqrt(c)/radius)**2)
    # On a circle the unit-coordinate magnitude has central quantile
    # cos(pi*alpha/2). The sine form resolves levels close to alpha=1.
    shell = mean_radius*math.sin(math.pi/2*(1-alpha)) if mean_radius is not None else None
    return MeanResidualCutoffs(gaussian, ball, student, shell)


@dataclass(frozen=True)
class ShellRepeatBand:
    probability: float
    mean_coverage_bounds: tuple[float, float]


def shell_repeat_band(rows, *, radius, tolerance, mean_cut):
    """Mass of ||W||<=tolerance and bounds on P(|U_1|<=mean_cut | band).

    W is uniform on its radius-R ball by codimension two. At W=w the
    remaining two coordinates are uniform on a circle. The two bounds use
    the smallest and largest contrast lengths in the selected band.
    """
    dimension = _contrast_dimension(rows)
    if not math.isfinite(radius) or radius < 0 or not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("use a finite nonnegative radius and positive finite tolerance")
    if not math.isfinite(mean_cut) or mean_cut < 0:
        raise ValueError("mean cut must be finite and nonnegative")
    if radius == 0:
        return ShellRepeatBand(1., (1., 1.))
    ratio = min(1., tolerance/radius)
    smallest = radius*math.sqrt((1-ratio)*(1+ratio))

    def circle_coverage(r):
        if r <= mean_cut:
            return 1.
        return 2/math.pi*math.asin(mean_cut/r)

    return ShellRepeatBand(ratio**dimension, (circle_coverage(radius), circle_coverage(smallest)))
