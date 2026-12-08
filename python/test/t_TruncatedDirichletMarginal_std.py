import math

import openturns as ot
import openturns.testing as ott

# The three marginals of a uniformly distributed simplex truncated this way
# are affine images of Beta(1, 3), up to a reflection for the first one.
lower = 0.95
width = 1.0 - lower
truncated = ot.TruncatedDistribution(
    ot.Dirichlet([1.0] * 4), ot.Interval([lower, 0.0, 0.0], [1.0] * 3)
)
marginals = [truncated.getMarginal(i) for i in range(3)]
ott.assert_almost_equal(marginals[1].getRange().getUpperBound(), [width])
ott.assert_almost_equal(marginals[2].getRange().getUpperBound(), [width])
ott.assert_almost_equal(truncated.getMean(), [1.0 - 0.75 * width, 0.25 * width, 0.25 * width])
for i, marginal in enumerate(marginals):
    for t in [0.1, 0.25, 0.5, 0.75, 0.9]:
        x = lower + t * width if i == 0 else t * width
        ott.assert_almost_equal(marginal.computePDF(x), 3.0 * (1.0 - t) ** 2 / width)
ott.assert_almost_equal(marginals[1].computePDF(0.0), 3.0 / width)
assert marginals[1].computePDF(width) == 0.0
assert marginals[1].computePDF(width + 0.001) == 0.0
assert marginals[0].computePDF(lower - 0.001) == 0.0

basis = ot.OrthogonalProductPolynomialFactory(marginals)
point = [0.97, 0.01, 0.01]
means = truncated.getMean()
sigma = width * math.sqrt(3.0 / 80.0)
ott.assert_almost_equal(basis.build(0)(point), [1.0])
for i in range(3):
    ott.assert_almost_equal(basis.build(i + 1)(point), [(point[i] - means[i]) / sigma])
assert all(math.isfinite(basis.build(i)(point)[0]) for i in range(4, 10))

# Two active bounds retain the general route. This rectangle is entirely
# inside the uniform simplex, so the two marginals are uniform.
rectangle = ot.TruncatedDistribution(
    ot.Dirichlet([1.0] * 3), ot.Interval([0.10, 0.15], [0.20, 0.30])
)
ott.assert_almost_equal(rectangle.getMean(), [0.15, 0.225])
ott.assert_almost_equal(rectangle.getMarginal(0).computePDF(0.16), 10.0)
ott.assert_almost_equal(rectangle.getMarginal(1).computePDF(0.24), 1.0 / 0.15)

# A finite placeholder for an infinite endpoint must not restrict the support.
upper = 0.25
upper_only = ot.TruncatedDistribution(
    ot.Dirichlet([1.0] * 3),
    ot.Interval([0.20, 0.0], [upper, 1.0], [False, True], [True, True]),
)
ott.assert_almost_equal(upper_only.getRange().getLowerBound(), [0.0, 0.0])
mass = 2.0 * upper - upper**2
ott.assert_almost_equal(upper_only.getMarginal(0).computePDF(0.1), 2.0 * 0.9 / mass)
ott.assert_almost_equal(upper_only.computePDF([0.1, 0.1]), 2.0 / mass)
