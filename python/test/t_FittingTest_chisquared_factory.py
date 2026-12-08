import math

import openturns as ot
import openturns.testing as ott


def chi2_reference(sample, model, estimated, bins):
    mu, sigma = model.getParameter()
    counts = [0] * bins
    for row in sample:
        z = (row[0] - mu) / sigma
        u = 0.5 * math.erfc(-z / math.sqrt(2.0))
        i = max(0, min(bins - 1, math.ceil(bins * u) - 1))
        counts[i] += 1
    expected = sample.getSize() / bins
    statistic = sum((count - expected) ** 2 / expected for count in counts)
    dof = bins - 1 - estimated
    p_value = math.erfc(math.sqrt(statistic / 2.0))
    if dof == 2:
        p_value = math.exp(-statistic / 2.0)
    elif dof == 3:
        p_value += math.sqrt(2.0 * statistic / math.pi) * math.exp(-statistic / 2.0)
    else:
        assert dof == 1
    return statistic, p_value


sample = ot.Sample([[-1.5]] + [[-0.3]] * 3 + [[0.2]] * 7 + [[0.9]] * 8 + [[1.4]])
ot.ResourceMap.SetAsUnsignedInteger("FittingTest-ChiSquaredMinimumBinCount", 5)
for known in ([], [0], [0, 1]):
    factory = ot.NormalFactory()
    if known:
        factory.setKnownParameter(known, [0.0, 1.0][: len(known)])
    fitted, result = ot.FittingTest.ChiSquared(sample, factory)
    estimated = 2 - len(known)
    statistic, p_value = chi2_reference(sample, fitted, estimated, 4)
    direct = ot.FittingTest.ChiSquared(sample, fitted, 0.05, estimated)
    ott.assert_almost_equal(result.getStatistic(), statistic)
    ott.assert_almost_equal(result.getPValue(), p_value)
    ott.assert_almost_equal(result.getPValue(), direct.getPValue())
    for index, value in zip(known, [0.0, 1.0]):
        ott.assert_almost_equal(fitted.getParameter()[index], value)
ott.assert_almost_equal(statistic, 8.0)

# No changes to the discrete factory path.
discrete = ot.Sample([[k] for k in range(6)] * 20)
fitted, result = ot.FittingTest.ChiSquared(discrete, ot.PoissonFactory())
direct = ot.FittingTest.ChiSquared(discrete, fitted, 0.05, 1)
ott.assert_almost_equal(result.getStatistic(), direct.getStatistic())
ott.assert_almost_equal(result.getPValue(), direct.getPValue())

# A higher minimum expected count is used by the continuous factory overload.
ot.ResourceMap.SetAsUnsignedInteger("FittingTest-ChiSquaredMinimumBinCount", 10)
fitted, result = ot.FittingTest.ChiSquared(sample, factory)
statistic, p_value = chi2_reference(sample, fitted, 0, 2)
ott.assert_almost_equal(result.getStatistic(), statistic)
ott.assert_almost_equal(result.getPValue(), p_value)

for data, model in (
    (ot.Sample(20, 2), ot.NormalFactory()),
    (sample, ot.Normal(2)),
    (sample, ot.NormalFactory()),  # Two bins cannot support two estimated parameters.
):
    with ott.assert_raises(TypeError):
        ot.FittingTest.ChiSquared(data, model)
