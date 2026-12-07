//                                               -*- C++ -*-
/**
 *  @brief Continuous truncation in the right tail
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include "openturns/Logistic.hxx"
#include "openturns/OTtestcode.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/TruncatedDistribution.hxx"

using namespace OT;
using namespace OT::Test;

static Scalar logisticSurvival(const Scalar x)
{
  const Scalar expMinusX = std::exp(-x);
  return expMinusX / (1.0 + expMinusX);
}

static Scalar inverseLogisticSurvival(const Scalar p)
{
  return std::log1p(-p) - std::log(p);
}

int main(int, char *[])
{
  TESTPREAMBLE;
  try
  {
    // Widen the numerical range of the underlying logistic distribution so
    // the narrow intervals below are retained without clipping.
    ResourceMap::SetAsScalar("Distribution-DefaultCDFEpsilon", 1.e-25);
    const Logistic logistic;
    for (const Scalar a : {30.0, 37.0, 40.0})
    {
      const Scalar b = a + 1.0;
      const TruncatedDistribution truncated(logistic, Interval(a, b));
      const Scalar sa = logisticSurvival(a);
      const Scalar sb = logisticSurvival(b);
      for (const Scalar p : {0.0, 0.05, 0.5, 0.95, 1.0})
      {
        const Scalar expected = inverseLogisticSurvival((1.0 - p) * sa + p * sb);
        assert_almost_equal(truncated.computeScalarQuantile(p), expected, 0.0, 2.e-12);
        assert_almost_equal(truncated.computeScalarQuantile(1.0 - p, true), expected, 0.0, 2.e-12);
      }
      const Point midpoint(1, a + 0.5);
      const Scalar sx = logisticSurvival(midpoint[0]);
      assert_almost_equal(truncated.computeCDF(midpoint), (sa - sx) / (sa - sb), 0.0, 2.e-14);
      assert_almost_equal(truncated.computeSurvivalFunction(midpoint), (sx - sb) / (sa - sb), 0.0, 2.e-14);
      RandomGenerator::SetSeed(42);
      const Sample sample(truncated.getSample(64));
      assert_equal(sample.getMin()[0] >= a && sample.getMax()[0] <= b, true);
    }

    const TruncatedDistribution oneSided(logistic, 40.0, TruncatedDistribution::LOWER);
    assert_almost_equal(oneSided.computeScalarQuantile(0.0), 40.0, 0.0, 2.e-12);
    assert_equal(oneSided.computeScalarQuantile(1.0), logistic.computeScalarQuantile(0.0, true));
    assert_equal(oneSided.computeScalarQuantile(0.0, true), logistic.computeScalarQuantile(0.0, true));
    const Scalar expected = inverseLogisticSurvival(0.5 * logisticSurvival(40.0));
    assert_almost_equal(oneSided.computeScalarQuantile(0.5), expected, 0.0, 2.e-12);
    const Point midpoint(1, expected);
    assert_almost_equal(oneSided.computeCDF(midpoint), 0.5, 0.0, 2.e-14);
    assert_almost_equal(oneSided.computeSurvivalFunction(midpoint), 0.5, 0.0, 2.e-14);

    // The CDF-based path for ordinary truncation remains in use.
    const TruncatedDistribution centered(logistic, Interval(-1.0, 1.0));
    assert_almost_equal(centered.computeScalarQuantile(0.5), 0.0, 0.0, 2.e-14);
  }
  catch (const Exception & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }
  return ExitCode::Success;
}
