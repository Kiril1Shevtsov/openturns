//                                               -*- C++ -*-
/**
 *  @brief Exact formulas for single-coordinate Dirichlet truncation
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
 */

#ifndef OPENTURNS_DIRICHLETCOORDINATETRUNCATION_HXX
#define OPENTURNS_DIRICHLETCOORDINATETRUNCATION_HXX

#include <algorithm>
#include <cmath>
#include <optional>

#include "openturns/Dirichlet.hxx"
#include "openturns/DistFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

// Private implementation shared by the joint truncation and its marginals.
struct DirichletCoordinateTruncation
{
  Point theta;
  UnsignedInteger index;
  Scalar lower;
  Scalar upper;

  static std::optional<DirichletCoordinateTruncation> Find(
      const Distribution & distribution,
      const Interval & bounds)
  {
    const auto * dirichlet = dynamic_cast<const Dirichlet *>(distribution.getImplementation().get());
    if (!dirichlet || distribution.getDimension() < 2) return std::nullopt;
    const UnsignedInteger dimension = distribution.getDimension();
    const Point a(bounds.getLowerBound());
    const Point b(bounds.getUpperBound());
    const auto finiteA = bounds.getFiniteLowerBound();
    const auto finiteB = bounds.getFiniteUpperBound();
    UnsignedInteger coordinate = dimension;
    Scalar lowerBound = 0.0;
    Scalar upperBound = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      const Scalar lo = finiteA[i] ? std::max(0.0, a[i]) : 0.0;
      const Scalar hi = finiteB[i] ? std::min(1.0, b[i]) : 1.0;
      if (lo == 0.0 && hi == 1.0) continue;
      if (coordinate != dimension) return std::nullopt;
      coordinate = i;
      lowerBound = lo;
      upperBound = hi;
    }
    if (coordinate == dimension) return std::nullopt;
    return DirichletCoordinateTruncation{dirichlet->getTheta(), coordinate, lowerBound, upperBound};
  }

  Scalar residualShape(const UnsignedInteger j, const UnsignedInteger k) const
  {
    Scalar sum = 0.0;
    for (UnsignedInteger i = 0; i < theta.getSize(); ++i)
      if (i != j && i != k) sum += theta[i];
    return sum;
  }

  // P(lower <= (1-x) B <= upper) for B ~ Beta(a,b). Use the smaller
  // tail to avoid subtracting values near one, and evaluate the remaining
  // simplex length before scaling so it is not lost at a right boundary.
  Scalar betaMass(const Scalar a, const Scalar b, const Scalar x = 0.0) const
  {
    const Scalar scale = 1.0 - x;
    const auto remainder = [x, scale](const Scalar bound)
    {
      return bound >= 0.5 ? (1.0 - bound) - x : scale - bound;
    };
    const Scalar lowSlack = remainder(lower);
    if (!(lower < upper) || !(lowSlack > 0.0)) return 0.0;
    const Scalar highSlack = remainder(upper);
    const Scalar lowCDF = DistFunc::pBeta(a, b, lower / scale);
    if (lowCDF <= 0.5)
      return (highSlack > 0.0 ? DistFunc::pBeta(a, b, upper / scale) : 1.0) - lowCDF;
    const Scalar lowTail = DistFunc::pBeta(b, a, lowSlack / scale);
    const Scalar highTail = highSlack > 0.0 ? DistFunc::pBeta(b, a, highSlack / scale) : 0.0;
    return lowTail - highTail;
  }

  Interval supportBox() const
  {
    Point a(theta.getSize() - 1, 0.0);
    Point b(theta.getSize() - 1, 1.0);
    a[index] = lower;
    b[index] = upper;
    return Interval(a, b);
  }

  Scalar probability() const
  {
    return betaMass(theta[index], residualShape(index, index));
  }

  Scalar marginalPDF(const UnsignedInteger j, const Scalar x) const
  {
    if (!(x >= 0.0 && x < 1.0)) return 0.0;
    const Scalar a = theta[j];
    const Scalar b = residualShape(j, j);
    Scalar weight = 1.0;
    if (j == index)
    {
      if (x < lower || x > upper) return 0.0;
    }
    else
    {
      // Conditionally on X_j=x, X_index has the law of (1-x) times a Beta.
      weight = betaMass(theta[index], residualShape(j, index), x);
      if (!(weight > 0.0)) return 0.0;
    }
    const Scalar mass = probability();
    if (x == 0.0) return a == 1.0 ? b * (weight / mass) : 0.0;
    return std::exp(DistFunc::logdBeta(a, b, x) + std::log(weight) - std::log(mass));
  }

  Point mean() const
  {
    const Scalar a = theta[index];
    const Scalar b = residualShape(index, index);
    const Scalar mass = betaMass(a, b);
    // Multiplying a Beta density by t or 1-t just shifts one shape.
    const Scalar selected = (a / (a + b)) * (betaMass(a + 1.0, b) / mass);
    const Scalar remaining = (b / (a + b)) * (betaMass(a, b + 1.0) / mass);
    Point result(theta.getSize() - 1);
    for (UnsignedInteger j = 0; j < result.getSize(); ++j)
      result[j] = j == index ? selected : theta[j] / b * remaining;
    return result;
  }
};

END_NAMESPACE_OPENTURNS

#endif
