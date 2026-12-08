//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for all space filling criteria implementations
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
#include "openturns/SpaceFillingImplementation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>


namespace OT
{

CLASSNAMEINIT(SpaceFillingImplementation)

static const Factory<SpaceFillingImplementation> Factory_SpaceFillingImplementation;


/* Default constructor */
SpaceFillingImplementation::SpaceFillingImplementation(OT::Bool minimization)
  : PersistentObject()
  , minimization_(minimization)
{
  // Nothing to do
}

/* Virtual constructor method */
SpaceFillingImplementation * SpaceFillingImplementation::clone() const
{
  return new SpaceFillingImplementation(*this);
}

/** Evaluate criterion on a sample */
Scalar SpaceFillingImplementation::evaluate(const Sample & ) const
{
  throw NotYetImplementedException(HERE);
}

/** Compute criterion when performing an elementary perturbation */
Scalar SpaceFillingImplementation::perturbLHS(const Sample & oldDesign, const Scalar,
    const UnsignedInteger row1, const UnsignedInteger row2, const UnsignedInteger column) const
{
  // Default method uses O(N*N) computations
  Sample newDesign(oldDesign);
  // Swap coordinates
  std::swap(newDesign(row1, column), newDesign(row2, column));
  const Scalar criterion = evaluate(newDesign);
  // Return criterion
  return criterion;
}

/** Rescale argument if it does not belong to the unit cube */
Sample SpaceFillingImplementation::normalize(const Sample & sample) const
{
  const UnsignedInteger dimension(sample.getDimension());
  const Point minPoint(sample.getMin());
  const Point maxPoint(sample.getMax());
  Bool toNormalize(false);
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    if (minPoint[d] < 0.0 || maxPoint[d] > 1.0)
    {
      toNormalize = true;
      break;
    }
  }
  if (!toNormalize) return sample;

  LOGDEBUG(OSS() << "Sample must be normalized");
  const auto requiresHalfScaling = [](const Scalar lower, const Scalar upper)
  {
    return lower < 0.0 && upper > 0.0 && upper >= SpecFunc::MaxScalar + lower;
  };
  Point delta(dimension);
  Bool safeScalingNeeded = false;
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    const Scalar lower = minPoint[d];
    const Scalar upper = maxPoint[d];
    // Preserve the existing handling of constant coordinates and nonfinite
    // inputs. The fallback only addresses positive ranges of finite inputs.
    if (lower == upper || !std::isfinite(lower) || !std::isfinite(upper))
      return (sample - minPoint) / (maxPoint - minPoint);
    // Do not form the overflowing range even temporarily. At the
    // rounded boundary, use the scaled difference as a precaution.
    if (requiresHalfScaling(lower, upper))
    {
      delta[d] = 0.5 * upper - 0.5 * lower;
      safeScalingNeeded = true;
    }
    else
    {
      delta[d] = upper - lower;
      if (!std::isnormal(delta[d]))
        safeScalingNeeded = true;
    }
  }
  if (!safeScalingNeeded) return (sample - minPoint) / delta;

  Sample result(sample.getSize(), dimension);
  result.setDescription(sample.getDescription());
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    // Opposite-sign endpoints can overflow on subtraction. Halving both
    // endpoints before subtraction avoids overflow without changing ratios.
    const Scalar scale = requiresHalfScaling(minPoint[d], maxPoint[d]) ? 0.5 : 1.0;
    const Scalar lower = scale * minPoint[d];
    for (UnsignedInteger i = 0; i < sample.getSize(); ++i)
      // Divide directly: multiplying by the reciprocal may overflow for
      // a subnormal width, even though the quotient is at most one.
      result(i, d) = (scale * sample(i, d) - lower) / delta[d];
  }
  return result;
}

/* String converter */
String SpaceFillingImplementation::__repr__() const
{
  OSS oss;
  oss << "class=" << SpaceFillingImplementation::GetClassName()
      << " minimization=" << minimization_;
  return oss;
}

/* Method save() stores the object through the StorageManager */
void SpaceFillingImplementation::save(Advocate & adv) const
{
  PersistentObject::save( adv );
  adv.saveAttribute( "minimization_", minimization_ );
}

/* Method load() reloads the object from the StorageManager */
void SpaceFillingImplementation::load(Advocate & adv)
{
  PersistentObject::load( adv );
  adv.loadAttribute( "minimization_", minimization_ );
}

} /* namespace OT */
