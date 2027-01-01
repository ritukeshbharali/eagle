/*
 *  von Mises equivalent strain measure.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file VonMisesStrain.cpp
 *  @brief Modified von Mises equivalent strain measure.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported from falcon. The constructor now
 *       initialises the coefficients. (RB)
 */

#include <cmath>

#include <jem/base/Array.h>
#include <jem/base/RuntimeException.h>

#include "materials/research/damage/VonMisesStrain.h"

// -------------------------------------------------------------------
//  constructor
// -------------------------------------------------------------------

VonMisesStrain::VonMisesStrain

  (double k, double nu)

{
  init(k, nu);
}

// -------------------------------------------------------------------
//  init
// -------------------------------------------------------------------

void VonMisesStrain::init

  (double k,
   double nu)

{
  a_ = (k - 1.0) / (1.0 - 2.0 * nu);
  b_ =  0.5 / k;
  c_ = 12.0 * k / ((1.0 + nu) * (1.0 + nu));
}

// ---------------------------------------------------------------------
//  double  operator() (I1, J2)
// ---------------------------------------------------------------------

double VonMisesStrain::operator()

  (const double  I1,
   const double  J2) const

{
  const double  d = a_ * a_ * I1 * I1 + c_ * J2;

  if (d < 0.0)
  {
    using namespace jem;
    throw RuntimeException(
      JEM_FUNC,
      "invalid parameters for the von Mises equivalent strain"
    );
  }

  return b_ * (a_ * I1 + std::sqrt(d));
}

// ---------------------------------------------------------------------
//  Vector  operator() (dI1, dJ2)
// ---------------------------------------------------------------------

Vector VonMisesStrain::operator()

  (const Vector& dI1dStrain,
   const Vector& dJ2dStrain,
   const double  I1,
   const double  J2) const

{
  Vector  ret(dI1dStrain.size());

  double  d = a_ * a_ * I1 * I1 + c_ * J2;

  if (d < 0.0)
  {
    using namespace jem;
    throw RuntimeException(
      JEM_FUNC,
      "invalid parameters for the von Mises equivalent strain"
    );
  }

  d = std::sqrt(d);

  // The square root is not differentiable at zero strain; there the
  // derivative of the root term is taken as zero.

  if (d == 0.0)
  {
    d = 1.0;
  }

  const double  e      = b_ / d;
  const double  deqdI1 = a_ * b_ + e * a_ * a_ * I1;
  const double  deqdJ2 = 0.5 * e * c_;

  ret = deqdI1 * dI1dStrain + deqdJ2 * dJ2dStrain;

  return ret;
}
