/** @file VonMisesStrain.h
 *  @brief Modified von Mises equivalent strain measure.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported from falcon. The constructor now
 *       initialises the coefficients. (RB)
 */

#ifndef VON_MISES_STRAIN_H
#define VON_MISES_STRAIN_H

#include <jive/Array.h>

using jive::Vector;

//=======================================================================
//   class VonMisesStrain
//=======================================================================

/** @brief
 *  The modified von Mises equivalent strain of de Vree et al. (1995):
 *
 *  eps_eq = (k-1)/(2k(1-2nu)) I1
 *         + 1/(2k) sqrt( ((k-1)/(1-2nu))^2 I1^2 + 12k/(1+nu)^2 J2 )
 *
 *  where I1 is the first invariant of the strain tensor, J2 the second
 *  invariant of its deviator, and k the ratio of the compressive and
 *  tensile strength. For k = 1 the measure is symmetric in tension
 *  and compression.
 */

class VonMisesStrain
{
 public:

  /**
   * @brief Constructor; see init().
   *
   * @param k   Ratio of compressive to tensile strength (> 0)
   * @param nu  Poisson's ratio
   */
  explicit VonMisesStrain

    (double k = 1.0, double nu = 0.0);

  /**
   * @brief Return the equivalent strain for the invariants I1 and J2.
   */
  double operator()

    (const double I1,
     const double J2) const;

  /**
   * @brief Return the derivative of the equivalent strain.
   *
   * @param dI1dStrain  Derivative of I1 with respect to the strain
   * @param dJ2dStrain  Derivative of J2 with respect to the strain
   * @param I1          First strain invariant
   * @param J2          Second invariant of the strain deviator
   */
  Vector operator()

    (const Vector& dI1dStrain,
     const Vector& dJ2dStrain,
     const double  I1,
     const double  J2) const;

  /**
   * @brief Set the parameters.
   *
   * @param k   Ratio of compressive to tensile strength (> 0)
   * @param nu  Poisson's ratio
   */
  void init

    (double k,
     double nu);

 private:

  double a_;  ///< (k - 1) / (1 - 2 nu)
  double b_;  ///< 1 / (2 k)
  double c_;  ///< 12 k / (1 + nu)^2
};

#endif
