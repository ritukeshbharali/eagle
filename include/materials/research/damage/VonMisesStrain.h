/*
 *  von Mises equivalent strain measure.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file VonMisesStrain.h
 *  @brief Modified von Mises equivalent strain measure.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported from falcon. The constructor now
 *       initialises the coefficients. (RB)
 *     - [19 December 2026] equivalent strain equations in the docstring
 *       (MathJax). (RB)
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
 *  \f[
 *    \varepsilon_{eq} = \frac{k - 1}{2 k (1 - 2\nu)} \, I_1
 *      + \frac{1}{2 k} \sqrt{ \left( \frac{k - 1}{1 - 2\nu} \right)^2 I_1^2
 *      + \frac{12 k}{(1 + \nu)^2} \, J_2 } ,
 *  \f]
 *  \f[
 *    I_1 = \mathrm{tr}(\boldsymbol{\varepsilon}) , \qquad
 *    J_2 = \tfrac{1}{2} \, \boldsymbol{e} : \boldsymbol{e} , \qquad
 *    \boldsymbol{e} = \boldsymbol{\varepsilon} - \tfrac{1}{3} I_1 \boldsymbol{I} ,
 *  \f]
 *  where \f$I_1\f$ is the first invariant of the strain tensor,
 *  \f$J_2\f$ the second invariant of its deviator, and \f$k\f$ the ratio
 *  of the compressive and tensile strength. For \f$k = 1\f$ the measure
 *  is symmetric in tension and compression.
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
