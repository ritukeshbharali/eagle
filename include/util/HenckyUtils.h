/** @file HenckyUtils.h
 *  @brief Kinematics of the logarithmic (Hencky) strain: strain, stress
 *         rotation and the consistent spatial tangent.
 *
 *  Used by TDepUpdatedLagrangianContinuumModel. All Voigt vectors have
 *  the order of Material.h ({xx, yy, zz, xy} in 2D, {xx, yy, zz, xy, yz,
 *  zx} in 3D), with engineering shear strains and tensor shear stresses.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] First version. (RB)
 */

#ifndef HENCKY_UTILS_H
#define HENCKY_UTILS_H

#include "util/Arrays.h"

//-----------------------------------------------------------------------
//   class HenckyKinematics
//-----------------------------------------------------------------------

/**
 * @brief Hencky strain, rotation and tangent for one deformation
 *        gradient.
 *
 * With the polar decomposition
 * \f$\boldsymbol{F} = \boldsymbol{R} \boldsymbol{U} = \boldsymbol{V} \boldsymbol{R}\f$
 * and the principal stretches \f$\lambda_a\f$ with the directions
 * \f$\boldsymbol{N}_a\f$ (reference) and
 * \f$\boldsymbol{n}_a = \boldsymbol{R} \boldsymbol{N}_a\f$ (current),
 * the strain exists in two frames:
 * \f[
 *   \ln\boldsymbol{U} = \sum_a \ln\lambda_a \, \boldsymbol{N}_a \otimes \boldsymbol{N}_a , \qquad
 *   \ln\boldsymbol{V} = \boldsymbol{R} \, (\ln\boldsymbol{U}) \, \boldsymbol{R}^T .
 * \f]
 * \f$\ln\boldsymbol{U}\f$ does not change under a rigid rotation. A
 * small strain material that receives it, and whose stress
 * \f$\hat{\boldsymbol{\sigma}}\f$ is rotated to
 * \f$\boldsymbol{\sigma} = \boldsymbol{R} \hat{\boldsymbol{\sigma}} \boldsymbol{R}^T\f$,
 * is therefore objective, also if it has tensor history variables.
 *
 * @par Consistent tangent
 * getSpatialTangent() returns \f$\mathbf{c}\f$ such that, for a
 * displacement increment with the spatial gradient \f$\boldsymbol{l}\f$
 * and \f$\boldsymbol{d} = \mathrm{sym}\,\boldsymbol{l}\f$,
 * \f[
 *   \frac{1}{J} \, d(J\boldsymbol{\sigma})
 *   = \mathbf{c} : \boldsymbol{d} + \boldsymbol{l} \boldsymbol{\sigma}
 *     + \boldsymbol{\sigma} \boldsymbol{l}^T ,
 * \f]
 * so that the stiffness matrix is the usual sum of
 * \f$\mathbf{B}^T \mathbf{c} \mathbf{B}\f$ and the geometric part, on the
 * current volume. In the principal frame, with
 * \f$\hat{\mathbf{D}} = \partial\hat{\boldsymbol{\sigma}} / \partial\ln\boldsymbol{U}\f$,
 * \f[
 *   (d\ln\boldsymbol{U})_{ab} = \lambda_a \lambda_b
 *     \frac{\ln\lambda_a^2 - \ln\lambda_b^2}{\lambda_a^2 - \lambda_b^2} \, d_{ab} , \qquad
 *   (d\boldsymbol{R} \boldsymbol{R}^T)_{ab} =
 *     \frac{\lambda_b - \lambda_a}{\lambda_a + \lambda_b} \, d_{ab} ,
 * \f]
 * \f[
 *   \mathbf{c} : \boldsymbol{d} = \boldsymbol{R} \, (\hat{\mathbf{D}} : d\ln\boldsymbol{U}) \, \boldsymbol{R}^T
 *     + \boldsymbol{\Omega} \boldsymbol{\sigma} - \boldsymbol{\sigma} \boldsymbol{\Omega}
 *     + \boldsymbol{\sigma} \, \mathrm{tr}\,\boldsymbol{d}
 *     - \boldsymbol{d} \boldsymbol{\sigma} - \boldsymbol{\sigma} \boldsymbol{d} ,
 *   \qquad \boldsymbol{\Omega} = d\boldsymbol{R} \boldsymbol{R}^T .
 * \f]
 * The term \f$\boldsymbol{\sigma} \, \mathrm{tr}\,\boldsymbol{d}\f$ makes
 * \f$\mathbf{c}\f$ unsymmetric.
 */
class HenckyKinematics
{
 public:

  /// Undeformed state (F = I).
  HenckyKinematics ();

  /**
   * @brief Set the deformation gradient.
   *
   * @param F    Deformation gradient (2 x 2 or 3 x 3)
   * @param f33  Out-of-plane stretch, for a 2 x 2 F: 1 in plane strain,
   *             the hoop stretch in axisymmetry
   *
   * @throws jem::Exception if det F <= 0
   */
  void setDefGrad

    ( const Matrix&  F,
      const double   f33 = 1.0 );

  /// Volume ratio J = det F.
  double getJ () const
  {
    return J_;
  }

  /// ln U, the strain for the material (Voigt, size 4 or 6).
  void getMaterialStrain

    ( const Vector&  strain ) const;

  /// ln V, the strain in the current configuration (Voigt).
  void getSpatialStrain

    ( const Vector&  strain ) const;

  /// sigma = R sigHat R^T (Voigt).
  void rotateStress

    ( const Vector&  sigma,
      const Vector&  sigHat ) const;

  /**
   * @brief Consistent spatial tangent c, see the class comment.
   *
   * @param c      Tangent (4 x 4 or 6 x 6) for engineering shear
   * @param sigma  Cauchy stress, from rotateStress()
   * @param dHat   Material tangent d(sigHat) / d(ln U)
   */
  void getSpatialTangent

    ( const Matrix&  c,
      const Vector&  sigma,
      const Matrix&  dHat ) const;

 private:

  double  lambda_[3];   ///< Principal stretches
  double  N_[3][3];     ///< Reference directions, in the columns
  double  n_[3][3];     ///< Current directions n = R N, in the columns
  double  R_[3][3];     ///< Rotation
  double  J_;           ///< det F
};

#endif
