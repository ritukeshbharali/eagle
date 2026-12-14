/** @file IsoHardeningMaterial.h
 *  @brief Base class of the von Mises plasticity materials with
 *         isotropic hardening (ANSYS BISO and MISO).
 *
 *  Yield function: f = q - sigma_y(epsp_eq, T), with q the von Mises
 *  stress and epsp_eq the accumulated equivalent plastic strain. The
 *  derived class gives the hardening curve sigma_y(epsp_eq, T); it is
 *  piecewise linear in epsp_eq for BISO and MISO, and the radial return
 *  solves it exactly by walking along its segments.
 *
 *  - 2D (plane strain, axisymmetric) and 3D: radial return on the
 *    deviatoric stress, with the consistent tangent
 *      D = De - (6 G^2 dgam / q_tr) I_dev
 *             + 6 G^2 (dgam / q_tr - 1 / (3 G + H)) N (x) N.
 *  - 1D: uniaxial stress, sigma = E (eps - epsp), with tangent
 *    E H / (E + H) when flowing. Stress and tangent are multiplied by
 *    `area`.
 *
 *  The history is evaluated at the current temperature: when sigma_y
 *  drops with T the trial state may lie outside the yield surface and
 *  is returned to it. epsp_eq does not change with T.
 *
 *  History per point: plastic strain (6 tensor components; 1D: the
 *  first one) and epsp_eq.
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#ifndef ISO_HARDENING_MATERIAL_H
#define ISO_HARDENING_MATERIAL_H

#include "materials/commercial/plasticity/TDepPlasticityMaterial.h"

//-----------------------------------------------------------------------
//   class IsoHardeningMaterial
//-----------------------------------------------------------------------

/**
 * @brief von Mises plasticity with isotropic hardening.
 *
 * Derived classes implement yieldStress_(), clone(), updateConfig().
 */

class IsoHardeningMaterial : public TDepPlasticityMaterial
{
 public:

  typedef IsoHardeningMaterial   Self;
  typedef TDepPlasticityMaterial Super;

  /// Index of epsp_eq in the history of a point.
  static const idx_t EPSP_EQ;

  explicit IsoHardeningMaterial

    (const idx_t rank, const Properties& globdat);

  /// Equivalent plastic strain of a point (current iteration).
  double getEqPlasticStrain

    (const idx_t ipoint) const;

  /**
   * @brief Yield stress at equivalent plastic strain p and
   *        temperature T.
   *
   * @param[out] slope  d sigma_y / d p on the segment that starts at p
   * @param[out] pNext  Next break point after p (a large number if none)
   */
  virtual double yieldStress

    (const double p,
     const double T,
     double&      slope,
     double&      pNext) const = 0;

 protected:

  virtual ~IsoHardeningMaterial();

  virtual idx_t historySize_() const override;

  virtual void updateMech

    (Vector&       stress,
     Matrix&       stiff,
     const Vector& strain0,
     const Vector& strain,
     const double& time0,
     const double& time,
     const double& temp0,
     const double& temp,
     const idx_t   ipoint) override;

 private:

  /**
   * @brief Solve q_tr - c dgam - sigma_y(p0 + dgam, T) = 0 for dgam,
   *        segment by segment.
   *
   * @param[out] slope  Hardening modulus H at the solution
   */
  double returnMap_

    (const double q,
     const double c,
     const double p0,
     const double T,
     double&      slope) const;

 private:

  // work space
  Vector  et_;   ///< total strain (tensor form)
  Vector  dev_;  ///< deviatoric strain
  Vector  str_;  ///< trial / final deviatoric stress
  Vector  s6_;   ///< stress, 6 components
  Matrix  d6_;   ///< tangent, 6 x 6
};

#endif
