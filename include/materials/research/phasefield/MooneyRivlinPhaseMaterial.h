/** @file MooneyRivlinPhaseMaterial.h
 *  @brief Compressible Mooney-Rivlin phase-field fracture material.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface; AXISYMMETRIC is now
 *       supported. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef MOONEYRIVLIN_PHASE_MATERIAL_H
#define MOONEYRIVLIN_PHASE_MATERIAL_H

#include "materials/research/phasefield/PhaseFractureMaterial.h"

//-----------------------------------------------------------------------
//   class MooneyRivlinPhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  LARGE_STRAIN phase-field material: compressible Mooney-Rivlin with
 *  its isochoric part degraded.
 *
 *  @par Material law
 *  \f[
 *    \Psi^+ = c_1 \left( \bar{I}_1 - 3 \right) + c_2 \left( \bar{I}_2 - 3 \right) , \qquad
 *    \Psi^- = \frac{\kappa}{2} \left( \ln J \right)^2 ,
 *  \f]
 *  with \f$\boldsymbol{C} = \boldsymbol{I} + 2 \boldsymbol{E}\f$,
 *  \f$J = \sqrt{\det\boldsymbol{C}}\f$ and
 *  \f[
 *    \bar{I}_1 = J^{-2/3} I_1 , \qquad \bar{I}_2 = J^{-4/3} I_2 , \qquad
 *    I_1 = \mathrm{tr}(\boldsymbol{C}) , \qquad
 *    I_2 = \tfrac{1}{2} \left( I_1^2 - \mathrm{tr}(\boldsymbol{C}^2) \right) .
 *  \f]
 *  The 2nd Piola-Kirchhoff stresses are
 *  \f[
 *    \boldsymbol{S}^+ = 2 c_1 J^{-2/3} \left( \boldsymbol{I}
 *        - \tfrac{1}{3} I_1 \boldsymbol{C}^{-1} \right)
 *      + 2 c_2 J^{-4/3} \left( I_1 \boldsymbol{I} - \boldsymbol{C}
 *        - \tfrac{2}{3} I_2 \boldsymbol{C}^{-1} \right) , \qquad
 *    \boldsymbol{S}^- = \kappa \ln J \, \boldsymbol{C}^{-1} .
 *  \f]
 *  The initial shear modulus is \f$2 (c_1 + c_2)\f$.
 *
 *  Properties: `c1`, `c2`, `kappa`, `state` (PLANE_STRAIN or
 *  AXISYMMETRIC in 2D), `rho`. 2D and 3D only.
 */

class MooneyRivlinPhaseMaterial : public PhaseFractureMaterial
{
 public:

  static const char* C1_PROP;     ///< "c1": coefficient of (I1bar - 3)
  static const char* C2_PROP;     ///< "c2": coefficient of (I2bar - 3)
  static const char* KAPPA_PROP;  ///< "kappa": bulk modulus

  /**
   * @brief Constructor; sets default parameters.
   *
   * @param rank     Spatial dimension (2 or 3)
   * @param globdat  Global data container
   */
  explicit MooneyRivlinPhaseMaterial
  (const idx_t rank, const Properties& globdat);

  virtual void configure
  (const Properties& props, const Properties& globdat) override;

  virtual void getConfig
  (const Properties& conf, const Properties& globdat) const override;

  virtual void updateConfig() override;

  virtual double updateSplit
  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint) override;

  /// E = 9 kappa mu / (3 kappa + mu), mu = 2 (c1 + c2)
  virtual double getYoung() const override;

  virtual Ref<Material> clone() const override;

 protected:

  virtual ~MooneyRivlinPhaseMaterial();

 private:

  double c1_;     ///< Coefficient of (I1bar - 3)
  double c2_;     ///< Coefficient of (I2bar - 3)
  double kappa_;  ///< Bulk modulus
};

#endif
