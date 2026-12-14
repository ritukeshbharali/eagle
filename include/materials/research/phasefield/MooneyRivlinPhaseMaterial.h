/** @file MooneyRivlinPhaseMaterial.h
 *  @brief Compressible Mooney-Rivlin phase-field fracture material.
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface; AXISYMMETRIC is now
 *       supported. (RB)
 */

#ifndef MOONEYRIVLIN_PHASE_MATERIAL_H
#define MOONEYRIVLIN_PHASE_MATERIAL_H

#include "materials/research/phasefield/PhaseFractureMaterial.h"

//-----------------------------------------------------------------------
//   class MooneyRivlinPhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  LARGE_STRAIN phase-field material: compressible Mooney-Rivlin with
 *  its isochoric part degraded,
 *
 *    Psi+ = c1 (I1bar - 3) + c2 (I2bar - 3),   Psi- = kappa/2 (ln J)^2,
 *
 *  I1bar = J^(-2/3) I1, I2bar = J^(-4/3) I2, I2 = 1/2 (I1^2 - tr C^2).
 *  The initial shear modulus is 2 (c1 + c2). Properties: `c1`, `c2`,
 *  `kappa`, `state` (PLANE_STRAIN or AXISYMMETRIC in 2D), `rho`.
 *  2D and 3D only.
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
