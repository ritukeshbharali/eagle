/** @file NeoHookePhaseMaterial.h
 *  @brief Compressible Neo-Hookean phase-field fracture material.
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface; AXISYMMETRIC is now
 *       supported. (RB)
 *     - [17 December 2026] volumetric part degraded for J > 1,
 *       as in AmorPhaseMaterial. (RB)
 */

#ifndef NEOHOOKE_PHASE_MATERIAL_H
#define NEOHOOKE_PHASE_MATERIAL_H

#include "materials/research/phasefield/PhaseFractureMaterial.h"

//-----------------------------------------------------------------------
//   class NeoHookePhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  LARGE_STRAIN phase-field material: the Neo-Hooke model of
 *  NeoHookeMaterial with its isochoric part, and its volumetric part
 *  in tension, degraded,
 *
 *    J > 1 :  Psi+ = mu/2 (J^(-2/3) I1 - 3) + kappa/2 (ln J)^2,
 *             Psi- = 0,
 *    J <= 1:  Psi+ = mu/2 (J^(-2/3) I1 - 3),
 *             Psi- = kappa/2 (ln J)^2,
 *
 *  kappa = lambda + 2/3 mu: the finite strain counterpart of
 *  AmorPhaseMaterial. With g = 1 the response equals that of
 *  NeoHookeMaterial.
 *
 *  (falcon never degrades the volumetric part. A fully broken material
 *  then still resists volume increase, so a crack cannot open freely
 *  where the lateral strain is constrained.)
 *
 *  Properties: `lambda`, `mu`, `state` (PLANE_STRAIN or AXISYMMETRIC
 *  in 2D), `rho`. 2D and 3D only.
 */

class NeoHookePhaseMaterial : public PhaseFractureMaterial
{
 public:

  static const char* LAMBDA_PROP;  ///< "lambda": Lame parameter
  static const char* MU_PROP;      ///< "mu": shear modulus

  /**
   * @brief Constructor; sets default parameters.
   *
   * @param rank     Spatial dimension (2 or 3)
   * @param globdat  Global data container
   */
  explicit NeoHookePhaseMaterial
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

  /// E = mu (3 lambda + 2 mu) / (lambda + mu)
  virtual double getYoung() const override;

  virtual Ref<Material> clone() const override;

 protected:

  virtual ~NeoHookePhaseMaterial();

 private:

  double lambda_;  ///< Lame parameter
  double mu_;      ///< Shear modulus
  double kappa_;   ///< Bulk modulus, lambda + 2/3 mu
};

#endif
