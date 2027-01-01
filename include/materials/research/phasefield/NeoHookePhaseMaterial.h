/** @file NeoHookePhaseMaterial.h
 *  @brief Compressible Neo-Hookean phase-field fracture material.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface; AXISYMMETRIC is now
 *       supported. (RB)
 *     - [17 December 2026] volumetric part degraded for J > 1,
 *       as in AmorPhaseMaterial. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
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
 *  in tension, degraded: the finite strain counterpart of
 *  AmorPhaseMaterial. With \f$g = 1\f$ the response equals that of
 *  NeoHookeMaterial.
 *
 *  @par Material law
 *  With \f$\boldsymbol{C} = \boldsymbol{I} + 2 \boldsymbol{E}\f$,
 *  \f$I_1 = \mathrm{tr}(\boldsymbol{C})\f$,
 *  \f$J = \sqrt{\det\boldsymbol{C}}\f$ and
 *  \f$\kappa = \lambda + \tfrac{2}{3} \mu\f$, the isochoric and volumetric
 *  parts are
 *  \f[
 *    \Psi_{iso} = \frac{\mu}{2} \left( J^{-2/3} I_1 - 3 \right) , \qquad
 *    \Psi_{vol} = \frac{\kappa}{2} \left( \ln J \right)^2 ,
 *  \f]
 *  \f[
 *    \boldsymbol{S}_{iso} = \mu J^{-2/3} \left( \boldsymbol{I}
 *      - \tfrac{1}{3} I_1 \boldsymbol{C}^{-1} \right) , \qquad
 *    \boldsymbol{S}_{vol} = \kappa \ln J \, \boldsymbol{C}^{-1} ,
 *  \f]
 *  and the split is
 *  \f[
 *    (\Psi^+, \Psi^-) =
 *    \begin{cases}
 *      (\Psi_{iso} + \Psi_{vol}, \; 0) & J > 1 \\[2pt]
 *      (\Psi_{iso}, \; \Psi_{vol})     & J \le 1
 *    \end{cases}
 *    \qquad
 *    (\boldsymbol{S}^+, \boldsymbol{S}^-) =
 *    \begin{cases}
 *      (\boldsymbol{S}_{iso} + \boldsymbol{S}_{vol}, \; \boldsymbol{0}) & J > 1 \\[2pt]
 *      (\boldsymbol{S}_{iso}, \; \boldsymbol{S}_{vol})                  & J \le 1
 *    \end{cases}
 *  \f]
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
