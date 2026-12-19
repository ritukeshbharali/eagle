/** @file BourdinPhaseMaterial.h
 *  @brief Phase-field fracture material without energy split.
 *
 *  This class implements a phase-field fracture material
 *  model without any split in the strain energy density
 *  (see DOI: 10.1016/S0022-5096(99)00028-9).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [09 December 2022] Added Setters and a function updateConfig
 *       to update private members. (RB)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef BOURDIN_PHASE_MATERIAL_H
#define BOURDIN_PHASE_MATERIAL_H

#include "materials/research/elasticity/HookeMaterial.h"
#include "materials/research/phasefield/PhaseFractureMaterial.h"

//-----------------------------------------------------------------------
//   class BourdinPhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  Linear elastic phase-field material without split (Bourdin et al.
 *  2000), so the stiffness is degraded in tension and in compression.
 *
 *  @par Material law
 *  \f[
 *    \Psi^+ = \tfrac{1}{2} \, \boldsymbol{\varepsilon} : \mathbb{D} : \boldsymbol{\varepsilon} , \qquad
 *    \Psi^- = 0 ,
 *  \f]
 *  \f[
 *    \boldsymbol{\sigma}^+ = \mathbb{D} : \boldsymbol{\varepsilon} , \qquad
 *    \boldsymbol{\sigma}^- = \boldsymbol{0} , \qquad
 *    \boldsymbol{\sigma} = g(\phi) \, \mathbb{D} : \boldsymbol{\varepsilon} ,
 *  \f]
 *  with \f$\mathbb{D}\f$ the elastic stiffness of HookeMaterial.
 *
 *  Properties are those of HookeMaterial (`young`, `poisson`, `state`,
 *  `area` in 1D, `rho`). All ranks and 2D states are supported.
 */

class BourdinPhaseMaterial : public PhaseFractureMaterial
{
 public:

  /**
   * @brief Constructor; sets default parameters.
   *
   * @param rank     Spatial dimension (1, 2 or 3)
   * @param globdat  Global data container
   */
  explicit BourdinPhaseMaterial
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

  virtual double getYoung() const override;

  virtual Ref<Material> clone() const override;

 protected:

  virtual ~BourdinPhaseMaterial();

 private:

  Ref<HookeMaterial> elasticMat_;   ///< Elastic part
  Matrix             elasticMod_;   ///< Elastic stiffness D
};

#endif
