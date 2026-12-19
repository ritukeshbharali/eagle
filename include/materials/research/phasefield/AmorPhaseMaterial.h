/** @file AmorPhaseMaterial.h
 *  @brief Phase-field fracture material with the Amor split.
 *
 *  This class implements a phase-field fracture material
 *  model. Vol-dev decomposition of the strain energy
 *  density is carried out based on Amor et. al. (2009).
 *  (see DOI: 10.1016/j.jmps.2009.04.011).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [09 December 2022] Added Setters and a function updateConfig
 *       to update private members. (RB)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface. PLANE_STRESS and 1D are
 *       rejected. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef AMOR_PHASE_MATERIAL_H
#define AMOR_PHASE_MATERIAL_H

#include "materials/research/phasefield/PhaseFractureMaterial.h"

//-----------------------------------------------------------------------
//   class AmorPhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  Linear elastic phase-field material with the volumetric-deviatoric
 *  split of Amor et al. (2009).
 *
 *  @par Material law
 *  \f[
 *    \Psi^+ = \tfrac{1}{2} K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_+^2
 *           + G \, \boldsymbol{e} : \boldsymbol{e} , \qquad
 *    \Psi^- = \tfrac{1}{2} K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_-^2 ,
 *  \f]
 *  \f[
 *    \boldsymbol{\sigma}^+ = K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_+ \boldsymbol{I}
 *           + 2 G \, \boldsymbol{e} , \qquad
 *    \boldsymbol{\sigma}^- = K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_- \boldsymbol{I} ,
 *  \f]
 *  with \f$\boldsymbol{e} = \boldsymbol{\varepsilon} - \tfrac{1}{3}
 *  \mathrm{tr}(\boldsymbol{\varepsilon}) \boldsymbol{I}\f$ the deviatoric
 *  strain, \f$\langle x\rangle_+ = \max(x, 0)\f$,
 *  \f$\langle x\rangle_- = \min(x, 0)\f$, and the bulk and shear modulus
 *  \f[
 *    K = \frac{E}{3 (1 - 2\nu)} , \qquad G = \frac{E}{2 (1 + \nu)} .
 *  \f]
 *
 *  Properties: `young`, `poisson`, `state` (PLANE_STRAIN or
 *  AXISYMMETRIC in 2D), `rho`. 2D and 3D only.
 */

class AmorPhaseMaterial : public PhaseFractureMaterial
{
 public:

  static const char* YOUNG_PROP;    ///< "young": Young's modulus
  static const char* POISSON_PROP;  ///< "poisson": Poisson's ratio

  /**
   * @brief Constructor; sets default parameters.
   *
   * @param rank     Spatial dimension (2 or 3)
   * @param globdat  Global data container
   */
  explicit AmorPhaseMaterial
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

  virtual double getYoung() const override
  {
    return young_;
  }

  virtual Ref<Material> clone() const override;

 protected:

  virtual ~AmorPhaseMaterial();

 private:

  double young_;    ///< Young's modulus
  double poisson_;  ///< Poisson's ratio
  double K_;        ///< bulk modulus
  double G_;        ///< shear modulus

  Matrix PVol_;     ///< (tr eps) = PVol eps contribution, Voigt
  Matrix PDev_;     ///< deviatoric projection, Voigt
};

#endif
