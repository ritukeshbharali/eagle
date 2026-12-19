/** @file MiehePhaseMaterial.h
 *  @brief Phase-field fracture material with the Miehe spectral split.
 *
 *  This class implements a phase-field fracture material model with
 *  the spectral decomposition of the strain energy density of Miehe
 *  et al. (2010) (see DOI: 10.1016/j.cma.2010.04.011).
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

#ifndef MIEHE_PHASE_MATERIAL_H
#define MIEHE_PHASE_MATERIAL_H

#include "materials/research/phasefield/PhaseFractureMaterial.h"
#include "util/Arrays.h"

//-----------------------------------------------------------------------
//   class MiehePhaseMaterial
//-----------------------------------------------------------------------

/** @brief
 *  Linear elastic phase-field material with the spectral split of
 *  Miehe et al. (2010).
 *
 *  @par Material law
 *  With \f$\varepsilon_a\f$ and \f$\boldsymbol{n}_a\f$ the principal
 *  strains and directions, the strain is split into
 *  \f[
 *    \boldsymbol{\varepsilon}^+ = \sum_{a=1}^{3} \langle\varepsilon_a\rangle_+ \,
 *      \boldsymbol{n}_a \otimes \boldsymbol{n}_a , \qquad
 *    \boldsymbol{\varepsilon}^- = \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}^+ ,
 *  \f]
 *  and the energy and the stress into
 *  \f[
 *    \Psi^\pm = \tfrac{1}{2} \lambda \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_\pm^2
 *             + \mu \, \boldsymbol{\varepsilon}^\pm : \boldsymbol{\varepsilon}^\pm , \qquad
 *    \boldsymbol{\sigma}^\pm = \lambda \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_\pm \boldsymbol{I}
 *             + 2 \mu \, \boldsymbol{\varepsilon}^\pm .
 *  \f]
 *  \f$\lambda\f$ and \f$\mu\f$ are the Lam&eacute; parameters,
 *  \f$\langle x\rangle_+ = \max(x, 0)\f$ and
 *  \f$\langle x\rangle_- = \min(x, 0)\f$. The tangents are
 *  \f[
 *    \mathbb{D}^\pm = \lambda \, H(\pm\mathrm{tr}\,\boldsymbol{\varepsilon}) \,
 *      \boldsymbol{I} \otimes \boldsymbol{I} + 2 \mu \, \mathbb{P}^\pm , \qquad
 *    \mathbb{P}^\pm = \frac{\partial\boldsymbol{\varepsilon}^\pm}{\partial\boldsymbol{\varepsilon}} ,
 *  \f]
 *  with \f$H\f$ the Heaviside function.
 *
 *  Properties: `young`, `poisson`, `state` (PLANE_STRAIN or
 *  AXISYMMETRIC in 2D), `rho`. 2D and 3D only.
 */

class MiehePhaseMaterial : public PhaseFractureMaterial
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
  explicit MiehePhaseMaterial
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

  virtual ~MiehePhaseMaterial();

 private:

  /// Derivative d eps+ / d eps (4th order tensor).
  void getPosProj_
  (Quadix&       posProj,
   const Matrix& strain) const;

 private:

  double young_;    ///< Young's modulus
  double poisson_;  ///< Poisson's ratio
  double lambda_;   ///< Lame constant
  double mu_;       ///< shear modulus

  Matrix I2_;       ///< 2nd order identity
  Quadix I4_;       ///< symmetric 4th order identity
};

#endif
