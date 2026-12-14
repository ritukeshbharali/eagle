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
 *  Miehe et al. (2010). With eps+ = sum \<e_a\>+ n_a (x) n_a (e_a, n_a the
 *  principal strains and directions) and eps- = eps - eps+:
 *
 *    Psi+ = lambda/2 \<tr eps\>+^2 + mu eps+ : eps+
 *    Psi- = lambda/2 \<tr eps\>-^2 + mu eps- : eps-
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
