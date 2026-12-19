/** @file PhaseFractureMaterial.h
 *  @brief Base class of the phase-field fracture materials.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon. The pure virtual mix-in
 *       (used together with Material by multiple inheritance) is now a
 *       Material subclass. A derived class implements a single split
 *       update; the degraded update and the undegraded Material::update
 *       are built from it here. The fracture driving energy and its
 *       derivative are returned by the update instead of being stored
 *       in the material (givePsi/giveDerivPsi were removed). (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef PHASE_FRACTURE_MATERIAL_H
#define PHASE_FRACTURE_MATERIAL_H

#include "materials/research/Material.h"

//-----------------------------------------------------------------------
//   class PhaseFractureMaterial
//-----------------------------------------------------------------------

/** @brief
 *  The PhaseFractureMaterial class is the base class of the materials
 *  used by PhaseFractureModel.
 *
 *  @par Material law
 *  The strain energy density is split into a part that is degraded by
 *  the phase field and a part that is not,
 *  \f[
 *    \Psi(\boldsymbol{\varepsilon}, \phi) = g(\phi) \, \Psi^+(\boldsymbol{\varepsilon})
 *      + \Psi^-(\boldsymbol{\varepsilon}) ,
 *  \f]
 *  so that the stress and the tangent are
 *  \f[
 *    \boldsymbol{\sigma} = g \, \boldsymbol{\sigma}^+ + \boldsymbol{\sigma}^- , \qquad
 *    \mathbf{D} = g \, \mathbf{D}^+ + \mathbf{D}^- , \qquad
 *    \boldsymbol{\sigma}^\pm = \frac{\partial\Psi^\pm}{\partial\boldsymbol{\varepsilon}} , \qquad
 *    \mathbf{D}^\pm = \frac{\partial\boldsymbol{\sigma}^\pm}{\partial\boldsymbol{\varepsilon}} .
 *  \f]
 *  \f$\Psi^+\f$ drives the phase field; \f$g(\phi)\f$ is given by
 *  PhaseFractureModel. A derived class implements updateSplit(), which
 *  returns the two parts.
 *
 *  For a SMALL_STRAIN material \f$\boldsymbol{\varepsilon}\f$ is the small
 *  strain and \f$\boldsymbol{\sigma}\f$ the Cauchy stress; for a
 *  LARGE_STRAIN material they are the Green-Lagrange strain
 *  \f$\boldsymbol{E}\f$ and the 2nd Piola-Kirchhoff stress
 *  \f$\boldsymbol{S}\f$ (Voigt form, engineering shear strains, see
 *  Material).
 *
 *  | type           | kinematics   | split (degraded part)                  |
 *  |----------------|--------------|----------------------------------------|
 *  | `BourdinPhase` | small strain | none: all of Psi is degraded           |
 *  | `AmorPhase`    | small strain | volumetric-deviatoric (Amor 2009)      |
 *  | `MiehePhase`   | small strain | spectral (Miehe 2010)                  |
 *  | `NeoHookePhase`| large strain | isochoric part of Neo-Hooke, and its volumetric part for J > 1 |
 *  | `MooneyRivlinPhase` | large strain | isochoric part of Mooney-Rivlin   |
 *
 *  The standard Material::update() returns the undegraded response
 *  (g = 1), so these materials can also be used in the continuum
 *  models without a phase field.
 */

class PhaseFractureMaterial : public Material
{
 public:

  typedef PhaseFractureMaterial Self;   ///< This class
  typedef Material              Super;  ///< Base class

  /**
   * @brief Constructor.
   *
   * @param rank        Spatial dimension
   * @param globdat     Global data container
   * @param kinematics  SMALL_STRAIN or LARGE_STRAIN
   */
  explicit PhaseFractureMaterial
  (
    const idx_t       rank,
    const Properties& globdat,
    const Kinematics  kinematics
  );

  /**
   * @brief Undegraded update (g = 1).
   *
   * stress = sigma+ + sigma-, stiff = D+ + D-.
   */
  virtual void update
  (
    Vector&       stress,
    Matrix&       stiff,
    const Vector& strain0,
    const Vector& strain,
    const double& time0,
    const double& time,
    const double& temp0,
    const double& temp,
    const idx_t   ipoint
  ) override;

  /**
   * @brief Split update.
   *
   * @param[out] stressP  Degraded part sigma+ = dPsi+/deps
   * @param[out] stressN  Undegraded part sigma-
   * @param[out] stiffP   Tangent of sigma+
   * @param[out] stiffN   Tangent of sigma-
   * @param[in]  strain   Strain (small strain or Green-Lagrange)
   * @param[in]  ipoint   Material point index
   *
   * @return The fracture driving energy Psi+.
   */
  virtual double updateSplit
  (
    Vector&       stressP,
    Vector&       stressN,
    Matrix&       stiffP,
    Matrix&       stiffN,
    const Vector& strain,
    const idx_t   ipoint
  ) = 0;

  /**
   * @brief Degraded update.
   *
   * @param[out] stress   g sigma+ + sigma-
   * @param[out] stiff    g D+ + D-
   * @param[out] stressP  sigma+ = dPsi+/deps (needed for the
   *                      displacement - phase-field coupling)
   * @param[in]  strain   Strain (small strain or Green-Lagrange)
   * @param[in]  gphi     Degradation g(phi)
   * @param[in]  ipoint   Material point index
   *
   * @return The fracture driving energy Psi+.
   */
  double updateDegraded
  (
    Vector&       stress,
    Matrix&       stiff,
    Vector&       stressP,
    const Vector& strain,
    const double  gphi,
    const idx_t   ipoint
  );

  /**
   * @brief Young's modulus of the undamaged material at zero strain.
   *
   * Used by the cohesive phase-field models (Psi0 = ft^2 / 2E).
   */
  virtual double getYoung() const = 0;

 protected:

  virtual ~PhaseFractureMaterial();

  /// Throws if the 2D state is PLANE_STRESS (the split needs eps_zz).
  void rejectPlaneStress_
  (
    const Properties& props,
    const char*       type
  ) const;

 private:

  // work space of updateDegraded and update
  Vector  stressN_;  ///< Work space: sigma-
  Matrix  stiffP_;   ///< Work space: D+
  Matrix  stiffN_;   ///< Work space: D-
};

#endif
