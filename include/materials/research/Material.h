/** @file Material.h
 *  @brief Base class for small strain and large strain constitutive models.
 *
 *  A single interface serves both kinematic settings. Every material
 *  declares its kinematics in its constructor, and the meaning of the
 *  arguments of update() follows from it:
 *
 *  | Kinematics    | strain (input)                | stress (output)      | stiff (output) |
 *  |---------------|-------------------------------|----------------------|----------------|
 *  | SMALL_STRAIN  | small strain eps              | Cauchy stress sigma  | d sigma/d eps  |
 *  | LARGE_STRAIN  | Green-Lagrange strain E       | 2nd Piola-Kirchhoff S| dS/dE          |
 *
 *  All quantities are in Voigt form:
 *
 *    1D : { xx }
 *    2D : { xx, yy, zz, xy }
 *    3D : { xx, yy, zz, xy, yz, zx }
 *
 *  Strains use engineering shear components (gamma_xy = 2 eps_xy,
 *  2 E_xy, ...). Stresses use the tensor components (sigma_xy, S_xy).
 *  With this convention stress . strain is the work-conjugate product.
 *
 *  Finite element models must check getKinematics() and only accept
 *  the materials whose kinematics they support.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Replaces SmallStrainMaterial, so that small
 *       and large strain materials share one base class. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef MATERIAL_H
#define MATERIAL_H

#include <jem/base/Object.h>
#include <jem/base/System.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>

using jem::idx_t;
using jem::Object;
using jem::Ref;
using jem::String;
using jem::System;
using jem::util::Properties;
using jive::BoolVector;
using jive::IdxVector;
using jive::Matrix;
using jive::StringVector;
using jive::Vector;

//-----------------------------------------------------------------------------
//   class Material
//-----------------------------------------------------------------------------

/**
 * @brief Base class for all constitutive material models.
 *
 * Derived classes must implement:
 *  - updateConfig()
 *  - update()
 *  - clone()
 *
 * and pass their kinematics (SMALL_STRAIN or LARGE_STRAIN) to the
 * constructor of this class.
 *
 * @par Material law
 * update() evaluates the stress and the tangent
 * \f[
 *   \boldsymbol{\sigma} = \boldsymbol{\sigma}(\boldsymbol{\varepsilon}, T) , \quad
 *   \mathbf{D} = \frac{\partial\boldsymbol{\sigma}}{\partial\boldsymbol{\varepsilon}}
 *   \;\; \text{(small strain)} , \qquad
 *   \boldsymbol{S} = \boldsymbol{S}(\boldsymbol{E}, T) , \quad
 *   \mathbf{D} = \frac{\partial\boldsymbol{S}}{\partial\boldsymbol{E}}
 *   \;\; \text{(large strain)} ,
 * \f]
 * with \f$\boldsymbol{\varepsilon}\f$ the small strain,
 * \f$\boldsymbol{\sigma}\f$ the Cauchy stress, \f$\boldsymbol{E}\f$ the
 * Green-Lagrange strain and \f$\boldsymbol{S}\f$ the 2nd Piola-Kirchhoff
 * stress. In Voigt form (3D)
 * \f[
 *   \boldsymbol{\varepsilon} = \{ \varepsilon_{xx}, \varepsilon_{yy}, \varepsilon_{zz},
 *     2\varepsilon_{xy}, 2\varepsilon_{yz}, 2\varepsilon_{zx} \}^T , \qquad
 *   \boldsymbol{\sigma} = \{ \sigma_{xx}, \sigma_{yy}, \sigma_{zz},
 *     \sigma_{xy}, \sigma_{yz}, \sigma_{zx} \}^T ;
 * \f]
 * 2D uses the first four components and 1D the first one.
 */
class Material : public Object
{
 public:

  /**
   * @brief Geometric formulation of the constitutive law in 2D.
   */
  enum ProblemType
  {
    PlaneStrain,   ///< 2D plane strain formulation
    PlaneStress,   ///< 2D plane stress formulation
    AxiSymmetric   ///< Axisymmetric formulation
  };

  /**
   * @brief Kinematic setting; fixes the stress/strain measures of update().
   */
  enum Kinematics
  {
    SMALL_STRAIN,  ///< small strain eps in, Cauchy stress out
    LARGE_STRAIN   ///< Green-Lagrange E in, 2nd Piola-Kirchhoff S out
  };

  static const char* STATE_PROP;  ///< "state": PLANE_STRAIN | PLANE_STRESS | AXISYMMETRIC
  static const char* RHO_PROP;    ///< "rho": mass density

 public:

  /**
   * @brief Constructor.
   *
   * @param rank        Spatial dimension (1, 2 or 3)
   * @param globdat     Global data container
   * @param kinematics  Kinematic setting of the derived material
   */
  explicit Material
  (
    const idx_t       rank,
    const Properties& globdat,
    const Kinematics  kinematics
  );

  /**
   * @brief Read material parameters from input properties.
   *
   * The base class reads `rho` and `state`. Derived classes must
   * call this function from their own configure().
   */
  virtual void configure
  (
    const Properties& props,
    const Properties& globdat
  );

  /**
   * @brief Write the current material configuration.
   */
  virtual void getConfig
  (
    const Properties& conf,
    const Properties& globdat
  ) const;

  /**
   * @brief Finalize configuration and compute derived parameters.
   */
  virtual void updateConfig() = 0;

  /**
   * @brief Compute stress and material tangent at a material point.
   *
   * The stress and strain measures depend on getKinematics();
   * see the table at the top of this file.
   *
   * @param stress   Stress vector (output): Cauchy (small strain)
   *                 or 2nd Piola-Kirchhoff (large strain)
   * @param stiff    Material tangent d(stress)/d(strain) (output)
   * @param strain0  Strain at the previous time step
   * @param strain   Current strain: small strain (small strain) or
   *                 Green-Lagrange (large strain)
   * @param time0    Previous time
   * @param time     Current time
   * @param temp0    Previous temperature
   * @param temp     Current temperature
   * @param ipoint   Material point index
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
  ) = 0;

  /**
   * @brief Allocate internal storage for material points.
   */
  virtual void allocPoints
  (
    const idx_t npoints
  );

  /**
   * @brief Deallocate material point storage.
   */
  virtual void deallocPoints
  (
    const idx_t npoints
  );

  /**
   * @brief Return the number of allocated material points.
   */
  virtual idx_t pointCount() const;

  /**
   * @brief Commit the current material state.
   */
  virtual void commit();

  /**
   * @brief Check whether committing the state is allowed.
   */
  virtual void checkCommit
  (
    const Properties& params
  );

  /**
   * @brief Revert to the last committed state.
   */
  virtual void cancel();

  /**
   * @brief Check whether a material point is currently loading.
   */
  virtual bool isLoading
  (
    const idx_t ipoint
  ) const;

  /**
   * @brief Check whether a material point was loading in the previous step.
   */
  virtual bool wasLoading
  (
    const idx_t ipoint
  ) const;

  /**
   * @brief Return the kinematic setting of this material.
   */
  Kinematics getKinematics() const
  {
    return kinematics_;
  }

  /**
   * @brief Return `true` for a large strain material.
   */
  bool isLargeStrain() const
  {
    return kinematics_ == LARGE_STRAIN;
  }

  /**
   * @brief Return the problem formulation (2D).
   */
  ProblemType getState() const
  {
    return state_;
  }

  /**
   * @brief Return the spatial dimension.
   */
  idx_t getRank() const
  {
    return rank_;
  }

  /**
   * @brief Return the mass density (property `rho`, default 0).
   */
  double getDensity() const
  {
    return rho_;
  }

  /**
   * @brief Return the number of Voigt components for this rank.
   */
  idx_t strainCount() const;

  /**
   * @brief Create a polymorphic copy of the material.
   */
  virtual Ref<Material> clone() const = 0;

 protected:

  /**
   * @brief Protected destructor to enforce reference counting.
   */
  virtual ~Material();

  /**
   * @brief Return the name of a ProblemType, as used for `state`.
   */
  static const char* stateName_
  (
    const ProblemType state
  );

 protected:

  int         rank_;        ///< Spatial dimension
  ProblemType state_;       ///< Geometric formulation (2D)
  double      rho_;         ///< Mass density

 private:

  Kinematics  kinematics_;  ///< Fixed by the derived class
};

//-----------------------------------------------------------------------
//   Factory function
//-----------------------------------------------------------------------

/**
 * @brief Create a Material based on input properties.
 *
 * Supported types: `Hooke`, `TDepHooke`, `BISO`, `MISO`, `BKIN`,
 * `MKIN` and `Damage` (small strain), `NeoHooke` and
 * `StVenantKirchhoff` (large strain), and the phase-field materials.
 *
 * @param rank     Spatial dimension of the mesh. An optional `rank`
 *                 property in the material block must match it.
 * @param name     Name of the material property block (e.g. "material").
 * @param conf     Configuration properties of the calling model.
 * @param props    Input properties of the calling model.
 * @param globdat  Global data container.
 *
 * @return The new material; configure() must still be called on it.
 */
Ref<Material> newMaterial
(
  const idx_t rank,
  const String& name,
  const Properties& conf,
  const Properties& props,
  const Properties& globdat
);

#endif
