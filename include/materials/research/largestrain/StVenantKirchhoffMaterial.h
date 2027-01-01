/** @file StVenantKirchhoffMaterial.h
 *  @brief St. Venant-Kirchhoff material: isotropic linear elasticity for
 *         large strain models.
 *
 *  The linear law of HookeMaterial between the Green-Lagrange strain E
 *  and the 2nd Piola-Kirchhoff stress S:
 *
 *    S = lambda tr(E) I + 2 mu E
 *
 *  It is meant for large displacements and rotations with small to
 *  moderate strains. It softens under strong compression (S stays finite
 *  if an element is squeezed to zero volume); use NeoHooke there.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type    = "StVenantKirchhoff";
 *      young   = 1.14e5;
 *      poisson = 0.33;
 *      state   = "PLANE_STRAIN";  // 2D: PLANE_STRAIN or AXISYMMETRIC
 *      rho     = 0.0;             // optional mass density
 *    };
 *  @endcode
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] Created. (RB)
 */

#ifndef ST_VENANT_KIRCHHOFF_MATERIAL_H
#define ST_VENANT_KIRCHHOFF_MATERIAL_H

#include "materials/research/elasticity/HookeMaterial.h"

//-----------------------------------------------------------------------
//   class StVenantKirchhoffMaterial
//-----------------------------------------------------------------------

/**
 * @brief Linear elastic material in E and S (LARGE_STRAIN).
 *
 * The elastic constants, the matrix \f$\mathbf{D}\f$ and update() are
 * those of HookeMaterial; only the kinematics differ.
 *
 * @par Material law
 * \f[
 *   \Psi = \frac{\lambda}{2} \, \mathrm{tr}(\boldsymbol{E})^2
 *        + \mu \, \boldsymbol{E} : \boldsymbol{E} , \qquad
 *   \boldsymbol{S} = \lambda \, \mathrm{tr}(\boldsymbol{E}) \, \boldsymbol{I}
 *     + 2 \mu \, \boldsymbol{E} .
 * \f]
 */
class StVenantKirchhoffMaterial : public HookeMaterial
{
 public:

  /**
   * @brief Constructor.
   *
   * @param rank     Spatial dimension (2 or 3)
   * @param globdat  Global data container
   */
  explicit                StVenantKirchhoffMaterial

    (const idx_t          rank,
     const Properties&    globdat);

  /// Read the Hooke properties; PLANE_STRESS is an error.
  virtual void            configure

    (const Properties&    props,
     const Properties&    globdat);

  virtual Ref<Material>   clone() const;

 protected:

  virtual                ~StVenantKirchhoffMaterial();
};

#endif
