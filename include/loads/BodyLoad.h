/** @file BodyLoad.h
 *  @brief Body force from gravity and from rotation (centrifugal
 *         force).
 *
 *  BodyLoad applies the body force per unit volume
 *
 *    b = rho ( g + omega^2 r_perp )
 *
 *  to the elements of an element group, with rho the mass density of
 *  the material (its `rho` property, Material::getDensity()), g
 *  the gravitational acceleration, omega the angular velocity and
 *  r_perp the vector from the rotation axis to the point, normal to
 *  the axis. The nodal forces are f_a = int rho N_a b dV.
 *
 *  The rotation axis is:
 *
 *   - **3D:** the line through `center` along `axis`.
 *   - **2D:** the out-of-plane (z) axis through `center`
 *     (r_perp = x - center).
 *   - **2D axisymmetric** (material `state = "AXISYMMETRIC"`): the
 *     symmetry axis, i.e. the x axis
 *     (r_perp = (0, r)); `center` is not used. Gravity must be along
 *     the axis (g_y = 0).
 *   - **1D:** the point `center` (r_perp = x - center).
 *
 *  Gravity and rotation can be used together or alone. The
 *  centrifugal force is computed on the reference configuration; the
 *  spin softening and Coriolis effects are not included (a steady,
 *  small strain rotation). In 2D the load is per unit thickness; for
 *  an axisymmetric material it is for the full ring (dV = 2 pi r dA).
 *
 *  The density comes from a `material` block, read with newMaterial()
 *  exactly like the material of the bulk model; the simplest is to
 *  refer to that block (see the example). The material must have
 *  `rho > 0`. Its `state` also sets the axisymmetric option, so
 *  `axisymmetric` need not be given; if it is given as true, the
 *  state must be AXISYMMETRIC.
 *
 *  Input properties (besides `elements` and `shape`, see
 *  ElementLoad.h):
 *
 *  | Property   | Meaning                                                    | Default |
 *  |------------|------------------------------------------------------------|---------|
 *  | `material` | material block of the bulk model; gives `rho` and `state`  | -       |
 *  | `gravity`  | constant acceleration vector, one number per direction    | none    |
 *  | `omega`    | angular velocity (rad per unit time): function of `i`, `t` | none    |
 *  | `center`   | point on the rotation axis                                 | origin  |
 *  | `axis`     | 3D: direction of the rotation axis                         | [0,0,1] |
 *
 *  Usage:
 *
 *  @code
 *    solid =
 *    {
 *      type     = "SmallStrainContinuum";
 *      elements = "DomainElems";
 *      shape    = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
 *      material = { type = "Hooke"; E = 2.1e5; nu = 0.3;
 *                   rho = 7.85e-9; };     // t/mm^3
 *    };
 *
 *    gravity = "BodyLoad"
 *    {
 *      elements = "DomainElems";
 *      shape    = solid.shape;
 *      material = solid.material;           // same material as the bulk
 *      gravity  = [ 0.0, -9810.0 ];        // mm/s^2
 *    };
 *
 *    spin = "BodyLoad"
 *    {
 *      elements = "DomainElems";
 *      shape    = { type = "Hex8"; intScheme = "Gauss2*Gauss2*Gauss2"; };
 *      material = { type = "Hooke"; E = 2.1e5; nu = 0.3; rho = 7.85e-9; };
 *      omega    = "300.0 * t";             // rad/s
 *      center   = [ 0.0, 0.0, 0.0 ];
 *      axis     = [ 0.0, 0.0, 1.0 ];
 *    };
 *  @endcode
 *
 *  Based on jive::femodel::LoadModel (Jive 3.0).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 *     - [07 December 2026] Density from the material (`rho`) instead
 *       of a `density` property. (RB)
 *     - [19 December 2026] load equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef BODY_LOAD_H
#define BODY_LOAD_H

#include <jive/util/FuncUtils.h>

#include "loads/ElementLoad.h"

class Material;


//-----------------------------------------------------------------------
//   class BodyLoad
//-----------------------------------------------------------------------

/**
 * @brief Load model for gravity and centrifugal body forces.
 *
 * See the description of this file for the input.
 *
 * @par Weak form
 * The contribution to the external virtual work, the right-hand side of
 * the weak form of the bulk model (see SmallStrainContinuumModel), is
 * \f[
 *   \delta W_{ext} = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega , \qquad
 *   \boldsymbol{b} = \rho \left( \boldsymbol{g} + \omega(t)^2 \, \boldsymbol{r}_\perp \right) ,
 * \f]
 * with \f$\rho\f$ the mass density of the material, \f$\boldsymbol{g}\f$
 * the `gravity` and \f$\omega\f$ the angular velocity `omega`.
 *
 * @par Vector from the rotation axis
 * With \f$\boldsymbol{x}_c\f$ the `center` and \f$\boldsymbol{a}\f$ the
 * unit vector along `axis`:
 * \f[
 *   \boldsymbol{r}_\perp =
 *   \begin{cases}
 *     \left( \boldsymbol{I} - \boldsymbol{a} \otimes \boldsymbol{a} \right)
 *       (\boldsymbol{x} - \boldsymbol{x}_c) & \text{3D} \\[2pt]
 *     \boldsymbol{x} - \boldsymbol{x}_c & \text{1D, 2D} \\[2pt]
 *     (0, \, r)^T & \text{axisymmetric}
 *   \end{cases}
 * \f]
 *
 * @par Discrete form
 * The force on node \f$a\f$ is
 * \f[
 *   \mathbf{f}_a = \int_\Omega N_a \, \boldsymbol{b} \, d\Omega ,
 * \f]
 * with \f$d\Omega = 2 \pi r \, dA\f$ in an axisymmetric analysis (the full
 * ring), and per unit thickness in 2D and per unit cross-section area in
 * 1D. The integral is over the reference configuration.
 */
class BodyLoad : public ElementLoad
{
 public:

  typedef BodyLoad      Self;   ///< This class
  typedef ElementLoad   Super;  ///< Base class

  static const char*  TYPE_NAME;     ///< "BodyLoad"
  static const char*  MATERIAL_PROP; ///< "material": gives the density
  static const char*  GRAVITY_PROP;  ///< "gravity": acceleration vector
  static const char*  OMEGA_PROP;    ///< "omega": angular velocity
  static const char*  CENTER_PROP;   ///< "center": point on the axis
  static const char*  AXIS_PROP;     ///< "axis": axis direction (3D)

  /**
   * @brief Constructor; reads the properties of the load.
   *
   * @param name     Name of the model
   * @param conf     Actual parameters (written)
   * @param props    Input parameters
   * @param globdat  Global data
   */
  BodyLoad

    ( const jem::String&            name,
      const jem::util::Properties&  conf,
      const jem::util::Properties&  props,
      const jem::util::Properties&  globdat );

  /// @brief Factory function for the jive ModelFactory.
  static jem::Ref<jive::model::Model>
  makeNew

    ( const jem::String&            name,
      const jem::util::Properties&  conf,
      const jem::util::Properties&  props,
      const jem::util::Properties&  globdat );

  /// @brief Declare the `BodyLoad` model type.
  static void         declare ();

 protected:

  virtual            ~BodyLoad ();

  /**
   * @brief Read the material, gravity and rotation.
   *
   * Throws a property error if the material has no density
   * (`rho` <= 0), if `axisymmetric = true` but the material state
   * is not AXISYMMETRIC, if neither `gravity` nor `omega` is
   * given, if `gravity` does not have one entry per direction (or,
   * axisymmetric, has a radial component), or if `axis` is zero.
   */
  virtual void        configure_

    ( const jem::util::Properties&  myProps,
      const jem::util::Properties&  globdat ) override;

  virtual void        getConfig_

    ( const jem::util::Properties&  myConf,
      const jem::util::Properties&  globdat ) const override;

  virtual bool        hasLoad_ () const override;

  virtual void        resolve_

    ( const jem::util::Properties&  globdat ) override;

  virtual void        getExtVector_

    ( const jive::Vector&           fext,
      double                        scale,
      const jem::util::Properties&  globdat ) override;

 private:

  jem::Ref<Material>  material_;   ///< Material; gives the density
  jive::Vector        gravity_;    ///< Constant acceleration (empty: none)
  FuncRef             omega_;      ///< Angular velocity
  jive::Vector        center_;     ///< Point on the rotation axis
  jive::Vector        axis_;       ///< Unit axis direction (3D)
};


#endif
