/** @file SurfaceLoad.h
 *  @brief Normal (pressure) and shear tractions on the surface of the
 *         elements.
 *
 *  SurfaceLoad applies a traction on the faces (3D) or edges (2D) of
 *  the elements of an element group. The loaded faces are those whose
 *  nodes all belong to the node group `nodeGroup`; a face shared by two
 *  elements of the group is an internal face and is not loaded. In 1D
 *  the faces are the end points of the elements.
 *
 *  The traction is the sum of three optional parts:
 *
 *    t = - p n  +  tau s  +  t_g
 *
 *   - **pressure p**, normal to the face, with n the outward unit
 *     normal. A positive pressure pushes into the body (compression);
 *     a negative one pulls (suction).
 *   - **shear tau**, tangential to the face, along the unit tangent s:
 *     - 2D (and axisymmetric): s = (-n_y, n_x), the direction that
 *       runs counterclockwise around the body (the body on the left).
 *       On a bottom face s = +x, on a right face s = +y.
 *     - 3D: s is `shearDir` projected on the face plane and
 *       normalised; it is an error if `shearDir` is normal to a loaded
 *       face.
 *     - 1D: not defined (use `traction`).
 *   - **traction t_g**, a vector in global components (x, y, z), one
 *     function per direction. It can hold any mix of normal and shear.
 *
 *  The nodal forces are
 *
 *    f_a = int_face N_a t dA
 *
 *  integrated with the boundary integration scheme of the element
 *  shape. In 2D the load is per unit thickness; with
 *  `axisymmetric = true` it is per radian times 2 pi, i.e. for the full
 *  ring (dA = 2 pi r ds, y is the radius), as in the continuum models.
 *  The load acts on the reference configuration (it does not follow
 *  the deformed surface).
 *
 *  Input properties (besides `elements`, `shape` and `axisymmetric`,
 *  see ElementLoad.h):
 *
 *  | Property    | Meaning                                                   |
 *  |-------------|-----------------------------------------------------------|
 *  | `nodeGroup` | node group of the loaded surface                          |
 *  | `pressure`  | normal pressure: function of `i`, `t`, `x`, `y` (, `z`)   |
 *  | `shear`     | shear traction along s: function as for `pressure`        |
 *  | `shearDir`  | 3D only, needed with `shear`: direction of the shear      |
 *  | `traction`  | global traction vector: one function per direction        |
 *  |             | (quote every entry if any entry is an expression)         |
 *
 *  At least one of `pressure`, `shear` and `traction` must be given;
 *  they add up when several are given.
 *
 *  Usage (inner pressure on a thick-walled cylinder, growing with
 *  time):
 *
 *  @code
 *    pressure = "SurfaceLoad"
 *    {
 *      elements     = "DomainElems";
 *      nodeGroup    = "InnerNodes";
 *      shape        = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
 *      pressure     = "100.0 * t";
 *      axisymmetric = true;
 *    };
 *  @endcode
 *
 *  Parabolic shear on the free end x = L of a cantilever of depth
 *  2c = 10 (plane stress, P = 1, I = 2c^3/3), pointing down. The face
 *  is a right face, so s = +y:
 *
 *  @code
 *    endLoad = "SurfaceLoad"
 *    {
 *      elements  = "DomainElems";
 *      nodeGroup = "RightNodes";
 *      shape     = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
 *      shear     = "-1.0 * (25.0 - y*y) / (2.0 * 250.0 / 3.0)";
 *    };
 *  @endcode
 *
 *  The same load as a global traction:
 *  `traction = [ "0.0", "-1.0 * (25.0 - y*y) / (2.0 * 250.0 / 3.0)" ];`.
 *  A jem list holds one type, so a list that mixes numbers and
 *  expressions must quote every entry (all numbers need no quotes).
 *  In 3D, a shear along x on a face normal to z:
 *  `shear = 2.0; shearDir = [1, 0, 0];`.
 *
 *  Based on jive::femodel::LoadModel (Jive 3.0).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 *     - [07 December 2026] Shear (`shear`, `shearDir`) and global
 *       (`traction`) tractions besides the pressure. (RB)
 *     - [19 December 2026] load equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef SURFACE_LOAD_H
#define SURFACE_LOAD_H

#include "loads/ElementLoad.h"


//-----------------------------------------------------------------------
//   class SurfaceLoad
//-----------------------------------------------------------------------

/**
 * @brief Load model for normal (pressure) and shear tractions on the
 *        element faces whose nodes lie in a node group.
 *
 * See the description of this file for the input.
 *
 * @par Weak form
 * The contribution to the external virtual work, the right-hand side of
 * the weak form of the bulk model (see SmallStrainContinuumModel), is
 * \f[
 *   \delta W_{ext} = \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma , \qquad
 *   \bar{\boldsymbol{t}} = - p \, \boldsymbol{n} + \tau \, \boldsymbol{s} + \boldsymbol{t}_g ,
 * \f]
 * with \f$\Gamma_t\f$ the loaded faces, \f$p\f$ the `pressure`,
 * \f$\boldsymbol{n}\f$ the outward unit normal, \f$\tau\f$ the `shear` and
 * \f$\boldsymbol{t}_g\f$ the global `traction`. These are functions of
 * \f$\boldsymbol{x}\f$ and \f$t\f$.
 *
 * @par Shear direction
 * With \f$\boldsymbol{d}\f$ the `shearDir`, the unit tangent is
 * \f[
 *   \boldsymbol{s} =
 *   \begin{cases}
 *     (-n_y, \, n_x)^T & \text{2D, axisymmetric} \\[4pt]
 *     \dfrac{\boldsymbol{d} - (\boldsymbol{d} \cdot \boldsymbol{n}) \, \boldsymbol{n}}
 *           {\Vert \boldsymbol{d} - (\boldsymbol{d} \cdot \boldsymbol{n}) \, \boldsymbol{n} \Vert}
 *       & \text{3D}
 *   \end{cases}
 * \f]
 *
 * @par Discrete form
 * The force on node \f$a\f$ is
 * \f[
 *   \mathbf{f}_a = \int_{\Gamma_t} N_a \, \bar{\boldsymbol{t}} \, d\Gamma ,
 * \f]
 * with \f$d\Gamma = 2 \pi r \, ds\f$ in an axisymmetric analysis (the full
 * ring), and per unit thickness in 2D. The integral is over the
 * reference configuration, so the load does not follow the deformation.
 */
class SurfaceLoad : public ElementLoad
{
 public:

  typedef SurfaceLoad   Self;   ///< This class
  typedef ElementLoad   Super;  ///< Base class

  static const char*  TYPE_NAME;        ///< "SurfaceLoad"
  static const char*  NODE_GROUP_PROP;  ///< "nodeGroup": loaded surface
  static const char*  PRESSURE_PROP;    ///< "pressure": normal pressure
  static const char*  SHEAR_PROP;       ///< "shear": tangential traction
  static const char*  SHEAR_DIR_PROP;   ///< "shearDir": 3D shear direction
  static const char*  TRACTION_PROP;    ///< "traction": global traction vector

  /**
   * @brief Find the loaded element faces.
   *
   * Throws a jem::IllegalInputException if no element face has all
   * its nodes in the node group.
   */
  SurfaceLoad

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

  /// @brief Declare the `SurfaceLoad` model type.
  static void         declare ();

 protected:

  virtual            ~SurfaceLoad ();

  /**
   * @brief Read the pressure, shear and traction.
   *
   * Throws a property error if none is given, if `traction` does not
   * have one entry per direction, if `shear` is given in 1D, or if
   * `shearDir` is missing, of the wrong size or zero in 3D.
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

  /**
   * @brief Add the shear traction tau s to @p t.
   *
   * @param t    Traction (updated)
   * @param tau  Shear traction
   * @param n    Outward unit normal of the face
   *
   * Throws a jem::Exception (3D) if `shearDir` is normal to the face.
   */
  void                addShear_

    ( const jive::Vector&           t,
      double                        tau,
      const jive::Vector&           n ) const;

  /// Find the element faces whose nodes all lie in the node group.
  void                findFaces_

    ( const jem::String&            groupName,
      const jem::util::Properties&  globdat );

 private:

  jem::String         groupName_;   ///< Name of the node group
  jive::IdxVector     faceElems_;   ///< Element of each loaded face
  jive::IdxVector     faceIds_;     ///< Boundary index of each face in its element
  FuncRef             pressure_;    ///< Normal pressure (null: none)
  FuncRef             shear_;       ///< Shear traction (null: none)
  jive::Vector        shearDir_;    ///< Unit shear direction (3D)
  jem::Array<FuncRef> traction_;    ///< Global traction (empty: none)
};


#endif
