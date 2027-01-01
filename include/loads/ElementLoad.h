/** @file ElementLoad.h
 *  @brief Base class of the load models that integrate a distributed
 *         load over the elements of an element group (SurfaceLoad,
 *         BodyLoad).
 *
 *  ElementLoad holds what the load models share: the element group,
 *  the element shape, the displacement DOFs (`ux`, `uy`, `uz`), the
 *  axisymmetric option and the handling of
 *  jive::model::Actions::GET_EXT_VECTOR. A derived class only adds its
 *  contribution to the external force vector in getExtVector_().
 *
 *  Input properties shared by all load models:
 *
 *  | Property       | Meaning                                              | Default |
 *  |----------------|------------------------------------------------------|---------|
 *  | `elements`     | element group (as for the bulk model)               | -       |
 *  | `shape`        | element shape, as for the bulk model (`type`, `intScheme`) | - |
 *  | `axisymmetric` | 2D only: y is the radius, weights are 2 pi r w       | false   |
 *
 *  BodyLoad takes the axisymmetric option from the state of its material.
 *
 *  The loads are functions, as in jive's `Load` model: a number, or an
 *  expression of the step number `i`, the time `t` and, where the
 *  description says so, the coordinates `x`, `y` (and `z`) of the
 *  integration point. The external force vector is the total load at
 *  the current time (Globdat::TIME, Globdat::TIME_STEP), so a load
 *  that grows with time is given as for example `"10.0 * t"`. The
 *  loads act on the reference configuration (no follower loads).
 *
 *  Based on jive::femodel::LoadModel (Jive 3.0).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 */

#ifndef ELEMENT_LOAD_H
#define ELEMENT_LOAD_H

#include <jem/numeric/func/Function.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>
#include <jive/util/Assignable.h>
#include <jive/util/XDofSpace.h>
#include <jive/model/Model.h>
#include <jive/geom/InternalShape.h>
#include <jive/fem/ElementGroup.h>
#include <jive/fem/ElementSet.h>
#include <jive/fem/NodeSet.h>


//-----------------------------------------------------------------------
//   class ElementLoad
//-----------------------------------------------------------------------

/**
 * @brief Base class of the load models that integrate a load over
 *        the elements (or element faces) of an element group.
 *
 * See the description of this file for the shared input.
 */
class ElementLoad : public jive::model::Model
{
 public:

  typedef ElementLoad                Self;   ///< This class
  typedef jive::model::Model         Super;  ///< Base class
  typedef jem::Ref<jem::numeric::Function>
  FuncRef;                                  ///< Reference to a function of i, t, x, y, z

  static const char*  SHAPE_PROP;    ///< "shape": element shape
  static const char*  AXISYM_PROP;   ///< "axisymmetric": 2D ring weights
  static const char*  DOF_NAMES[3];  ///< "ux", "uy", "uz"

  /**
   * @brief Read the element group and the shape, and add the
   *        displacement DOFs to the nodes of the group.
   *
   * @param name     Name of the model
   * @param conf     Output: the configuration used
   * @param props    Input properties
   * @param globdat  Global database
   */
  ElementLoad

    ( const jem::String&            name,
      const jem::util::Properties&  conf,
      const jem::util::Properties&  props,
      const jem::util::Properties&  globdat );

  /// @brief Read `axisymmetric` and the loads of the derived class.
  virtual void        configure

    ( const jem::util::Properties&  props,
      const jem::util::Properties&  globdat ) override;

  /// @brief Write `axisymmetric` and the loads of the derived class.
  virtual void        getConfig

    ( const jem::util::Properties&  conf,
      const jem::util::Properties&  globdat ) const override;

  /**
   * @brief Handle Actions::GET_EXT_VECTOR: add the load, times
   *        ActionParams::SCALE_FACTOR (default 1), to
   *        ActionParams::EXT_VECTOR.
   *
   * @return true for GET_EXT_VECTOR (when a load is given)
   */
  virtual bool        takeAction

    ( const jem::String&            action,
      const jem::util::Properties&  params,
      const jem::util::Properties&  globdat ) override;

 protected:

  virtual            ~ElementLoad ();

  /// @brief Read the loads of the derived class (from configure()).
  virtual void        configure_

    ( const jem::util::Properties&  myProps,
      const jem::util::Properties&  globdat ) = 0;

  /// @brief Write the loads of the derived class (from getConfig()).
  virtual void        getConfig_

    ( const jem::util::Properties&  myConf,
      const jem::util::Properties&  globdat ) const = 0;

  /// @brief True if a load has been given.
  virtual bool        hasLoad_ () const = 0;

  /// @brief Resolve the global variables used by the functions.
  virtual void        resolve_

    ( const jem::util::Properties&  globdat ) = 0;

  /**
   * @brief Add the load to the external force vector.
   *
   * @param fext     External force vector (global DOF numbering)
   * @param scale    Factor of the load
   * @param globdat  Global database (time and step number)
   */
  virtual void        getExtVector_

    ( const jive::Vector&           fext,
      double                        scale,
      const jem::util::Properties&  globdat ) = 0;

  /// @brief Arguments of the space-time functions: "i, t, x[, y[, z]]".
  jem::String         spaceArgs_ () const;

  /**
   * @brief Set args[0] to the step number and args[1] to the time.
   */
  void                getTimeArgs_

    ( double*                       args,
      const jem::util::Properties&  globdat ) const;

  /**
   * @brief Multiply the integration weights by 2 pi r (axisymmetric).
   *
   * @param w  Integration weights (scaled in place)
   * @param x  Global coordinates of the integration points
   *
   * Throws a jem::Exception if a point lies at r <= 0.
   */
  void                axiWeights_

    ( const jive::Vector&           w,
      const jive::Matrix&           x ) const;

  /**
   * @brief Read an optional list of numbers.
   *
   * A list of whole numbers such as [0, 0, 1] is stored by jem as an
   * integer array; it is accepted as well.
   *
   * @return false if the property is not present.
   */
  static bool         findVector_

    ( jive::Vector&                 v,
      const jem::util::Properties&  props,
      const char*                   name );

 protected:

  jive::util::Assignable<jive::fem::ElementGroup>
  egroup_;      ///< Elements of this model
  jive::util::Assignable<jive::fem::ElementSet>
  elems_;       ///< All elements
  jive::util::Assignable<jive::fem::NodeSet>
  nodes_;       ///< All nodes
  jem::idx_t          rank_;        ///< Spatial dimension (1, 2 or 3)

  jem::Ref<jive::geom::IShape>
  shape_;       ///< Element shape
  jem::Ref<jive::util::XDofSpace>
  dofs_;        ///< DOF space
  jive::IdxVector     dofTypes_;    ///< ux, uy (, uz)

  bool                axisym_;      ///< Axisymmetric (2D, y = radius)
};


#endif
