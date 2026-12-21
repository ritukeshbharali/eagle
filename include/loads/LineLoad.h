/** @file LineLoad.h
 *  @brief Constant loads on all DOF types of a group of boundary
 *         elements (Neumann boundary conditions).
 *
 *  LineLoad integrates a constant load per DOF type over the
 *  boundary elements of an element group (line elements in 2D,
 *  surface elements in 3D):
 *
 *    f_a = scale * int N_a q dA     (times dtime if dtimeMult = true)
 *
 *  with one value of q per DOF type of the DOF space, in the order in
 *  which the DOF types were added (for SaturatedPorousFracture in 2D:
 *  ux, uy, p, phi). It can therefore load any field, for example a
 *  fluid flux on the pressure DOF. The model must come after the
 *  finite element model in the `.pro` file, so that all DOF types
 *  exist. The scale factor is ActionParams::SCALE_FACTOR (for example
 *  from a jive `LoadScale` model).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 13 March 2022
 *
 *  Usage:
 *
 *  @code
 *    force = "LoadScale"
 *    {
 *      model =
 *      {
 *        type     = "LineLoad";
 *        elements = "TopElems";
 *        loads    = [0.0, -1.0e+04, 0.0];   // one value per DOF type
 *        shape    =
 *        {
 *          type       = "BLine2";
 *          shapeFuncs = { type = "Linear"; };
 *          intScheme  = "Gauss1";
 *        };
 *      };
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [22 March 2022] throws an IllegalInputException
 *       when size of loads is not equal to dofs. (RB)
 *     - [20 December 2026] Ported to eagle (needed by the poromechanics
 *       demos): static declare(), the configuration is written to
 *       `conf` (it was written to `props`), SET_STEP_SIZE returns
 *       true, the unused globdat entry "fexternal" is not set. (RB)
 *     - [21 December 2026] Renamed from LineLoad (type name
 *       "Neumann") to LineLoad, after SurfaceLoad and BodyLoad. (RB)
 */

#ifndef LINE_LOAD_H
#define LINE_LOAD_H

#include <jem/base/Array.h>
#include <jem/util/Properties.h>
#include <jive/util/Assignable.h>
#include <jive/util/XDofSpace.h>
#include <jive/geom/BoundaryShape.h>
#include <jive/model/Model.h>
#include <jive/fem/ElementGroup.h>

using namespace jem;

using jem::util::Properties;
using jive::Vector;
using jive::StringVector;
using jive::Matrix;
using jive::IdxVector;
using jive::util::Assignable;
using jive::util::XDofSpace;
using jive::model::Model;
using jive::fem::NodeSet;
using jive::fem::ElementSet;
using jive::fem::ElementGroup;
using jive::geom::BShape;


//=======================================================================
//   class LineLoad
//=======================================================================

/**
 * @brief Constant loads on all DOF types of a group of boundary
 *        elements; see the file documentation.
 *
 * Handles GET_EXT_VECTOR and XActions::SET_STEP_SIZE.
 */
class LineLoad : public Model
{
 public:

  typedef Model             Super;            ///< Base class
  typedef LineLoad      Self;             ///< This class

  static const char*        TYPE_NAME;        ///< "LineLoad"
  static const char*        LOADS_PROP;       ///< "loads": one value per DOF type
  static const char*        SHAPE_PROP;       ///< "shape": boundary shape
  static const char*        DTIME_PROP;       ///< "dtime": time step (1)
  static const char*        DTIME_MULT_PROP;  ///< "dtimeMult": multiply the load by dtime (false)

  /// @brief Constructor; reads the input (see the file documentation).
                            LineLoad

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Handle GET_EXT_VECTOR and XActions::SET_STEP_SIZE.
  virtual bool              takeAction

    ( const String&           action,
      const Properties&       params,
      const Properties&       globdat ) override;

  /// @brief Factory function for the jive ModelFactory.
  static Ref<Model>         makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Declare the `LineLoad` model type.
  static void               declare ();


 protected:

  virtual                  ~LineLoad ();


 private:

  void                      getExtForce_

    ( const Vector&           fext,
      double                  scale )        const;


 private:

  Assignable<ElementGroup>  egroup_;    ///< Boundary elements
  Assignable<ElementSet>    elems_;     ///< Elements of the group
  Assignable<NodeSet>       nodes_;     ///< Nodes of the elements

  int                       rank_;      ///< Spatial dimension

  Ref<BShape>               shape_;     ///< Boundary shape
  Ref<XDofSpace>            dofs_;      ///< DOF space
  IdxVector                 dofTypes_;  ///< All DOF types

  Vector                    loads_;     ///< Load per DOF type
  double                    dtime_;     ///< Time step
  bool                      dtimeMult_; ///< Multiply the load by dtime
};

#endif
