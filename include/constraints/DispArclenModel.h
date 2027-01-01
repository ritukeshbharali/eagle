/*
 *  Copyright (C) 2009 TU Delft. All rights reserved.
 *
 *  This class implements a model that combines displacement and
 *  arclen control. This model is designed for use in comination
 *  with FlexArclenModule to have a flexible path following solver.
 *  Boundary conditions are applied via a DispArclenBCs object that
 *  is member of this class.
 *
 *  There are two different solution strategies, each with it's own
 *  solver (NonlinModule or ArclenModule) and way of handling
 *  boundary conditions. The FlexArclenModule decides which strategy
 *  is applied and communicates with this model via takeAction calls.
 *
 *  The tasks of this model are:
 *   - let the DispArclenBCs apply correct boundary conditions
 *     (adaptive in step type and step size)
 *   - perform actions required for ArclenModule related to energy
 *     arclength method (compute dissipation etc)
 *   - pass information to FlexArclenModule for strategy decision
 *     making
 *
 *  Authors:
 *  V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  F.P. van der Meer, F.P.vanderMeer@tudelft.nl
 *
 *  Date: 27 February 2009
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file DispArclenModel.h
 *  @brief Boundary conditions that switch between displacement control
 *         and dissipation based arc-length control.
 *
 *  This model is designed for use in combination with FlexArclenModule
 *  to have a flexible path following solver. Boundary conditions are
 *  applied via a DispArclenBCs object that is member of this class.
 *
 *  There are two different solution strategies, each with its own
 *  solver (NonlinModule or ArclenModule) and way of handling boundary
 *  conditions. The FlexArclenModule decides which strategy is applied
 *  and communicates with this model via takeAction calls.
 *
 *  The tasks of this model are:
 *   - let the DispArclenBCs apply correct boundary conditions
 *     (adaptive in step type and step size);
 *   - perform actions required for ArclenModule related to the energy
 *     arc-length method (dissipated energy, unit load);
 *   - pass information to FlexArclenModule for strategy decision
 *     making (XActions::CHECK_COMMIT, XActions::ADAPT_STEP, ...).
 *
 *  The energy released in a step is taken from the finite element model
 *  when it stores XProps::FE_DISSIPATION in globdat (PhaseFractureModel
 *  with `arcLenMode = true` does so in ArclenActions::GET_ARC_FUNC);
 *  otherwise it is computed from the load and displacement of the
 *  loaded DOF. With PhaseFractureModel that is the case under
 *  displacement control, also after a switch back. The model must therefore come after the finite element
 *  model in the `.pro` file.
 *
 *  Authors: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *           F.P. van der Meer, F.P.vanderMeer@tudelft.nl
 *  Date: 27 February 2009
 *
 *  Usage:
 *
 *  @code
 *    cons =
 *    {
 *      type      = "DispArclen";
 *      dispIncr  = 1.e-2;    // displacement increment (required)
 *      initDisp  = 0.0;      // initial displacement
 *      optIter   = 5;        // optimal number of iterations
 *      minIncr   = 1.e-6;    // energy increment bounds
 *      maxIncr   = 5.e-3;
 *      swtEnergy = 5.e-3;    // switch to arc-length above this energy
 *      swtIter   = 10;       // ... or above this number of iterations
 *
 *      constraints =
 *      {
 *        nodeGroups = [ "RightNodes" ];
 *        dofs       = [ "ux" ];
 *        loaded     = 0;     // index of the loaded node group
 *      };
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [30 April 2024] The dissipation-based arc-length and the unit
 *       force may be assembled by the FE model (phase-field fracture). (RB)
 *     - [12 December 2026] Ported to eagle with FlexArclenModule:
 *       include paths, the uninitialised flag `tempStep_`, and the
 *       declarations without definition (`setLoadIncr`, `getLoadIncr`,
 *       `LOAD_SCALE_PROP`) and unused members removed. (RB)
 */

#ifndef DISP_ARCLEN_MODEL_H
#define DISP_ARCLEN_MODEL_H

#include <jem/util/Flex.h>
#include <jem/io/Writer.h>
#include <jive/Array.h>
#include <jive/model/Model.h>
#include <jive/fem/NodeGroup.h>
#include <jive/model/Actions.h>
#include <jive/model/ModelFactory.h>

#include "constraints/DispArclenBCs.h"

namespace jive
{
namespace util
{
class Constraints;
class XDofSpace;
}
}

namespace jive
{
namespace model
{
class Model;
}
}

namespace jive
{
namespace algebra
{
class VectorSpace;
}
}

using namespace jem;

using jem::util::Properties;
using jem::util::Flex;
using jem::io::Writer;
using jive::Vector;
using jive::IdxVector;
using jive::algebra::VectorSpace;
using jive::model::Model;
using jive::StringVector;
using jive::fem::NodeGroup;
using jive::fem::NodeSet;
using jive::util::XDofSpace;
using jive::util::DofSpace;
using jive::util::Constraints;

//=======================================================================
//   class DispArclenModel
//=======================================================================

/**
 * @brief Displacement control or dissipation based arc-length control
 *        of one loaded node group. See the description of this file.
 *
 * Under displacement control the loaded DOFs get a prescribed value
 * that grows by the displacement increment in every step. Under
 * arc-length control the loaded DOFs are tied to one master DOF, which
 * gets a unit load scaled by the load scale of the arc-length solver;
 * the arc-length function is the energy dissipated in the step minus
 * the energy increment.
 *
 * Step size rules (after a committed step with n iterations at most):
 *  - displacement control: du * 0.5^((n - optIter)/4), at most
 *    `dispIncr`; below `minDispIncr` it is reset to `dispIncr`;
 *  - arc-length control: dE * 1.2 if n < optIter, else
 *    dE * 0.5^((n - optIter)/4), clamped to [`minIncr`, `maxIncr`].
 *
 * The run switches to arc-length control when the energy released in a
 * step exceeds `swtEnergy`, or when a step needs more than `swtIter`
 * iterations and releases more than `minIncr`.
 */

class DispArclenModel : public Model
{
 public:

  typedef DispArclenModel   Self;   ///< This class
  typedef Model             Super;  ///< Base class

  static const char*        TYPE_NAME;        ///< "DispArclen"

  static const char*        CONSTRAINT_PROP;  ///< "constraints": properties of the DispArclenBCs
  static const char*        OPT_ITER_PROP;    ///< "optIter": optimal number of iterations (4)
  static const char*        SWT_ITER_PROP;    ///< "swtIter": iterations above which to switch to arc-length (100)
  static const char*        SWT_ENER_PROP;    ///< "swtEnergy": released energy above which to switch to arc-length (no switch)
  static const char*        MIN_INCR_PROP;    ///< "minIncr": minimum energy increment (1e-3)
  static const char*        MAX_INCR_PROP;    ///< "maxIncr": maximum energy increment (10)
  static const char*        MAX_DISP_PROP;    ///< "maxDisp": stop when the displacement exceeds this value (no limit)
  static const char*        MAX_DISS_PROP;    ///< "maxTotalDiss": stop when the total dissipation exceeds this value (no limit)
  static const char*        DISP_INCR_PROP;   ///< "dispIncr": displacement increment (required)
  static const char*        INIT_DISP_PROP;   ///< "initDisp": initial displacement (0)
  static const char*        MIN_DISP_PROP;    ///< "minDispIncr": minimum displacement increment (|dispIncr|)
  static const char*        REDUCTION_PROP;   ///< "reduction": factor for reducing a failed step (0.55)
  static const char*        PREFER_DC_PROP;   ///< "preferDisp": switch back to displacement control when the load increases (false)

  /**
   * @brief Constructor.
   *
   * @param name   Name of the model (its path in the input file)
   * @param child  Not used
   */
  explicit                  DispArclenModel

    ( const String&           name  = "arclen",
      const Ref<Model>&       child = NIL );

  /// @brief Return this model, whatever the name.
  virtual Model*            findModel

    ( const String&           name )         const;

  /// @brief Read the properties listed above and configure the DispArclenBCs.
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat );

  /// @brief Write the properties.
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )      const;

  /**
   * @brief Handle the jive actions (INIT, GET_CONSTRAINTS, GET_EXT_VECTOR,
   *        ADVANCE, COMMIT, CANCEL, GET_ARC_FUNC, GET_UNIT_LOAD, ...)
   *        and the actions of FlexArclenModule (XActions::CHECK_COMMIT,
   *        GET_STEP_SIZE, SET_STEP_SIZE, ADAPT_STEP, TO_ARCLEN, TO_DISP,
   *        STOP_ARCLEN).
   */
  virtual bool              takeAction

    ( const String&           action,
      const Properties&       params,
      const Properties&       globdat );

  /// @brief Set the optimal number of iterations.
  void                      setMaxIter

    ( idx_t                   count );

  /// @brief Return the optimal number of iterations.
  inline idx_t              getMaxIter      () const;

  /// @brief Set the bounds of the energy increment.
  void                      setIncrRange

    ( double                  minIncr,
      double                  maxIncr );

  /// @brief Return the minimum energy increment.
  inline double             getMinIncr      () const;
  /// @brief Return the maximum energy increment.
  inline double             getMaxIncr      () const;

  /// @brief Factory function for the jive ModelFactory.
  static Ref<Model>         makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );


 protected:

  virtual                  ~DispArclenModel  ();


 private:

  void                      init_

    ( const Properties&       globdat );

  void                      initLoad_

    ( const Properties&       globdat );

  void                      evalArcFunc_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      getUnitLoad_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      getExtVector_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      commit_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      cancel_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      reportProgress_  ()  const;

  void                      checkCommit_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      checkSwitch_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      getStepSize_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      setStepSize_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      reduceStep_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      increaseStep_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      connect_        ();

  void                      dofsChanged_    ();

  double                    getReleasedEnergy_

    ( const Properties&  params,
      const Properties&  globdat );

  void                      toArclControl_

    ( const Properties&  params,
      const Properties&  globdat );

  void                      toDispControl_

    ( const Properties&  params,
      const Properties&  globdat );

 private:

  static const idx_t        U_LOAD_;  ///< Flag in updated_: the unit load is up to date

  Ref<DispArclenBCs>        dispBC_;    ///< Boundary conditions
  Ref<DofSpace>             dofs_;      ///< DOF space
  Ref<VectorSpace>          vspace_;    ///< Vector space of the DOFs

  idx_t                     updated_;   ///< U_LOAD_ set: unitLoad_ is up to date
  Vector                    unitLoad_;  ///< Unit load vector
  IdxVector                 idofs_;     ///< DOFs with a nonzero unit load

  // stored quantities

  double                    arcLength_; ///< Energy increment (arc-length)
  double                    lastArcl_;  ///< Energy released in the last step
  double                    energy0_;   ///< Work of the load at the start of the step
  double                    totalDiss_; ///< Total released energy

  idx_t                     maxNIter_;  ///< Largest iteration count in this step

  // flags

  bool                      isDispControl_; ///< Displacement control (else arc-length)
  bool                      onceDown_;      ///< The load has decreased (preferDisp)
  bool                      isTmpDisp_;     ///< Temporary displacement control (tmpNonlin)
  bool                      hasDespaired_;  ///< "DESPAIR" action received: keep the step size
  bool                      tempStep_;      ///< Never set to true (kept from falcon)

  Writer&                   out_;           ///< Info output

  /* the following members are constant input variables
   *
   * optIter:     optimal number of iterations (for adaptive stepping)
   * swtIter:     number of iterations for which to switch to arc-length
   * swtEnergy:   amount of energy for which to switch to arc-length
   * reduction:   factor for reduction of increments
   * minIncr:     minimum energy increment
   * maxIncr:     maximum energy increment
   * preferDisp:  switch to displacement control when hardening
   * dispIncr:    initial displacement increment
   * minDispIncr: minimum (absolute) displacement increment
   * maxDispVal:  maximum (absolute) displacement value (in disp.control)
   */

  idx_t                     optIter_;      ///< `optIter`
  idx_t                     swtIter_;      ///< `swtIter`
  double                    swtEner_;      ///< `swtEnergy`
  double                    reduction_;    ///< `reduction`
  double                    minIncr_;      ///< `minIncr`
  double                    maxIncr_;      ///< `maxIncr`
  bool                      preferDisp_;   ///< `preferDisp`

  double                    initDisp_;     ///< `initDisp`
  double                    dispIncr0_;    ///< `dispIncr`
  double                    minDispIncr_;  ///< `minDispIncr`
  double                    maxDispVal_;   ///< `maxDisp`
  double                    maxTotalDiss_; ///< `maxTotalDiss`
};


//#######################################################################
//   Implementation
//#######################################################################


//-----------------------------------------------------------------------
//   getMaxIter
//-----------------------------------------------------------------------


inline idx_t DispArclenModel::getMaxIter () const
{
  return optIter_;
}


//-----------------------------------------------------------------------
//   get(Min|Max)Incr
//-----------------------------------------------------------------------


inline double DispArclenModel::getMinIncr () const
{
  return minIncr_;
}


inline double DispArclenModel::getMaxIncr () const
{
  return maxIncr_;
}


#endif
