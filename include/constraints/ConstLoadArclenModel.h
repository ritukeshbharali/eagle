/*
 *  Copyright (C) 2009 TU Delft. All rights reserved.
 *
 *  Based on DispArclenModel. The original description of that class:
 *
 *  This class implements a model that combines displacement and
 *  arclen control. This model is designed for use in combination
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

/** @file ConstLoadArclenModel.h
 *  @brief Constant load arc-length model, for use with the time step
 *         computing TSArclenModule.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 11 January 2024
 *
 *  Used with FlexArclenModule (`timeStepBased = true`) for problems in
 *  which the external load cannot be scaled, such as fluid injection
 *  in hydraulic fracturing. The external load stays constant, and the
 *  time step plays the role of the load scale: under arc-length
 *  control TSArclenModule computes the time step for which the
 *  dissipated energy equals the path parameter.
 *
 *  The finite element model supplies the dissipated energy
 *  (XProps::FE_DISSIPATION) and the unit load (XProps::FE_UNIT_LOAD):
 *  SaturatedPorousFractureModel with `arcLenMode = true`. This model
 *  must come after the finite element model in the `.pro` file.
 *
 *  Strategy:
 *   - start under "load control" (Nonlin with the input time step);
 *   - switch to arc-length control when the dissipated energy of a
 *     step exceeds `swtEnergy`, or when a step needs more than
 *     `swtIter` iterations and dissipates more than `minIncr`;
 *   - under arc-length control, the path parameter (dissipated energy
 *     per step) grows by 15 % after a step with fewer than `optIter`
 *     iterations and is reduced otherwise; it is bounded by
 *     [`minIncr`, `maxIncr`];
 *   - a failed step reduces the path parameter by `reduction`, down to
 *     `minIncr`. If that fails too, FlexArclenModule tries load control,
 *     and then larger values than those tried, up to `maxIncr`. If all
 *     fail, the run stops.
 *
 *  Usage:
 *
 *  @code
 *    bc =
 *    {
 *      type      = "ConstLoadArclen";
 *      optIter   = 10;      // optimal number of iterations
 *      maxIncr   = 0.1;     // bounds of the dissipated energy per step
 *      minIncr   = 1.e-4;
 *      swtEnergy = 1.e-7;   // switch to arc-length above this energy
 *      swtIter   = 5;       // ... or above this number of iterations
 *      reduction = 0.55;    // factor for a failed step
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] Ported to eagle: include paths, missing
 *       include of IllegalInputException, the uninitialised flag
 *       `tempStep_`. Removed the empty member functions (initLoad_,
 *       checkCommit_, reportProgress_, consChanged_) and the unused
 *       members. (RB)
 */


#ifndef CONSTLOAD_ARCLEN_MODEL_H
#define CONSTLOAD_ARCLEN_MODEL_H

#include <jem/io/Writer.h>
#include <jive/Array.h>
#include <jive/model/Model.h>
#include <jive/model/Actions.h>
#include <jive/model/ModelFactory.h>

namespace jive
{
namespace util
{
class DofSpace;
}
}

using namespace jem;

using jem::util::Properties;
using jem::io::Writer;
using jive::Vector;
using jive::IdxVector;
using jive::model::Model;
using jive::util::DofSpace;

//-----------------------------------------------------------------------
//   class ConstLoadArclenModel
//-----------------------------------------------------------------------

/**
 * @brief Arc-length control with a constant external load; the time
 *        step is the extra unknown (TSArclenModule).
 *
 * Handles the actions INIT, GET_ARC_FUNC, GET_UNIT_LOAD, COMMIT,
 * CANCEL and the XActions of FlexArclenModule (CHECK_COMMIT,
 * SET_STEP_SIZE, ADAPT_STEP, TO_ARCLEN, TO_DISP, STOP_ARCLEN).
 *
 * @par Arc-length function
 * \f[
 *   f = \Delta\mathcal{E} - \Delta\tau ,
 * \f]
 * with \f$\Delta\mathcal{E}\f$ the energy dissipated in the step (from
 * the finite element model) and \f$\Delta\tau\f$ the path parameter.
 * The unit load is minus the time derivative of the residual,
 * supplied by the finite element model.
 */
class ConstLoadArclenModel : public Model
{
 public:

  typedef ConstLoadArclenModel   Self;   ///< This class
  typedef Model                  Super;  ///< Base class

  static const char*        TYPE_NAME;       ///< "ConstLoadArclen"

  static const char*        OPT_ITER_PROP;   ///< "optIter": optimal number of iterations (4)
  static const char*        SWT_ITER_PROP;   ///< "swtIter": switch above this number of iterations (10)
  static const char*        SWT_ENER_PROP;   ///< "swtEnergy": switch above this dissipated energy (no switch)
  static const char*        MIN_INCR_PROP;   ///< "minIncr": lower bound of the path parameter (1e-3)
  static const char*        MAX_INCR_PROP;   ///< "maxIncr": upper bound of the path parameter (10)
  static const char*        REDUCTION_PROP;  ///< "reduction": factor for a failed step (0.55)

  /// @brief Constructor; @p child is not used.
  explicit                  ConstLoadArclenModel

    ( const String&           name  = "constArclen",
      const Ref<Model>&       child = NIL );

  /// @brief Returns this model for any name.
  virtual Model*            findModel

    ( const String&           name )         const override;

  /// @brief Read the input properties (see the file documentation).
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat ) override;

  /// @brief Write the configuration.
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )      const override;

  /// @brief Handle the actions listed in the class documentation.
  virtual bool              takeAction

    ( const String&           action,
      const Properties&       params,
      const Properties&       globdat ) override;

  /// @brief Set the optimal number of iterations.
  void                      setMaxIter

    ( idx_t                   count );

  /// @brief Return the optimal number of iterations.
  inline idx_t              getMaxIter      () const;

  /// @brief Set the bounds of the path parameter.
  void                      setIncrRange

    ( double                  minIncr,
      double                  maxIncr );

  /// @brief Return the lower bound of the path parameter.
  inline double             getMinIncr      () const;

  /// @brief Return the upper bound of the path parameter.
  inline double             getMaxIncr      () const;

  /// @brief Factory function for the jive ModelFactory.
  static Ref<Model>         makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );


 protected:

  virtual                  ~ConstLoadArclenModel  ();


 private:

  void                      init_

    ( const Properties&       globdat );

  void                      evalArcFunc_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      getUnitLoad_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      commit_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      cancel_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      checkSwitch_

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

  void                      dofsChanged_    ();

  void                      toArclControl_

    ( const Properties&  params,
      const Properties&  globdat );

  void                      toLoadControl_

    ( const Properties&  params,
      const Properties&  globdat );

 private:

  Ref<DofSpace>             dofs_;           ///< DOF space
  idx_t                     updated_;        ///< Reset when the DOFs change

  // input params

  idx_t                     optIter_;        ///< `optIter`
  idx_t                     swtIter_;        ///< `swtIter`
  double                    swtEner_;        ///< `swtEnergy`
  double                    reduction_;      ///< `reduction`
  double                    minIncr_;        ///< `minIncr`
  double                    maxIncr_;        ///< `maxIncr`

  // arc-length constraint related quantities

  double                    arcLength_;      ///< Path parameter (dissipated energy per step)
  double                    lastArclength_;  ///< Dissipated energy of the last step
  double                    arcLength0_;     ///< Path parameter of the last committed step
  double                    maxTried_;       ///< Largest path parameter tried in this step

  // time step

  double                    dtime_;          ///< Time step
  double                    dtime0_;         ///< Time step of the last committed step

  // flags

  bool                      isLoadControl_;  ///< Under load control
  bool                      isTmpLoad_;      ///< Temporary load control
  bool                      hasDespaired_;   ///< A "DESPAIR" action was received
  bool                      tempStep_;       ///< Temporary step

  idx_t                     maxNIter_;       ///< Largest iteration count of the step

  Writer&                   out_;            ///< Output (info)
};



//#######################################################################
//   Implementation
//#######################################################################


//-----------------------------------------------------------------------
//   getMaxIter
//-----------------------------------------------------------------------


inline idx_t ConstLoadArclenModel::getMaxIter () const
{
  return optIter_;
}


//-----------------------------------------------------------------------
//   get(Min|Max)Incr
//-----------------------------------------------------------------------


inline double ConstLoadArclenModel::getMinIncr () const
{
  return minIncr_;
}


inline double ConstLoadArclenModel::getMaxIncr () const
{
  return maxIncr_;
}


#endif
