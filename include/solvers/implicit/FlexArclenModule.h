/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implements a flexible path following
 *  method using both displacement control and energy based
 *  arclength control. This is very helpful in tracing
 *  complex equilibrium paths.
 *
 *  Basic idea:
 *
 *    Start the simulation with load control until dissipation
 *    becomes significant or convergence becomes problematic.
 *    Then continue with energy-based arclength
 *    control with amount of released energy computed. Proceeding
 *    with this arclength control till hardening branch is
 *    detected, then switch back to displacement control.
 *
 *  Authors: V.P. Nguyen, F.P. van der Meer
 *  Date: January 2009
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file FlexArclenModule.h
 *  @brief Flexible path following: switches between displacement
 *         control (Nonlin) and dissipation based arc-length control
 *         (Arclen).
 *
 *  Basic idea:
 *
 *    Start the simulation with displacement control until dissipation
 *    becomes significant or convergence becomes problematic. Then
 *    continue with energy-based arc-length control, with the amount of
 *    released energy as the path parameter. Proceed with arc-length
 *    control until a hardening branch is detected, then switch back to
 *    displacement control.
 *
 *  The module owns three solvers: `nonLin` (jive NonlinModule),
 *  `arcLen` (jive ArclenModule) and `tsArcLen` (TSArclenModule, used in
 *  place of `arcLen` when `timeStepBased = true`). The strategy is
 *  decided together with the boundary condition model, which must be a
 *  DispArclenModel (type `DispArclen`): it handles the actions
 *  XActions::TO_DISP, TO_ARCLEN, ADAPT_STEP, GET_STEP_SIZE,
 *  SET_STEP_SIZE and CHECK_COMMIT sent by this module.
 *
 *  For phase-field fracture, the finite element model must supply the
 *  dissipated energy: `arcLenMode = true` in PhaseFractureModel.
 *
 *  Failed steps are retried in this order: temporary displacement
 *  control is turned off (if it was tried), the step is reduced, the
 *  solver is switched, the energy increment is increased, the residual
 *  based switch is turned off. When none applies, the run stops.
 *
 *  Authors: V.P. Nguyen, F.P. van der Meer
 *  Date: January 2009
 *
 *  Usage:
 *
 *  @code
 *    solver =
 *    {
 *      type = "FlexArclen";
 *
 *      nonLin =                    // jive NonlinModule properties
 *      {
 *        precision = 1.e-4;
 *        maxIter   = 10;
 *        bounds    = ["b1"];
 *        b1        = { dofType = "phi"; lowerBound = 0.; upperBound = 1.; };
 *        solver.type = "SkylineLU";
 *      };
 *
 *      arcLen =                    // jive ArclenModule properties
 *      {
 *        precision = 1.e-4;
 *        maxIter   = 50;
 *        deltaCons = false;
 *        model     = none;         // the arc-length function comes from the main model
 *        solver.type = "SkylineLU";
 *      };
 *    };
 *  @endcode
 *
 *  Other properties: `timeStepBased` (false; use `tsArcLen` in place of
 *  `arcLen`), `doTmpNonlin` (false; after a converged but not accepted
 *  arc-length step, finish it under displacement control),
 *  `keepLargeTmp` (true) and `writeStats` (false; write `flex.stats`).
 *
 *  Updates (when, what and who)
 *     - [10 January 2024] Added the time-step computing
 *       arc-length module. (RB)
 *     - [12 December 2026] Ported to eagle: include paths, static
 *       declare() in place of declareFlexArclenModule(), XProps::ACCEPTED
 *       for "var.accepted". The members `isCareful_`, `nNonlTotal_`
 *       and `nIterCont_` were not initialised; they are now set in the
 *       constructor. (RB)
 */

#ifndef FLEX_ARCLEN_MODULE_H
#define FLEX_ARCLEN_MODULE_H

#include <jem/io/PrintWriter.h>
#include <jem/util/CPUTimer.h>
#include <jem/util/Properties.h>
#include <jive/app/Module.h>
#include <jive/model/Model.h>

namespace jive
{
namespace implict
{
class ArclenModule;
class TSArclenModule;
class NonlinModule;
class SolverModule;
}
}

using jem::Ref;
using jem::String;
using jem::NIL;
using jem::idx_t;
using jem::lint;
using jem::io::PrintWriter;
using jem::util::Properties;
using jem::util::CPUTimer;
using jive::app::Module;
using jive::model::Model;
using jive::implict::NonlinModule;
using jive::implict::ArclenModule;
using jive::implict::TSArclenModule;
using jive::implict::SolverModule;


//-----------------------------------------------------------------------
//   class FlexArclenModule
//-----------------------------------------------------------------------

/**
 * @brief Path following module that switches between displacement
 *        control and dissipation based arc-length control. See the
 *        description of this file.
 *
 * In every step the current solver is advanced and solved. A converged
 * solution is offered to the models with XActions::CHECK_COMMIT; they
 * can accept it, ask to continue the step, discard it, ask for a
 * solver switch (XActions::DO_SWITCH) or stop the run
 * (XActions::TERMINATE). A solver exception cancels the step, after
 * which a new strategy is tried.
 */

class FlexArclenModule : public Module
{
 public:

  typedef FlexArclenModule   Self;   ///< This class
  typedef Module             Super;  ///< Base class

  static const char*        TYPE_NAME;        ///< "FlexArclen"
  static const char*        TIMESTEP_BASED;   ///< "timeStepBased": use `tsArcLen` in place of `arcLen` (false)
  static const char*        NONLIN;           ///< "nonLin": name of the NonlinModule
  static const char*        ARCLEN;           ///< "arcLen": name of the ArclenModule
  static const char*        TSARCLEN;         ///< "tsArcLen": name of the TSArclenModule
  static const char*        TMP_NONLIN_PROP;  ///< "doTmpNonlin": finish a not accepted arc-length step under displacement control (false)
  static const char*        KEEP_LARGE_PROP;  ///< "keepLargeTmp": keep a temporary displacement control solution with a large dissipation (true)
  static const char*        WRITE_STAT_PROP;  ///< "writeStats": write the counters to `flex.stats` after every commit (false)

  /**
   * @brief Constructor.
   *
   * @param name     Name of the module (its path in the input file)
   * @param solver1  Displacement control solver
   * @param solver2  Arc-length solver
   * @param solver3  Time-step arc-length solver
   */
  explicit                  FlexArclenModule

    ( const String&         name    = "FlexArclen",
      Ref<NonlinModule>     solver1 = NIL,
      Ref<ArclenModule>     solver2 = NIL,
      Ref<TSArclenModule>   solver3 = NIL );

  /// @brief Initialise the three solvers; the run starts with `nonLin`.
  virtual Status            init

    ( const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Solve one step (see the class description).
  virtual Status            run

    ( const Properties&       globdat );

  /// @brief Shut down the solvers and print the run statistics.
  virtual void              shutdown

    ( const Properties&       globdat );

  /// @brief Read the properties and configure the solvers.
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat );

  /// @brief Write the properties of this module and of the solvers.
  virtual void              getConfig

    ( const Properties&       props,
      const Properties&       globdat )    const;

  /// @brief Factory function: creates the module and its three solvers.
  static Ref<Module>        makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Register the module type `FlexArclen` with the jive ModuleFactory.
  static void               declare ();

 protected:

  virtual                  ~FlexArclenModule  ();

 private:

  bool                      switchSolver_

    ( const Properties&       globdat );

  bool                      switchToNonlin_

    ( const Properties&       globdat,
      const Properties&       params = Properties() );

  bool                      switchToArclen_

    ( const Properties&       globdat,
      const Properties&       params = Properties() );

  bool                      reduceStep_

    ( const Properties&       globdat );

  bool                      increaseStep_

    ( const Properties&       globdat );

  bool                      turnOffResSwt_

    ( const Properties&       globdat );

  bool                      considerCarefulMode_

    ( const Properties&       globdat );

  void                      storeMaxIncrs_

    ( const Properties&       globdat );

  void                      commit_

    ( const Properties&       globdat );

  void                      continue_

    ( const Properties&       params,
      const Properties&       globdat );

  void                      cancel_

    ( const Properties&       globdat );

  void                      getDissForce_

    ( const Properties&       globdat ) const;

 private:

  Ref<NonlinModule>         nonlinSolver_;     ///< Newton-Raphson (displacement control)
  Ref<ArclenModule>         arclenSolver_;     ///< Load-displacement arc-length
  Ref<TSArclenModule>       tsArclenSolver_;   ///< Time-step arc-length

  Ref<SolverModule>         currentSolver_;    ///< Solver used for the current step

  Ref<Model>                model_;            ///< Main model

  idx_t                     istep_;            ///< Step number
  idx_t                     istep0_;           ///< Last committed step number

  bool                      tsBased_;          ///< `timeStepBased`

  double                    maxDispTried_;     ///< Largest displacement increment tried in this step
  double                    maxArcTried_;      ///< Largest energy increment tried in this step
  double                    swtResidual0_;     ///< Not used
  double                    arcBackup_;        ///< Energy increment saved before temporary displacement control

  bool                      nonlinTriedAll_;   ///< No more options with `nonLin` in this step
  bool                      arclenTriedAll_;   ///< No more options with the arc-length solver in this step
  bool                      arclenTriedSma_;   ///< Smallest energy increment tried in this step
  bool                      persistent_;       ///< Don't switch until cancel/commit
  bool                      writeStats_;       ///< `writeStats`

  Ref<PrintWriter>          statOut_;          ///< Output of `writeStats`

  // counters inside time step

  idx_t                     nCancels_;         ///< Cancels in this step
  idx_t                     nContinues_;       ///< Continues in this step

  // cumulative counters (for shutdown statistics)

  lint                      nRunTotal_;        ///< Runs
  lint                      nNonlTotal_;       ///< Runs with `nonLin`
  lint                      nCancTotal_;       ///< Cancels
  lint                      nContTotal_;       ///< Continues
  lint                      nIterTotal_;       ///< Iterations
  lint                      nIterCont_;        ///< Iterations after a continue
  lint                      nCommTotal_;       ///< Commits
  lint                      nCancCont_;        ///< Canceled continues
  lint                      nChanges_;         ///< Changes reported by the models in this step

  CPUTimer                  cpuTimer_;         ///< CPU time for `writeStats`

  // some flags for trying to switch to nonlin after crack propagation

  bool                      doTmpNonlin_;      ///< `doTmpNonlin`
  bool                      isTmpNonlin_;      ///< Temporary displacement control is active
  bool                      keepLargeTmp_;     ///< `keepLargeTmp`
  idx_t                     doneTmpNonlin_;    ///< 0: not done, 1: doing, 2: done and turned off (per step size)
  bool                      triedCareful_;     ///< Careful mode tried in this step
  bool                      isCareful_;        ///< Careful mode is active

  // some flags to temporarily turn off the residual based switch

  bool                      noResSwitch_;      ///< Residual based switch turned off
  bool                      doneResSwitch_;    ///< Residual based switch done in this step
};


#endif
