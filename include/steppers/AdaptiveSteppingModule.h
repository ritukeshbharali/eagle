/** @file AdaptiveSteppingModule.h
 *  @brief (Time) stepping module with an adaptive step size. One class
 *         for adaptive stepping and for step sizes that only decrease
 *         (the former ReduceStepping).
 *
 *  AdaptiveSteppingModule wraps another solver module (usually `Nonlin`
 *  or `BFGS`) and controls the size of each load or time step.
 *
 *  **Adaptivity types.** After each committed step, the property
 *  `adaptivity` selects how the next increment is computed from the
 *  current one (dt), with n the largest number of iterations used in
 *  the step:
 *
 *  | `adaptivity`         | Next increment                                  | Parameters (default) |
 *  |----------------------|-------------------------------------------------|----------------------|
 *  | `adaptive` (default) | dt 0.5^((n - optIter)/4): every 4 iterations above (below) `optIter` halve (double) the step | `optIter` (5) |
 *  | `crisfield`          | dt (optIter / n)^exponent (Crisfield)            | `optIter` (5), `exponent` (0.5) |
 *  | `reduce`             | dt: the step only becomes smaller (the former ReduceStepping); also selected by `optIter = 0` without `adaptivity` | |
 *  | `fixed`              | startIncr (default 1): constant steps; a cut after a failure lasts one step | |
 *
 *  **Rules for all types:**
 *
 *   - **Failure.** If the solver throws, the step is cancelled and
 *     repeated with the increment multiplied by `reduction`, but not
 *     below `minIncr`. Once a step has failed at `minIncr`, and
 *     `tryLarger` is true, increments larger than any tried in this
 *     step are tried (divided by `reduction`, up to `maxIncr`). When
 *     nothing is left to try the run stops. `tryLarger` is true by
 *     default for `adaptive` only.
 *   - **Scheduled reduction.** After each step listed in `reduceStep`
 *     is committed, the increment is multiplied by `reduction`. For
 *     `fixed` the fixed increment is scaled for the rest of the run.
 *   - **Bounds.** The increment always stays within
 *     [`minIncr`, `maxIncr`]. The only exception is the last step
 *     before `timeMax`, which is shortened to end exactly at
 *     `timeMax`.
 *   - **End.** The run stops at the start of the first step that would
 *     begin at or after `timeMax`, so the last step is written by the
 *     output modules that follow in the module chain.
 *
 *  Each committed step is reported in the info log: its number, time,
 *  increment and iterations, and the next increment.
 *
 *  Commit protocol of a converged step:
 *
 *   1. XActions::CHECK_COMMIT (`"checkCommit"`) is sent to the models.
 *      A model can set XActions::DISCARD (cancel the step and reduce
 *      the increment), XActions::ACCEPT = false (continue the step) or
 *      XActions::TERMINATE = "sure" (stop after this step).
 *   2. The wrapped solver commits: jive sends Actions::CHECK_COMMIT,
 *      in which a model can set ActionParams::ACCEPT = false, and then
 *      Actions::COMMIT.
 *   3. A step that is not accepted is continued: it is solved again
 *      with the same increment, starting from the converged solution
 *      (XActions::CONTINUE is sent with XProps::N_CONTINUES).
 *
 *  Before a step whose increment differs from the previous one, the
 *  module sends XActions::SET_STEP_SIZE to the models with
 *  XProps::STEP_SIZE and XProps::STEP_SIZE_0 (DirichletModel uses it
 *  as its load step), and sets `deltaTime` in the wrapped solver.
 *
 *  Globdat::TIME and Globdat::OLD_TIME follow the committed increments
 *  (jive's Globdat::advanceTime, commitTime and restoreTime). The step
 *  number Globdat::TIME_STEP is kept by the wrapped solver.
 *
 *  Exceptions of the solver are treated as a failed step, except
 *  jem::IllegalInputException, which is passed on: an input error
 *  stops the run at once instead of being retried with smaller steps.
 *
 *  Usage (the values shown for the optional properties are the
 *  defaults):
 *
 *  @code
 *    solver = "AdaptiveStepping"
 *    {
 *      adaptivity = "adaptive";  // adaptive, crisfield, reduce, fixed
 *      startIncr  = 1.0;      // first increment
 *      minIncr    = 1.e-3;    // smallest increment (startIncr * 1e-3)
 *      maxIncr    = 1.0;      // largest increment (startIncr)
 *      reduction  = 0.45;     // factor after a failed step, in (0, 1)
 *      optIter    = 5;        // iterations, ratio: target iterations
 *      tryLarger  = true;     // try larger steps once minIncr failed
 *      reduceStep = [ 27 ];   // reduce after these steps (none)
 *      timeMax    = 1.0;      // end time (none)
 *      writeStats = false;    // write statistics to statsFile
 *      statsFile  = "flex.stats";
 *
 *      solver = "Nonlin"      // the solver that is wrapped
 *      {
 *        precision = 1.e-6;
 *        maxIter   = 10;
 *        solver.type = "SparseLU";
 *      };
 *    };
 *  @endcode
 *
 *  Reducing steps only, cut once after step 27 (as in
 *  demo/research/solidmech/smallstrain/phasefield/taperBar):
 *
 *  @code
 *    solver = "AdaptiveStepping"
 *    {
 *      adaptivity = "reduce";
 *      startIncr  = 1.e-2;
 *      minIncr    = 1.e-8;
 *      reduction  = 0.005;
 *      reduceStep = 27;
 *      solver = "Nonlin" { ... };
 *    };
 *  @endcode
 *
 *  Other types:
 *
 *  @code
 *    adaptivity = "crisfield"; optIter = 4;  exponent = 0.5;
 *    adaptivity = "fixed";     startIncr = 0.01;
 *  @endcode
 *
 *  `strict` is still accepted but has no effect: the bounds are always
 *  enforced.
 *
 *  Based on the Jive 2.2 AdaptiveStepGeneralModule by F.P. van der
 *  Meer (TU Delft), the solver-as-input change by E.C. Simons (TU
 *  Delft, 2016) and ReduceSteppingModule by R. Bharali (2022).
 *
 *  Authors: F.P. van der Meer (TU Delft)
 *           E.C. Simons (TU Delft)
 *           R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Adaptivity types (`adaptivity`: adaptive,
 *       crisfield, reduce, fixed). (RB)
 *     - [07 December 2026] ReduceSteppingModule merged into this class
 *       (now `adaptivity = "reduce"`), with fixes: the result of
 *       the solver's commit() is used, time is kept with OLD_TIME, the
 *       increment always stays within its bounds, the last step is
 *       written before the run stops, and timeMax is not overshot.
 *       The module type `ReduceStepping` was removed. (RB)
 */

#ifndef ADAPTIVE_STEPPING_MODULE_H
#define ADAPTIVE_STEPPING_MODULE_H

#include <jem/io/PrintWriter.h>
#include <jem/util/CPUTimer.h>
#include <jive/Array.h>
#include <jive/app/Module.h>
#include <jive/model/Model.h>
#include <jive/implict/SolverModule.h>


//-----------------------------------------------------------------------
//   class AdaptiveSteppingModule
//-----------------------------------------------------------------------

/**
 * @brief Solver module that adapts the (time) step size of the solver
 *        it wraps.
 *
 * Each call of run() computes one step. A step that fails is
 * cancelled, its size is reduced, and the next call of run() repeats
 * it. After each committed step the next increment is computed as
 * selected by `adaptivity` (see Adaptivity). See the description of
 * this file for the rules and the input.
 */
class AdaptiveSteppingModule : public jive::app::Module
{
 public:

  typedef AdaptiveSteppingModule  Self;   ///< This class
  typedef jive::app::Module       Super;  ///< Base class

  static const char*  TYPE_NAME;           ///< "AdaptiveStepping"

  /// How the next increment is computed after a committed step.
  enum Adaptivity
  {
    ADAPTIVE,     ///< "adaptive": dt 0.5^((n - optIter)/4)
    CRISFIELD,    ///< "crisfield": dt (optIter / n)^exponent
    REDUCE,       ///< "reduce": only reduced (failure, reduceStep)
    FIXED,        ///< "fixed": startIncr after each step
    ADAPTIVITY_COUNT
  };

  /// Input names of the Adaptivity values, in the order of the enum.
  static const char*  ADAPTIVITY_NAMES[ADAPTIVITY_COUNT];

  static const char*  SOLVER_PROP;         ///< "solver": wrapped solver module
  static const char*  START_INCR_PROP;     ///< "startIncr": first increment
  static const char*  MIN_INCR_PROP;       ///< "minIncr": smallest increment
  static const char*  MAX_INCR_PROP;       ///< "maxIncr": largest increment
  static const char*  REDUCTION_PROP;      ///< "reduction": factor in (0, 1)
  static const char*  OPT_ITER_PROP;       ///< "optIter": target iterations (iterations, ratio)
  static const char*  TRY_LARGER_PROP;     ///< "tryLarger": try larger steps after minIncr failed
  static const char*  REDUCE_STEP_PROP;    ///< "reduceStep": steps after which to reduce
  static const char*  TIME_MAX_PROP;       ///< "timeMax": end time
  static const char*  WRITE_STATS_PROP;    ///< "writeStats": write statistics
  static const char*  STATS_FILE_PROP;     ///< "statsFile": statistics file name
  static const char*  STRICT_PROP;         ///< "strict": accepted, no effect
  static const char*  ADAPTIVITY_PROP;     ///< "adaptivity": type of adaptivity
  static const char*  EXPONENT_PROP;       ///< "exponent": exponent of `crisfield`

  /**
   * @brief Constructor; sets the default parameters.
   *
   * @param name    Name of the module (its path in the input file)
   * @param solver  The solver module that computes each step
   */
  explicit                AdaptiveSteppingModule

    ( const jem::String&            name,
      const jem::Ref<jive::implict::SolverModule>&
      solver );

  /**
   * @brief Find the model, initialize the time, open the statistics
   *        file and initialize the wrapped solver.
   *
   * @return OK
   */
  virtual Status          init

    ( const jem::util::Properties&  conf,
      const jem::util::Properties&  props,
      const jem::util::Properties&  globdat )       override;

  /**
   * @brief Compute one step (see the description of this file).
   *
   * @return OK to continue, or EXIT when the end time is reached, a
   *         model asked to terminate, or no increment is left to try
   */
  virtual Status          run

    ( const jem::util::Properties&  globdat )       override;

  /**
   * @brief Shut down the wrapped solver and print the statistics.
   */
  virtual void            shutdown

    ( const jem::util::Properties&  globdat )       override;

  /**
   * @brief Read the step size properties and configure the wrapped
   *        solver.
   *
   * @throws jem::IllegalInputException if the bounds are inconsistent
   */
  virtual void            configure

    ( const jem::util::Properties&  props,
      const jem::util::Properties&  globdat )       override;

  /**
   * @brief Write the step size properties and those of the wrapped
   *        solver.
   */
  virtual void            getConfig

    ( const jem::util::Properties&  conf,
      const jem::util::Properties&  globdat ) const override;

  /**
   * @brief Factory function for the jive ModuleFactory.
   *
   * Builds the wrapped solver from the `solver` sub-property.
   */
  static jem::Ref<Module> makeNew

    ( const jem::String&            name,
      const jem::util::Properties&  conf,
      const jem::util::Properties&  props,
      const jem::util::Properties&  globdat );

  /**
   * @brief Declare the `AdaptiveStepping` module type with the
   *        ModuleFactory.
   */
  static void             declare ();

 protected:

  virtual                ~AdaptiveSteppingModule ();

 private:

  /**
   * @brief Send the increment to the models and the wrapped solver,
   *        if it differs from the last one sent.
   */
  void                    setStepSize_

    ( const jem::util::Properties&  globdat );

  /**
   * @brief Bookkeeping after an accepted step: commit the time,
   *        adapt the next increment and reset the per-step counters.
   */
  void                    commit_

    ( const jem::util::Properties&  globdat );

  /**
   * @brief Repeat the step without cancelling it: the converged but
   *        not accepted solution is the starting point.
   */
  void                    continue_

    ( const jem::util::Properties&  params,
      const jem::util::Properties&  globdat );

  /**
   * @brief Cancel the step through the wrapped solver and restore
   *        the time.
   */
  void                    cancel_

    ( const jem::util::Properties&  globdat );

  /**
   * @brief Multiply the increment by `reduction`, but not below
   *        `minIncr`.
   *
   * @return false if the increment was already at `minIncr`
   */
  bool                    reduceStep_ ();

  /**
   * @brief Try an increment larger than any tried in this step,
   *        up to `maxIncr`.
   *
   * @return false once `maxIncr` has been tried
   */
  bool                    increaseStep_ ();

  /// Clamp the increment to [minIncr_, maxIncr_].
  void                    clampIncrement_ ();

  /// Append a line to the statistics file (if writeStats_).
  void                    printStats_ ();

 private:

  jem::Ref<jive::implict::SolverModule>
  solver_;        ///< Wrapped solver
  jem::Ref<jive::model::Model>
  model_;         ///< Root of the model tree

  // input

  Adaptivity              adaptivity_;    ///< Type of adaptivity
  double                  exponent_;      ///< Exponent of CRISFIELD
  double                  startIncr_;     ///< First increment
  double                  minIncr_;       ///< Smallest increment
  double                  maxIncr_;       ///< Largest increment
  double                  reduction_;     ///< Factor after a failed step
  jem::idx_t              optIter_;       ///< Target iterations per step (ADAPTIVE, CRISFIELD)
  bool                    tryLarger_;     ///< Try larger steps after minIncr failed
  jive::IdxVector         reduceSteps_;   ///< Steps after which to reduce
  double                  timeMax_;       ///< End time
  bool                    writeStats_;    ///< Write statistics to statsFile_
  jem::String             statsFile_;     ///< Statistics file name

  // state

  double                  increment_;     ///< Current increment
  double                  increment0_;    ///< Last committed increment
  double                  sentIncr_;      ///< Last increment sent (< 0: none)
  double                  maxIncrTried_;  ///< Largest increment tried in this step
  jem::idx_t              maxNIter_;      ///< Most iterations used in this step
  jem::idx_t              nContinues_;    ///< Continues in this step
  bool                    triedSmall_;    ///< reduceStep_() has run out
  bool                    terminate_;     ///< Stop at the next run()
  double                  scale_;         ///< Product of the reduceStep cuts (FIXED)

  // statistics

  jem::idx_t              nRunTotal_;     ///< Calls of run()
  jem::idx_t              nCommTotal_;    ///< Committed steps
  jem::idx_t              nCancTotal_;    ///< Cancelled steps
  jem::idx_t              nContTotal_;    ///< Continued steps
  jem::idx_t              nCancCont_;     ///< Continues that were later cancelled
  jem::idx_t              nIterTotal_;    ///< Solver iterations
  jem::idx_t              nIterCont_;     ///< Solver iterations after a continue

  jem::Ref<jem::io::PrintWriter>
  statOut_;       ///< Statistics file
  jem::util::CPUTimer     cpuTimer_;      ///< CPU time for the statistics
};


#endif
