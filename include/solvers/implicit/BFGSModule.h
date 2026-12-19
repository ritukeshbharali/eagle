/** @file BFGSModule.h
 *  @brief Newton-Raphson / quasi-Newton BFGS nonlinear solver module,
 *         with line search and bounds on the DOFs.
 *
 *  The BFGS method was implemented by Yuli Huang (Arup) and Jian-Ying
 *  Wu (SCUT); see BFGSModule.cpp for the references. Registered as
 *  module type `BFGS` by BFGSModule::declare().
 *
 *  Usage:
 *
 *  @code
 *    solver = "BFGS"
 *    {
 *      precision  = 1.e-4;
 *      maxIter    = 100;
 *      reformIter = 10;      // 0: Newton-Raphson
 *      lineSearch = false;
 *      bounds     = ["b1"];  // optional bounds, as in Nonlin
 *      b1 = { dofType = "phi"; lowerBound = 0.; upperBound = 1.; };
 *      solver.type = "SkylineLU";
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef JIVE_IMPLICT_BFGSMODULE_H
#define JIVE_IMPLICT_BFGSMODULE_H

#include <jem/base/Flags.h>
#include <jive/implict/SolverModule.h>


JIVE_BEGIN_PACKAGE( implict )


class SolverBounds;


//-----------------------------------------------------------------------
//   class BFGSModule
//-----------------------------------------------------------------------

/**
 * @brief Nonlinear solver module: Newton-Raphson, or quasi-Newton BFGS
 *        when `reformIter` > 0, with optional line search and bounds
 *        on the DOFs.
 *
 * With `reformIter` = 0 the tangent matrix is rebuilt in every
 * iteration (Newton-Raphson). With `reformIter` = n > 0 the factorized
 * tangent is reused and corrected with up to n rank-two BFGS updates
 * before it is rebuilt. A rebuild also happens when the residual does
 * not decrease enough (see `maxResIncr`).
 *
 * The solver throws a jem::Exception if it does not converge within
 * `maxIter` iterations, so that a stepping module (for example
 * AdaptiveSteppingModule) can cancel and retry the step.
 */

class BFGSModule : public SolverModule
{
 public:

  JEM_DECLARE_CLASS       ( BFGSModule, SolverModule );

  static const char*        TYPE_NAME;   ///< "BFGS"

  /**
   * @brief Solver options, set with setOption() or in the input.
   */
  enum                      Option
  {
    LINE_SEARCH = 1 << 0,  ///< `lineSearch`: use a line search
    DELTA_CONS  = 1 << 1   ///< `deltaCons`: constraints are increments
  };

  typedef
  jem::Flags<Option>      Options;  ///< Set of Option flags


  /**
   * @brief Constructor; sets the default parameters.
   *
   * @param name  Name of the module (its path in the input file)
   */
  explicit                  BFGSModule

    ( const String&           name = "bfgs" );

  /**
   * @brief Create the run data and the linear solver (from the
   *        `solver` sub-property).
   *
   * @return OK
   */
  virtual Status            init

    ( const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat )            override;

  /**
   * @brief Release the run data.
   */
  virtual void              shutdown

    ( const Properties&       globdat )            override;

  /**
   * @brief Read the solver properties.
   *
   * Reads `maxIter`, `reformIter`, `tiny`, `precision`,
   * `lineSearchTol`, `maxIncr`, `maxResIncr`, `lineSearch`,
   * `deltaCons` and the bounds (as jive's SolverBounds), and
   * configures the linear solver.
   */
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat )            override;

  /**
   * @brief Write the solver properties.
   */
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )      const override;

  /**
   * @brief Advance to the next step (step counter and Actions::ADVANCE).
   */
  virtual void              advance

    ( const Properties&       globdat )            override;

  /**
   * @brief Solve the nonlinear system of the current step.
   *
   * Stores SolverInfo::CONVERGED, SolverInfo::ITER_COUNT and
   * SolverInfo::RESIDUAL in @p info.
   *
   * @throws jem::Exception if there is no convergence within maxIter
   */
  virtual void              solve

    ( const Properties&       info,
      const Properties&       globdat )            override;

  /**
   * @brief Restore the last committed state (Actions::CANCEL).
   */
  virtual void              cancel

    ( const Properties&       globdat )            override;

  /**
   * @brief Ask the models to accept the step (Actions::CHECK_COMMIT)
   *        and commit it if they do.
   *
   * @return true if the step was committed
   */
  virtual bool              commit

    ( const Properties&       globdat )            override;

  /// @brief Set the convergence tolerance on the scaled residual norm.
  virtual void              setPrecision

    ( double                  eps )                override;

  /// @brief Return the convergence tolerance.
  virtual double            getPrecision  () const override;

  /// @brief Switch one option on or off.
  void                      setOption

    ( Option                  option,
      bool                    yesno = true );

  /// @brief Replace all options.
  void                      setOptions

    ( Options                 options );

  /// @brief Return the options.
  Options                   getOptions    () const;

  /**
   * @brief Set the number of BFGS updates before the tangent is
   *        rebuilt; 0 gives Newton-Raphson.
   */
  virtual void              setReformIter

    ( idx_t reformIter );

  /// @brief Return the number of BFGS updates before a rebuild.
  virtual idx_t             getReformIter () const;


  /// @brief Set the maximum number of iterations per step.
  virtual void              setMaxIter

    ( idx_t maxIter );

  /// @brief Return the maximum number of iterations per step.
  virtual idx_t             getMaxIter () const;


  /**
   * @brief Factory function for the jive ModuleFactory.
   */
  static Ref<Module>        makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /**
   * @brief Declare the `BFGS` module type with the ModuleFactory.
   */
  static void               declare       ();


 protected:

  virtual                  ~BFGSModule    ();


 private:

  class                     RunData_;  ///< Data kept between steps
  class                     Work_;     ///< Work data of one call of solve()

  friend class              RunData_;
  friend class              Work_;


  /**
   * @brief Iterate until convergence or until maxIter is passed.
   *
   * @return true if the iteration converged
   */
  bool                      solve_

    ( Work_&                  work,
      const Properties&       globdat );

  /**
   * @brief Line search along the current increment.
   *
   * Looks for the step length s at which the energy norm r . du is
   * zero: first brackets it (doubling or halving s, at most 10 times),
   * then refines it with the secant method. Stops once
   * |r . du| < lineSearchTol * |r0 . du|.
   */
  void                      lineSearch_

    ( Work_&                  work,
      const Properties&       globdat );

  /**
   * @brief Steepest descent line search, used for bounded problems
   *        when lineSearch_() does not reduce the residual enough.
   */
  void                      lineSearch2_

    ( Work_&                  work,
      const Properties&       globdat );

  /**
   * @brief Line search that also tries negative step lengths.
   *
   * @note Not called at present.
   */
  void                      lineSearch3_  // negative line search

    ( Work_&                  work,
      const Properties&       globdat );


 private:

  idx_t                     maxIter_;     ///< `maxIter`: iterations per step (default 20)
  idx_t                     reformIter_;  ///< `reformIter`: BFGS updates per rebuild (default 0)
  Options                   options_;     ///< Option flags

  double                    tiny_;        ///< `tiny`: residual scale below which the step is converged
  double                    precision_;   ///< `precision`: tolerance on the scaled residual (default 1e-3)
  double                    lsearchTol_;  ///< `lineSearchTol`: line search tolerance (default 0.9)
  double                    maxIncr_;     ///< `maxIncr`: largest growth of the increment norm (default 10)
  double                    maxResIncr_;  ///< `maxResIncr`: BFGS update only if r < maxResIncr * rmin (default 0.99)

  Ref<SolverBounds>         bounds_;      ///< Bounds on DOFs (for example the phase field in [0, 1])
  Ref<RunData_>             rundat_;      ///< Run data, created by init()

};


JEM_DEFINE_FLAG_OPS( BFGSModule::Options )

JIVE_END_PACKAGE( implict )

#endif
