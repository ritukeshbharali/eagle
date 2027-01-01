/*
 *  Copyright (C) 2019 DRG. All rights reserved.
 *
 *  This file is part of Jive, an object oriented toolkit for solving
 *  partial differential equations.
 *
 *  Commercial License Usage
 *
 *  This file may be used under the terms of a commercial license
 *  provided with the software, or under the terms contained in a written
 *  agreement between you and DRG. For more information contact DRG at
 *  http://www.dynaflow.com.
 *
 *  GNU Lesser General Public License Usage
 *
 *  Alternatively, this file may be used under the terms of the GNU
 *  Lesser General Public License version 2.1 or version 3 as published
 *  by the Free Software Foundation and appearing in the file
 *  LICENSE.LGPLv21 and LICENSE.LGPLv3 included in the packaging of this
 *  file. Please review the following information to ensure the GNU
 *  Lesser General Public License requirements will be met:
 *  https://www.gnu.org/licenses/lgpl.html and
 *  http://www.gnu.org/licenses/old-licenses/lgpl-2.1.html.
 *  This file is part of Jive, an object oriented toolkit for
 *  solving partial differential equations.
 *
 *  Jive version: 3.0
 *  Date:         Fri 20 Dec 14:30:12 CET 2019
 *
 *  Based on ArclenModule of Jive.
 *  Modified for eagle; see the list of updates below.
 */

/** @file TSArclenModule.h
 *  @brief Arc-length solver in which the time-step size is the extra
 *         unknown.
 *
 *  A copy of the jive ArclenModule in which the load scale is a time
 *  step: in every iteration the load scale is sent to the models with
 *  XActions::SET_STEP_SIZE, and the residual is fext - fint (the unit
 *  load is not added). After a failed step, the step restarts with half
 *  the last converged time step.
 *
 *  In eagle it is used only inside FlexArclenModule (`tsArcLen`, with
 *  `timeStepBased = true`); the module type is not registered.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 10 January 2024
 *
 *  Usage: same as the jive ArclenModule (`maxIter`, `precision`,
 *  `loadScale`, `deltaCons`, `solver`, `model`).
 *
 *  Updates (when, what and who)
 *     - [12 December 2026] Ported to eagle with FlexArclenModule; only
 *       the include paths changed. (RB)
 */

#ifndef JIVE_IMPLICT_TSARCLENMODULE_H
#define JIVE_IMPLICT_TSARCLENMODULE_H

#include <jem/base/Flags.h>
#include <jive/implict/SolverModule.h>


JIVE_BEGIN_PACKAGE( implict )


//-----------------------------------------------------------------------
//   class TSArclenModule
//-----------------------------------------------------------------------

/** @brief
 *  The TSArclenModule class implements an Arc-length method, where time
 *  -step size is the additional scalar unknown. It can used for time
 *  -dependent problems, where the external force is constant or user
 *  -defined and cannot be scaled with a load parameter.
 *
 *  <a href="https://research.chalmers.se/en/publication/538910" target="_blank">Link to Article</a>
 */

class TSArclenModule : public SolverModule
{
 public:

  JEM_DECLARE_CLASS       ( TSArclenModule, SolverModule );

  static const char*        TYPE_NAME;   ///< "TimeStepArclen"

  /// @brief Solver options.
  enum                      Option
  {
    DELTA_CONS = 1 << 0  ///< `deltaCons`: constraints are increments
  };

  typedef
  jem::Flags<Option>      Options;     ///< Set of Option flags


  /// @brief Constructor (maxIter 20, precision 1e-3, load scale 0).
  explicit                  TSArclenModule

    ( const String&           name = "tsArclen" );

  /// @brief Create the run data, the linear solver and the arc-length model.
  virtual Status            init

    ( const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat )            override;

  /// @brief Release the run data.
  virtual void              shutdown

    ( const Properties&       globdat )            override;

  /// @brief Read `maxIter`, `precision`, `loadScale` and `deltaCons`.
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat )            override;

  /// @brief Write the properties.
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )      const override;

  /// @brief Advance to the next step.
  virtual void              advance

    ( const Properties&       globdat )            override;

  /**
   * @brief Solve the step; throws a jem::Exception when it does not
   *        converge in `maxIter` iterations.
   */
  virtual void              solve

    ( const Properties&       info,
      const Properties&       globdat )            override;

  /// @brief Restore the old state; the next step uses half the last time step.
  virtual void              cancel

    ( const Properties&       globdat )            override;

  /// @brief Commit the step if the models accept it (jive CHECK_COMMIT).
  virtual bool              commit

    ( const Properties&       globdat )            override;

  /// @brief Set the precision.
  virtual void              setPrecision

    ( double                  eps )                override;

  /// @brief Return the precision.
  virtual double            getPrecision  () const override;

  /// @brief Set or clear an option.
  void                      setOption

    ( Option                  option,
      bool                    yesno = true );

  /// @brief Set the options.
  void                      setOptions

    ( Options                 options );

  /// @brief Return the options.
  Options                   getOptions    () const;

  /// @brief Set the load scale (time step).
  void                      setLoadScale

    ( double                  scale );

  /// @brief Return the load scale (time step).
  double                    getLoadScale  () const;

  /// @brief Factory function for the jive ModelFactory.
  static Ref<Module>        makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Register the module type (not called in eagle).
  static void               declare       ();


 protected:

  virtual                  ~TSArclenModule  ();


 private:

  class                     Work_;
  class                     RunData_;

  friend class              Work_;
  friend class              RunData_;


  bool                      solve_

    ( Work_&                  work,
      const Properties&       globdat );


 private:

  idx_t                     maxIter_;    ///< Maximum number of iterations
  Options                   options_;    ///< Options that are set
  double                    precision_;  ///< Tolerance of the residual and the arc-length function
  double                    loadScale_;  ///< Initial load scale (time step)

  Ref<RunData_>             rundat_;  ///< Run data, from init() to shutdown()

};


JEM_DEFINE_FLAG_OPS( TSArclenModule::Options )


JIVE_END_PACKAGE( implict )

#endif
