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
 *  Based on SparseLU of Jive,
 *  Copyright (C) 2019 Dynaflow Research Group (DRG).
 *
 *  This class implements a wrapper to solve the linear
 *  system of equations using the Intel Pardiso solver.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 03 May 2022
 *
 *  Modified for eagle; see the list of updates below.
 */

/**
 * @file    PardisoSolver.h
 * @brief   Declares the class jive::solver::PardisoSolver, which solves linear
 *          systems of equations with Intel oneMKL PARDISO.
 *
 * Call jive::solver::PardisoSolver::declare() once in a program, and set the
 * type of the linear solver to `"Pardiso"` in the input file.
 *
 * Ported from falcon. Only compiled if eagle is built with oneMKL
 * (`make opt PARDISO=1`, see build/pardiso.mk).
 *
 *  Updates (when, what and who)
 *     - [03 May 2022] First version, in falcon. (RB)
 *     - [20 December 2026] Ported from falcon. Symmetric matrix types get the
 *       upper triangle only; complex matrix types are refused; `metis` and
 *       `nd` select the documented MKL orderings. (RB)
 */

#ifndef JIVE_SOLVER_PARDISOSOLVER_H
#define JIVE_SOLVER_PARDISOSOLVER_H

#include <vector>

#include <mkl_types.h>

#include <jive/solver/DirectSolver.h>

JIVE_BEGIN_PACKAGE( solver )

class Constrainer;

//-----------------------------------------------------------------------
//   class PardisoSolver
//-----------------------------------------------------------------------

/**
 * @brief Solves a linear system of equations with oneMKL PARDISO, a direct
 *        sparse solver for shared memory (multi-threaded).
 *
 * @code{.unparsed}
 * solver =
 * {
 *   type           = "Pardiso";
 *   precision      = 1.0e-10;
 *   mtype          = 11;
 *   numThreads     = 4;
 *   matrixOrdering = "metis";
 * };
 * @endcode
 *
 * | Property         | Default | Meaning                                      |
 * |:-----------------|:--------|:---------------------------------------------|
 * | `mtype`          | 11      | matrix type, see below                       |
 * | `numThreads`     | 1       | number of threads                            |
 * | `matrixOrdering` | `"amd"` | fill-in reduction: `amd` (minimum degree), `metis` (nested dissection) or `nd` (parallel nested dissection) |
 * | `matrixScaling`  | false   | weighted matching, for `mtype` 11 and -2     |
 * | `parFactorize`   | false   | two-level parallel factorization; always on with more than 8 threads |
 * | `sortColumns`    | true    | sort the column indices of each row, as PARDISO requires |
 * | `matrixChecker`  | false   | let PARDISO check the matrix (debugging)     |
 * | `msglvl`         | 0       | 1: PARDISO prints statistics                 |
 *
 * | `mtype` | Matrix                                        |
 * |:--------|:----------------------------------------------|
 * | 1       | structurally symmetric                        |
 * | 2       | symmetric positive definite                   |
 * | -2      | symmetric indefinite                          |
 * | 11      | non-symmetric; also works for all of the above |
 *
 * With `mtype` 2 and -2 the lower triangle of the matrix is ignored. It is
 * not checked that the matrix is symmetric.
 *
 * The properties `precision`, `lenient`, `zeroThreshold` and `maxZeroPivots`
 * are those of other direct solvers in Jive, but the last two have no effect:
 * PARDISO perturbs small pivots and does not report them as zero.
 *
 * @note Does not support distributed matrices (parallel runs with MPI).
 */

class PardisoSolver : public DirectSolver
{
 public:

  JEM_DECLARE_CLASS       ( PardisoSolver, DirectSolver );

  static const char*        TYPE_NAME;   ///< The solver type, `"Pardiso"`.
  static const int          MAX_ITER;    ///< Maximum number of refinements.

  /** @name Names of the properties
   *  @{ */

  static const char*        MATRIX_TYPE;
  static const char*        MSG_LEVEL;
  static const char*        NUM_THREADS;
  static const char*        SORT_COLUMNS;
  static const char*        MATRIX_CHECKER;
  static const char*        MATRIX_SCALING;
  static const char*        MATRIX_ORDERING;
  static const char*        PARALLEL_FACTORIZE;

  /** @} */

  /**
   * @brief Creates a solver. Normally called by makeNew().
   *
   * @param[in] name    the name of the solver; also the name of its properties.
   * @param[in] matrix  the matrix, without constraints. It must have the
   *                    extension SparseMatrixExt.
   * @param[in] cons    the constraints, or null if there are none.
   *
   * @throws jem::IllegalInputException if the matrix is distributed.
   */

                            PardisoSolver

    ( const String&           name,
      Ref<AbstractMatrix>     matrix,
      Ref<Constraints>        cons );

  /** @brief Factors the matrix if it has changed. Calls may be nested. */

  virtual void              start             ()       override;
  virtual void              finish            ()       override;

  /** @brief Releases the factors. */

  virtual void              clear             ()       override;

  /**
   * @brief Solves the system of equations, with iterative refinement.
   *
   * @param[in,out] lhs  the initial guess; receives the solution.
   * @param[in]     rhs  the right-hand side.
   *
   * @throws SolverException if PARDISO fails, or if the residual is too large.
   */

  virtual void              improve

    ( const Vector&           lhs,
      const Vector&           rhs )                    override;

  virtual void              getInfo

    ( const Properties&       info )             const override;

  virtual void              configure

    ( const Properties&       props )                  override;

  virtual void              getConfig

    ( const Properties&       props )            const override;

  virtual void              setMode

    ( int                     mode )                   override;

  virtual int               getMode           () const override;

  virtual void              setPrecision

    ( double                  eps )                    override;

  virtual double            getPrecision      () const override;
  virtual AbstractMatrix*   getMatrix         () const override;
  virtual Constraints*      getConstraints    () const override;

  /** @brief Returns an empty null space: PARDISO does not detect one. */

  virtual void              getNullSpace

    ( Matrix&                 nspace )                 override;

  virtual void              setZeroThreshold

    ( double                  eps )                    override;

  virtual double            getZeroThreshold  () const override;

  virtual void              setMaxZeroPivots

    ( idx_t                   maxPivots )              override;

  virtual idx_t             getMaxZeroPivots  () const override;

  /** @brief Creates a solver; called by SolverFactory. Returns null if the
   *         matrix does not have the extension SparseMatrixExt. */

  static Ref<Solver>        makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       params,
      const Properties&       globdat );

  /** @brief Registers the solver type `"Pardiso"` in the SolverFactory. */

  static void               declare           ();

 protected:

  virtual                  ~PardisoSolver     ();

 private:

  /** @brief Copies the matrix and factors it. */

  void                      update_           ();

  /** @brief Copies the matrix to #offsets_, #indices_ and #values_. */

  void                      copyMatrix_       ();

  /** @brief Sets the PARDISO parameters #iparm_ from the properties. */

  void                      initParams_       ();

  /**
   * @brief Runs a phase of PARDISO.
   *
   * @param[in]  phase  11: analysis, 22: factorization, 33: solve,
   *                    -1: release all memory.
   * @param[in]  rhs    the right-hand side (phase 33 only).
   * @param[out] lhs    the solution (phase 33 only).
   *
   * @return the error code of PARDISO; zero if there is no error.
   */

  MKL_INT                   run_

    ( MKL_INT                 phase,
      double*                 rhs = nullptr,
      double*                 lhs = nullptr );

  /** @brief Calls run_() and throws a SolverException if it fails. */

  void                      runChecked_

    ( MKL_INT                 phase,
      double*                 rhs = nullptr,
      double*                 lhs = nullptr );

  /** @brief Releases the memory of PARDISO, if there is any. */

  void                      freeMemory_       ();

  void                      valuesChanged_    ();
  void                      structChanged_    ();

  void                      setEvents_

    ( int                     events );

 private:

  static const int          NEW_VALUES_;
  static const int          NEW_STRUCT_;

  Ref<AbstractMatrix>       matrix_;      ///< The matrix with constraints.
  Ref<Constrainer>          conman_;

  int                       mode_;
  double                    small_;
  double                    precision_;
  idx_t                     maxZeroes_;

  int                       iiter_;       ///< Refinements in the last solve.
  double                    error_;       ///< Residual of the last solve.
  int                       events_;      ///< Changes since the last update.
  idx_t                     started_;     ///< Number of active calls to start().

  /// @name Properties
  /// @{

  int                       mtype_;
  int                       msglvl_;
  int                       nThreads_;
  int                       ordering_;    ///< Index in the list of orderings.
  bool                      sortCols_;
  bool                      matrixChk_;
  bool                      scaling_;
  bool                      parfact_;

  /// @}
  /// @name Data of PARDISO
  /// @{

  void*                     pt_[64];      ///< Internal pointers.
  MKL_INT                   iparm_[64];   ///< Parameters.
  MKL_INT                   activeType_;  ///< Matrix type in #pt_; 0 if empty.
  MKL_INT                   n_;           ///< Number of equations.

  std::vector<MKL_INT>      offsets_;     ///< Start of each row.
  std::vector<MKL_INT>      indices_;     ///< Column indices.
  std::vector<double>       values_;      ///< Matrix values.

  /// @}
};

JIVE_END_PACKAGE( solver )

#endif
