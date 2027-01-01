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
 *  Based on PardisoSolver, a wrapper to solve the linear
 *  system of equations using the Intel Pardiso solver.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 22 December 2026
 *
 *  Modified for eagle; see the list of updates below.
 */

/**
 * @file    AppleAccelerateSolver.h
 * @brief   Declares the class jive::solver::AppleAccelerateSolver, which
 *          solves linear systems of equations with the sparse direct solvers
 *          of the Accelerate framework of macOS.
 *
 * Call jive::solver::AppleAccelerateSolver::declare() once in a program, and
 * set the type of the linear solver to `"AppleAccelerate"` in the input file.
 *
 * Only compiled on macOS, where the makefile defines OSX (see
 * build/accelerate.mk).
 *
 *  Updates (when, what and who)
 *     - [22 December 2026] First version, based on PardisoSolver. (RB)
 */

#ifndef JIVE_SOLVER_APPLEACCELERATESOLVER_H
#define JIVE_SOLVER_APPLEACCELERATESOLVER_H

#include <memory>
#include <vector>

#include <jive/solver/DirectSolver.h>

JIVE_BEGIN_PACKAGE( solver )

class Constrainer;

//-----------------------------------------------------------------------
//   class AppleAccelerateSolver
//-----------------------------------------------------------------------

/**
 * @brief Solves a linear system of equations with the sparse direct solvers
 *        of Apple Accelerate, for shared memory.
 *
 * @code{.unparsed}
 * solver =
 * {
 *   type           = "AppleAccelerate";
 *   precision      = 1.0e-10;
 *   factorization  = "LU";
 *   matrixOrdering = "metis";
 * };
 * @endcode
 *
 * | Property         | Default     | Meaning                                  |
 * |:-----------------|:------------|:-----------------------------------------|
 * | `factorization`  | `"LU"`      | type of the factorization, see below     |
 * | `matrixOrdering` | `"default"` | fill-in reduction: `amd` (minimum degree), `metis` (nested dissection) or `default` (the choice of Accelerate) |
 * | `matrixScaling`  | false       | scale the matrix with the maximum norm; no effect with `QR`, always on with `LDLT` |
 * | `pivotTolerance` | 0.01        | threshold for pivoting, from 0 to 0.5, for `LU` and `LDLT` |
 *
 * | `factorization` | Matrix                                         |
 * |:----------------|:-----------------------------------------------|
 * | `LU`            | non-symmetric; also works for all of the below |
 * | `Cholesky`      | symmetric positive definite                    |
 * | `LDLT`          | symmetric indefinite                           |
 * | `QR`            | non-symmetric; slower than `LU`, but reports a singular matrix |
 *
 * With `Cholesky` and `LDLT` the lower triangle of the matrix is ignored. It
 * is not checked that the matrix is symmetric.
 *
 * The properties `precision`, `lenient`, `zeroThreshold` and `maxZeroPivots`
 * are those of other direct solvers in Jive, but the last two have no effect:
 * Accelerate does not report zero pivots. With `LU` and `LDLT` a singular
 * matrix is only noticed if the residual is too large.
 *
 * @note Does not support distributed matrices (parallel runs with MPI).
 */

class AppleAccelerateSolver : public DirectSolver
{
 public:

  JEM_DECLARE_CLASS       ( AppleAccelerateSolver, DirectSolver );

  static const char*        TYPE_NAME;   ///< The solver type, `"AppleAccelerate"`.
  static const int          MAX_ITER;    ///< Maximum number of refinements.

  /** @name Names of the properties
   *  @{ */

  static const char*        FACTORIZATION;
  static const char*        MATRIX_ORDERING;
  static const char*        MATRIX_SCALING;
  static const char*        PIVOT_TOLERANCE;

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

                            AppleAccelerateSolver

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
   * @throws SolverException if Accelerate fails, or if the residual is too large.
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

  /** @brief Returns an empty null space: Accelerate does not detect one. */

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

  /** @brief Registers the solver type `"AppleAccelerate"` in the SolverFactory. */

  static void               declare           ();

 protected:

  virtual                  ~AppleAccelerateSolver     ();

 private:

  struct                    Factors_;

  /** @brief Copies the matrix and factors it. */

  void                      update_           ();

  /**
   * @brief Copies the matrix to #starts_, #rows_ and #values_.
   *
   * @return true if the structure of the matrix has changed.
   */

  bool                      copyMatrix_       ();

  /** @brief Factors the copy of the matrix; does the analysis if needed. */

  void                      factorize_        ();

  /** @brief Solves the system of equations with the factors. The vectors
   *         must be contiguous. */

  void                      solve_

    ( const Vector&           lhs,
      const Vector&           rhs );

  /** @brief Throws a SolverException if a status of Accelerate is an error. */

  void                      checkStatus_

    ( const char*             phase,
      int                     status );

  /** @brief Returns true if the factorization is for symmetric matrices. */

  bool                      isSymmetric_      () const;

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

  int                       factor_;      ///< Index in the list of factorizations.
  int                       ordering_;    ///< Index in the list of orderings.
  bool                      scaling_;
  double                    pivotTol_;

  /// @}
  /// @name Data of Accelerate
  /// @{

  std::unique_ptr<Factors_> factors_;     ///< Hides the types of Accelerate.

  std::vector<long>         starts_;      ///< Start of each column.
  std::vector<int>          rows_;        ///< Row indices.
  std::vector<double>       values_;      ///< Matrix values.

  /// @}
};

JIVE_END_PACKAGE( solver )

#endif
