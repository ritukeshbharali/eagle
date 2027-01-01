/**
 * @file    PetscSolver.h
 * @brief   Declares the class jive::solver::PetscSolver, which solves linear
 *          systems of equations with PETSc.
 *
 * Call jive::solver::PetscSolver::declare() once in a program, and set the
 * type of the linear solver to `"PETSc"` in the input file.
 *
 * Ported from jemjive-petsc. Only compiled if eagle is built with PETSc
 * (`make opt PETSC=1`, see build/petsc.mk).
 *
 * Jem, Jive and PETSc must be compiled with the same MPI library. PETSc must
 * be version 3.17 or newer.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  The parts that follow the iterative solvers of Jive 3.0 (see
 *  StdIterativeSolver) are Copyright (C) 2019 DRG, LGPL version 2.1 or 3.
 *
 *  Updates (when, what and who)
 *     - [19 December 2026] Ported from jemjive-petsc. (RB)
 *     - [31 December 2026] numberDofs, also used by ModalModule. (RB)
 */

#ifndef JIVE_SOLVER_PETSCSOLVER_H
#define JIVE_SOLVER_PETSCSOLVER_H

#include <petscksp.h>

#include <jem/base/Flags.h>
#include <jive/SparseMatrix.h>
#include <jive/solver/StdIterativeSolver.h>

JIVE_BEGIN_PACKAGE( solver )

//-----------------------------------------------------------------------
//   class PetscSession
//-----------------------------------------------------------------------

/**
 * @brief Starts PETSc when it is first needed and stops it after its last use.
 *
 * The class counts its instances. The first instance calls
 * `PetscInitialize`, unless the program has already done so, and the
 * destructor of the last instance calls `PetscFinalize`.
 *
 * The order in which PETSc, Jem and MPI are started and stopped is important:
 *
 *  - in a parallel run Jem calls `MPI_Init` itself, so PETSc must not be started
 *    before Jem, because it would initialize MPI as well;
 *  - in a serial run Jem does not use MPI. The first instance then calls
 *    `MPI_Init`, and MPI is stopped when the program exits;
 *  - PETSc must be stopped before Jem calls `MPI_Finalize`.
 *
 * Each PetscSolver has a PetscSession as a member. Since solvers are created
 * after Jem has been started and are destroyed before it stops, the order is
 * correct.
 *
 * @note PETSc can not be restarted after MPI has been finalized. Stopping and
 *       restarting PETSc while MPI is active is allowed, except after the
 *       use of SuperLU_DIST: its interface in PETSc 3.26 then fails with an
 *       MPI error. Keep an instance of this class to prevent a restart.
 *
 * @warning The instance counter is not protected by a lock. Create and destroy
 *          instances in one thread only.
 */

class PetscSession
{
 public:

  /**
   * @brief Starts PETSc if this is the first instance.
   * @throws SolverException if PETSc can not be started.
   */

                            PetscSession  ();

  /** @brief Stops PETSc if this is the last instance and if it was started by
   *         this class. */

                           ~PetscSession  ();

  /** @brief Sessions can not be copied. */

                            PetscSession  ( const PetscSession& ) = delete;

  /** @brief Sessions can not be assigned. */

  PetscSession&             operator =    ( const PetscSession& ) = delete;

 private:

  static int                count_;   ///< Number of instances.
  static bool               owner_;   ///< True if this class started PETSc.
};

//-----------------------------------------------------------------------
//   class PetscSolver
//-----------------------------------------------------------------------

/**
 * @brief Solves a linear system of equations with a PETSc `KSP` object.
 *
 * The class makes all solvers and preconditioners of PETSc available in Jive.
 * It can be used on one process and on many, as the main solver of a program
 * and as a preconditioner for another Jive solver.
 *
 * @section petsc_use Use
 *
 * Register the class once, for example in the function `mainModule`:
 *
 * @code{.cpp}
 * jive::solver::PetscSolver::declare ();
 * @endcode
 *
 * Then select it in the input file:
 *
 * @code{.unparsed}
 * linsolve.solver =
 * {
 *   type      = "PETSc";
 *   precision = 1.0e-8;
 *   maxIter   = 1000;
 *   options   = "-ksp_type cg -pc_type hypre";
 * };
 * @endcode
 *
 * @section petsc_props Properties
 *
 * | Property       | Default    | Meaning                                     |
 * |:---------------|:-----------|:--------------------------------------------|
 * | `options`      | `""`       | PETSc options, written as on a command line |
 * | `prefix`       | `""`       | prefix for the options of this solver       |
 * | `precision`    | from Jive  | maximum relative norm of the true residual  |
 * | `maxIter`      | from Jive  | maximum number of iterations per solve      |
 * | `updatePolicy` | `"Always"` | when to rebuild the preconditioner          |
 *
 * The last three, and others that are not listed, are handled by the base
 * class. If a program has more than one PetscSolver, give each its own prefix;
 * otherwise they share the same options. The prefix is added to the options
 * automatically.
 *
 * With `updatePolicy = "Always"`, PETSc rebuilds the preconditioner if the
 * matrix has changed, and only then. With `"Auto"` an old preconditioner is
 * kept until the number of iterations has increased by more than 20%. Do not
 * use that with a direct solver.
 *
 * @section petsc_design Design
 *
 * The base class StdIterativeSolver handles the constraints, calculates the
 * true residual and checks the convergence. This class only implements solve_(),
 * which computes a correction for a given residual. If PETSc returns an
 * inaccurate solution, the base class therefore calls solve_() again.
 *
 * Jive does not store the global matrix. Each process has a matrix @f$A_p@f$
 * for its own elements, and the global matrix is
 * @f[ A = \sum_p R_p^T A_p R_p , @f]
 * in which @f$R_p@f$ selects the DOFs of process @f$p@f$. This class makes a
 * PETSc matrix from the local matrices in three steps:
 *
 *  1. initNumbering_() assigns a unique global number to each DOF;
 *  2. initMatrix_() sets up the sparsity pattern;
 *  3. updateValues_() copies the matrix values.
 *
 * Only the last step is repeated if the values have changed but the structure
 * has not, as in a Newton iteration.
 *
 * With constraints, the DOFs satisfy @f$u = C \hat{u} + g@f$. The PETSc matrix
 * is then @f$C^T A C@f$, with a one on the diagonal for each slave DOF.
 *
 * @section petsc_limits Limitations
 *
 *  - Master-slave constraints can not be used with overlapping partitions.
 *  - The master of a constraint can not be a slave itself.
 *  - The matrix must have the extension SparseMatrixExt.
 *  - A distributed matrix requires the MPI driver of Jem.
 *
 * @see PetscSession, StdIterativeSolver
 */

class PetscSolver : public StdIterativeSolver
{
 public:

  JEM_DECLARE_CLASS       ( PetscSolver, StdIterativeSolver );

  /** @name Constants
   *  @{ */

  static const char*        TYPE_NAME;  ///< The solver type, `"PETSc"`.
  static const char*        OPTIONS;    ///< Name of the property `options`.
  static const char*        PREFIX;     ///< Name of the property `prefix`.

  /** @} */

  /**
   * @brief Creates a solver. Normally called by makeNew().
   *
   * No PETSc matrix is made yet; that is done by the first call to start().
   *
   * @param[in] name       the name of the solver; also the name of its
   *                       properties.
   * @param[in] matrix     the matrix, without constraints. It must have the
   *                       extension SparseMatrixExt.
   * @param[in] vspace     the vector space. It must be an
   *                       algebra::MPVectorSpace if the matrix is distributed.
   * @param[in] cons       the constraints, or null if there are none.
   * @param[in] exchanger  exchanges the values of shared DOFs, or null if the
   *                       matrix is not distributed.
   * @param[in] mpx        the object that owns the MPI communicator, or null.
   *                       The solver keeps a reference to it, so that the
   *                       communicator exists as long as the solver.
   * @param[in] comm       the MPI communicator to be used by PETSc.
   *
   * @throws SolverException if a PETSc function fails.
   *
   * @note Collective: all processes in @p comm must create the solver.
   */

                            PetscSolver

    ( const String&           name,
      Ref<AbstractMatrix>     matrix,
      Ref<VectorSpace>        vspace,
      Ref<Constraints>        cons,
      Ref<VectorExchanger>    exchanger,
      Ref<Object>             mpx,
      MPI_Comm                comm );

  /**
   * @brief Prepares the solver and updates the PETSc matrix if necessary.
   *
   * Calls may be nested. Only the first one updates the matrix. Until the
   * matching call to finish(), the matrix must not be changed.
   *
   * @throws SolverException if the matrix or the constraints are not supported,
   *         or if a PETSc function fails.
   *
   * @note Collective: must be called by all processes.
   */

  virtual void              start         ()       override;

  /** @brief Ends the block of code that was started by start(). */

  virtual void              finish        ()       override;

  /**
   * @brief Returns information about the last solve.
   * @param[out] info  receives the solver type, the number of iterations, the
   *                   relative residual and the number of DOFs.
   */

  virtual void              getInfo

    ( const Properties&       info )         const override;

  /**
   * @brief Reads the properties of this solver.
   *
   * If the property `options` or `prefix` is present, the PETSc options are
   * set and the PETSc matrix is made again in the next call to start().
   *
   * @param[in] props  the properties of the program. This function reads the
   *                   part that has the name of this solver.
   *
   * @throws SolverException if PETSc does not accept the options.
   */

  virtual void              configure

    ( const Properties&       props )              override;

  /**
   * @brief Returns the current values of the properties.
   * @param[out] conf  receives the properties, under the name of this solver.
   */

  virtual void              getConfig

    ( const Properties&       conf )         const override;

  /**
   * @brief Creates a solver from a set of parameters; called by SolverFactory.
   *
   * @param[in]  name     the name of the solver.
   * @param[out] conf     the actual properties; not used.
   * @param[in]  props    the properties of the program; not used. The caller
   *                      must call configure() afterwards.
   * @param[in]  params   contains the matrix, the vector space and the
   *                      constraints; see the class SolverParams.
   * @param[in]  globdat  the global data; not used.
   *
   * @return the new solver, or null if the matrix is not supported. That is the
   *         case if the matrix has no extension SparseMatrixExt, or if it is
   *         distributed in an unknown way.
   *
   * @throws jem::IllegalInputException if the matrix is distributed but Jem does
   *         not use its MPI driver.
   */

  static Ref<Solver>        makeNew

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       params,
      const Properties&       globdat );

  /**
   * @brief Gives each DOF a global number, for a PETSc matrix.
   *
   * @param[out] ownedDofs   the local DOFs that are owned by this process.
   * @param[out] globalDofs  the global number of each local DOF. It is zero
   *                         for the DOFs that are left out.
   * @param[out] globalSize  the total number of DOFs that are not left out.
   * @param[in]  vspace      the vector space.
   * @param[in]  exchanger   exchanges the values of shared DOFs, or null if the
   *                         matrix is not distributed.
   * @param[in]  comm        the MPI communicator.
   * @param[in]  skip        if not null, the slave DOFs of these constraints
   *                         are left out.
   * @param[in]  context     the context of error messages.
   *
   * @throws SolverException if a DOF does not have exactly one owner.
   *
   * @note Collective: must be called by all processes.
   */

  static void               numberDofs

    ( IdxVector&              ownedDofs,
      jem::Array<PetscInt>&   globalDofs,
      PetscInt&               globalSize,
      VectorSpace&            vspace,
      VectorExchanger*        exchanger,
      MPI_Comm                comm,
      const Constraints*      skip,
      const String&           context );

  /**
   * @brief Registers the solver type `"PETSc"` in the SolverFactory.
   *
   * Call this function once, before the solver is created.
   */

  static void               declare       ();

 protected:

  /** @brief Destroys the PETSc objects. */

  virtual                  ~PetscSolver   ();

  /**
   * @brief Marks the preconditioner as out of date.
   *
   * Called by the base class, depending on the property `updatePolicy`.
   */

  virtual void              updatePrecon_ ()       override;

  /**
   * @brief Computes an approximate solution of @f$A\,x = r@f$ with PETSc.
   *
   * Called by the base class with the current residual as right-hand side. The
   * constraints have already been applied.
   *
   * @param[in,out] iiter   the number of iterations in this solve so far; it is
   *                        increased by the iterations that PETSc used, and by
   *                        at least one.
   * @param[in,out] error   the relative norm of @p rhs. The value is used to
   *                        determine the tolerance for PETSc; it is not changed.
   * @param[in]     rscale  one divided by the norm of the original right-hand
   *                        side; not used.
   * @param[out]    lhs     the solution @f$x@f$, with the right values for all
   *                        local DOFs, including the shared ones.
   * @param[in]     rhs     the residual @f$r@f$.
   *
   * @throws IterativeSolverException if PETSc reports that it diverged. Reaching
   *         the maximum number of iterations is not an error here, because the
   *         base class checks that.
   */

  virtual void              solve_

    ( idx_t&                  iiter,
      double&                 error,
      double                  rscale,
      const Vector&           lhs,
      const Vector&           rhs )                override;

 private:

  /** @name Functions that set up the PETSc objects
   *  All of these are collective.
   *  @{ */

  /**
   * @brief Finds the DOFs that are owned by this process and numbers all DOFs.
   *
   * Sets #ownedDofs_, #globalDofs_ and #globalSize_.
   *
   * @throws SolverException if a DOF does not have exactly one owner.
   */

  void                      initNumbering_  ();

  /**
   * @brief Creates the PETSc matrix and vectors, and sets the sparsity pattern.
   *
   * Requires initNumbering_(). The values are set by updateValues_().
   *
   * @param[in] sm  the local matrix of this process.
   *
   * @throws SolverException if the constraints are not supported; see the
   *         limitations in the description of this class.
   */

  void                      initMatrix_     ( const SparseMatrix& sm );

  /**
   * @brief Determines the block size of the matrix.
   *
   * @return the number of DOFs per node if, on all processes, the owned DOFs are
   *         numbered node by node and all nodes have the same DOF types in the
   *         same order. Otherwise one.
   */

  PetscInt                  getBlockSize_   () const;

  /**
   * @brief Tells the preconditioner `bddc` which DOFs have the same type.
   *
   * Has no effect if there is one DOF type, or with other preconditioners.
   */

  void                      setFields_      ();

  /**
   * @brief Passes the rigid body modes to PETSc.
   *
   * Does this only if the nodes have two or three coordinates and the same
   * number of DOFs, because then the DOFs can be displacements. The modes help
   * multigrid methods and `bddc`. They do not affect the solution, also if the
   * DOFs are not displacements.
   *
   * @param[in] blockSize  the value returned by getBlockSize_().
   *
   * @note The DOF types must have been added in the order x, y, z.
   */

  void                      setRigidBodyModes_ ( PetscInt blockSize );

  /**
   * @brief Copies the matrix values to PETSc.
   * @param[in] sm  the local matrix, with the same structure as in the last
   *                call to initMatrix_().
   */

  void                      updateValues_   ( const SparseMatrix& sm );

  /** @brief Updates everything that is out of date according to #events_. */

  void                      update_         ();

  /** @brief Destroys the PETSc matrix and vectors. The solver itself is kept. */

  void                      destroy_        ();

  /** @brief Passes the properties `options` and `prefix` to PETSc. */

  void                      applyOptions_   ();

  /** @} */

  /** @name Event handlers
   *  @{ */

  /** @brief Called if the values of the matrix have changed. */

  void                      valuesChanged_  ();

  /** @brief Called if the structure of the matrix or the constraints have
   *         changed. */

  void                      structChanged_  ();

  /**
   * @brief Records changes, to be handled by the next call to start().
   * @param[in] events  a combination of #NEW_VALUES_ and #NEW_STRUCT_.
   * @throws jem::IllegalOperationException if called between start() and
   *         finish().
   */

  void                      setEvents_      ( int events );

  /** @} */

 private:

  static const int          NEW_VALUES_;  ///< Flag: new matrix values.
  static const int          NEW_STRUCT_;  ///< Flag: new matrix structure.

  // The order of the next three members is important. Members are destroyed in
  // reverse order, so PETSc is stopped while the communicator still exists.

  Ref<Object>               mpx_;         ///< Owner of the communicator, or null.
  MPI_Comm                  comm_;        ///< Communicator used by PETSc.
  PetscSession              session_;     ///< Keeps PETSc active.

  Ref<Constraints>          cons_;        ///< The constraints, or null.
  Ref<VectorExchanger>      exchanger_;   ///< Null if not distributed.

  IdxVector                 ownedDofs_;   ///< Local numbers of the owned DOFs.
  jem::Array<PetscInt>      globalDofs_;  ///< Global number of each local DOF.
  PetscInt                  globalSize_;  ///< Total number of DOFs.

  /// @name Matrix in coordinate (COO) format
  /// Entry `i` has the value `cooScale_[i] * values[cooSource_[i]]`, in which
  /// `values` are the values of the local Jive matrix.
  /// @{

  IdxVector                 cooSource_;   ///< Index of the Jive value; -1 means one.
  Vector                    cooScale_;    ///< Scale factor of the value.
  jem::Array<PetscScalar>   cooValues_;   ///< Work array with the result.

  /// @}

  Mat                       mat_;         ///< The PETSc matrix.
  Vec                       x_;           ///< Solution; owned DOFs only.
  Vec                       b_;           ///< Right-hand side; owned DOFs only.
  KSP                       ksp_;         ///< The PETSc solver.

  String                    options_;     ///< Value of the property `options`.
  String                    prefix_;      ///< Value of the property `prefix`.

  int                       events_;      ///< Changes since the last update.
  int                       depth_;       ///< Number of active calls to start().
  bool                      newPrecon_;   ///< Rebuild the preconditioner?
};

JIVE_END_PACKAGE( solver )

#endif
