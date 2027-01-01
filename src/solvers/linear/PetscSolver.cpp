/**
 * @file    PetscSolver.cpp
 * @brief   Implements the class jive::solver::PetscSolver.
 *
 * The comments in this file describe how the functions work. See PetscSolver.h
 * for what they do and how to use them.
 *
 * Terms that are used in this file:
 *
 *  - *local DOF*: a DOF on this process, with a number that is only valid on this
 *    process. Processes that share a node all have its DOFs.
 *  - *owned DOF*: a local DOF for which this process is responsible. Each DOF is
 *    owned by exactly one process.
 *  - *global number*: the number of a DOF in the PETSc matrix. The global numbers
 *    of the DOFs that are owned by a process are consecutive.
 *  - *slave DOF*: a DOF with a value that is given by a constraint, either as a
 *    constant or as a linear combination of *master DOFs*.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  The parts that follow the iterative solvers of Jive 3.0 (see
 *  StdIterativeSolver) are Copyright (C) 2019 DRG, LGPL version 2.1 or 3.
 *
 *  Updates (when, what and who)
 *     - [19 December 2026] Ported from jemjive-petsc. (RB)
 */

#if defined(WITH_PETSC)

#include <cmath>
#include <cstdlib>
#include <vector>

#include <jem/base/Array.h>
#include <jem/base/ClassTemplate.h>
#include <jem/base/CString.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/IllegalOperationException.h>
#include <jem/base/System.h>
#include <jem/base/array/utilities.h>
#include <jem/mp/MPIContext.h>
#include <jem/mp/utilities.h>
#include <jem/util/Event.h>
#include <jem/util/Properties.h>
#include <jive/util/Constraints.h>
#include <jive/util/DofSpace.h>
#include <jive/util/PointSet.h>
#include <jive/mp/ItemMask.h>
#include <jive/mp/VectorExchanger.h>
#include <jive/algebra/ConstrainedMatrix.h>
#include <jive/algebra/MPMatrixExtension.h>
#include <jive/algebra/MPVectorSpace.h>
#include <jive/algebra/SparseMatrixExtension.h>
#include <jive/solver/IterativeSolverException.h>
#include <jive/solver/Names.h>
#include <jive/solver/SolverFactory.h>
#include <jive/solver/SolverInfo.h>

#include "solvers/linear/PetscSolver.h"

JEM_DEFINE_CLASS( jive::solver::PetscSolver );

JIVE_BEGIN_PACKAGE( solver )

using jem::dynamicCast;
using jem::newInstance;
using jive::algebra::MPVectorSpace;
using jive::mp::EXCHANGE;

//-----------------------------------------------------------------------
//   check: turn a PETSc error code into a Jem exception
//-----------------------------------------------------------------------

/**
 * @brief Throws an exception if a PETSc function has failed.
 *
 * PETSc prints its own, more detailed, error message before this function is
 * called.
 *
 * @param[in] err    the value returned by the PETSc function.
 * @param[in] where  the name of the calling function.
 *
 * @throws SolverException if @p err is not zero.
 */

static void check ( PetscErrorCode err, const char* where )
{
  if ( err )
  {
    const char*  text = nullptr;

    PetscErrorMessage ( err, &text, nullptr );

    throw SolverException ( where, text ? text : "PETSc error" );
  }
}

/**
 * @brief Calls a PETSc or MPI function and throws an exception if it fails.
 *
 * Use this for all PETSc calls, except in destructors, which must not throw.
 */

#define CHECK( call )  check ( call, JEM_FUNC )

//=======================================================================
//   class PetscSession
//=======================================================================

/**
 * @brief Stops MPI at the exit of a program in which PetscSession started it.
 */

static void finalizeMPI ()
{
  int  done = 0;

  MPI_Finalized ( &done );

  if ( ! done )
  {
    MPI_Finalize ();
  }
}

int   PetscSession::count_ = 0;
bool  PetscSession::owner_ = false;

/**
 * @par Implementation
 * The function checks first if PETSc is active already, so that a program can also
 * start PETSc itself. In that case this class does not stop it either.
 *
 * In a serial run (`Application::exec`) Jem does not start MPI. If PETSc would do
 * that, `PetscFinalize` would also stop MPI, after which neither can be started
 * again and no new solver could be created. This class therefore starts MPI
 * itself, and stops it when the program exits.
 *
 * PETSc normally installs its own signal handler. That is removed, because Jive
 * applications handle signals such as Ctrl-C themselves.
 */

PetscSession::PetscSession ()
{
  if ( count_ == 0 )
  {
    PetscBool  active;

    CHECK( PetscInitialized( &active ) );

    if ( ! active )
    {
      int  mpiActive = 0;

      CHECK( MPI_Initialized( &mpiActive ) );

      if ( ! mpiActive )
      {
        CHECK( MPI_Init( nullptr, nullptr ) );

        std::atexit ( finalizeMPI );
      }

      CHECK( PetscInitializeNoArguments() );

      // Leave signals and floating point traps to the application.
      CHECK( PetscPopSignalHandler() );

      owner_ = true;
    }
  }

  count_++;
}

/**
 * @par Implementation
 * Errors are ignored, because a destructor must not throw an exception.
 */

PetscSession::~PetscSession ()
{
  if ( --count_ == 0 && owner_ )
  {
    (void) PetscFinalize ();

    owner_ = false;
  }
}

//=======================================================================
//   class PetscSolver
//=======================================================================

const char*  PetscSolver::TYPE_NAME   = "PETSc";
const char*  PetscSolver::OPTIONS     = "options";
const char*  PetscSolver::PREFIX      = "prefix";
const int    PetscSolver::NEW_VALUES_ = 1 << 0;
const int    PetscSolver::NEW_STRUCT_ = 1 << 1;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * All event flags are set initially, so that the first call to start() makes the
 * matrix.
 */

PetscSolver::PetscSolver

  ( const String&         name,
    Ref<AbstractMatrix>   matrix,
    Ref<VectorSpace>      vspace,
    Ref<Constraints>      cons,
    Ref<VectorExchanger>  exchanger,
    Ref<Object>           mpx,
    MPI_Comm              comm ) :

    Super       ( name, matrix, vspace, cons ),
    mpx_        ( mpx       ),
    comm_       ( comm      ),
    cons_       ( cons      ),
    exchanger_  ( exchanger ),
    globalSize_ ( 0         ),
    mat_        ( nullptr   ),
    x_          ( nullptr   ),
    b_          ( nullptr   ),
    ksp_        ( nullptr   ),
    events_     ( ~0x0      ),
    depth_      ( 0         ),
    newPrecon_  ( true      )
{
  // PETSc only rebuilds a preconditioner if the matrix has been changed,
  // so "Always" is a safe default, also for direct solvers. The policy is
  // set through a Properties object because Jive 3.0 declares the function
  // setUpdatePolicy but does not define it.

  Properties  defaults;

  defaults.makeProps ( myName_ ).set ( PropNames::UPDATE_POLICY,
                                       UPDATE_POLICIES[ALWAYS_UPDATE] );
  Super::configure   ( defaults );

  CHECK( KSPCreate( comm_, &ksp_ ) );

  // Here, matrix_ is the constrained matrix if there are constraints. It
  // passes on the events of the inner matrix and of the constraints.

  connect ( matrix_->newValuesEvent, this, & Self::valuesChanged_ );
  connect ( matrix_->newStructEvent, this, & Self::structChanged_ );
}

/**
 * @par Implementation
 * The matrix and vectors are destroyed first. After the body of the destructor the
 * members are destroyed, and #session_ stops PETSc if this was the last solver.
 */

PetscSolver::~PetscSolver ()
{
  destroy_ ();

  (void) KSPDestroy ( &ksp_ );
}

//-----------------------------------------------------------------------
//   start & finish
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * Setting up and filling the PETSc matrix are collective operations, so either all
 * processes must do it or none. A change may have been noticed on some processes
 * only. The event flags of all processes are therefore combined.
 */

void PetscSolver::start ()
{
  Super::start ();

  if ( depth_ == 0 )
  {
    matrix_->resetEvents ();

    // Assembly is collective: all processes must take the same branch,
    // even if the matrix has been changed on only some of them.

    int  events = events_;

    CHECK( MPIU_Allreduce( &events, &events_, 1,
                           MPI_INT, MPI_BOR, comm_ ) );

    if ( events_ )
    {
      update_ ();
    }
  }

  depth_++;
}

/**
 * @par Implementation
 * The counter is not decreased below zero, so that a call without a matching start()
 * does no harm. The PETSc matrix is kept for the next solve.
 */

void PetscSolver::finish ()
{
  if ( depth_ > 0 )
  {
    depth_--;
  }

  Super::finish ();
}

//-----------------------------------------------------------------------
//   getInfo, configure & getConfig
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The base class sets everything except the name of the solver type.
 */

void PetscSolver::getInfo ( const Properties& info ) const
{
  Super::getInfo ( info );

  info.set ( SolverInfo::TYPE_NAME, TYPE_NAME );
}

/**
 * @par Implementation
 * Both properties are read before the options are applied, because the prefix is
 * needed for that. The result of the first call to `find` is stored in a variable,
 * so that the second call is always made.
 */

void PetscSolver::configure ( const Properties& props )
{
  Super::configure ( props );

  if ( props.contains( myName_ ) )
  {
    Properties  myProps = props.findProps ( myName_ );

    bool  found = myProps.find ( prefix_, PREFIX );

    if ( myProps.find( options_, OPTIONS ) || found )
    {
      applyOptions_ ();
    }
  }
}

/**
 * @par Implementation
 * The options are returned as they were given, without the prefix that applyOptions_()
 * adds to them.
 */

void PetscSolver::getConfig ( const Properties& conf ) const
{
  Properties  myConf = conf.makeProps ( myName_ );

  Super::getConfig ( conf );

  myConf.set ( PREFIX,  prefix_  );
  myConf.set ( OPTIONS, options_ );
}

/**
 * @par Implementation
 * The options are added to the global options database of PETSc. They are read from
 * there in initMatrix_(), when the matrix and the solver are created.
 *
 * Options that were set earlier remain in the database, unless they are set
 * again.
 */

void PetscSolver::applyOptions_ ()
{
  const jem::CString  prefix  = jem::makeCString ( prefix_  );
  const jem::CString  options = jem::makeCString ( options_ );

  // PetscOptionsPrefixPush prepends the prefix to all inserted options. It
  // does not accept an empty prefix.

  const bool  hasPrefix = (prefix_.size() > 0);

  if ( hasPrefix )
  {
    CHECK( PetscOptionsPrefixPush ( nullptr, prefix.addr() ) );
  }

  CHECK( PetscOptionsInsertString ( nullptr, options.addr() ) );

  if ( hasPrefix )
  {
    CHECK( PetscOptionsPrefixPop  ( nullptr ) );
  }

  // The options may select another matrix type, so start from scratch.

  setEvents_ ( NEW_STRUCT_ );
}

//-----------------------------------------------------------------------
//   makeNew & declare
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * A distributed matrix is recognised by its extension MPMatrixExt, which gives
 * access to the exchanger, and through that to the MPI communicator. A matrix that
 * is not distributed gets the communicator `MPI_COMM_SELF`. This also makes it
 * possible to use this solver within one process of a parallel run.
 *
 * The exchange mode `SCATTER` in combination with overlap is used for matrices that
 * are the sum of all local matrices including the overlap. Those are not supported,
 * because initMatrix_() assumes that the rows of the owned DOFs are complete.
 */

Ref<Solver> PetscSolver::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  params,
    const Properties&  globdat )

{
  using jem::mp::MPIContext;

  Ref<AbstractMatrix>   matrix;
  Ref<VectorSpace>      vspace;
  Ref<Constraints>      cons;
  Ref<VectorExchanger>  exchanger;
  Ref<MPIContext>       mpx;
  MPI_Comm              comm = MPI_COMM_SELF;

  if ( ! Super::decodeParams( matrix, vspace, cons, params ) ||
       ! matrix->hasExtension<SparseMatrixExt>() )
  {
    return nullptr;
  }

  if ( matrix->isDistributed() )
  {
    MPMatrixExt*  mpExt = matrix->getExtension<MPMatrixExt> ();

    if ( ! mpExt || ! dynamicCast<MPVectorSpace*>( vspace ) )
    {
      return nullptr;
    }

    exchanger = mpExt->getExchanger ();

    if ( exchanger->hasOverlap() &&
         mpExt->getExchangeMode() != EXCHANGE )
    {
      return nullptr;
    }

    mpx = dynamicCast<MPIContext> (
      Ref<jem::mp::Context> ( exchanger->getMPContext() )
    );

    if ( ! mpx )
    {
      throw jem::IllegalInputException (
        name, "PETSc requires the MPI driver (use `-md mpi\')"
      );
    }

    comm = mpx->getComm ();
  }

  return newInstance<Self> ( name, matrix, vspace, cons,
                             exchanger, mpx, comm );
}

/**
 * @par Implementation
 * The solver is registered under two names: the short name #TYPE_NAME and the name of
 * the class. The other solvers of Jive do the same.
 */

void PetscSolver::declare ()
{
  SolverFactory::declare ( TYPE_NAME,  & makeNew );
  SolverFactory::declare ( CLASS_NAME, & makeNew );
}

//-----------------------------------------------------------------------
//   updatePrecon_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The preconditioner is rebuilt by PETSc itself in the next call to solve_().
 */

void PetscSolver::updatePrecon_ ()
{
  newPrecon_ = true;
}

//-----------------------------------------------------------------------
//   solve_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The function has three steps:
 *
 *  1. copy the owned part of the right-hand side to a PETSc vector;
 *  2. solve the system of equations;
 *  3. copy the solution back, and get the values of the other DOFs from their
 *     owners.
 *
 * The base class requires that the norm of the true residual is reduced by a factor
 * `precision / error`. PETSc gets a slightly smaller value. This avoids a second
 * call to this function if PETSc just reaches the tolerance. Many PETSc methods
 * check the norm of the preconditioned residual, so a second call may still be
 * necessary.
 */

void PetscSolver::solve_

  ( idx_t&         iiter,
    double&        error,
    double         rscale,
    const Vector&  lhs,
    const Vector&  rhs )

{
  const idx_t         ownedCount = ownedDofs_.size ();

  PetscScalar*        bv;
  const PetscScalar*  xv;
  KSPConvergedReason  reason;
  PetscInt            iterCount;

  // Copy the owned part of the right-hand side to PETSc.

  CHECK( VecGetArrayWrite( b_, &bv ) );

  for ( idx_t i = 0; i < ownedCount; i++ )
  {
    bv[i] = rhs[ownedDofs_[i]];
  }

  CHECK( VecRestoreArrayWrite( b_, &bv ) );

  // Solve.

  CHECK( KSPSetReusePreconditioner( ksp_, newPrecon_ ? PETSC_FALSE
                                                     : PETSC_TRUE ) );
  CHECK( KSPSetTolerances( ksp_, 0.95 * precision_ / error,
                           PETSC_DEFAULT, PETSC_DEFAULT,
                           (PetscInt) (maxIter_ - iiter) ) );
  CHECK( KSPSolve              ( ksp_, b_, x_ ) );
  CHECK( KSPGetConvergedReason ( ksp_, &reason ) );
  CHECK( KSPGetIterationNumber ( ksp_, &iterCount ) );

  newPrecon_ = false;
  iiter     += jem::max ( (idx_t) iterCount, 1_idx );

  // Copy the owned part of the solution back and get the rest from the
  // neighbors. This works with and without overlap, because the DOFs that
  // are not owned have been set to zero.

  lhs = 0.0;

  CHECK( VecGetArrayRead( x_, &xv ) );

  for ( idx_t i = 0; i < ownedCount; i++ )
  {
    lhs[ownedDofs_[i]] = PetscRealPart ( xv[i] );
  }

  CHECK( VecRestoreArrayRead( x_, &xv ) );

  if ( exchanger_ )
  {
    exchanger_->exchange ( lhs );
  }

  if ( reason < 0 && reason != KSP_DIVERGED_ITS )
  {
    const char*  text = nullptr;

    CHECK( KSPGetConvergedReasonString( ksp_, &text ) );

    throw IterativeSolverException (
      getContext (),
      String::format ( "PETSc solver failed: %s", text ),
      iiter, error
    );
  }
}

//-----------------------------------------------------------------------
//   numberDofs & initNumbering_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * Jive stores the owner of each node in an ItemMask. This process owns a DOF if it
 * owns the node. If there is no mask, it owns all DOFs.
 *
 * PETSc requires that the global numbers on a process are consecutive. The first
 * number is the total number of DOFs that are owned by the processes with a lower
 * rank, which is calculated with `MPI_Exscan`.
 *
 * The VectorExchanger is then used to obtain the global numbers of the DOFs that
 * are owned by other processes. Before the exchange, these have the value zero. Both
 * types of exchange give the correct result:
 *
 *  - without overlap, the values of all processes are added. Only the owner has a
 *    value that is not zero;
 *  - with overlap, the value of the owner replaces the other values.
 *
 * The same exchange is first done with ones instead of numbers. If the result is not
 * one for all DOFs, some DOF has no owner or more than one.
 */

void PetscSolver::numberDofs

  ( IdxVector&              ownedDofs,
    jem::Array<PetscInt>&   globalDofs,
    PetscInt&               globalSize,
    VectorSpace&            vspace,
    VectorExchanger*        exchanger,
    MPI_Comm                comm,
    const Constraints*      skip,
    const String&           context )

{
  DofSpace*    dofs     = vspace.getDofSpace ();
  const idx_t  dofCount = dofs->dofCount ();

  BoolVector   owned  ( dofCount );
  Vector       number ( dofCount );
  PetscInt     first, count;
  idx_t        i, k;

  owned = true;

  if ( exchanger )
  {
    MPVectorSpace*  mpSpace = dynamic_cast<MPVectorSpace*> ( &vspace );
    mp::ItemMask*   mask    = mpSpace->getItemMask ();

    for ( i = 0; i < dofCount; i++ )
    {
      idx_t  iitem, itype;

      dofs->decodeDofIndex ( iitem, itype, i );

      owned[i] = ( ! mask || mask->getValue( iitem ) );
    }

    // Each DOF must have one owner, also if it is shared by more than two
    // processes. This also checks the exchange borders.

    for ( i = 0; i < dofCount; i++ )
    {
      number[i] = owned[i] ? 1.0 : 0.0;
    }

    exchanger->exchange ( number );

    int  bad = 0;

    for ( i = 0; i < dofCount; i++ )
    {
      if ( std::fabs( number[i] - 1.0 ) > 0.1 )
      {
        bad = 1;
      }
    }

    if ( jem::mp::allmax( *exchanger->getMPContext(), bad ) )
    {
      throw SolverException (
        context, "item mask and exchange borders do not match"
      );
    }
  }

  // Leave out the slave DOFs, if required

  if ( skip )
  {
    for ( i = 0; i < dofCount; i++ )
    {
      owned[i] = owned[i] && ! skip->isSlaveDof ( i );
    }
  }

  ownedDofs .resize ( jem::count( owned ) );
  globalDofs.resize ( dofCount );

  count = (PetscInt) ownedDofs.size ();
  first = 0;

  CHECK( MPI_Exscan   ( &count, &first, 1, MPIU_INT, MPI_SUM, comm ) );
  CHECK( MPI_Allreduce( &count, &globalSize, 1,
                        MPIU_INT, MPI_SUM, comm ) );

  for ( i = k = 0; i < dofCount; i++ )
  {
    number[i] = 0.0;

    if ( owned[i] )
    {
      number[i]       = (double) (first + k);
      ownedDofs[k++] = i;
    }
  }

  // Obtain the global numbers of the other DOFs from their owners. A
  // double can represent all integers up to 2^53.

  if ( exchanger )
  {
    exchanger->exchange ( number );
  }

  for ( i = 0; i < dofCount; i++ )
  {
    globalDofs[i] = (PetscInt) std::llround ( number[i] );
  }
}

/**
 * @par Implementation
 * See numberDofs().
 */

void PetscSolver::initNumbering_ ()
{
  numberDofs ( ownedDofs_, globalDofs_, globalSize_, *vspace_,
               exchanger_.get(), comm_, nullptr, getContext() );
}

//-----------------------------------------------------------------------
//   initMatrix_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The function translates the local CSR matrix and the constraints into a list of
 * entries in coordinate (COO) format. PETSc adds entries with the same row and
 * column, also if they come from different processes. This adds the contributions of
 * the processes to the rows of shared DOFs.
 *
 * The constraints are included by expanding each DOF @f$i@f$ into pairs
 * @f$(p, c)@f$, which mean @f$u_i = \sum c\,u_p@f$:
 *
 *  - a normal DOF gives one pair, @f$(i, 1)@f$;
 *  - a slave DOF with masters gives one pair for each master;
 *  - a slave DOF with a prescribed value gives no pairs.
 *
 * A matrix entry @f$a_{ij}@f$ is added to row @f$p@f$ and column @f$q@f$ with the
 * factor @f$c_p\,c_q@f$, for all pairs of @f$i@f$ and @f$j@f$. The result is the
 * matrix @f$C^T A C@f$ that is applied by ConstrainedMatrix::matmul. Constant terms in
 * the constraints only affect the right-hand side, which is handled by the base
 * class.
 *
 * For each entry, #cooSource_ and #cooScale_ store where its value comes from, so
 * that updateValues_() does not have to look at the structure again.
 */

void PetscSolver::initMatrix_ ( const SparseMatrix& sm )
{
  const idx_t      dofCount = sm.size (0);
  const bool       overlap  = exchanger_ && exchanger_->hasOverlap ();
  const IdxVector  offsets  = sm.getRowOffsets    ();
  const IdxVector  indices  = sm.getColumnIndices ();

  IdxVector              xoffsets ( dofCount + 1 );
  std::vector<idx_t>     xdofs;
  std::vector<double>    xcoeffs;
  std::vector<PetscInt>  irows;
  std::vector<PetscInt>  jcols;
  std::vector<idx_t>     source;
  std::vector<double>    scale;
  BoolVector             owned ( dofCount );
  idx_t                  i, k;

  owned = false;

  for ( i = 0; i < ownedDofs_.size(); i++ )
  {
    owned[ownedDofs_[i]] = true;
  }

  // Set up the expansion of each DOF.

  for ( i = 0; i < dofCount; i++ )
  {
    xoffsets[i] = (idx_t) xdofs.size ();

    if ( ! cons_ || ! cons_->isSlaveDof( i ) )
    {
      xdofs  .push_back ( i   );
      xcoeffs.push_back ( 1.0 );

      continue;
    }

    const idx_t  n = cons_->masterDofCount ( i );

    if ( n == 0 )
    {
      continue;
    }

    if ( overlap )
    {
      throw SolverException (
        getContext (),
        "master-slave constraints are not supported in combination "
        "with overlapping partitions"
      );
    }

    IdxVector  jdofs  ( n );
    Vector     coeffs ( n );
    double     rval;

    cons_->getConstraint ( rval, jdofs, coeffs, i );

    for ( k = 0; k < n; k++ )
    {
      if ( cons_->isSlaveDof( jdofs[k] ) )
      {
        throw SolverException (
          getContext (), "chained constraints are not supported"
        );
      }

      xdofs  .push_back ( jdofs [k] );
      xcoeffs.push_back ( coeffs[k] );
    }
  }

  xoffsets[dofCount] = (idx_t) xdofs.size ();

  // Expand the matrix entries. Without overlap, all processes contribute
  // to the shared rows. With overlap, the owner has the complete row.

  for ( i = 0; i < dofCount; i++ )
  {
    if ( overlap && ! owned[i] )
    {
      continue;
    }

    for ( k = offsets[i]; k < offsets[i + 1]; k++ )
    {
      const idx_t  j = indices[k];

      for ( idx_t p = xoffsets[i]; p < xoffsets[i + 1]; p++ )
      {
        for ( idx_t q = xoffsets[j]; q < xoffsets[j + 1]; q++ )
        {
          irows .push_back ( globalDofs_[xdofs[(size_t) p]] );
          jcols .push_back ( globalDofs_[xdofs[(size_t) q]] );
          source.push_back ( k );
          scale .push_back ( xcoeffs[(size_t) p] *
                             xcoeffs[(size_t) q] );
        }
      }
    }
  }

  // Put a one on the diagonal of the slave DOFs. Other owned DOFs get an
  // explicit zero, because some preconditioners need a full diagonal.

  for ( i = 0; i < dofCount; i++ )
  {
    if ( owned[i] )
    {
      const bool  slave = cons_ && cons_->isSlaveDof ( i );

      irows .push_back ( globalDofs_[i] );
      jcols .push_back ( globalDofs_[i] );
      source.push_back ( -1 );
      scale .push_back ( slave ? 1.0 : 0.0 );
    }
  }

  const idx_t  cooSize = (idx_t) source.size ();

  cooSource_.resize ( cooSize );
  cooScale_ .resize ( cooSize );
  cooValues_.resize ( cooSize );

  for ( k = 0; k < cooSize; k++ )
  {
    cooSource_[k] = source[(size_t) k];
    cooScale_ [k] = scale [(size_t) k];
  }

  // Create the PETSc objects.

  const PetscInt      n         = (PetscInt) ownedDofs_.size ();
  const PetscInt      blockSize = getBlockSize_ ();
  const jem::CString  prefix    = jem::makeCString ( prefix_ );

  ISLocalToGlobalMapping  dofMap;

  // The map from local to global DOFs is required by the matrix type "is",
  // which stores one unassembled matrix per process, like Jive does.

  CHECK( ISLocalToGlobalMappingCreate ( comm_, 1, (PetscInt) dofCount,
                                        globalDofs_.addr(),
                                        PETSC_COPY_VALUES, &dofMap ) );

  CHECK( MatCreate                ( comm_, &mat_ ) );
  CHECK( MatSetSizes              ( mat_, n, n,
                                    globalSize_, globalSize_ ) );
  CHECK( MatSetOptionsPrefix      ( mat_, prefix.addr() ) );
  CHECK( MatSetBlockSize          ( mat_, blockSize ) );
  CHECK( MatSetType               ( mat_, MATAIJ ) );
  CHECK( MatSetFromOptions        ( mat_ ) );
  CHECK( MatSetLocalToGlobalMapping ( mat_, dofMap, dofMap ) );
  CHECK( ISLocalToGlobalMappingDestroy ( &dofMap ) );
  CHECK( MatSetPreallocationCOO   ( mat_, (PetscCount) cooSize,
                                    irows.data(), jcols.data() ) );
  CHECK( MatSetOption             ( mat_, MAT_SYMMETRIC,
                                    matrix_->isSymmetric() ?
                                    PETSC_TRUE : PETSC_FALSE ) );
  CHECK( MatCreateVecs            ( mat_, &x_, &b_ ) );
  CHECK( KSPSetOptionsPrefix      ( ksp_, prefix.addr() ) );
  CHECK( KSPSetOperators          ( ksp_, mat_, mat_ ) );
  CHECK( KSPSetInitialGuessNonzero( ksp_, PETSC_FALSE ) );
  CHECK( KSPSetFromOptions        ( ksp_ ) );

  setFields_         ();
  setRigidBodyModes_ ( blockSize );
}

//-----------------------------------------------------------------------
//   getBlockSize_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * Each owned DOF is compared with the first DOF of its block: both must belong to
 * the same node, and the type of the DOF must be equal to its position in the
 * block. All processes must use the same block size, so the results are combined.
 */

PetscInt PetscSolver::getBlockSize_ () const
{
  DofSpace*    dofs      = vspace_->getDofSpace ();
  const idx_t  typeCount = dofs->typeCount  ();
  const idx_t  n         = ownedDofs_.size  ();
  int          blocked   = (typeCount > 0 && n % typeCount == 0);
  int          result    = 0;

  for ( idx_t i = 0; i < n && blocked; i++ )
  {
    idx_t  iitem, jitem, itype;

    dofs->decodeDofIndex ( jitem, itype,
                           ownedDofs_[i - i % typeCount] );
    dofs->decodeDofIndex ( iitem, itype, ownedDofs_[i] );

    blocked = (iitem == jitem && itype == i % typeCount);
  }

  CHECK( MPIU_Allreduce( &blocked, &result, 1, MPI_INT, MPI_MIN, comm_ ) );

  return result ? (PetscInt) typeCount : 1;
}

//-----------------------------------------------------------------------
//   setRigidBodyModes_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * PETSc computes the modes from a vector with the coordinates of the nodes. This
 * vector has the same layout as the solution, with the x-coordinate of a node at the
 * position of its first DOF, and so on.
 *
 * The modes are added as *near* null space. The matrix is not singular itself,
 * because of the constraints.
 */

void PetscSolver::setRigidBodyModes_ ( PetscInt blockSize )
{
  DofSpace*        dofs   = vspace_->getDofSpace ();
  util::PointSet*  points =

    dynamic_cast<util::PointSet*> ( dofs->getItems() );

  if ( ! points || points->rank() < 2 || points->rank() != blockSize )
  {
    return;
  }

  const idx_t   n = ownedDofs_.size ();

  Vector        coords ( points->rank() );
  Vec           xvec;
  PetscScalar*  xv;
  MatNullSpace  modes;

  CHECK( MatCreateVecs    ( mat_, &xvec, nullptr ) );
  CHECK( VecSetBlockSize  ( xvec, blockSize ) );
  CHECK( VecGetArrayWrite ( xvec, &xv ) );

  for ( idx_t i = 0; i < n; i++ )
  {
    idx_t  iitem, itype;

    dofs  ->decodeDofIndex ( iitem,  itype, ownedDofs_[i] );
    points->getPointCoords ( coords, iitem );

    xv[i] = coords[itype];
  }

  CHECK( VecRestoreArrayWrite        ( xvec, &xv ) );
  CHECK( MatNullSpaceCreateRigidBody ( xvec, &modes ) );
  CHECK( MatSetNearNullSpace         ( mat_, modes ) );
  CHECK( MatNullSpaceDestroy         ( &modes ) );
  CHECK( VecDestroy                  ( &xvec ) );
}

//-----------------------------------------------------------------------
//   setFields_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The function makes one index set per DOF type, with local DOF numbers. The PETSc
 * function `PCBDDCSetDofsSplittingLocal` does nothing if the preconditioner has
 * another type than `bddc`.
 *
 * Without this information, `bddc` may use too few coarse DOFs for problems with more
 * than one DOF type. Its local problems are then singular.
 */

void PetscSolver::setFields_ ()
{
  DofSpace*        dofs      = vspace_->getDofSpace ();
  const idx_t      dofCount  = dofs->dofCount  ();
  const idx_t      typeCount = dofs->typeCount ();

  std::vector< std::vector<PetscInt> >  fields ( (size_t) typeCount );
  std::vector<IS>                       sets   ( (size_t) typeCount );
  PC                                    pc;

  if ( typeCount < 2 )
  {
    return;
  }

  for ( idx_t i = 0; i < dofCount; i++ )
  {
    idx_t  iitem, itype;

    dofs->decodeDofIndex ( iitem, itype, i );

    fields[(size_t) itype].push_back ( (PetscInt) i );
  }

  for ( size_t j = 0; j < sets.size(); j++ )
  {
    CHECK( ISCreateGeneral ( comm_, (PetscInt) fields[j].size(),
                             fields[j].data(), PETSC_COPY_VALUES,
                             &sets[j] ) );
  }

  CHECK( KSPGetPC                    ( ksp_, &pc ) );
  CHECK( PCBDDCSetDofsSplittingLocal ( pc, (PetscInt) typeCount,
                                       sets.data() ) );

  for ( size_t j = 0; j < sets.size(); j++ )
  {
    CHECK( ISDestroy ( &sets[j] ) );
  }
}

//-----------------------------------------------------------------------
//   updateValues_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The entries with a source of -1 are the diagonal entries that were added by
 * initMatrix_(). `INSERT_VALUES` replaces the old values of the matrix; entries with
 * the same row and column in the list are still added.
 */

void PetscSolver::updateValues_ ( const SparseMatrix& sm )
{
  const Vector  values = sm.getValues ();
  const idx_t   n      = cooSource_.size ();

  for ( idx_t i = 0; i < n; i++ )
  {
    const idx_t  k = cooSource_[i];

    cooValues_[i] = cooScale_[i] * (k < 0 ? 1.0 : values[k]);
  }

  CHECK( MatSetValuesCOO( mat_, cooValues_.addr(), INSERT_VALUES ) );
}

//-----------------------------------------------------------------------
//   update_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * A new structure always requires new values too. The PETSc objects are then made
 * again from the beginning.
 */

void PetscSolver::update_ ()
{
  SparseMatrixExt*    sx = matrix_->getExtension<SparseMatrixExt> ();
  const SparseMatrix  sm = sx->toSparseMatrix ();

  if ( events_ & NEW_STRUCT_ )
  {
    print ( jem::System::debug( myName_ ), myName_,
            " : initializing PETSc matrix ...\n" );

    destroy_       ();
    initNumbering_ ();
    initMatrix_    ( sm );

    newPrecon_ = true;
  }

  print ( jem::System::debug( myName_ ), myName_,
          " : updating PETSc matrix values ...\n" );

  updateValues_ ( sm );

  events_ = 0;
}

//-----------------------------------------------------------------------
//   destroy_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * `KSPReset` removes the matrix and the preconditioner from the solver. Errors are
 * ignored, because this function is also called by the destructor.
 */

void PetscSolver::destroy_ ()
{
  (void) KSPReset   ( ksp_  );
  (void) VecDestroy ( &x_   );
  (void) VecDestroy ( &b_   );
  (void) MatDestroy ( &mat_ );
}

//-----------------------------------------------------------------------
//   event handlers
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The function only sets a flag. The values are copied by the next call to start(),
 * so several changes in a row cost one update.
 */

void PetscSolver::valuesChanged_ ()
{
  setEvents_ ( NEW_VALUES_ );
}

/**
 * @par Implementation
 * See valuesChanged_(). A new structure makes the numbering, the matrix and the
 * preconditioner out of date; see update_().
 */

void PetscSolver::structChanged_ ()
{
  setEvents_ ( NEW_STRUCT_ );
}

/**
 * @par Implementation
 * The base class does not allow changes during a solve, because the solution would
 * then belong to neither the old nor the new matrix.
 */

void PetscSolver::setEvents_ ( int events )
{
  if ( depth_ > 0 )
  {
    throw jem::IllegalOperationException (
      getContext (),
      "matrix changed while solving a linear system of equations"
    );
  }

  events_ |= events;
}

JIVE_END_PACKAGE( solver )

#endif
