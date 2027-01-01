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
 * @file    PardisoSolver.cpp
 * @brief   Implements the class jive::solver::PardisoSolver.
 *
 * See PardisoSolver.h for what the functions do and how to use them. The
 * parameters `iparm` are described in the reference manual of oneMKL; note
 * that the manual counts them from one for Fortran and from zero for C.
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] Ported from falcon. (RB)
 */

#if defined(WITH_PARDISO)

#include <algorithm>
#include <cmath>
#include <utility>

#include <mkl_pardiso.h>
#include <mkl_service.h>

#include <jem/base/ArithmeticException.h>
#include <jem/base/ClassTemplate.h>
#include <jem/base/Float.h>
#include <jem/base/IllegalArgumentException.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/IllegalOperationException.h>
#include <jem/base/System.h>
#include <jem/base/array/operators.h>
#include <jem/base/array/utilities.h>
#include <jem/base/limits.h>
#include <jem/util/Event.h>
#include <jem/util/Properties.h>
#include <jive/algebra/SparseMatrixExtension.h>
#include <jive/algebra/SparseMatrixObject.h>
#include <jive/solver/DummyConstrainer.h>
#include <jive/solver/Names.h>
#include <jive/solver/SolverException.h>
#include <jive/solver/SolverFactory.h>
#include <jive/solver/SolverInfo.h>
#include <jive/solver/SolverParams.h>
#include <jive/solver/StdConstrainer.h>
#include <jive/util/Constraints.h>
#include <jive/util/error.h>
#include <jive/util/utilities.h>

#include "solvers/linear/PardisoSolver.h"

JEM_DEFINE_CLASS( jive::solver::PardisoSolver );

JIVE_BEGIN_PACKAGE( solver )

using jem::newInstance;
using jive::algebra::SparseMatrixExt;

//-----------------------------------------------------------------------
//   orderings & error messages
//-----------------------------------------------------------------------

static const int    ORDERING_COUNT                   = 3;
static const char*  ORDERING_NAMES[ORDERING_COUNT]   = { "amd", "metis", "nd" };
static const int    ORDERING_IPARM[ORDERING_COUNT]   = { 0, 2, 3 };

/** @brief Returns the meaning of a PARDISO error code. */

static const char* errorText ( MKL_INT err )
{
  switch ( err )
  {
    case  -1: return "input inconsistent";
    case  -2: return "not enough memory";
    case  -3: return "reordering problem";
    case  -4: return "zero pivot, or the matrix is not positive definite";
    case  -5: return "unclassified (internal) error";
    case  -6: return "reordering failed";
    case  -7: return "diagonal matrix is singular";
    case  -8: return "32-bit integer overflow";
    case  -9: return "not enough memory for out-of-core";
    case -10: return "can not open out-of-core files";
    case -11: return "read/write error with out-of-core files";
    default:  return "unknown error";
  }
}

//=======================================================================
//   class PardisoSolver
//=======================================================================

const char*  PardisoSolver::TYPE_NAME          = "Pardiso";
const int    PardisoSolver::MAX_ITER           = 10;

const char*  PardisoSolver::MATRIX_TYPE        = "mtype";
const char*  PardisoSolver::MSG_LEVEL          = "msglvl";
const char*  PardisoSolver::NUM_THREADS        = "numThreads";
const char*  PardisoSolver::SORT_COLUMNS       = "sortColumns";
const char*  PardisoSolver::MATRIX_CHECKER     = "matrixChecker";
const char*  PardisoSolver::MATRIX_SCALING     = "matrixScaling";
const char*  PardisoSolver::MATRIX_ORDERING    = "matrixOrdering";
const char*  PardisoSolver::PARALLEL_FACTORIZE = "parFactorize";

const int    PardisoSolver::NEW_VALUES_        = 1 << 0;
const int    PardisoSolver::NEW_STRUCT_        = 1 << 1;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

PardisoSolver::PardisoSolver

  ( const String&        name,
    Ref<AbstractMatrix>  matrix,
    Ref<Constraints>     cons ) :

    Super       ( name ),
    mode_       ( 0 ),
    small_      ( ZERO_THRESHOLD ),
    precision_  ( PRECISION ),
    maxZeroes_  ( 0 ),
    iiter_      ( 0 ),
    error_      ( 0.0 ),
    events_     ( ~0x0 ),
    started_    ( 0 ),
    mtype_      ( 11 ),
    msglvl_     ( 0 ),
    nThreads_   ( 1 ),
    ordering_   ( 0 ),
    sortCols_   ( true ),
    matrixChk_  ( false ),
    scaling_    ( false ),
    parfact_    ( false ),
    activeType_ ( 0 ),
    n_          ( 0 )
{
  JEM_PRECHECK ( matrix );

  const String  conName = util::joinNames ( myName_, "constrainer" );

  if ( ! matrix->hasExtension<SparseMatrixExt>() )
  {
    throw jem::IllegalArgumentException (
      JEM_FUNC,
      matrix->getContext() +
      " does not implement the sparse matrix extension"
    );
  }

  if ( matrix->isDistributed() )
  {
    throw jem::IllegalInputException (
      getContext (),
      getContext () + " does not support distributed matrices"
    );
  }

  if ( ! cons )
  {
    conman_ = newInstance<DummyConstrainer> ( conName, matrix );
  }
  else
  {
    conman_ = newInstance<StdConstrainer>   ( conName, cons, matrix );
  }

  matrix_ = conman_->getOutputMatrix ();

  std::fill ( pt_,    pt_    + 64, nullptr );
  std::fill ( iparm_, iparm_ + 64, 0 );

  connect ( matrix_->newValuesEvent, this, & Self::valuesChanged_ );
  connect ( matrix_->newStructEvent, this, & Self::structChanged_ );
}

PardisoSolver::~PardisoSolver ()
{
  freeMemory_ ();
}

//-----------------------------------------------------------------------
//   start, finish & clear
//-----------------------------------------------------------------------

void PardisoSolver::start ()
{
  conman_->update ();

  if ( ! started_ )
  {
    matrix_->resetEvents ();
  }

  if ( events_ )
  {
    update_ ();
  }

  started_++;
}

void PardisoSolver::finish ()
{
  if ( started_ )
  {
    started_--;
  }
}

void PardisoSolver::clear ()
{
  JEM_PRECHECK ( ! started_ );

  freeMemory_ ();

  events_ = ~0x0;
}

//-----------------------------------------------------------------------
//   improve
//-----------------------------------------------------------------------

void PardisoSolver::improve

  ( const Vector&  lhs,
    const Vector&  rhs )

{
  using jem::ArithmeticException;
  using jem::dot;
  using jem::Float;
  using jem::max;

  JEM_PRECHECK ( lhs.size() == rhs.size() );

  SolverScope  scope    ( *this );

  const idx_t  dofCount = matrix_->size (0);

  Vector       du;
  Vector       r;
  Vector       u;
  Vector       f;

  if ( lhs.size() != dofCount )
  {
    util::sizeError ( getContext(),
                      "lhs vector", lhs.size(), dofCount );
  }

  if ( mode_ & PRECON_MODE )
  {
    Matrix  vbuf ( dofCount, 2 );

    r .ref ( vbuf[0] );
    du.ref ( vbuf[1] );
    u .ref ( lhs );
    f .ref ( rhs );
  }
  else
  {
    Matrix  vbuf ( dofCount, 4 );

    r .ref ( vbuf[0] );
    du.ref ( vbuf[1] );
    u .ref ( vbuf[2] );
    f .ref ( vbuf[3] );

    conman_->getRhs  ( f, rhs );
    conman_->initLhs ( u, lhs );
  }

  iiter_ = 0;
  error_ = 0.0;

  double  rscale = std::sqrt ( dot( f, f ) );

  if ( Float::isNaN( rscale ) )
  {
    throw ArithmeticException (
      getContext (),
      "invalid norm of right-hand vector: NaN"
    );
  }

  if ( Float::isTiny( rscale ) )
  {
    u = 0.0;

    if ( ! (mode_ & PRECON_MODE) )
    {
      conman_->getLhs ( lhs, u );
    }

    return;
  }

  rscale = 1.0 / rscale;

  matrix_->matmul ( r, u );

  r = f - r;

  while ( iiter_ < MAX_ITER )
  {
    runChecked_ ( 33, r.addr(), du.addr() );

    u += du;

    matrix_->matmul ( r, u );

    r = f - r;

    iiter_++;
    error_ = rscale * std::sqrt ( dot( r, r ) );

    solveEvent.emit ( error_, *this );

    if ( Float::isNaN( error_ ) )
    {
      throw ArithmeticException (
        getContext (),
        "invalid norm of residual vector: NaN"
      );
    }

    if ( error_ <= precision_ || error_ > 1.0e5 )
    {
      break;
    }
  }

  if ( (error_ > max( 1.0, precision_ )) ||
       (error_ > precision_ && ! (mode_ & LENIENT_MODE)) )
  {
    throw SolverException (
      getContext     (),
      String::format ( "residual norm too large: %e", error_ )
    );
  }

  if ( ! (mode_ & PRECON_MODE) )
  {
    conman_->getLhs ( lhs, u );
  }
}

//-----------------------------------------------------------------------
//   getInfo, configure & getConfig
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * PARDISO reports its permanent memory in kilobytes: `iparm[15]` for the
 * analysis and `iparm[16]` for the factors.
 */

void PardisoSolver::getInfo ( const Properties& info ) const
{
  const double  memUsage = 1024.0 * ( (double) iparm_[15] +
                                      (double) iparm_[16] );

  Super::getInfo ( info );

  info.set ( SolverInfo::TYPE_NAME,  TYPE_NAME );
  info.set ( SolverInfo::MEM_USAGE,  memUsage  );
  info.set ( SolverInfo::RESIDUAL,   error_    );
  info.set ( SolverInfo::ITER_COUNT, iiter_    );
  info.set ( SolverInfo::DOF_COUNT,  matrix_->size(0) );
}

void PardisoSolver::configure ( const Properties& props )
{
  Super::configure ( props );

  if ( ! props.contains( myName_ ) )
  {
    return;
  }

  Properties  myProps = props.findProps ( myName_ );
  String      ordering;

  if ( myProps.find( mtype_, MATRIX_TYPE ) &&
       mtype_ != 1 && mtype_ != 2 && mtype_ != -2 && mtype_ != 11 )
  {
    myProps.propertyError (
      MATRIX_TYPE,
      "invalid matrix type; should be 1, 2, -2 or 11 (real matrices)"
    );
  }

  if ( myProps.find( ordering, MATRIX_ORDERING ) )
  {
    int  i = 0;

    while ( i < ORDERING_COUNT &&
            ! ordering.equalsIgnoreCase( ORDERING_NAMES[i] ) )
    {
      i++;
    }

    if ( i == ORDERING_COUNT )
    {
      myProps.propertyError (
        MATRIX_ORDERING,
        "invalid ordering; should be `amd\', `metis\' or `nd\'"
      );
    }

    ordering_ = i;
  }

  myProps.find ( nThreads_,  NUM_THREADS, 1, jem::maxOf( nThreads_ ) );
  myProps.find ( msglvl_,    MSG_LEVEL,   0, 1 );
  myProps.find ( sortCols_,  SORT_COLUMNS       );
  myProps.find ( matrixChk_, MATRIX_CHECKER     );
  myProps.find ( scaling_,   MATRIX_SCALING     );
  myProps.find ( parfact_,   PARALLEL_FACTORIZE );

  setEvents_ ( NEW_STRUCT_ );
}

void PardisoSolver::getConfig ( const Properties& conf ) const
{
  Properties  myConf = conf.makeProps ( myName_ );

  Super::getConfig ( conf );

  myConf.set ( MATRIX_TYPE,        mtype_     );
  myConf.set ( NUM_THREADS,        nThreads_  );
  myConf.set ( MSG_LEVEL,          msglvl_    );
  myConf.set ( SORT_COLUMNS,       sortCols_  );
  myConf.set ( MATRIX_CHECKER,     matrixChk_ );
  myConf.set ( MATRIX_ORDERING,    ORDERING_NAMES[ordering_] );
  myConf.set ( MATRIX_SCALING,     scaling_   );
  myConf.set ( PARALLEL_FACTORIZE, parfact_   );
}

//-----------------------------------------------------------------------
//   get & set functions
//-----------------------------------------------------------------------

void PardisoSolver::setMode ( int mode )
{
  mode_ = mode;
}

int PardisoSolver::getMode () const
{
  return mode_;
}

void PardisoSolver::setPrecision ( double eps )
{
  JEM_PRECHECK ( eps >= 0.0 );

  precision_ = eps;
}

double PardisoSolver::getPrecision () const
{
  return precision_;
}

AbstractMatrix* PardisoSolver::getMatrix () const
{
  return conman_->getInputMatrix ();
}

Constraints* PardisoSolver::getConstraints () const
{
  return conman_->getConstraints ();
}

void PardisoSolver::getNullSpace ( Matrix& nspace )
{
  nspace.resize ( matrix_->size(0), 0 );
}

void PardisoSolver::setZeroThreshold ( double eps )
{
  small_ = eps;
}

double PardisoSolver::getZeroThreshold () const
{
  return small_;
}

void PardisoSolver::setMaxZeroPivots ( idx_t n )
{
  maxZeroes_ = n;
}

idx_t PardisoSolver::getMaxZeroPivots () const
{
  return maxZeroes_;
}

//-----------------------------------------------------------------------
//   makeNew & declare
//-----------------------------------------------------------------------

Ref<Solver> PardisoSolver::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  params,
    const Properties&  globdat )

{
  Ref<AbstractMatrix>  mat;
  Ref<Constraints>     cons;

  params.find ( mat,  SolverParams::MATRIX      );
  params.find ( cons, SolverParams::CONSTRAINTS );

  if ( mat && mat->hasExtension<SparseMatrixExt>() )
  {
    return newInstance<Self> ( name, mat, cons );
  }

  return nullptr;
}

void PardisoSolver::declare ()
{
  SolverFactory::declare ( TYPE_NAME,  & makeNew );
  SolverFactory::declare ( CLASS_NAME, & makeNew );
}

//-----------------------------------------------------------------------
//   update_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The analysis is repeated for new values too, because the scaling and
 * matching of PARDISO depend on them.
 */

void PardisoSolver::update_ ()
{
  freeMemory_ ();
  copyMatrix_ ();
  initParams_ ();

  print ( jem::System::debug( myName_ ), myName_,
          " : factoring matrix ...\n" );

  runChecked_ ( 11 );
  runChecked_ ( 22 );

  matrix_->resetEvents ();

  events_ = 0;
}

//-----------------------------------------------------------------------
//   copyMatrix_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * For symmetric matrix types PARDISO requires the upper triangle only, with
 * all diagonal entries, also if they are zero.
 */

void PardisoSolver::copyMatrix_ ()
{
  SparseMatrixExt*    sx = matrix_->getExtension<SparseMatrixExt> ();
  const SparseMatrix  sm = sx->toSparseMatrix ();

  if ( sm.size(0) != sm.size(1) )
  {
    util::nonSquareMatrixError ( getContext(), sm.shape() );
  }

  const idx_t      n         = sm.size (0);
  const idx_t      nnz       = sm.nonZeroCount ();
  const bool       symmetric = (mtype_ == 2 || mtype_ == -2);

  const IdxVector  offsets   = sm.getRowOffsets    ();
  const IdxVector  indices   = sm.getColumnIndices ();
  const Vector     values    = sm.getValues        ();

  if ( nnz > (idx_t) jem::maxOf<MKL_INT>() - n )
  {
    throw SolverException (
      getContext (), "matrix too large for 32-bit integers"
    );
  }

  std::vector< std::pair<MKL_INT,double> >  row;

  offsets_.clear   ();
  indices_.clear   ();
  values_ .clear   ();
  offsets_.reserve ( (size_t) n + 1 );
  indices_.reserve ( (size_t) nnz );
  values_ .reserve ( (size_t) nnz );

  offsets_.push_back ( 0 );

  for ( idx_t i = 0; i < n; i++ )
  {
    bool  diagonal = false;

    row.clear ();

    for ( idx_t k = offsets[i]; k < offsets[i + 1]; k++ )
    {
      const idx_t  j = indices[k];

      if ( symmetric && j < i )
      {
        continue;
      }

      diagonal = diagonal || (j == i);

      row.emplace_back ( (MKL_INT) j, values[k] );
    }

    if ( symmetric && ! diagonal )
    {
      row.emplace ( row.begin(), (MKL_INT) i, 0.0 );
    }

    if ( sortCols_ )
    {
      std::sort ( row.begin(), row.end(),
                  [] ( const std::pair<MKL_INT,double>& a,
                       const std::pair<MKL_INT,double>& b )
                  {
                    return a.first < b.first;
                  } );
    }

    for ( const auto& entry : row )
    {
      indices_.push_back ( entry.first  );
      values_ .push_back ( entry.second );
    }

    offsets_.push_back ( (MKL_INT) indices_.size() );
  }

  n_ = (MKL_INT) n;
}

//-----------------------------------------------------------------------
//   initParams_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The pivot perturbation is 10^-iparm[9], with the values that the manual
 * gives for non-symmetric (13) and symmetric indefinite (8) matrices. Scaling
 * is standard for non-symmetric matrices; matching requires scaling.
 */

void PardisoSolver::initParams_ ()
{
  const bool  nonsym = (mtype_ == 11);
  const bool  match  = scaling_ && (nonsym || mtype_ == -2);

  std::fill ( iparm_, iparm_ + 64, 0 );

  iparm_[0]  = 1;                            // do not use the default values
  iparm_[1]  = ORDERING_IPARM[ordering_];    // fill-in reducing ordering
  iparm_[7]  = MAX_ITER;                     // maximum number of refinements
  iparm_[9]  = (mtype_ == -2) ? 8 : 13;      // pivot perturbation
  iparm_[10] = (nonsym || match);            // scaling
  iparm_[12] = match;                        // weighted matching
  iparm_[23] = (parfact_ || nThreads_ > 8);  // two-level factorization
  iparm_[26] = matrixChk_;                   // matrix checker
  iparm_[34] = 1;                            // indices start at zero
}

//-----------------------------------------------------------------------
//   run_ & runChecked_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The number of threads is set for the calling thread only and restored
 * afterwards, so that other users of oneMKL are not affected.
 */

MKL_INT PardisoSolver::run_

  ( MKL_INT  phase,
    double*  rhs,
    double*  lhs )

{
  const MKL_INT  one    = 1;
  const MKL_INT  mtype  = (phase == 11) ? mtype_ : activeType_;
  const MKL_INT  msglvl = msglvl_;

  MKL_INT        perm   = 0;      // not used
  double         dummy  = 0.0;
  MKL_INT        err    = 0;

  activeType_ = mtype;

  const int  oldThreads = mkl_set_num_threads_local ( nThreads_ );

  pardiso ( pt_, &one, &one, &mtype, &phase, &n_,
            values_.data(), offsets_.data(), indices_.data(),
            &perm, &one, iparm_, &msglvl,
            rhs ? rhs : &dummy, lhs ? lhs : &dummy, &err );

  mkl_set_num_threads_local ( oldThreads );

  return err;
}

void PardisoSolver::runChecked_

  ( MKL_INT  phase,
    double*  rhs,
    double*  lhs )

{
  const MKL_INT  err = run_ ( phase, rhs, lhs );

  if ( err )
  {
    const char*  what = (phase == 11) ? "analysis"      :
                        (phase == 22) ? "factorization" : "solve";

    throw SolverException (
      getContext     (),
      String::format ( "Pardiso %s failed: %s (error code %d)",
                       what, errorText( err ), (int) err )
    );
  }
}

//-----------------------------------------------------------------------
//   freeMemory_
//-----------------------------------------------------------------------

void PardisoSolver::freeMemory_ ()
{
  if ( activeType_ )
  {
    (void) run_ ( -1 );

    activeType_ = 0;

    std::fill ( pt_, pt_ + 64, nullptr );
  }
}

//-----------------------------------------------------------------------
//   event handlers
//-----------------------------------------------------------------------

void PardisoSolver::valuesChanged_ ()
{
  setEvents_ ( NEW_VALUES_ );
}

void PardisoSolver::structChanged_ ()
{
  setEvents_ ( NEW_STRUCT_ );
}

void PardisoSolver::setEvents_ ( int events )
{
  if ( started_ )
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
