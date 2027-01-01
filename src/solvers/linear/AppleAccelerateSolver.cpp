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
 * @file    AppleAccelerateSolver.cpp
 * @brief   Implements the class jive::solver::AppleAccelerateSolver.
 *
 * See AppleAccelerateSolver.h for what the functions do and how to use them.
 * The functions of Accelerate are described in its header Sparse/Solve.h.
 *
 *  Updates (when, what and who)
 *     - [22 December 2026] First version, based on PardisoSolver. (RB)
 */

#if defined(OSX)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

// Do not let the system headers define macros such as `check` and `verify`

#define __ASSERT_MACROS_DEFINE_VERSIONS_WITHOUT_UNDERSCORES 0

#include <Accelerate/Accelerate.h>

// The system headers define these as macros; Nil is a class of Jem

#undef nil
#undef Nil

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

#include "solvers/linear/AppleAccelerateSolver.h"

JEM_DEFINE_CLASS( jive::solver::AppleAccelerateSolver );

JIVE_BEGIN_PACKAGE( solver )

using jem::newInstance;
using jive::algebra::SparseMatrixExt;

//-----------------------------------------------------------------------
//   factorizations, orderings & error messages
//-----------------------------------------------------------------------

static const int              FACTOR_COUNT                 = 4;
static const char*            FACTOR_NAMES[FACTOR_COUNT]   =
  { "LU", "Cholesky", "LDLT", "QR" };
static const SparseFactorization_t  FACTOR_TYPES[FACTOR_COUNT] =
{
  SparseFactorizationLU,
  SparseFactorizationCholesky,
  SparseFactorizationLDLT,
  SparseFactorizationQR
};

static const int              ORDERING_COUNT               = 3;
static const char*            ORDERING_NAMES[ORDERING_COUNT] =
  { "default", "amd", "metis" };
static const SparseOrder_t    ORDERING_TYPES[ORDERING_COUNT] =
{
  SparseOrderDefault,
  SparseOrderAMD,
  SparseOrderMetis
};

/** @brief The last error message of Accelerate; empty if there is none. */

static thread_local std::string  lastMessage;

/** @brief Stores an error message of Accelerate. Without this function
 *         Accelerate stops the program if a parameter is wrong. */

static void storeMessage ( const char* message )
{
  lastMessage = message;
}

/** @brief Returns the meaning of a status of Accelerate. */

static const char* errorText ( int status )
{
  switch ( status )
  {
    case SparseFactorizationFailed:
      return "numerical problem, or the matrix is not positive definite";
    case SparseMatrixIsSingular: return "the matrix is singular";
    case SparseInternalError:    return "internal error, or not enough memory";
    case SparseParameterError:   return "invalid parameter";
    default:                     return "unknown error";
  }
}

/** @brief Returns the index of a name in a list, or -1 if it is not there. */

static int findName

  ( const String&  name,
    const char**   list,
    int            count )

{
  for ( int i = 0; i < count; i++ )
  {
    if ( name.equalsIgnoreCase( list[i] ) )
    {
      return i;
    }
  }

  return -1;
}

//=======================================================================
//   struct AppleAccelerateSolver::Factors_
//=======================================================================

/** @brief The factors, in the types of Accelerate. */

struct AppleAccelerateSolver::Factors_
{
  SparseOpaqueSymbolicFactorization  symbolic;
  SparseOpaqueFactorization_Double   numeric;

  bool  hasSymbolic = false;
  bool  hasNumeric  = false;

  ~Factors_ ()
  {
    clear ();
  }

  void clearNumeric ()
  {
    if ( hasNumeric )
    {
      SparseCleanup ( numeric );

      hasNumeric = false;
    }
  }

  void clear ()
  {
    clearNumeric ();

    if ( hasSymbolic )
    {
      SparseCleanup ( symbolic );

      hasSymbolic = false;
    }
  }
};

//=======================================================================
//   class AppleAccelerateSolver
//=======================================================================

const char*  AppleAccelerateSolver::TYPE_NAME       = "AppleAccelerate";
const int    AppleAccelerateSolver::MAX_ITER        = 10;

const char*  AppleAccelerateSolver::FACTORIZATION   = "factorization";
const char*  AppleAccelerateSolver::MATRIX_ORDERING = "matrixOrdering";
const char*  AppleAccelerateSolver::MATRIX_SCALING  = "matrixScaling";
const char*  AppleAccelerateSolver::PIVOT_TOLERANCE = "pivotTolerance";

const int    AppleAccelerateSolver::NEW_VALUES_     = 1 << 0;
const int    AppleAccelerateSolver::NEW_STRUCT_     = 1 << 1;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

AppleAccelerateSolver::AppleAccelerateSolver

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
    factor_     ( 0 ),
    ordering_   ( 0 ),
    scaling_    ( false ),
    pivotTol_   ( 0.01 ),
    factors_    ( new Factors_ )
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

  connect ( matrix_->newValuesEvent, this, & Self::valuesChanged_ );
  connect ( matrix_->newStructEvent, this, & Self::structChanged_ );
}

AppleAccelerateSolver::~AppleAccelerateSolver ()
{}

//-----------------------------------------------------------------------
//   start, finish & clear
//-----------------------------------------------------------------------

void AppleAccelerateSolver::start ()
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

void AppleAccelerateSolver::finish ()
{
  if ( started_ )
  {
    started_--;
  }
}

void AppleAccelerateSolver::clear ()
{
  JEM_PRECHECK ( ! started_ );

  factors_->clear ();

  events_ = ~0x0;
}

//-----------------------------------------------------------------------
//   improve
//-----------------------------------------------------------------------

void AppleAccelerateSolver::improve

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
    solve_ ( du, r );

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
 * The memory usage is the minimum size of the factors that Accelerate gives
 * after the analysis; pivoting can make them larger.
 */

void AppleAccelerateSolver::getInfo ( const Properties& info ) const
{
  double  memUsage = 0.0;

  if ( factors_->hasSymbolic )
  {
    memUsage = (double) factors_->symbolic.factorSize_Double;
  }

  Super::getInfo ( info );

  info.set ( SolverInfo::TYPE_NAME,  TYPE_NAME );
  info.set ( SolverInfo::MEM_USAGE,  memUsage  );
  info.set ( SolverInfo::RESIDUAL,   error_    );
  info.set ( SolverInfo::ITER_COUNT, iiter_    );
  info.set ( SolverInfo::DOF_COUNT,  matrix_->size(0) );
}

void AppleAccelerateSolver::configure ( const Properties& props )
{
  Super::configure ( props );

  if ( ! props.contains( myName_ ) )
  {
    return;
  }

  Properties  myProps = props.findProps ( myName_ );
  String      name;

  if ( myProps.find( name, FACTORIZATION ) )
  {
    const int  i = findName ( name, FACTOR_NAMES, FACTOR_COUNT );

    if ( i < 0 )
    {
      myProps.propertyError (
        FACTORIZATION,
        "invalid factorization; should be `LU\', `Cholesky\', "
        "`LDLT\' or `QR\'"
      );
    }

    factor_ = i;
  }

  if ( myProps.find( name, MATRIX_ORDERING ) )
  {
    const int  i = findName ( name, ORDERING_NAMES, ORDERING_COUNT );

    if ( i < 0 )
    {
      myProps.propertyError (
        MATRIX_ORDERING,
        "invalid ordering; should be `default\', `amd\' or `metis\'"
      );
    }

    ordering_ = i;
  }

  myProps.find ( scaling_,  MATRIX_SCALING );
  myProps.find ( pivotTol_, PIVOT_TOLERANCE, 0.0, 0.5 );

  // The analysis depends on the properties, so it must be repeated

  setEvents_ ( NEW_STRUCT_ );

  factors_->clear ();
}

void AppleAccelerateSolver::getConfig ( const Properties& conf ) const
{
  Properties  myConf = conf.makeProps ( myName_ );

  Super::getConfig ( conf );

  myConf.set ( FACTORIZATION,   FACTOR_NAMES[factor_]     );
  myConf.set ( MATRIX_ORDERING, ORDERING_NAMES[ordering_] );
  myConf.set ( MATRIX_SCALING,  scaling_                  );
  myConf.set ( PIVOT_TOLERANCE, pivotTol_                 );
}

//-----------------------------------------------------------------------
//   get & set functions
//-----------------------------------------------------------------------

void AppleAccelerateSolver::setMode ( int mode )
{
  mode_ = mode;
}

int AppleAccelerateSolver::getMode () const
{
  return mode_;
}

void AppleAccelerateSolver::setPrecision ( double eps )
{
  JEM_PRECHECK ( eps >= 0.0 );

  precision_ = eps;
}

double AppleAccelerateSolver::getPrecision () const
{
  return precision_;
}

AbstractMatrix* AppleAccelerateSolver::getMatrix () const
{
  return conman_->getInputMatrix ();
}

Constraints* AppleAccelerateSolver::getConstraints () const
{
  return conman_->getConstraints ();
}

void AppleAccelerateSolver::getNullSpace ( Matrix& nspace )
{
  nspace.resize ( matrix_->size(0), 0 );
}

void AppleAccelerateSolver::setZeroThreshold ( double eps )
{
  small_ = eps;
}

double AppleAccelerateSolver::getZeroThreshold () const
{
  return small_;
}

void AppleAccelerateSolver::setMaxZeroPivots ( idx_t n )
{
  maxZeroes_ = n;
}

idx_t AppleAccelerateSolver::getMaxZeroPivots () const
{
  return maxZeroes_;
}

//-----------------------------------------------------------------------
//   makeNew & declare
//-----------------------------------------------------------------------

Ref<Solver> AppleAccelerateSolver::makeNew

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

void AppleAccelerateSolver::declare ()
{
  SolverFactory::declare ( TYPE_NAME,  & makeNew );
  SolverFactory::declare ( CLASS_NAME, & makeNew );
}

//-----------------------------------------------------------------------
//   update_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The analysis (ordering and structure of the factors) only depends on the
 * structure of the matrix, and is kept if only the values have changed.
 */

void AppleAccelerateSolver::update_ ()
{
  factors_->clearNumeric ();

  if ( copyMatrix_() )
  {
    factors_->clear ();
  }

  print ( jem::System::debug( myName_ ), myName_,
          " : factoring matrix ...\n" );

  factorize_ ();

  matrix_->resetEvents ();

  events_ = 0;
}

//-----------------------------------------------------------------------
//   copyMatrix_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * Jive stores the matrix by rows and Accelerate by columns. The entries are
 * visited row by row, so the row indices in each column are sorted. For the
 * symmetric factorizations only the upper triangle is stored.
 */

bool AppleAccelerateSolver::copyMatrix_ ()
{
  SparseMatrixExt*    sx = matrix_->getExtension<SparseMatrixExt> ();
  const SparseMatrix  sm = sx->toSparseMatrix ();

  if ( sm.size(0) != sm.size(1) )
  {
    util::nonSquareMatrixError ( getContext(), sm.shape() );
  }

  const idx_t      n         = sm.size (0);
  const bool       symmetric = isSymmetric_ ();

  const IdxVector  offsets   = sm.getRowOffsets    ();
  const IdxVector  indices   = sm.getColumnIndices ();
  const Vector     values    = sm.getValues        ();

  if ( n > (idx_t) jem::maxOf<int>() )
  {
    throw SolverException (
      getContext (), "matrix too large for 32-bit integers"
    );
  }

  std::vector<long>  starts ( (size_t) n + 1, 0 );

  for ( idx_t i = 0; i < n; i++ )
  {
    for ( idx_t k = offsets[i]; k < offsets[i + 1]; k++ )
    {
      if ( ! symmetric || indices[k] >= i )
      {
        starts[(size_t) indices[k] + 1]++;
      }
    }
  }

  for ( size_t j = 0; j < (size_t) n; j++ )
  {
    starts[j + 1] += starts[j];
  }

  std::vector<long>  next ( starts );
  std::vector<int>   rows ( (size_t) starts[(size_t) n] );

  values_.resize ( rows.size() );

  for ( idx_t i = 0; i < n; i++ )
  {
    for ( idx_t k = offsets[i]; k < offsets[i + 1]; k++ )
    {
      if ( ! symmetric || indices[k] >= i )
      {
        const size_t  pos = (size_t) next[(size_t) indices[k]]++;

        rows   [pos] = (int) i;
        values_[pos] = values[k];
      }
    }
  }

  const bool  changed = (starts != starts_ || rows != rows_);

  starts_.swap ( starts );
  rows_  .swap ( rows   );

  return changed;
}

//-----------------------------------------------------------------------
//   factorize_ & solve_
//-----------------------------------------------------------------------

void AppleAccelerateSolver::factorize_ ()
{
  Factors_&            f = *factors_;
  SparseMatrix_Double  a = SparseMatrix_Double ();

  a.structure.rowCount     = (int) starts_.size() - 1;
  a.structure.columnCount  = a.structure.rowCount;
  a.structure.columnStarts = starts_.data ();
  a.structure.rowIndices   = rows_  .data ();
  a.structure.blockSize    = 1;
  a.data                   = values_.data ();

  if ( isSymmetric_() )
  {
    a.structure.attributes.kind     = SparseSymmetric;
    a.structure.attributes.triangle = SparseUpperTriangle;
  }

  lastMessage.clear ();

  if ( ! f.hasSymbolic )
  {
    SparseSymbolicFactorOptions  options = SparseSymbolicFactorOptions ();

    options.control     = SparseDefaultControl;
    options.orderMethod = ORDERING_TYPES[ordering_];
    options.malloc      = std::malloc;
    options.free        = std::free;
    options.reportError = storeMessage;

    f.symbolic    = SparseFactor ( FACTOR_TYPES[factor_],
                                   a.structure, options );
    f.hasSymbolic = true;

    checkStatus_ ( "analysis", f.symbolic.status );
  }

  SparseNumericFactorOptions  options = SparseNumericFactorOptions ();

  options.control        = SparseDefaultControl;
  options.scalingMethod  = scaling_ ? SparseScalingEquilibriationInf
                                    : SparseScalingDefault;
  options.pivotTolerance = pivotTol_;
  options.zeroTolerance  = 1.0e-4 * jem::Float::EPSILON;

  f.numeric    = SparseFactor ( f.symbolic, a, options );
  f.hasNumeric = true;

  checkStatus_ ( "factorization", f.numeric.status );
}

void AppleAccelerateSolver::solve_

  ( const Vector&  lhs,
    const Vector&  rhs )

{
  DenseVector_Double  b = { (int) rhs.size(), rhs.addr() };
  DenseVector_Double  x = { (int) lhs.size(), lhs.addr() };

  lastMessage.clear ();

  SparseSolve ( factors_->numeric, b, x );

  // SparseSolve does not return a status

  if ( ! lastMessage.empty() )
  {
    checkStatus_ ( "solve", SparseParameterError );
  }
}

//-----------------------------------------------------------------------
//   checkStatus_ & isSymmetric_
//-----------------------------------------------------------------------

/**
 * @par Implementation
 * The factors are released after an error, so that a next call to start()
 * begins with the analysis.
 */

void AppleAccelerateSolver::checkStatus_

  ( const char*  phase,
    int          status )

{
  if ( status != SparseStatusOK )
  {
    factors_->clear ();

    events_ = ~0x0;

    throw SolverException (
      getContext     (),
      String::format ( "Accelerate %s failed: %s (status %d) %s",
                       phase, errorText( status ), status,
                       lastMessage.c_str() )
    );
  }
}

bool AppleAccelerateSolver::isSymmetric_ () const
{
  return ( FACTOR_TYPES[factor_] == SparseFactorizationCholesky ||
           FACTOR_TYPES[factor_] == SparseFactorizationLDLT );
}

//-----------------------------------------------------------------------
//   event handlers
//-----------------------------------------------------------------------

void AppleAccelerateSolver::valuesChanged_ ()
{
  setEvents_ ( NEW_VALUES_ );
}

void AppleAccelerateSolver::structChanged_ ()
{
  setEvents_ ( NEW_STRUCT_ );
}

void AppleAccelerateSolver::setEvents_ ( int events )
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
