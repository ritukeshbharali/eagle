/** @file ModalModule.cpp
 *  @brief Implementation of ModalModule (natural frequencies, SLEPc).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [31 December 2026] Created. (RB)
 *     - [31 December 2026] Uses the eigenvalue solvers of SLEPc. (RB)
 */

#if defined(WITH_SLEPC)

#include <algorithm>
#include <cmath>
#include <vector>

#include <slepceps.h>

#include <jem/base/Array.h>
#include <jem/base/ClassTemplate.h>
#include <jem/base/CString.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/System.h>
#include <jem/base/array/operators.h>
#include <jem/base/array/utilities.h>
#include <jem/mp/MPIContext.h>
#include <jem/numeric/func/Function.h>
#include <jem/util/Properties.h>
#include <jive/algebra/AbstractMatrix.h>
#include <jive/algebra/MPMatrixExtension.h>
#include <jive/algebra/SparseMatrixExtension.h>
#include <jive/algebra/VectorSpace.h>
#include <jive/app/ModuleFactory.h>
#include <jive/model/Actions.h>
#include <jive/model/Model.h>
#include <jive/mp/VectorExchanger.h>
#include <jive/solver/SolverException.h>
#include <jive/util/Constraints.h>
#include <jive/util/DofSpace.h>
#include <jive/util/FuncUtils.h>
#include <jive/util/Globdat.h>

#include "solvers/eigen/ModalModule.h"
#include "solvers/linear/PetscSolver.h"

using jem::idx_t;
using jem::IllegalInputException;
using jem::newInstance;
using jem::System;
using jem::mp::MPIContext;
using jem::numeric::Function;
using jive::IdxVector;
using jive::SparseMatrix;
using jive::Vector;
using jive::algebra::AbstractMatrix;
using jive::algebra::MPMatrixExt;
using jive::algebra::SparseMatrixExt;
using jive::algebra::VectorSpace;
using jive::model::ActionParams;
using jive::model::Actions;
using jive::model::Model;
using jive::mp::VectorExchanger;
using jive::solver::PetscSession;
using jive::solver::PetscSolver;
using jive::solver::SolverException;
using jive::util::Constraints;
using jive::util::DofSpace;
using jive::util::FuncUtils;
using jive::util::Globdat;

/// Throw an exception if a PETSc or SLEPc function fails; these print their
/// own message first.

static void check (PetscErrorCode err, const char* where)
{
  if (err)
  {
    throw SolverException(where, "error in PETSc or SLEPc");
  }
}

#define CHECK(call)  check(call, JEM_FUNC)


//=======================================================================
//   class SlepcSession
//=======================================================================

/// Starts SLEPc for the first instance and stops it after the last one. PETSc
/// is started before SLEPc, and stopped after it.

class SlepcSession
{
 public:

  SlepcSession ()
  {
    if (count_ == 0)
    {
      CHECK(SlepcInitializeNoArguments());
    }

    count_++;
  }

  ~SlepcSession ()
  {
    if (--count_ == 0)
    {
      (void) SlepcFinalize();
    }
  }

  SlepcSession (const SlepcSession&) = delete;

  SlepcSession& operator = (const SlepcSession&) = delete;

 private:

  PetscSession  petsc_;
  static int    count_;
};

int  SlepcSession::count_ = 0;


//=======================================================================
//   class ModalModule::RunData_
//=======================================================================


class ModalModule::RunData_ : public jem::Object
{
 public:

                            RunData_ ();

  /// Find the communicator of a distributed matrix.
  void                      initComm ();

  void                      applyOptions () const;

  /// Update the matrices to the current state.
  void                      update

    (const Properties&        globdat);

  /// Eigenvalues closest to zero, sorted.
  std::vector<double>       solve

    (double                   omega2) const;

 protected:

  virtual                  ~RunData_ ();

 private:

  /// The local entries (i, j, v) of a matrix.

  struct                    Entries_
  {
    std::vector<PetscInt>     irows;
    std::vector<PetscInt>     jcols;
    std::vector<PetscScalar>  values;
  };

  void                      addEntries_

    (Entries_&                entries,
     AbstractMatrix&          matrix) const;

  void                      addSoftening_

    (Entries_&                entries,
     double                   omega2) const;

  /// C^T A C, with A the sum of the entries of all processes.
  Mat                       reduce_

    (Entries_&                entries,
     Mat                      cmat)   const;

  /// The matrix C, with the free DOFs as columns.
  Mat                       newConsMatrix_ () const;

 public:

  String                    context;
  Ref<Model>                model;
  Ref<DofSpace>             dofs;
  Ref<VectorSpace>          vspace;
  Ref<Constraints>          cons;
  Ref<AbstractMatrix>       stiff;
  Ref<AbstractMatrix>       mass;

  Ref<Function>             when;
  Ref<Function>             omega;
  Vector                    axis;
  int                       count;
  int                       maxIter;
  double                    precision;
  String                    options;
  String                    prefix;

 private:

  // The session is destroyed before the owner of the communicator, so that
  // PETSc stops while the communicator still exists

  Ref<VectorExchanger>      exchanger_;
  Ref<MPIContext>           mpx_;
  MPI_Comm                  comm_;
  SlepcSession              session_;

  IdxVector                 ownedDofs_;
  jem::Array<PetscInt>      globalDofs_;
  PetscInt                  globalSize_;
};


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------


ModalModule::RunData_::RunData_ () :

  axis        (3),
  count       (1),
  maxIter     (100),
  precision   (1.0e-8),
  comm_       (MPI_COMM_SELF),
  globalSize_ (0)

{
  axis    = 0.0;
  axis[2] = 1.0;
}


ModalModule::RunData_::~RunData_ ()
{}


//-----------------------------------------------------------------------
//   initComm
//-----------------------------------------------------------------------


void ModalModule::RunData_::initComm ()
{
  if (! stiff->hasExtension<SparseMatrixExt>() ||
      ! mass ->hasExtension<SparseMatrixExt>())
  {
    throw IllegalInputException(
      context, "the matrices must be sparse matrices (type = \"FEM\")"
    );
  }

  if (stiff->isDistributed())
  {
    MPMatrixExt*  ext = stiff->getExtension<MPMatrixExt>();

    if (ext)
    {
      exchanger_ = ext->getExchanger();
      mpx_       = jem::dynamicCast<MPIContext>(
                     Ref<jem::mp::Context>(exchanger_->getMPContext()));
    }

    if (! mpx_ || exchanger_->hasOverlap())
    {
      throw IllegalInputException(
        context, "a parallel run requires MPI, and a mesh partitioning "
        "without overlap"
      );
    }

    comm_ = mpx_->getComm();
  }

  PetscSolver::numberDofs(ownedDofs_, globalDofs_, globalSize_, *vspace,
                          exchanger_.get(), comm_, nullptr, context);
}


//-----------------------------------------------------------------------
//   applyOptions
//-----------------------------------------------------------------------


void ModalModule::RunData_::applyOptions () const
{
  const jem::CString  pre  = jem::makeCString(prefix);
  const jem::CString  opts = jem::makeCString(options);

  if (prefix.size() > 0)
  {
    CHECK(PetscOptionsPrefixPush(nullptr, pre.addr()));
  }

  CHECK(PetscOptionsInsertString(nullptr, opts.addr()));

  if (prefix.size() > 0)
  {
    CHECK(PetscOptionsPrefixPop(nullptr));
  }
}


//-----------------------------------------------------------------------
//   update
//-----------------------------------------------------------------------


void ModalModule::RunData_::update (const Properties& globdat)
{
  Properties  params;
  Vector      fint(dofs->dofCount());

  fint = 0.0;

  params.set(ActionParams::INT_VECTOR, fint);
  model->takeAction(Actions::UPD_MATRIX0, params, globdat);

  params.clear();
  model->takeAction(Actions::UPD_MATRIX2, params, globdat);
}


//-----------------------------------------------------------------------
//   addEntries_
//-----------------------------------------------------------------------


void ModalModule::RunData_::addEntries_

  (Entries_&        entries,
   AbstractMatrix&  matrix) const

{
  const SparseMatrix  sm =
    matrix.getExtension<SparseMatrixExt>()->toSparseMatrix();

  const IdxVector  offsets = sm.getRowOffsets();
  const IdxVector  indices = sm.getColumnIndices();
  const Vector     values  = sm.getValues();

  for (idx_t i = 0; i < sm.size(0); i++)
  {
    for (idx_t k = offsets[i]; k < offsets[i + 1]; k++)
    {
      entries.irows .push_back(globalDofs_[i]);
      entries.jcols .push_back(globalDofs_[indices[k]]);
      entries.values.push_back(values[k]);
    }
  }
}


//-----------------------------------------------------------------------
//   addSoftening_
//-----------------------------------------------------------------------

/// Add - Omega^2 M P: P = I - n n^T for the displacements of a node, with n
/// the rotation axis, and zero for other DOFs.

void ModalModule::RunData_::addSoftening_

  (Entries_&  entries,
   double     omega2) const

{
  static const char*  NAMES[3] = { "ux", "uy", "uz" };

  const SparseMatrix  sm =
    mass->getExtension<SparseMatrixExt>()->toSparseMatrix();

  const IdxVector  offsets = sm.getRowOffsets();
  const IdxVector  indices = sm.getColumnIndices();
  const Vector     values  = sm.getValues();

  idx_t  types[3];

  for (int s = 0; s < 3; s++)
  {
    types[s] = dofs->findType(NAMES[s]);
  }

  for (idx_t i = 0; i < sm.size(0); i++)
  {
    for (idx_t k = offsets[i]; k < offsets[i + 1]; k++)
    {
      idx_t  item, type;

      if (values[k] == 0.0)
      {
        continue;
      }

      dofs->decodeDofIndex(item, type, indices[k]);

      for (int t = 0; t < 3; t++)
      {
        if (type != types[t])
        {
          continue;
        }

        for (int s = 0; s < 3; s++)
        {
          const double  p = (s == t ? 1.0 : 0.0) - axis[s] * axis[t];
          const idx_t   j = types[s] < 0 ? idx_t(-1)
                                         : dofs->findDofIndex(item, types[s]);

          if (p != 0.0 && j >= 0)
          {
            entries.irows .push_back(globalDofs_[i]);
            entries.jcols .push_back(globalDofs_[j]);
            entries.values.push_back(-omega2 * p * values[k]);
          }
        }
      }
    }
  }
}


//-----------------------------------------------------------------------
//   newConsMatrix_
//-----------------------------------------------------------------------


Mat ModalModule::RunData_::newConsMatrix_ () const
{
  IdxVector             freeDofs;
  jem::Array<PetscInt>  freeNumbers;
  PetscInt              freeSize;
  Entries_              e;
  Mat                   cmat;

  PetscSolver::numberDofs(freeDofs, freeNumbers, freeSize, *vspace,
                          exchanger_.get(), comm_, cons.get(), context);

  // The owner of a DOF sets its row. In a parallel run it also has the
  // masters, because the partitioning keeps these together.

  for (idx_t k = 0; k < ownedDofs_.size(); k++)
  {
    const idx_t  idof = ownedDofs_[k];

    if (! cons->isSlaveDof(idof))
    {
      e.irows .push_back(globalDofs_[idof]);
      e.jcols .push_back(freeNumbers[idof]);
      e.values.push_back(1.0);

      continue;
    }

    const idx_t  n = cons->masterDofCount(idof);

    IdxVector  jdofs(n);
    Vector     coeffs(n);
    double     rval;

    cons->getConstraint(rval, jdofs, coeffs, idof);

    for (idx_t m = 0; m < n; m++)
    {
      if (cons->isSlaveDof(jdofs[m]))
      {
        throw IllegalInputException(
          context, "a master DOF of a constraint is a slave itself"
        );
      }

      e.irows .push_back(globalDofs_[idof]);
      e.jcols .push_back(freeNumbers[jdofs[m]]);
      e.values.push_back(coeffs[m]);
    }
  }

  CHECK(MatCreate(comm_, &cmat));
  CHECK(MatSetSizes(cmat, (PetscInt) ownedDofs_.size(),
                    (PetscInt) freeDofs.size(), globalSize_, freeSize));
  CHECK(MatSetType(cmat, MATAIJ));
  CHECK(MatSetPreallocationCOO(cmat, (PetscCount) e.values.size(),
                               e.irows.data(), e.jcols.data()));
  CHECK(MatSetValuesCOO(cmat, e.values.data(), INSERT_VALUES));

  return cmat;
}


//-----------------------------------------------------------------------
//   reduce_
//-----------------------------------------------------------------------

/// The result is made symmetric: (A + A^T) / 2.

Mat ModalModule::RunData_::reduce_

  (Entries_&  e,
   Mat        cmat) const

{
  const PetscInt  n = (PetscInt) ownedDofs_.size();

  Mat  full, red, trans;

  CHECK(MatCreate(comm_, &full));
  CHECK(MatSetSizes(full, n, n, globalSize_, globalSize_));
  CHECK(MatSetType(full, MATAIJ));
  CHECK(MatSetPreallocationCOO(full, (PetscCount) e.values.size(),
                               e.irows.data(), e.jcols.data()));
  CHECK(MatSetValuesCOO(full, e.values.data(), INSERT_VALUES));

  CHECK(MatPtAP(full, cmat, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &red));
  CHECK(MatDestroy(&full));

  CHECK(MatTranspose(red, MAT_INITIAL_MATRIX, &trans));
  CHECK(MatAXPY(red, 1.0, trans, DIFFERENT_NONZERO_PATTERN));
  CHECK(MatScale(red, 0.5));
  CHECK(MatDestroy(&trans));
  CHECK(MatSetOption(red, MAT_SYMMETRIC, PETSC_TRUE));

  return red;
}


//-----------------------------------------------------------------------
//   solve
//-----------------------------------------------------------------------


std::vector<double> ModalModule::RunData_::solve (double omega2) const
{
  Mat       cmat, kmat, mmat;
  EPS       eps;
  ST        st;
  KSP       ksp;
  PC        pc;
  PetscInt  found, iters;

  EPSConvergedReason   reason;
  std::vector<double>  lambda;

  // Matrices without the slave DOFs

  cmat = newConsMatrix_();

  {
    Entries_  e;

    addEntries_(e, *stiff);

    if (omega2 > 0.0)
    {
      addSoftening_(e, omega2);
    }

    kmat = reduce_(e, cmat);
  }

  {
    Entries_  e;

    addEntries_(e, *mass);

    mmat = reduce_(e, cmat);
  }

  // Defaults; the options can overrule them

  const jem::CString  pre = jem::makeCString(prefix);

  CHECK(EPSCreate(comm_, &eps));
  CHECK(EPSSetOptionsPrefix(eps, pre.addr()));
  CHECK(EPSSetOperators(eps, kmat, mmat));
  CHECK(EPSSetProblemType(eps, EPS_GHEP));
  CHECK(EPSSetDimensions(eps, count, PETSC_DEFAULT, PETSC_DEFAULT));
  CHECK(EPSSetTolerances(eps, precision, maxIter));
  CHECK(EPSSetWhichEigenpairs(eps, EPS_TARGET_MAGNITUDE));
  CHECK(EPSSetTarget(eps, 0.0));
  CHECK(EPSGetST(eps, &st));
  CHECK(STSetType(st, STSINVERT));
  CHECK(STGetKSP(st, &ksp));
  CHECK(KSPSetType(ksp, KSPPREONLY));
  CHECK(KSPGetPC(ksp, &pc));
  CHECK(PCSetType(pc, PCLU));

#if defined(PETSC_HAVE_SUPERLU_DIST)
  CHECK(PCFactorSetMatSolverType(pc, MATSOLVERSUPERLU_DIST));
#endif

  CHECK(EPSSetFromOptions(eps));
  CHECK(EPSSolve(eps));
  CHECK(EPSGetConverged(eps, &found));
  CHECK(EPSGetConvergedReason(eps, &reason));
  CHECK(EPSGetIterationNumber(eps, &iters));

  for (PetscInt k = 0; k < std::min(found, (PetscInt) count); k++)
  {
    PetscScalar  re, im;

    CHECK(EPSGetEigenvalue(eps, k, &re, &im));

    lambda.push_back(PetscRealPart(re));
  }

  CHECK(EPSDestroy(&eps));
  CHECK(MatDestroy(&mmat));
  CHECK(MatDestroy(&kmat));
  CHECK(MatDestroy(&cmat));

  if ((int) lambda.size() < count)
  {
    throw SolverException(
      context,
      String::format("SLEPc found %d of %d eigenvalues (%s)",
                     (int) lambda.size(), count,
                     EPSConvergedReasons[reason])
    );
  }

  print(System::info(), context, " : SLEPc converged in ", (int) iters,
        " iterations\n");

  std::sort(lambda.begin(), lambda.end());

  return lambda;
}


//=======================================================================
//   class ModalModule
//=======================================================================


const char*  ModalModule::TYPE_NAME      = "Modal";
const char*  ModalModule::WHEN_PROP      = "when";
const char*  ModalModule::COUNT_PROP     = "count";
const char*  ModalModule::PRECISION_PROP = "precision";
const char*  ModalModule::MAX_ITER_PROP  = "maxIter";
const char*  ModalModule::OMEGA_PROP     = "omega";
const char*  ModalModule::AXIS_PROP      = "axis";
const char*  ModalModule::OPTIONS_PROP   = "options";
const char*  ModalModule::PREFIX_PROP    = "prefix";


ModalModule::ModalModule (const String& name) : Super(name)
{}


ModalModule::~ModalModule ()
{}


//-----------------------------------------------------------------------
//   init
//-----------------------------------------------------------------------


Module::Status ModalModule::init

  (const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat)

{
  Properties     myConf  = conf .makeProps(myName_);
  Properties     myProps = props.findProps(myName_);
  Ref<RunData_>  d       = newInstance<RunData_>();
  Properties     params;

  d->context = getContext();

  myProps.find(d->count,     COUNT_PROP,     1,   1000);
  myProps.find(d->maxIter,   MAX_ITER_PROP,  1,   100000);
  myProps.find(d->precision, PRECISION_PROP, 0.0, 1.0);
  myProps.find(d->options,   OPTIONS_PROP);
  myProps.find(d->prefix,    PREFIX_PROP);

  FuncUtils::configCond(d->when,  WHEN_PROP,  myProps, globdat);
  FuncUtils::configFunc(d->omega, OMEGA_PROP, myProps, globdat);

  if (myProps.find(d->axis, AXIS_PROP))
  {
    if (d->axis.size() != 3 || jem::dot(d->axis, d->axis) <= 0.0)
    {
      myProps.propertyError(AXIS_PROP, "should have 3 entries, not all zero");
    }

    d->axis /= std::sqrt(jem::dot(d->axis, d->axis));
  }

  myConf.set(COUNT_PROP,     d->count);
  myConf.set(MAX_ITER_PROP,  d->maxIter);
  myConf.set(PRECISION_PROP, d->precision);
  myConf.set(AXIS_PROP,      d->axis);
  myConf.set(OPTIONS_PROP,   d->options);
  myConf.set(PREFIX_PROP,    d->prefix);

  FuncUtils::getConfig(myConf, d->when,  WHEN_PROP);
  FuncUtils::getConfig(myConf, d->omega, OMEGA_PROP);

  d->model  = Model      ::get(globdat, d->context);
  d->dofs   = DofSpace   ::get(globdat, d->context);
  d->vspace = VectorSpace::get(d->dofs, globdat);
  d->cons   = Constraints::get(d->dofs, globdat);

  d->model->takeAction(Actions::NEW_MATRIX0, params, globdat);

  if (! params.find(d->stiff, ActionParams::MATRIX0))
  {
    throw IllegalInputException(
      d->context, "the model has no matrix (use a model of type `Matrix')"
    );
  }

  params.clear();
  d->model->takeAction(Actions::NEW_MATRIX2, params, globdat);

  if (! params.find(d->mass, ActionParams::MATRIX2))
  {
    throw IllegalInputException(
      d->context,
      "the model has no mass matrix; add `matrix2 = { type = \"FEM\"; "
      "symmetric = true; };' to the `Matrix' model"
    );
  }

  d->initComm();
  d->applyOptions();

  data_ = d;

  return OK;
}


//-----------------------------------------------------------------------
//   run
//-----------------------------------------------------------------------


Module::Status ModalModule::run (const Properties& globdat)
{
  if (! data_)
  {
    return DONE;
  }

  RunData_&  d = *data_;

  if (d.when && ! FuncUtils::evalCond(*d.when, globdat))
  {
    return OK;
  }

  const double  om = d.omega ? FuncUtils::evalFunc(*d.omega, globdat) : 0.0;

  d.update(globdat);

  const std::vector<double>  lambda = d.solve(om * om);

  Vector  freq(d.count);

  for (int k = 0; k < d.count; k++)
  {
    // Negative: unstable

    const double  lam = lambda[(size_t) k];

    freq[k] = std::copysign(std::sqrt(std::fabs(lam)), lam) /
              (2.0 * std::acos(-1.0));
  }

  Globdat::getVariables(myName_, globdat).set("freq", freq);

  print(System::out(), myName_, " : natural frequencies = ", freq, "\n\n");

  return OK;
}


//-----------------------------------------------------------------------
//   shutdown, makeNew & declare
//-----------------------------------------------------------------------


void ModalModule::shutdown (const Properties& globdat)
{
  data_ = nullptr;
}


Ref<Module> ModalModule::makeNew

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat)

{
  return newInstance<Self>(name);
}


void ModalModule::declare ()
{
  jive::app::ModuleFactory::declare(TYPE_NAME, & makeNew);
}

#endif   // WITH_SLEPC
