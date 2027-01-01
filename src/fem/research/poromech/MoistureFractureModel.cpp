/** @file MoistureFractureModel.cpp
 *  @brief Moisture diffusion, hygral shrinkage / swelling and phase-field
 *         fracture (desiccation cracking), small or large strain.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 21 December 2026
 *
 *  Updates (when, what and who)
 *     - [21 December 2026] First version; see MoistureFractureModel.h. (RB)
 *     - [21 December 2026] Parallel runs (findSampleNode_,
 *       setVariables_). (RB)
 */

/* Include c++ headers */

#include <algorithm>
#include <cmath>

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/limits.h>
#include <jem/mp/utilities.h>
#include <jem/numeric/algebra/utilities.h>
#include <jive/mp/Globdat.h>
#include <jive/mp/ItemMask.h>
#include <jive/model/Actions.h>

/* Include other headers */

#include "fem/research/poromech/FalconPoroMechModels.h"
#include "fem/research/poromech/MoistureFractureModel.h"

#include "util/Constants.h"
#include "util/ParallelUtils.h"
#include "util/XNames.h"

using jive::BoolVector;

//=======================================================================
//   class MoistureFractureModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  MoistureFractureModel::DOF_NAMES[3]          = { "ux", "uy", "uz" };
const char*  MoistureFractureModel::MOIST_NAME            = "dw";
const char*  MoistureFractureModel::PHI_NAME              = "phi";
const char*  MoistureFractureModel::SHAPE_PROP            = "shape";
const char*  MoistureFractureModel::MATERIAL_PROP         = "material";
const char*  MoistureFractureModel::DIFFUSIVITY_PROP      = "diffusivity";
const char*  MoistureFractureModel::INIT_MOISTURE_PROP    = "initMoisture";
const char*  MoistureFractureModel::SHRINK_COEFF_PROP     = "shrinkCoeff";
const char*  MoistureFractureModel::RES_MOISTURE_PROP     = "residualMoisture";
const char*  MoistureFractureModel::NORMAL_MOISTURE_PROP  = "normalMoisture";
const char*  MoistureFractureModel::DTIME_PROP            = "dtime";
const char*  MoistureFractureModel::FRACTURE_TYPE_PROP    = "fractureType";
const char*  MoistureFractureModel::GRIFFITH_ENERGY_PROP  = "griffithEnergy";
const char*  MoistureFractureModel::LENGTH_SCALE_PROP     = "lengthScale";
const char*  MoistureFractureModel::TENSILE_STRENGTH_PROP = "tensileStrength";
const char*  MoistureFractureModel::RESIDUAL_STIFF_PROP   = "residualStiffness";
const char*  MoistureFractureModel::PENALTY_PROP          = "penalty";
const char*  MoistureFractureModel::KEEP_OFF_DIAGS_PROP   = "keepOffDiags";
const char*  MoistureFractureModel::SAMPLE_POINT_PROP     = "samplePoint";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  MoistureFractureModel::STRESS_NAMES[4][6] =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


MoistureFractureModel::MoistureFractureModel

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat) :

    Super(name),
    largeStrain_(false),
    axisym_(false),
    keepOffDiags_(false),
    diffusivity_(0.0),
    w0_(0.0),
    alphaMax_(0.0),
    wrs_(-1.0e30),
    wn_(-1.0e30),
    dtime_(1.0),
    fracType_(AT2),
    gc_(0.0),
    l0_(0.0),
    sigmaT_(0.0),
    resStiff_(1.0e-7),
    penalty_(0.0),
    cw_(2.0),
    eta_(0.0),
    p_(2.0),
    a1_(2.0),
    a2_(-0.5),
    a3_(0.0),
    psi0_(0.0),
    hasSample_(false),
    sampleNode_(-1),
    lastTime_(0.0),
    ownTime_(false)

{
  using jive::util::joinNames;
  using jive::geom::IShapeFactory;

  Properties    myProps = props.getProps(myName_);
  Properties    myConf  = conf .makeProps(myName_);

  const String  context = getContext();

  // Get the element group assigned to this FE model.
  // Extract element set, node set, and rank of the mesh (1D, 2D, 3D)

  egroup_ = ElemGroup::get(myConf, myProps, globdat, context);

  elems_  = egroup_.getElements();
  nodes_  = elems_ .getNodes();
  rank_   = nodes_ .rank();

  if (rank_ < 1 || rank_ > 3)
  {
    throw IllegalInputException(
      context,
      String::format(
        "invalid node rank: %d (should be 1, 2 or 3)", rank_
      )
    );
  }

  // Create an internal shape object for computing the element shape
  // functions.

  shape_ = IShapeFactory::newInstance(
             joinNames(myName_, SHAPE_PROP),
             conf,
             props
           );

  if (shape_->globalRank() != rank_)
  {
    throw IllegalInputException(
      context,
      String::format(
        "shape has invalid rank: %d (should be %d)",
        shape_->globalRank(),
        rank_
      )
    );
  }

  elems_.checkSomeElements(
    context,
    egroup_.getIndices(),
    shape_->nodeCount()
  );

  // Get the DOF space and add the DOFs: the displacements, the
  // moisture change and the phase field.

  dofs_ = XDofSpace::get(nodes_.getData(), globdat);

  dofTypes_.resize(rank_ + 2);

  dispTypes_ .ref(dofTypes_[slice(BEGIN, rank_)]);
  moistTypes_.ref(dofTypes_[slice(rank_, rank_ + 1)]);
  phiTypes_  .ref(dofTypes_[slice(rank_ + 1, END)]);

  for (int i = 0; i < rank_; i++)
  {
    dispTypes_[i] = dofs_->addType(DOF_NAMES[i]);
  }

  moistTypes_[0] = dofs_->addType(MOIST_NAME);
  phiTypes_  [0] = dofs_->addType(PHI_NAME);

  dofs_->addDofs(
    elems_.getUniqueNodesOf(egroup_.getIndices()),
    dofTypes_
  );

  // Create the material; it must be a phase-field material.

  Ref<Material> mat = newMaterial(rank_, MATERIAL_PROP, myConf, myProps, globdat);

  material_ = dynamicCast<PhaseFractureMaterial>(mat);

  if (material_ == nullptr)
  {
    throw IllegalInputException(
      context,
      "material `" + joinNames(myName_, MATERIAL_PROP) +
      "' is not a phase-field material; MoistureFracture needs "
      "BourdinPhase, AmorPhase, MiehePhase, NeoHookePhase or "
      "MooneyRivlinPhase"
    );
  }

  largeStrain_ = material_->isLargeStrain();

  const int ipCount = shape_->ipointCount() * egroup_.size();

  material_->allocPoints(ipCount);

  initializeIPMPMap_();

  // Select the correct functions for computing the B-matrices
  // and the N-matrix.

  getShapeGrads_ = getShapeGradsFunc(rank_);
  getShapeFuncs_ = getShapeFunc(rank_);

  if (largeStrain_)
  {
    getBMatrixLin_ = getBMatrixLinFunc(rank_);
  }

  // Voigt identity: the normal components xx, yy, zz (also zz in
  // plane strain and the hoop component if axisymmetric)

  const int strCount = STRAIN_COUNTS[rank_];

  voigtId_.resize(strCount);
  voigtId_ = 0.0;
  voigtId_[slice(BEGIN, std::min(strCount, 3))] = 1.0;

  // History field

  hist0_.resize(ipCount);
  hist_ .resize(ipCount);

  hist0_ = 0.0;
  hist_  = 0.0;
}


MoistureFractureModel::~MoistureFractureModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void MoistureFractureModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{
  using jem::maxOf;

  Properties  myProps  = props  .findProps(myName_);
  Properties  matProps = myProps.findProps(MATERIAL_PROP);

  material_->configure(matProps, globdat);

  axisym_ = (rank_ == 2 &&
             material_->getState() == Material::AxiSymmetric);

  if (axisym_)
  {
    System::info() << myName_
                   << " : axisymmetric formulation (x = z, y = r)\n";
  }

  // Moisture parameters

  myProps.get (diffusivity_, DIFFUSIVITY_PROP,   0.0, maxOf(diffusivity_));
  myProps.get (w0_,          INIT_MOISTURE_PROP);
  myProps.find(alphaMax_,    SHRINK_COEFF_PROP);
  myProps.find(wrs_,         RES_MOISTURE_PROP);

  wn_ = wrs_;

  myProps.find(wn_,          NORMAL_MOISTURE_PROP);
  myProps.find(dtime_,       DTIME_PROP,         0.0, maxOf(dtime_));

  if (diffusivity_ <= 0.0)
  {
    myProps.propertyError(DIFFUSIVITY_PROP, "must be positive");
  }

  if (dtime_ <= 0.0)
  {
    myProps.propertyError(DTIME_PROP, "must be positive");
  }

  if (wn_ < wrs_)
  {
    myProps.propertyError(NORMAL_MOISTURE_PROP,
                          "must not be smaller than residualMoisture");
  }

  // Fracture model (as PhaseFractureModel)

  String type = fractureName_(fracType_);

  myProps.find(type, FRACTURE_TYPE_PROP);

  if      (type == fractureName_(AT1))
  {
    fracType_ = AT1;
  }
  else if (type == fractureName_(AT2))
  {
    fracType_ = AT2;
  }
  else if (type == fractureName_(CZM_LINEAR))
  {
    fracType_ = CZM_LINEAR;
  }
  else if (type == fractureName_(CZM_EXPONENTIAL))
  {
    fracType_ = CZM_EXPONENTIAL;
  }
  else if (type == fractureName_(CZM_CORNELISSEN))
  {
    fracType_ = CZM_CORNELISSEN;
  }
  else if (type == fractureName_(CZM_HYPERBOLIC))
  {
    fracType_ = CZM_HYPERBOLIC;
  }
  else
  {
    myProps.propertyError(
      FRACTURE_TYPE_PROP,
      "invalid fracture type: " + type + " (should be at1, at2, "
      "czmLinear, czmExponential, czmCornelissen or czmHyperbolic)"
    );
  }

  myProps.get (gc_,       GRIFFITH_ENERGY_PROP, 0.0, maxOf(gc_));
  myProps.get (l0_,       LENGTH_SCALE_PROP,    0.0, maxOf(l0_));
  myProps.find(resStiff_, RESIDUAL_STIFF_PROP,  0.0, 1.0);
  myProps.find(keepOffDiags_, KEEP_OFF_DIAGS_PROP);

  if (gc_ <= 0.0)
  {
    myProps.propertyError(GRIFFITH_ENERGY_PROP, "must be positive");
  }

  if (l0_ <= 0.0)
  {
    myProps.propertyError(LENGTH_SCALE_PROP, "must be positive");
  }

  const bool czm = (fracType_ != AT1 && fracType_ != AT2);

  if (czm)
  {
    myProps.get(sigmaT_, TENSILE_STRENGTH_PROP, 0.0, maxOf(sigmaT_));

    if (sigmaT_ <= 0.0)
    {
      myProps.propertyError(TENSILE_STRENGTH_PROP,
                            "must be positive for a cohesive model");
    }
  }
  else
  {
    myProps.find(sigmaT_, TENSILE_STRENGTH_PROP);
  }

  // Derived constants

  const double E = material_->getYoung();

  switch (fracType_)
  {
  case AT1:

    cw_ = 8.0 / 3.0; eta_ = 1.0; p_ = 2.0;
    a1_ = 2.0;       a2_ = -0.5; a3_ = 0.0;

    psi0_ = 3.0 * gc_ / (16.0 * l0_);

    break;

  case AT2:

    cw_ = 2.0;       eta_ = 0.0; p_ = 2.0;
    a1_ = 2.0;       a2_ = -0.5; a3_ = 0.0;

    psi0_ = 0.0;

    break;

  default:

    cw_  = PI;
    eta_ = 2.0;
    a1_  = 4.0 * E * gc_ / (cw_ * l0_ * sigmaT_ * sigmaT_);

    if      (fracType_ == CZM_LINEAR)
    {
      p_ = 2.0; a2_ = -0.5; a3_ = 0.0;
    }
    else if (fracType_ == CZM_EXPONENTIAL)
    {
      p_ = 2.5; a2_ = std::pow(2.0, 5.0 / 3.0) - 3.0; a3_ = 0.0;
    }
    else if (fracType_ == CZM_CORNELISSEN)
    {
      p_ = 2.0; a2_ = 1.3868; a3_ = 0.6567;
    }
    else
    {
      p_ = 4.0; a2_ = std::pow(2.0, 7.0 / 3.0) - 4.5; a3_ = 0.0;
    }

    psi0_ = 0.5 * sigmaT_ * sigmaT_ / E;
  }

  // Lower bound penalty (Gerasimov and De Lorenzis 2019), zero for at2

  const double tol = 0.01;

  penalty_ = (8.0 / 3.0) * gc_ * eta_ / (cw_ * l0_) * 27.0 / (64.0 * tol * tol);

  myProps.find(penalty_, PENALTY_PROP, 0.0, maxOf(penalty_));

  // The history starts at the elastic threshold

  hist0_ = psi0_;
  hist_  = psi0_;

  // Sampled node: the node of the group closest to samplePoint

  Vector spoint;

  hasSample_  = myProps.find(spoint, SAMPLE_POINT_PROP);
  sampleNode_ = -1;

  if (hasSample_)
  {
    if (spoint.size() != rank_)
    {
      myProps.propertyError(SAMPLE_POINT_PROP,
                            "must have one coordinate per dimension");
    }

    findSampleNode_(spoint, globdat);
  }
}


//-----------------------------------------------------------------------
//   findSampleNode_
//-----------------------------------------------------------------------

/** Each process looks for the closest of the nodes it owns (a node on
 *  a border is listed by several processes, but owned by one). The
 *  global minimum distance is found with allmin, and the process with
 *  the lowest rank that has a node at that distance reports it.
 */

void MoistureFractureModel::findSampleNode_

  (const Vector&      point,
   const Properties&  globdat)

{
  using jem::maxOf;
  using jive::mp::ItemMask;

  Ref<jem::mp::Context> mpx = jive::mp::Globdat::getMPContext(globdat);

  Ref<ItemMask>  imask  = ItemMask::get(nodes_.getData(), globdat);

  IdxVector      inodes = elems_.getUniqueNodesOf(egroup_.getIndices());
  BoolVector     owned(inodes.size());
  Vector         x(rank_);

  imask->getSomeValues(owned, inodes);

  double         dmin   = maxOf<double>();
  idx_t          inode  = -1;

  for (idx_t i = 0; i < inodes.size(); i++)
  {
    if (! owned[i])
    {
      continue;
    }

    nodes_.getNodeCoords(x, inodes[i]);

    x -= point;

    const double d = dot(x, x);

    if (d < dmin)
    {
      dmin  = d;
      inode = inodes[i];
    }
  }

  const double  gmin   = jem::mp::allmin(*mpx, dmin);
  const int     myRank = mpx->myRank();
  const int     cand   = (inode >= 0 && dmin == gmin) ? myRank
                                                       : mpx->size();
  const int     chosen = jem::mp::allmin(*mpx, cand);

  if (chosen >= mpx->size())
  {
    throw IllegalInputException(
      getContext(),
      "no node found for samplePoint"
    );
  }

  sampleNode_ = (chosen == myRank) ? inode : idx_t(-1);
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void MoistureFractureModel::getConfig(const Properties& conf,
                                      const Properties& globdat) const
{
  Properties  myConf  = conf  .makeProps(myName_);
  Properties  matConf = myConf.makeProps(MATERIAL_PROP);

  material_->getConfig(matConf, globdat);

  myConf.set(DIFFUSIVITY_PROP,     diffusivity_);
  myConf.set(INIT_MOISTURE_PROP,   w0_);
  myConf.set(SHRINK_COEFF_PROP,    alphaMax_);
  myConf.set(RES_MOISTURE_PROP,    wrs_);
  myConf.set(NORMAL_MOISTURE_PROP, wn_);
  myConf.set(DTIME_PROP,           dtime_);
  myConf.set(FRACTURE_TYPE_PROP,   fractureName_(fracType_));
  myConf.set(GRIFFITH_ENERGY_PROP, gc_);
  myConf.set(LENGTH_SCALE_PROP,    l0_);
  myConf.set(RESIDUAL_STIFF_PROP,  resStiff_);
  myConf.set(PENALTY_PROP,         penalty_);
  myConf.set(KEEP_OFF_DIAGS_PROP,  keepOffDiags_);

  if (fracType_ != AT1 && fracType_ != AT2)
  {
    myConf.set(TENSILE_STRENGTH_PROP, sigmaT_);
  }
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool MoistureFractureModel::takeAction

  (const String&      action,
   const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::Actions;
  using jive::model::ActionParams;
  using jive::model::StateVector;

  // compute the tangent matrix and internal force vector

  if (action == Actions::GET_MATRIX0)
  {
    Ref<MatrixBuilder>  mbuilder;
    Vector              force;
    Vector              state;
    Vector              state0;

    params.get(mbuilder, ActionParams::MATRIX0);
    params.get(force,    ActionParams::INT_VECTOR);

    StateVector::get   (state,  dofs_, globdat);
    StateVector::getOld(state0, dofs_, globdat);

    runOnAll(globdat, [&]()
    {
      getMatrix_(mbuilder, force, state, state0);
    });

    return true;
  }

  // compute the internal force vector

  if (action == Actions::GET_INT_VECTOR)
  {
    Vector              force;
    Vector              state;
    Vector              state0;

    params.get(force, ActionParams::INT_VECTOR);

    StateVector::get   (state,  dofs_, globdat);
    StateVector::getOld(state0, dofs_, globdat);

    runOnAll(globdat, [&]()
    {
      getMatrix_(nullptr, force, state, state0);
    });

    return true;
  }

  // compute mass matrix

  if (action == Actions::GET_MATRIX2)
  {
    Ref<MatrixBuilder> mbuilder;

    params.get(mbuilder, ActionParams::MATRIX2);

    getMatrix2_(*mbuilder);

    return true;
  }

  // the time: set up, and advanced by dtime unless a stepper does

  if (action == Actions::INIT)
  {
    initTime_(globdat);

    return true;
  }

  if (action == Actions::ADVANCE)
  {
    advanceTime_(globdat);

    return true;
  }

  // the solution converged: accept the history and the time

  if (action == Actions::COMMIT)
  {
    hist0_ = hist_;

    material_->commit();

    commitTime_  (globdat);
    setVariables_(globdat);

    return true;
  }

  // the solution was rejected: restore the history and the time

  if (action == Actions::CANCEL)
  {
    hist_ = hist0_;

    material_->cancel();

    cancelTime_(globdat);

    return true;
  }

  // post processing: stress, strain, history and moisture tables

  if (action == Actions::GET_TABLE)
  {
    return getTable_(params, globdat);
  }

  // a stepper (AdaptiveStepping) changes the step size

  if (action == XActions::SET_STEP_SIZE)
  {
    setStepSize_(params, globdat);

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getDegradation
//-----------------------------------------------------------------------

/** As PhaseFractureModel::getDegradation(): g = n/d + k with
 *
 *    n = (1-phi)^p,
 *    d = n + a1 phi + a1 a2 phi^2 + a1 a2 a3 phi^3.
 */

void MoistureFractureModel::getDegradation

  (double&       g,
   double&       dg,
   double&       ddg,
   const double  phi) const

{
  const double x    = jem::max(1.0 - phi, 0.0);

  const double n    = std::pow(x, p_);
  const double dn   = (x > 0.0) ? -p_ * std::pow(x, p_ - 1.0) : 0.0;
  const double ddn  = (x > 0.0) ?  p_ * (p_ - 1.0) * std::pow(x, p_ - 2.0)
                      : 0.0;

  const double b    = a1_ * a2_;
  const double c    = a1_ * a2_ * a3_;

  const double d    = n   + a1_ * phi + b * phi * phi + c * phi * phi * phi;
  const double dd   = dn  + a1_ + 2.0 * b * phi + 3.0 * c * phi * phi;
  const double ddd  = ddn + 2.0 * b + 6.0 * c * phi;

  g   = n / d + resStiff_;
  dg  = (dn * d - n * dd) / (d * d);
  ddg = ((ddn * d - n * ddd) * d - 2.0 * (dn * d - n * dd) * dd)
        / (d * d * d);
}


//-----------------------------------------------------------------------
//   getShrinkCoeff, getShrinkInt_, getHygralStrain
//-----------------------------------------------------------------------

/** alpha(w): 0 below w_rs, linear up to alpha_max at w_n, then
 *  constant. The hygral strain is integrated piecewise over [w0, w]
 *  (not as a difference of antiderivatives, which would lose all
 *  digits with the default w_rs = -1e30):
 *
 *    int_lo^hi alpha = alpha_max (hi - lo) (hi + lo - 2 w_rs)
 *                      / (2 (w_n - w_rs))       on the ramp (w_rs, w_n)
 *    int_lo^hi alpha = alpha_max (hi - lo)       on [w_n, inf)
 */

double MoistureFractureModel::getShrinkCoeff(const double w) const
{
  if (w <= wrs_)
  {
    return 0.0;
  }

  if (w >= wn_)
  {
    return alphaMax_;
  }

  return alphaMax_ * (w - wrs_) / (wn_ - wrs_);
}


double MoistureFractureModel::getShrinkInt_

  (const double  a,
   const double  b) const

{
  double sum = 0.0;

  // the ramp

  const double lo = std::max(a, wrs_);
  const double hi = std::min(b, wn_);

  if (hi > lo)
  {
    sum += alphaMax_ * (hi - lo) * ((hi - wrs_) + (lo - wrs_))
           / (2.0 * (wn_ - wrs_));
  }

  // the constant part

  const double lc = std::max(a, wn_);

  if (b > lc)
  {
    sum += alphaMax_ * (b - lc);
  }

  return sum;
}


double MoistureFractureModel::getHygralStrain(const double w) const
{
  return (w >= w0_) ? getShrinkInt_(w0_, w) : -getShrinkInt_(w, w0_);
}


//-----------------------------------------------------------------------
//   getStrain_
//-----------------------------------------------------------------------


double MoistureFractureModel::getStrain_

  (Vector&        strain,
   Matrix&        bd,
   Matrix&        defGrad,
   const Vector&  disp,
   const Matrix&  grad,
   const Vector&  sfunc,
   const double   radius) const

{
  double ftt = 1.0;

  if (largeStrain_)
  {
    // Green-Lagrange strain E = 1/2 (F^T F - I) and dE = B_L(F) du

    getDeformationGradient(defGrad, disp, grad);
    getGreenLagrangeStrain(strain,  defGrad);

    getBMatrixLin_(bd, defGrad, grad);

    if (axisym_)
    {
      ftt       = getHoopStretch(disp, sfunc, radius);
      strain[2] = 0.5 * (ftt * ftt - 1.0);

      setHoopRow(bd, sfunc, ftt / radius);
    }

    checkDeformationGradient(defGrad, ftt);
  }
  else
  {
    getShapeGrads_(bd, grad);

    if (axisym_)
    {
      setHoopRow(bd, sfunc, 1.0 / radius);
    }

    matmul(strain, bd, disp);
  }

  return ftt;
}


//-----------------------------------------------------------------------
//   getHygroStress_
//-----------------------------------------------------------------------

/** Small strain: eps_e = eps - eps_w m, and
 *
 *    sigma = sigma(eps_e),  d sigma/dw = - alpha D m,
 *    Psi+  = Psi+(eps_e),   d Psi+/dw  = - alpha sigma+ . m.
 *
 *  Large strain: F = F_e lambda I, lambda = 1 + eps_w,
 *  E_e = E / lambda^2 + (lambda^-2 - 1)/2 m, and (S_e, D_e, Psi_e+ of
 *  the material)
 *
 *    S     = lambda S_e,           dS/dE = D_e / lambda,
 *    dS/dw = alpha ( S_e - D_e (2E + m) / lambda^2 ),
 *    Psi+  = lambda^3 Psi_e+,      sigma+ = dPsi+/dE = lambda S_e+,
 *    dPsi+/dw = alpha ( 3 lambda^2 Psi_e+ - S_e+ . (2E + m) ).
 *
 *  The Voigt products are exact with engineering shear strains.
 */

double MoistureFractureModel::getHygroStress_

  (Vector&        stress,
   Matrix&        stiff,
   Vector&        stressP,
   Vector&        dStress,
   double&        dPsi,
   const Vector&  strain,
   const double   w,
   const double   g,
   const idx_t    ipoint) const

{
  const double  ew    = getHygralStrain(w);
  const double  alpha = getShrinkCoeff(w);

  Vector        strainE(strain.size());

  if (! largeStrain_)
  {
    strainE = strain - ew * voigtId_;

    const double psi =
      material_->updateDegraded(stress, stiff, stressP, strainE, g, ipoint);

    matmul(dStress, stiff, voigtId_);

    dStress *= -alpha;
    dPsi     = -alpha * dot(stressP, voigtId_);

    return psi;
  }

  const double  lam   = 1.0 + ew;
  const double  il2   = 1.0 / (lam * lam);

  Vector        c(strain.size());     // 2E + m

  c       = 2.0 * strain + voigtId_;
  strainE = il2 * strain + (0.5 * (il2 - 1.0)) * voigtId_;

  const double psiE =
    material_->updateDegraded(stress, stiff, stressP, strainE, g, ipoint);

  // d S / d w with S_e and D_e (before scaling)

  matmul(dStress, stiff, c);

  dStress  = alpha * (stress - il2 * dStress);
  dPsi     = alpha * (3.0 * lam * lam * psiE - dot(stressP, c));

  stress  *= lam;
  stiff   *= 1.0 / lam;
  stressP *= lam;

  return lam * lam * lam * psiE;
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------

/** Internal force vectors (per element):
 *
 *    f_u   = int B^T sigma
 *    f_w   = int N (dw - dw0) / (D dt) + int dN^T dN dw
 *    f_phi = int N ( Gc/(cw l0) w'(phi) + g'(phi) H + gamma \<phi\>- )
 *          + int (2 Gc l0 / cw) dN^T dN phi
 *
 *  with H = max(Psi+, H0) the history field. Tangent blocks:
 *
 *    K_uu     = int B^T D B          (+ geometric part, large strain)
 *    K_uw     = int B^T (d sigma/dw) N^T
 *    K_ww     = int N N^T / (D dt) + dN^T dN
 *    K_phiphi = int ( Gc/(cw l0) w'' + g'' H + gamma H(-phi) ) N N^T
 *             + int (2 Gc l0 / cw) dN^T dN
 *    K_uphi   = int g' B^T sigma+ N^T                  (keepOffDiags)
 *    K_phiu   = int g' N sigma+^T B   (loading only)   (keepOffDiags)
 *    K_phiw   = int g' (dPsi+/dw) N N^T (loading only) (keepOffDiags)
 */

void MoistureFractureModel::getMatrix_

  (Ref<MatrixBuilder>  mbuilder,
   const Vector&       force,
   const Vector&       state,
   const Vector&       state0)

{
  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];

  // number of displacement and scalar (moisture, phase-field) dofs

  const int   dispCount  = nodeCount * rank_;
  const int   scalCount  = nodeCount;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs     = shape_->getShapeFunctions();

  // element state

  Vector      disp(dispCount);
  Vector      moist(scalCount);
  Vector      moist0(scalCount);
  Vector      phi(scalCount);

  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      stressP(strCount);
  Vector      dStress(strCount);
  Vector      strain(strCount);

  // internal force vectors

  Vector      elemForce1(dispCount);
  Vector      elemForce2(scalCount);
  Vector      elemForce3(scalCount);

  // element matrices

  Matrix      elemMat11(dispCount, dispCount);   // disp -disp
  Matrix      elemMat12(dispCount, scalCount);   // disp -moist
  Matrix      elemMat13(dispCount, scalCount);   // disp -phi
  Matrix      elemMat22(scalCount, scalCount);   // moist-moist
  Matrix      elemMat31(scalCount, dispCount);   // phi  -disp
  Matrix      elemMat32(scalCount, scalCount);   // phi  -moist
  Matrix      elemMat33(scalCount, scalCount);   // phi  -phi

  // B matrices of the displacement and the scalar dofs

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  Matrix      be(rank_, scalCount);
  Matrix      bet        = be.transpose();
  Vector      gradW(rank_);
  Vector      gradPhi(rank_);
  Vector      bs(dispCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  IdxVector   moistDofs(scalCount);
  IdxVector   phiDofs(scalCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  MChain1     mc1;
  MChain2     mc2;
  MChain3     mc3;

  const double gcl  = gc_ / (cw_ * l0_);         // Gc / (cw l0)
  const double gcl2 = 2.0 * gc_ * l0_ / cw_;     // 2 Gc l0 / cw
  const double idt  = 1.0 / (diffusivity_ * dtime_);

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,     ielem);
    nodes_.getSomeCoords(coords,    inodes);
    dofs_->getDofIndices(dispDofs,  inodes, dispTypes_);
    dofs_->getDofIndices(moistDofs, inodes, moistTypes_);
    dofs_->getDofIndices(phiDofs,   inodes, phiTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    disp   = select(state,  dispDofs);
    moist  = select(state,  moistDofs);
    moist0 = select(state0, moistDofs);
    phi    = select(state,  phiDofs);

    elemForce1 = 0.0;
    elemForce2 = 0.0;
    elemForce3 = 0.0;

    if (mbuilder != nullptr)
    {
      elemMat11 = 0.0;
      elemMat12 = 0.0;
      elemMat13 = 0.0;
      elemMat22 = 0.0;
      elemMat31 = 0.0;
      elemMat32 = 0.0;
      elemMat33 = 0.0;
    }

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int    ipoint = ipMpMap_(ielem, ip);
      const double wip    = ipWeights[ip];

      const Vector N      = sfuncs(ALL, ip);
      const Matrix grad   = grads(ALL, ALL, ip);

      getStrain_(strain, bd, defGrad, disp, grad, N,
                 axisym_ ? radii[ip] : 1.0);

      be = grad;

      // moisture and phase field

      const double dw  = dot(N, moist);
      const double dw0 = dot(N, moist0);
      const double pf  = dot(N, phi);

      double g, dg, ddg;

      getDegradation(g, dg, ddg, pf);

      const double wd  = eta_ + 2.0 * (1.0 - eta_) * pf;  // w'(phi)
      const double wdd = 2.0 * (1.0 - eta_);              // w''(phi)

      // degraded stress with the hygral strain removed, Psi+

      double dPsi = 0.0;

      const double psi =
        getHygroStress_(stress, stiff, stressP, dStress, dPsi,
                        strain, w0_ + dw, g, ipoint);

      // history: H = max(Psi+, H0)

      const double h0      = hist0_[ipoint];
      const bool   loading = (psi >= h0);
      const double h       = loading ? psi : h0;

      hist_[ipoint] = h;

      const double pen = (pf < 0.0) ? penalty_ : 0.0;

      matmul(gradW,   be, moist);
      matmul(gradPhi, be, phi);

      // internal forces

      elemForce1 += wip * mc1.matmul(bdt, stress);

      elemForce2 += (wip * idt * (dw - dw0)) * N
                    + wip * matmul(bet, gradW);

      elemForce3 += (wip * (gcl * wd + dg * h + pen * pf)) * N
                    + (wip * gcl2) * matmul(bet, gradPhi);

      if (mbuilder == nullptr)
      {
        continue;
      }

      // element matrices

      const Matrix NN  = matmul(N, N);
      const Matrix BB  = mc2.matmul(bet, be);

      elemMat11 += wip * mc3.matmul(bdt, stiff, bd);

      if (largeStrain_)
      {
        addGeomNonlinElemMat(elemMat11, stress, grad, wip);

        if (axisym_)
        {
          addAxiGeomNonlinElemMat(elemMat11, stress[2], N,
                                  radii[ip], wip);
        }
      }

      elemMat12 += wip * matmul(mc1.matmul(bdt, dStress), N);

      elemMat22 += wip * (idt * NN + BB);

      elemMat33 += wip * ((gcl * wdd + ddg * h + pen) * NN + gcl2 * BB);

      if (keepOffDiags_)
      {
        bs = mc1.matmul(bdt, stressP);

        elemMat13 += (wip * dg) * matmul(bs, N);

        if (loading)
        {
          elemMat31 += (wip * dg) * matmul(N, bs);
          elemMat32 += (wip * dg * dPsi) * NN;
        }
      }
    }  // end of loop on integration points

    // Assembly ...

    if (mbuilder != nullptr)
    {
      mbuilder->addBlock(dispDofs,  dispDofs,  elemMat11);
      mbuilder->addBlock(dispDofs,  moistDofs, elemMat12);
      mbuilder->addBlock(moistDofs, moistDofs, elemMat22);
      mbuilder->addBlock(phiDofs,   phiDofs,   elemMat33);

      if (keepOffDiags_)
      {
        mbuilder->addBlock(dispDofs, phiDofs,   elemMat13);
        mbuilder->addBlock(phiDofs,  dispDofs,  elemMat31);
        mbuilder->addBlock(phiDofs,  moistDofs, elemMat32);
      }
    }

    select(force, dispDofs)  += elemForce1;
    select(force, moistDofs) += elemForce2;
    select(force, phiDofs)   += elemForce3;
  }
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix of the displacement dofs
// current implementation: consistent mass matrix

void MoistureFractureModel::getMatrix2_

  (MatrixBuilder&          mbuilder)
{
  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   dofCount   = rank_ * nodeCount;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);

  Matrix      elemMat(dofCount, dofCount);

  Matrix      R(rank_, rank_);

  Matrix      sfuncs     = shape_->getShapeFunctions();
  Matrix      N(rank_, rank_ * nodeCount);
  Matrix      Nt         = N.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   idofs(dofCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  MChain3     mc3;

  const double rho = material_->getDensity();

  R = 0.0;

  for (int i = 0; i < rank_ ; i++)
  {
    R(i, i) = rho;
  }

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes, ielem);
    nodes_.getSomeCoords(coords, inodes);
    dofs_->getDofIndices(idofs,  inodes, dispTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    elemMat   = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      getShapeFuncs_(N, sfuncs(ALL, ip));

      elemMat   += ipWeights[ip] * mc3.matmul(Nt, R, N);
    }

    mbuilder.addBlock(idofs, idofs, elemMat);
  }
}


//-----------------------------------------------------------------------
//   setVariables_
//-----------------------------------------------------------------------

/** meanW = int w dV / int dV over the elements of all processes (each
 *  element belongs to one process), and w, phi at the sampled node,
 *  sent by the reporting process to all processes. All processes must
 *  call this function (COMMIT).
 */

void MoistureFractureModel::setVariables_

  (const Properties&  globdat)

{
  using jive::model::StateVector;

  Vector      state;

  StateVector::get(state, dofs_, globdat);

  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs     = shape_->getShapeFunctions();
  Vector      moist(nodeCount);
  IdxVector   inodes(nodeCount);
  IdxVector   moistDofs(nodeCount);
  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  double      vol  = 0.0;
  double      wint = 0.0;

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,     ielem);
    nodes_.getSomeCoords(coords,    inodes);
    dofs_->getDofIndices(moistDofs, inodes, moistTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    moist = select(state, moistDofs);

    for (int ip = 0; ip < ipCount; ip++)
    {
      vol  += ipWeights[ip];
      wint += ipWeights[ip] * (w0_ + dot(sfuncs(ALL, ip), moist));
    }
  }

  Ref<jem::mp::Context> mpx = jive::mp::Globdat::getMPContext(globdat);

  vol  = jem::mp::allsum(*mpx, vol);
  wint = jem::mp::allsum(*mpx, wint);

  Properties  myVars = Globdat::getVariables(myName_, globdat);

  myVars.set("meanW", (vol > 0.0) ? wint / vol : w0_);

  // the reporting process sends the values to all processes

  if (hasSample_)
  {
    double pw   = 0.0;
    double pphi = 0.0;

    if (sampleNode_ >= 0)
    {
      pw   = w0_ + state[dofs_->getDofIndex(sampleNode_, moistTypes_[0])];
      pphi = state[dofs_->getDofIndex(sampleNode_, phiTypes_[0])];
    }

    myVars.set("pointW",   jem::mp::allsum(*mpx, pw));
    myVars.set("pointPhi", jem::mp::allsum(*mpx, pphi));
  }
}


//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  MoistureFractureModel::initializeIPMPMap_()

{
  jive::IdxVector   ielems     = egroup_.getIndices();

  const idx_t   ielemCount = ielems.size();
  const idx_t   ipCount    = shape_->ipointCount();

  idx_t   ipoint     = 0;

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    for (int ip = 0; ip < ipCount; ip++, ipoint++)
    {
      ipMpMap_(ielem, ip) = ipoint;
    }
  }
}


//-----------------------------------------------------------------------
//   getTable_
//-----------------------------------------------------------------------


bool MoistureFractureModel::getTable_

  (const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::ActionParams;

  Ref<XTable>  table;
  Vector       weights;
  String       name;

  params.get(table,   ActionParams::TABLE);
  params.get(name,    ActionParams::TABLE_NAME);
  params.get(weights, ActionParams::TABLE_WEIGHTS);

  const bool onNodes = (table->getRowItems() == nodes_.getData());
  const bool onElems = (table->getRowItems() == elems_.getData());

  if (! onNodes && ! onElems)
  {
    return false;
  }

  if (name == "stress")
  {
    onNodes ? getStress_(*table, weights, globdat)
    : getElemStress_(*table, weights, globdat);
    return true;
  }

  if (name == "strain")
  {
    onNodes ? getStrain_(*table, weights, globdat)
    : getElemStrain_(*table, weights, globdat);
    return true;
  }

  if (name == "history")
  {
    onNodes ? getHistory_(*table, weights, globdat)
    : getElemHistory_(*table, weights, globdat);
    return true;
  }

  if (name == "moisture")
  {
    onNodes ? getMoisture_(*table, weights, globdat)
    : getElemMoisture_(*table, weights, globdat);
    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getStrain_, getElemStrain_,
//   getHistory_, getElemHistory_, getMoisture_, getElemMoisture_
//-----------------------------------------------------------------------


void MoistureFractureModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, true, globdat);
}


void MoistureFractureModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, false, globdat);
}


void MoistureFractureModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, true, globdat);
}


void MoistureFractureModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, false, globdat);
}


void MoistureFractureModel::getHistory_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HISTORY, true, globdat);
}


void MoistureFractureModel::getElemHistory_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HISTORY, false, globdat);
}


void MoistureFractureModel::getMoisture_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, MOISTURE, true, globdat);
}


void MoistureFractureModel::getElemMoisture_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, MOISTURE, false, globdat);
}


//-----------------------------------------------------------------------
//   getPostData_
//-----------------------------------------------------------------------

/** Values are evaluated in the integration points.
 *  Nodal output: every integration point value is distributed to the
 *  element nodes with the shape functions as weights (the caller
 *  divides by the accumulated weights -> smoothed nodal field).
 *  Element output: the integration point mean is added with weight 1.
 *
 *  The stress is the degraded Cauchy stress of the current state
 *  (sigma = F S F^T / J for large strain). The history is not changed.
 */

void MoistureFractureModel::getPostData_

  (XTable&            table,
   const Vector&      weights,
   const PostData     what,
   const bool         nodal,
   const Properties&  globdat)

{
  using jive::model::StateVector;

  static const char* MOIST_COLS[3] = { "w", "alpha", "ew" };

  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;
  const int   valCount   = (what == HISTORY)  ? 1
                         : (what == MOISTURE) ? 3 : strCount;

  Vector      state;

  StateVector::get(state, dofs_, globdat);

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs = shape_->getShapeFunctions();

  Vector      disp(dispCount);
  Vector      moist(nodeCount);
  Vector      phi(nodeCount);
  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      stressP(strCount);
  Vector      dStress(strCount);
  Vector      strain(strCount);
  Vector      value(valCount);
  Matrix      bd(strCount, dispCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  IdxVector   moistDofs(nodeCount);
  IdxVector   phiDofs(nodeCount);
  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  Matrix      ndData(nodeCount, valCount);
  Vector      ndWeights(nodeCount);
  Vector      elData(valCount);

  // Add (or find) the table columns

  IdxVector   jcols(valCount);

  if (what == HISTORY)
  {
    jcols[0] = table.addColumn("history");
  }
  else if (what == MOISTURE)
  {
    for (int i = 0; i < 3; i++)
    {
      jcols[i] = table.addColumn(MOIST_COLS[i]);
    }
  }
  else
  {
    for (int i = 0; i < strCount; i++)
    {
      jcols[i] = table.addColumn(STRESS_NAMES[rank_][i]);
    }
  }

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,     ielem);
    nodes_.getSomeCoords(coords,    inodes);
    dofs_->getDofIndices(dispDofs,  inodes, dispTypes_);
    dofs_->getDofIndices(moistDofs, inodes, moistTypes_);
    dofs_->getDofIndices(phiDofs,   inodes, phiTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    disp  = select(state, dispDofs);
    moist = select(state, moistDofs);
    phi   = select(state, phiDofs);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int    ipoint = ipMpMap_(ielem, ip);
      const Vector N      = sfuncs(ALL, ip);
      const double w      = w0_ + dot(N, moist);

      if (what == HISTORY)
      {
        value[0] = hist_[ipoint];
      }
      else if (what == MOISTURE)
      {
        value[0] = w;
        value[1] = getShrinkCoeff(w);
        value[2] = getHygralStrain(w);
      }
      else
      {
        const double ftt =
          getStrain_(strain, bd, defGrad, disp, grads(ALL, ALL, ip),
                     N, axisym_ ? radii[ip] : 1.0);

        if (what == STRESS)
        {
          double g, dg, ddg, dPsi;

          getDegradation(g, dg, ddg, dot(N, phi));

          getHygroStress_(stress, stiff, stressP, dStress, dPsi,
                          strain, w, g, ipoint);

          if (largeStrain_)
          {
            getCauchyStress(value, defGrad, stress, ftt);
          }
          else
          {
            value = stress;
          }
        }
        else
        {
          value = strain;
        }
      }

      if (nodal)
      {
        ndData    += matmul(N, value);
        ndWeights += N;
      }
      else
      {
        elData    += value;
      }
    }

    if (nodal)
    {
      select(weights, inodes) += ndWeights;
      table.addBlock(inodes, jcols, ndData);
    }
    else
    {
      elData          /= (double) ipCount;
      weights[ielem]  += 1.0;
      table.addRowValues(ielem, jcols, elData);
    }
  }
}


//-----------------------------------------------------------------------
//   setStepSize_
//-----------------------------------------------------------------------


void MoistureFractureModel::setStepSize_

  (const Properties&  params,
   const Properties&  globdat)

{
  double dt;

  params.get(dt, XProps::STEP_SIZE);

  System::info() << myName_ << " : setting step size to " << dt << " ("
    << dt / dtime_ * 100 << "% of previous step size)" << "\n";

  dtime_ = dt;

  // In a step whose time this model advanced: the time follows the
  // new step size

  if (ownTime_)
  {
    double t0 = 0.0;

    globdat.get(t0, Globdat::OLD_TIME);
    globdat.set(Globdat::TIME, t0 + dtime_);
  }
}


//-----------------------------------------------------------------------
//   initTime_, advanceTime_, commitTime_, cancelTime_
//-----------------------------------------------------------------------

/** As SaturatedPorousFractureModel: the model advances the time by
 *  dtime in a step only if nothing else has changed the time since the
 *  last commit. A stepper (such as AdaptiveStepping) advances the time
 *  before the solver sends ADVANCE, and then owns it.
 */

void MoistureFractureModel::initTime_(const Properties& globdat)
{
  double t = 0.0;

  if (! globdat.find(t, Globdat::TIME))
  {
    globdat.set(Globdat::TIME,     t);
    globdat.set(Globdat::OLD_TIME, t);
  }

  lastTime_ = t;
  ownTime_  = false;
}


void MoistureFractureModel::advanceTime_(const Properties& globdat)
{
  double t = 0.0;

  globdat.find(t, Globdat::TIME);

  // The same step again (converged, not accepted, no CANCEL): keep
  // the time of this step, with the current step size

  if (ownTime_)
  {
    globdat.set(Globdat::TIME, lastTime_ + dtime_);
    return;
  }

  ownTime_ = (t == lastTime_);

  if (ownTime_)
  {
    globdat.set(Globdat::OLD_TIME, t);
    globdat.set(Globdat::TIME,     t + dtime_);
  }
}


void MoistureFractureModel::commitTime_(const Properties& globdat)
{
  double t = 0.0;

  globdat.find(t, Globdat::TIME);

  if (ownTime_)
  {
    globdat.set(Globdat::OLD_TIME, t);
  }

  lastTime_ = t;
  ownTime_  = false;
}


void MoistureFractureModel::cancelTime_(const Properties& globdat)
{
  if (ownTime_)
  {
    globdat.set(Globdat::TIME, lastTime_);
  }

  ownTime_ = false;
}


//-----------------------------------------------------------------------
//   fractureName_
//-----------------------------------------------------------------------


const char* MoistureFractureModel::fractureName_

  (const FractureType type)

{
  switch (type)
  {
  case AT1:             return "at1";
  case AT2:             return "at2";
  case CZM_LINEAR:      return "czmLinear";
  case CZM_EXPONENTIAL: return "czmExponential";
  case CZM_CORNELISSEN: return "czmCornelissen";
  default:              return "czmHyperbolic";
  }
}

//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newMoistureFractureModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newMoistureFractureModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<MoistureFractureModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declareMoistureFractureModel
//-----------------------------------------------------------------------


void declareMoistureFractureModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare("MoistureFracture", & newMoistureFractureModel);
}
