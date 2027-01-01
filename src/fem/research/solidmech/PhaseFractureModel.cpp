/** @file PhaseFractureModel.cpp
 *  @brief Phase-field fracture model.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 14 June 2022
 *
 *  Updates (when, what and who)
 *     - [06 August 2022] replaced hard-coded Amor phase
 *       field model with generic material update to
 *       different phase-field material models. (RB)
 *     - [21 February 2023] added 'keepOffDiags' option. (RB)
 *     - [22 February 2023] added getDissipation function
 *       for dissipation based arc-length solver. (RB)
 *     - [25 December 2023] removed getIntForce_. (RB)
 *     - [05 December 2026] Adapted to eagle; see
 *       PhaseFractureModel.h. (RB)
 *     - [12 December 2026] Arc-length function restored
 *       (`arcLenMode`, getArcFunc_). (RB)
 *     - [19 December 2026] Parallel runs: the dissipation is summed
 *       and its derivative is exchanged over the processes. (RB)
 */

/* Include c++ headers */

#include <cmath>

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/limits.h>
#include <jem/mp/utilities.h>
#include <jive/mp/Globdat.h>
#include <jive/model/Actions.h>
#include <jive/implict/ArclenActions.h>

/* Include other headers */

#include "fem/research/solidmech/FalconSolidMechModels.h"
#include "fem/research/solidmech/PhaseFractureModel.h"

#include "util/DissipationUtils.h"
#include "util/ParallelUtils.h"
#include "util/Constants.h"
#include "util/XNames.h"

//=======================================================================
//   class PhaseFractureModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  PhaseFractureModel::DOF_NAMES[3]          = { "ux", "uy", "uz" };
const char*  PhaseFractureModel::PHI_NAME              = "phi";
const char*  PhaseFractureModel::SHAPE_PROP            = "shape";
const char*  PhaseFractureModel::MATERIAL_PROP         = "material";
const char*  PhaseFractureModel::FRACTURE_TYPE_PROP    = "fractureType";
const char*  PhaseFractureModel::GRIFFITH_ENERGY_PROP  = "griffithEnergy";
const char*  PhaseFractureModel::LENGTH_SCALE_PROP     = "lengthScale";
const char*  PhaseFractureModel::TENSILE_STRENGTH_PROP = "tensileStrength";
const char*  PhaseFractureModel::RESIDUAL_STIFF_PROP   = "residualStiffness";
const char*  PhaseFractureModel::PENALTY_PROP          = "penalty";
const char*  PhaseFractureModel::KEEP_OFF_DIAGS_PROP   = "keepOffDiags";
const char*  PhaseFractureModel::ARCLEN_MODE_PROP      = "arcLenMode";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  PhaseFractureModel::STRESS_NAMES[4][6] =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


PhaseFractureModel::PhaseFractureModel

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat) :

    Super(name),
    largeStrain_(false),
    axisym_(false),
    keepOffDiags_(false),
    arcLenMode_(false),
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
    psi0_(0.0)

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

  // Make sure that the number of spatial dimensions (the rank of the
  // mesh) is valid.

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

  // Make sure that the rank of the shape matches the rank of the
  // mesh.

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

  // Make sure that each element has the same number of nodes as the
  // shape object.

  elems_.checkSomeElements(
    context,
    egroup_.getIndices(),
    shape_->nodeCount()
  );

  // Get the DOF space and add the DOFs: first the displacements, then
  // the phase field.

  dofs_ = XDofSpace::get(nodes_.getData(), globdat);

  dofTypes_.resize(rank_ + 1);

  dispTypes_.ref(dofTypes_[slice(BEGIN, rank_)]);
  phiTypes_ .ref(dofTypes_[slice(rank_, END)]);

  for (int i = 0; i < rank_; i++)
  {
    dispTypes_[i] = dofs_->addType(DOF_NAMES[i]);
  }

  phiTypes_[0] = dofs_->addType(PHI_NAME);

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
      "' is not a phase-field material; PhaseFracture needs "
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

  // History field

  hist0_.resize(ipCount);
  hist_ .resize(ipCount);

  hist0_ = 0.0;
  hist_  = 0.0;
}


PhaseFractureModel::~PhaseFractureModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void PhaseFractureModel::configure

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

  // Fracture model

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

  // Fracture parameters

  myProps.get (gc_,       GRIFFITH_ENERGY_PROP, 0.0, maxOf(gc_));
  myProps.get (l0_,       LENGTH_SCALE_PROP,    0.0, maxOf(l0_));
  myProps.find(resStiff_, RESIDUAL_STIFF_PROP,  0.0, 1.0);
  myProps.find(keepOffDiags_, KEEP_OFF_DIAGS_PROP);
  myProps.find(arcLenMode_,   ARCLEN_MODE_PROP);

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
    // Not used by AT1/AT2, but accepted (as in falcon) so that an
    // input written for several fracture types gives no warning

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
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void PhaseFractureModel::getConfig(const Properties& conf,
                                   const Properties&  globdat)  const
{
  Properties  myConf  = conf  .makeProps(myName_);
  Properties  matConf = myConf.makeProps(MATERIAL_PROP);

  material_->getConfig(matConf, globdat);

  myConf.set(FRACTURE_TYPE_PROP,   fractureName_(fracType_));
  myConf.set(GRIFFITH_ENERGY_PROP, gc_);
  myConf.set(LENGTH_SCALE_PROP,    l0_);
  myConf.set(RESIDUAL_STIFF_PROP,  resStiff_);
  myConf.set(PENALTY_PROP,         penalty_);
  myConf.set(KEEP_OFF_DIAGS_PROP,  keepOffDiags_);
  myConf.set(ARCLEN_MODE_PROP,     arcLenMode_);

  if (fracType_ != AT1 && fracType_ != AT2)
  {
    myConf.set(TENSILE_STRENGTH_PROP, sigmaT_);
  }
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool PhaseFractureModel::takeAction

  (const String&      action,
   const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::Actions;
  using jive::model::ActionParams;
  using jive::model::StateVector;
  using jive::implict::ArclenActions;

  // compute the tangent matrix and internal force vector

  if (action == Actions::GET_MATRIX0)
  {
    Ref<MatrixBuilder>  mbuilder;
    Vector              force;
    Vector              state;

    params.get(mbuilder, ActionParams::MATRIX0);
    params.get(force,    ActionParams::INT_VECTOR);

    StateVector::get(state, dofs_, globdat);

    runOnAll(globdat, [&]()
    {
      getMatrix_(mbuilder, force, state);
    });

    return true;
  }

  // compute the internal force vector

  if (action == Actions::GET_INT_VECTOR)
  {
    Vector              force;
    Vector              state;

    params.get(force, ActionParams::INT_VECTOR);

    StateVector::get(state, dofs_, globdat);

    runOnAll(globdat, [&]()
    {
      getMatrix_(nullptr, force, state);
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

  // dissipated energy for the arc-length solver

  if (action == ArclenActions::GET_ARC_FUNC && arcLenMode_)
  {
    getArcFunc_(params, globdat);

    return true;
  }

  // the solution converged: accept the history

  if (action == Actions::COMMIT)
  {
    hist0_ = hist_;

    material_->commit();

    return true;
  }

  // the solution was rejected: restore the history

  if (action == Actions::CANCEL)
  {
    hist_ = hist0_;

    material_->cancel();

    return true;
  }

  // post processing: stress, strain and history tables

  if (action == Actions::GET_TABLE)
  {
    return getTable_(params, globdat);
  }

  return false;
}


//-----------------------------------------------------------------------
//   getDegradation
//-----------------------------------------------------------------------

/** g = n/d + k with
 *
 *    n = (1-phi)^p,
 *    d = n + a1 phi + a1 a2 phi^2 + a1 a2 a3 phi^3.
 *
 *  1 - phi is limited to zero, so that g does not grow again (p even)
 *  or become undefined (p = 2.5) when phi exceeds one.
 */

void PhaseFractureModel::getDegradation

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
//   getStrain_
//-----------------------------------------------------------------------


double PhaseFractureModel::getStrain_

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

    // Axisymmetric: F_tt = 1 + u_r / R, E_tt = (F_tt^2 - 1) / 2,
    // dE_tt = F_tt du_r / R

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

    // Axisymmetric: eps_tt = u_r / r

    if (axisym_)
    {
      setHoopRow(bd, sfunc, 1.0 / radius);
    }

    matmul(strain, bd, disp);
  }

  return ftt;
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------

/** Internal force vectors (per element):
 *
 *    f_u   = int B^T sigma,       sigma = g sigma+ + sigma-
 *    f_phi = int N ( Gc/(cw l0) w'(phi) + g'(phi) H + gamma \<phi\>- )
 *          + int (2 Gc l0 / cw) dN^T dN phi
 *
 *  with H = max(Psi+, H0) the history field. Tangent blocks:
 *
 *    K_uu     = int B^T (g D+ + D-) B   (+ geometric part, large strain)
 *    K_phiphi = int ( Gc/(cw l0) w'' + g'' H + gamma H(-phi) ) N N^T
 *             + int (2 Gc l0 / cw) dN^T dN
 *    K_uphi   = int g' B^T sigma+ N^T                  (keepOffDiags)
 *    K_phiu   = int g' N sigma+^T B   (loading only)   (keepOffDiags)
 *
 *  For large strain, sigma is the 2nd Piola-Kirchhoff stress, B is
 *  B_L(F) and the gradients are taken in the reference configuration.
 */

void PhaseFractureModel::getMatrix_

  (Ref<MatrixBuilder>  mbuilder,
   const Vector&       force,
   const Vector&       state)

{
  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];

  // number of displacement and phase-field dofs

  const int   dispCount  = nodeCount * rank_;
  const int   phiCount   = nodeCount;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs     = shape_->getShapeFunctions();

  // element state: phase field and displacement

  Vector      phi(phiCount);
  Vector      disp(dispCount);

  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      stressP(strCount);
  Vector      strain(strCount);

  // internal force vectors (displacement and phase-field dofs)

  Vector      elemForce1(dispCount);
  Vector      elemForce2(phiCount);

  // element matrices (four blocks)

  Matrix      elemMat1(dispCount, dispCount); // disp-disp
  Matrix      elemMat2(dispCount, phiCount);  // disp-phi
  Matrix      elemMat3(phiCount,  dispCount); // phi -disp
  Matrix      elemMat4(phiCount,  phiCount);  // phi -phi

  // B matrices of the displacement and the phase-field dofs

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  Matrix      be(rank_, phiCount);
  Matrix      bet        = be.transpose();
  Vector      gradPhi(rank_);

  IdxVector   inodes(nodeCount);
  IdxVector   phiDofs(phiCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  MChain1     mc1;
  MChain2     mc2;
  MChain3     mc3;

  const double gcl  = gc_ / (cw_ * l0_);         // Gc / (cw l0)
  const double gcl2 = 2.0 * gc_ * l0_ / cw_;     // 2 Gc l0 / cw

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    const int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(phiDofs,  inodes, phiTypes_);
    dofs_->getDofIndices(dispDofs, inodes, dispTypes_);

    // Compute the derivatives of the element shape functions in the
    // integration points (reference configuration).

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi r w

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    // Get the nodal phase field and displacements.

    phi  = select(state, phiDofs);
    disp = select(state, dispDofs);

    // Initialize the internal forces and the element matrices

    elemForce1 = 0.0;
    elemForce2 = 0.0;
    elemMat4   = 0.0;

    if (mbuilder != nullptr)
    {
      elemMat1 = 0.0;
      elemMat2 = 0.0;
      elemMat3 = 0.0;
    }

    // Loop on integration points

    for (int ip = 0; ip < ipCount; ip++)
    {
      // get the corresponding material point ipoint
      // of element ielem integration point ip from the mapping

      const int    ipoint = ipMpMap_(ielem, ip);
      const double wip    = ipWeights[ip];

      const Vector N      = sfuncs(ALL, ip);
      const Matrix grad   = grads(ALL, ALL, ip);

      // strain and B-matrix of the displacements, gradients of the
      // phase-field shape functions

      getStrain_(strain, bd, defGrad, disp, grad, N,
                 axisym_ ? radii[ip] : 1.0);

      be = grad;

      // phase field, degradation and crack density derivatives

      const double pf  = dot(N, phi);

      double g, dg, ddg;

      getDegradation(g, dg, ddg, pf);

      const double dw  = eta_ + 2.0 * (1.0 - eta_) * pf;
      const double ddw = 2.0 * (1.0 - eta_);

      // degraded stress and tangent, driving energy Psi+

      const double psi =
        material_->updateDegraded(stress, stiff, stressP, strain, g, ipoint);

      // history: H = max(Psi+, H0)

      const double h0      = hist0_[ipoint];
      const bool   loading = (psi >= h0);  // as falcon: Psi = H0 loads
      const double h       = loading ? psi : h0;

      hist_[ipoint] = h;

      // element matrices

      if (mbuilder != nullptr)
      {
        elemMat1 += wip * mc3.matmul(bdt, stiff, bd);

        if (largeStrain_)
        {
          addGeomNonlinElemMat(elemMat1, stress, grad, wip);

          if (axisym_)
          {
            addAxiGeomNonlinElemMat(elemMat1, stress[2], N,
                                    radii[ip], wip);
          }
        }

        if (keepOffDiags_)
        {
          elemMat2 += (wip * dg) *
                      matmul(mc1.matmul(bdt, stressP), N);

          if (loading)
          {
            elemMat3 += (wip * dg) *
                        matmul(N, mc1.matmul(bdt, stressP));
          }
        }
      }

      // lower bound penalty gamma/2 \<phi\>-^2

      const double pen = (pf < 0.0) ? penalty_ : 0.0;

      elemMat4   += wip * ((gcl * ddw + ddg * h + pen) * matmul(N, N)
                           + gcl2 * mc2.matmul(bet, be));

      // internal forces

      elemForce1 += wip * mc1.matmul(bdt, stress);
      // (grad phi in its own vector: a MatmulChain must not be
      // nested, since it reuses one result buffer)

      matmul(gradPhi, be, phi);

      elemForce2 += (wip * (gcl * dw + dg * h + pen * pf)) * N
                    + (wip * gcl2) * matmul(bet, gradPhi);

    }  // end of loop on integration points

    // Assembly ...

    if (mbuilder != nullptr)
    {
      mbuilder->addBlock(dispDofs, dispDofs, elemMat1);
      mbuilder->addBlock(phiDofs,  phiDofs,  elemMat4);

      if (keepOffDiags_)
      {
        mbuilder->addBlock(dispDofs, phiDofs,  elemMat2);
        mbuilder->addBlock(phiDofs,  dispDofs, elemMat3);
      }
    }

    select(force, dispDofs) += elemForce1;
    select(force, phiDofs)  += elemForce2;
  }
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix of the displacement dofs
// current implementation: consistent mass matrix

void PhaseFractureModel::getMatrix2_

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

  // Mass density matrix (isotropic)

  const double rho = material_->getDensity();

  R = 0.0;

  for (int i = 0; i < rank_ ; i++)
  {
    R(i, i) = rho;
  }

  // Iterate over all elements assigned to this model.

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
//   getArcFunc_
//-----------------------------------------------------------------------

/** Dissipated energy of the step (phi_0: last converged phase field)
 *
 *    Delta       = int ( g(phi_0) - g(phi) ) Psi+
 *    dDelta/du   = int ( g(phi_0) - g(phi) ) B^T sigma+
 *    dDelta/dphi = - int g'(phi) Psi+ N
 *
 *  as in falcon. Psi+ and sigma+ = dPsi+/deps are evaluated from the
 *  current strain; the history is not changed.
 */

void PhaseFractureModel::getArcFunc_

  (const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::StateVector;
  using jive::implict::ArclenParams;

  Vector      state;
  Vector      state0;

  StateVector::get(state,     dofs_, globdat);
  StateVector::getOld(state0, dofs_, globdat);

  // The part of this model is assembled here, and added to the vector of
  // the solver at the end. The solver has set that to zero, and there can
  // be more fracture models.

  Vector      jac10(dofs_->dofCount());

  jac10 = 0.0;

  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];

  const int   dispCount  = nodeCount * rank_;
  const int   phiCount   = nodeCount;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs     = shape_->getShapeFunctions();

  Vector      phi(phiCount);
  Vector      phi0(phiCount);
  Vector      disp(dispCount);

  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      stressP(strCount);
  Vector      strain(strCount);

  // element parts of the Jacobian (displacement and phase-field dofs)

  Vector      elemJac1(dispCount);
  Vector      elemJac2(phiCount);

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   phiDofs(phiCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  MChain1     mc1;

  double      dissipation = 0.0;

  runOnAll(globdat, [&]()
  {
    for (int ie = 0; ie < ielemCount; ie++)
    {
      const int  ielem = ielems[ie];

      elems_.getElemNodes(inodes,    ielem);
      nodes_.getSomeCoords(coords,   inodes);
      dofs_->getDofIndices(phiDofs,  inodes, phiTypes_);
      dofs_->getDofIndices(dispDofs, inodes, dispTypes_);

      shape_->getShapeGradients(grads, ipWeights, coords);

      if (axisym_)
      {
        getAxiWeights(radii, ipWeights, coords, sfuncs);
      }

      phi  = select(state,  phiDofs);
      phi0 = select(state0, phiDofs);
      disp = select(state,  dispDofs);

      elemJac1 = 0.0;
      elemJac2 = 0.0;

      for (int ip = 0; ip < ipCount; ip++)
      {
        const int    ipoint = ipMpMap_(ielem, ip);
        const double wip    = ipWeights[ip];
        const Vector N      = sfuncs(ALL, ip);

        getStrain_(strain, bd, defGrad, disp, grads(ALL, ALL, ip), N,
                   axisym_ ? radii[ip] : 1.0);

        // degradation with the current and the converged phase field

        double g, dg, ddg;
        double g0, dg0, ddg0;

        getDegradation(g,  dg,  ddg,  dot(N, phi));
        getDegradation(g0, dg0, ddg0, dot(N, phi0));

        // driving energy Psi+ and sigma+ = dPsi+/deps

        const double psi =
          material_->updateDegraded(stress, stiff, stressP, strain, g, ipoint);

        dissipation += wip * (g0 - g) * psi;

        elemJac1    += (wip * (g0 - g)) * mc1.matmul(bdt, stressP);
        elemJac2    -= (wip * dg * psi) * N;
      }

      select(jac10, dispDofs) += elemJac1;
      select(jac10, phiDofs)  += elemJac2;
    }
  });

  // Add the contributions of all processes. jive does this for the force
  // vectors, but not for the Jacobian of the arc-length function.

  Ref<jem::mp::Context> mpx = jive::mp::Globdat::getMPContext(globdat);

  dissipation = jem::mp::allsum(*mpx, dissipation);

  exchangeBorders(jac10, dofs_, globdat);

  Vector      totalJac10;

  params.get(totalJac10, ArclenParams::JACOBIAN10);

  totalJac10 += jac10;

  storeDissipation(globdat, this, dissipation);
  params .set(ArclenParams::JACOBIAN11, 0.0);
}


//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  PhaseFractureModel::initializeIPMPMap_()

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


bool PhaseFractureModel::getTable_

  (const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::ActionParams;

  Ref<XTable>  table;
  Vector       weights;
  String       name;

  // Get the table, the name of the table, and the table row weights
  // from the action parameters.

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

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getStrain_, getElemStrain_,
//   getHistory_, getElemHistory_
//-----------------------------------------------------------------------


void PhaseFractureModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, true, globdat);
}


void PhaseFractureModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, false, globdat);
}


void PhaseFractureModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, true, globdat);
}


void PhaseFractureModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, false, globdat);
}


void PhaseFractureModel::getHistory_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HISTORY, true, globdat);
}


void PhaseFractureModel::getElemHistory_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HISTORY, false, globdat);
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

void PhaseFractureModel::getPostData_

  (XTable&            table,
   const Vector&      weights,
   const PostData     what,
   const bool         nodal,
   const Properties&  globdat)

{
  using jive::model::StateVector;

  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;
  const int   valCount   = (what == HISTORY) ? 1 : strCount;

  Vector      state;

  StateVector::get(state, dofs_, globdat);

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs = shape_->getShapeFunctions();

  Vector      phi(nodeCount);
  Vector      disp(dispCount);
  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      stressP(strCount);
  Vector      strain(strCount);
  Vector      value(valCount);
  Matrix      bd(strCount, dispCount);

  IdxVector   inodes(nodeCount);
  IdxVector   phiDofs(nodeCount);
  IdxVector   dispDofs(dispCount);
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

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(phiDofs,  inodes, phiTypes_);
    dofs_->getDofIndices(dispDofs, inodes, dispTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    phi  = select(state, phiDofs);
    disp = select(state, dispDofs);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int    ipoint = ipMpMap_(ielem, ip);
      const Vector N      = sfuncs(ALL, ip);

      if (what == HISTORY)
      {
        value[0] = hist_[ipoint];
      }
      else
      {
        const double ftt =
          getStrain_(strain, bd, defGrad, disp, grads(ALL, ALL, ip),
                     N, axisym_ ? radii[ip] : 1.0);

        if (what == STRESS)
        {
          double g, dg, ddg;

          getDegradation(g, dg, ddg, dot(N, phi));

          material_->updateDegraded(stress, stiff, stressP,
                                    strain, g, ipoint);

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
//   fractureName_
//-----------------------------------------------------------------------


const char* PhaseFractureModel::fractureName_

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
//   newPhaseFractureModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newPhaseFractureModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<PhaseFractureModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declarePhaseFractureModel
//-----------------------------------------------------------------------


void declarePhaseFractureModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare("PhaseFracture", & newPhaseFractureModel);
}
