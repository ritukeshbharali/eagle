
/** @file SaturatedPorousFractureModel.cpp
 *  @brief Saturated porous media model with phase-field fracture.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 22 April 2022
 *
 *  Updates (when, what and who)
 *     - [19 May 2022] Corrected the expression for the storage
 *       term, Sto (RB) [BUG FIX!]
 *
 *     - [19 October 2022] Updated to a mass conserving scheme. (RB)
 *
 *     - [24 May 2023] Added arc-length mode, phase-field specific
 *       BFGS mode features (RB)
 *
 *     - [25 December 2023] getMatrix_ returns the internal force if
 *       mbuilder = nullptr. (RB)
 *
 *     - [12 January 2024] Added fracture permeability, dynamic
 *       viscosity, and an interpolated permeability type. (RB)
 *
 *     - [20 December 2026] Ported to eagle; dSto, time handling and
 *       MPI sums corrected, see SaturatedPorousFractureModel.h. (RB)
 */

/* Include c++ headers */

#include <algorithm>
#include <cmath>

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jem/numeric/algebra/EigenUtils.h>
#include <jem/numeric/algebra/utilities.h>
#include <jem/mp/utilities.h>
#include <jive/mp/Globdat.h>
#include <jive/model/Actions.h>
#include <jive/implict/ArclenActions.h>
#include <jive/geom/Geometries.h>

/* Include other headers */

#include "fem/research/poromech/FalconPoroMechModels.h"
#include "fem/research/poromech/SaturatedPorousFractureModel.h"
#include "util/DissipationUtils.h"
#include "util/ParallelUtils.h"
#include "util/TensorUtils.h"
#include "util/XNames.h"
#include "util/Constants.h"

using jive::implict::ArclenActions;
using jive::implict::ArclenParams;

//=======================================================================
//   class SaturatedPorousFractureModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------


const char*  SaturatedPorousFractureModel::DOF_NAMES[3]           = { "ux", "uy", "uz" };
const char*  SaturatedPorousFractureModel::PRES_NAME              = "p";
const char*  SaturatedPorousFractureModel::PHI_NAME               = "phi";
const char*  SaturatedPorousFractureModel::SHAPE_PROP             = "shape";
const char*  SaturatedPorousFractureModel::MATERIAL_PROP          = "material";

const char*  SaturatedPorousFractureModel::STRESS_NAMES[4][6] =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

const char*  SaturatedPorousFractureModel::KEEP_OFF_DIAGS_PROP    = "keepOffDiags";
const char*  SaturatedPorousFractureModel::ARCLEN_MODE_PROP       = "arcLenMode";
const char*  SaturatedPorousFractureModel::CONVEXIFY_PROP         = "convexify";

const char*  SaturatedPorousFractureModel::INTRIN_PERM_PROP       = "intrinPerm";
const char*  SaturatedPorousFractureModel::FLUID_VISC_PROP        = "fluidVisc";
const char*  SaturatedPorousFractureModel::FRAC_INTRIN_PERM_PROP  = "fracIntrinPerm";
const char*  SaturatedPorousFractureModel::FRAC_FLUID_VISC_PROP   = "fracFluidVisc";
const char*  SaturatedPorousFractureModel::SOLID_STIFF_PROP       = "solidStiff";
const char*  SaturatedPorousFractureModel::FLUID_STIFF_PROP       = "fluidStiff";
const char*  SaturatedPorousFractureModel::POROSITY_PROP          = "porosity";
const char*  SaturatedPorousFractureModel::BIOT_COEFF_PROP        = "biotCoeff";
const char*  SaturatedPorousFractureModel::DTIME_PROP             = "dtime";

const char*  SaturatedPorousFractureModel::SOLID_DENSITY_PROP     = "rhoSolid";
const char*  SaturatedPorousFractureModel::FLUID_DENSITY_PROP     = "rhoFluid";
const char*  SaturatedPorousFractureModel::GRAVITY_PROP           = "gravity";

const char*  SaturatedPorousFractureModel::FRACTURE_POROSITY_PROP = "fracPorosity";

const char*  SaturatedPorousFractureModel::PERM_TYPE_PROP         = "permType";
const char*  SaturatedPorousFractureModel::FIXED_ISO_PERM         = "fixedIsoPerm";
const char*  SaturatedPorousFractureModel::VOL_STRAIN_PERM        = "volStrainPerm";
const char*  SaturatedPorousFractureModel::TENSILE_STRAIN_PERM    = "tensileStrainPerm";
const char*  SaturatedPorousFractureModel::CUBIC_PERM             = "cubicPerm";
const char*  SaturatedPorousFractureModel::CUBIC_ISO_PERM         = "cubicIsoPerm";
const char*  SaturatedPorousFractureModel::INTERPOLATED_PERM      = "interpolatedPerm";

const char*  SaturatedPorousFractureModel::BOUND_PERM_PROP        = "boundPerm";

const char*  SaturatedPorousFractureModel::FRACTURE_TYPE_PROP     = "fractureType";
const char*  SaturatedPorousFractureModel::GRIFFITH_ENERGY_PROP   = "griffithEnergy";
const char*  SaturatedPorousFractureModel::LENGTH_SCALE_PROP      = "lengthScale";
const char*  SaturatedPorousFractureModel::TENSILE_STRENGTH_PROP  = "tensileStrength";

const char*  SaturatedPorousFractureModel::BRITTLE_AT1            = "at1";
const char*  SaturatedPorousFractureModel::BRITTLE_AT2            = "at2";
const char*  SaturatedPorousFractureModel::LINEAR_CZM             = "czmLinear";
const char*  SaturatedPorousFractureModel::EXPONENTIAL_CZM        = "czmExponential";
const char*  SaturatedPorousFractureModel::CORNELISSEN_CZM        = "czmCornelissen";
const char*  SaturatedPorousFractureModel::HYPERBOLIC_CZM         = "czmHyperbolic";


//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


SaturatedPorousFractureModel::SaturatedPorousFractureModel

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat ) :

    Super ( name )

{
  using jive::util::joinNames;
  using jive::geom::IShapeFactory;

  Properties    myProps = props.getProps  ( myName_ );
  Properties    myConf  = conf .makeProps ( myName_ );

  const String  context = getContext ();

  // Get the element group assigned to this model.

  egroup_ = ElemGroup::get ( myConf, myProps, globdat, context );

  elems_  = egroup_.getElements ();
  nodes_  = elems_ .getNodes    ();
  rank_   = nodes_ .rank        ();

  if ( rank_ < 1 || rank_ > 3 )
  {
    throw IllegalInputException (
      context,
      String::format (
        "invalid node rank: %d (should be 1, 2 or 3)", rank_
      )
    );
  }

  // Create an internal shape object for computing the element shape
  // functions.

  shape_ = IShapeFactory::newInstance (
    joinNames ( myName_, SHAPE_PROP ),
    conf,
    props
  );

  if ( shape_->globalRank() != rank_ )
  {
    throw IllegalInputException (
      context,
      String::format (
        "shape has invalid rank: %d (should be %d)",
        shape_->globalRank (),
        rank_
      )
    );
  }

  elems_.checkSomeElements (
    context,
    egroup_.getIndices (),
    shape_->nodeCount  ()
  );

  // Get the DOF space, add displacement, pressure, phase-field DOFs

  dofs_ = XDofSpace::get ( nodes_.getData(), globdat );

  dofTypes_.resize ( rank_ + 2 );

  dispTypes_.ref ( dofTypes_[slice(BEGIN,rank_)] );

  for ( int i = 0; i < rank_; i++ )
  {
    dispTypes_[i] = dofs_->addType ( DOF_NAMES[i] );
  }

  presTypes_.ref ( dofTypes_[slice(rank_,rank_+1)] );

  presTypes_[0] = dofs_->addType ( PRES_NAME );

  phiTypes_.ref ( dofTypes_[slice(rank_+1,END)] );

  phiTypes_[0] = dofs_->addType ( PHI_NAME );

  dofs_->addDofs (
    elems_.getUniqueNodesOf ( egroup_.getIndices() ),
    dofTypes_
  );

  // Create the material; it must be a small strain phase-field
  // material.

  Ref<Material> mat = newMaterial ( rank_, MATERIAL_PROP, myConf, myProps, globdat );

  material_ = dynamicCast<PhaseFractureMaterial> ( mat );

  if ( material_ == nullptr || material_->isLargeStrain() )
  {
    throw IllegalInputException (
      context,
      "material `" + joinNames ( myName_, MATERIAL_PROP ) +
      "' is not a small strain phase-field material; "
      "SaturatedPorousFracture needs BourdinPhase, AmorPhase or "
      "MiehePhase"
    );
  }

  const int  ipCount = shape_->ipointCount() * egroup_.size();

  material_->allocPoints ( ipCount );

  initializeIPMPMap_ ();

  getShapeGrads_ = getShapeGradsFunc ( rank_ );
  getShapeFuncs_ = getShapeFunc      ( rank_ );

  // Configure poromechanical parameters

  kappa_       = 1.0e-12;
  myProps.find ( kappa_, INTRIN_PERM_PROP );
  myConf. set  ( INTRIN_PERM_PROP, kappa_ );

  mu_          = 8.9e-4;
  myProps.find ( mu_, FLUID_VISC_PROP );
  myConf. set  ( FLUID_VISC_PROP, mu_ );

  kappaFrac_   = 1.0e-12;
  myProps.find ( kappaFrac_, FRAC_INTRIN_PERM_PROP );
  myConf. set  ( FRAC_INTRIN_PERM_PROP, kappaFrac_ );

  muFrac_      = 8.9e-4;
  myProps.find ( muFrac_, FRAC_FLUID_VISC_PROP );
  myConf. set  ( FRAC_FLUID_VISC_PROP, muFrac_ );

  Ks_          = 1.0e+10;
  myProps.find ( Ks_, SOLID_STIFF_PROP );
  myConf. set  ( SOLID_STIFF_PROP, Ks_ );

  Kf_          = 2.0e+09;
  myProps.find ( Kf_, FLUID_STIFF_PROP );
  myConf. set  ( FLUID_STIFF_PROP, Kf_ );

  n0_          = 0.375;
  myProps.find ( n0_, POROSITY_PROP );
  myConf. set  ( POROSITY_PROP, n0_ );

  alpha_       = 1.0;
  myProps.find ( alpha_, BIOT_COEFF_PROP );
  myConf. set  ( BIOT_COEFF_PROP, alpha_ );

  dtime_       = 1.0;
  myProps.find ( dtime_, DTIME_PROP );
  myConf. set  ( DTIME_PROP, dtime_ );

  fracPorosity_ = false;
  myProps.find ( fracPorosity_, FRACTURE_POROSITY_PROP );
  myConf. set  ( FRACTURE_POROSITY_PROP, fracPorosity_ );

  rhoS_        = 2000.0;
  myProps.find ( rhoS_, SOLID_DENSITY_PROP );
  myConf. set  ( SOLID_DENSITY_PROP, rhoS_ );

  rhoF_        = 1000.0;
  myProps.find ( rhoF_, FLUID_DENSITY_PROP );
  myConf. set  ( FLUID_DENSITY_PROP, rhoF_ );

  // Permeability type

  myProps.get ( permType_, PERM_TYPE_PROP );

  if ( permType_ != FIXED_ISO_PERM      &&
       permType_ != VOL_STRAIN_PERM     &&
       permType_ != TENSILE_STRAIN_PERM &&
       permType_ != CUBIC_PERM          &&
       permType_ != CUBIC_ISO_PERM      &&
       permType_ != INTERPOLATED_PERM )
  {
    myProps.propertyError (
      PERM_TYPE_PROP,
      "invalid permeability type: " + permType_ + " (should be " +
      FIXED_ISO_PERM + ", " + VOL_STRAIN_PERM + ", " +
      TENSILE_STRAIN_PERM + ", " + CUBIC_PERM + ", " +
      CUBIC_ISO_PERM + " or " + INTERPOLATED_PERM + ")"
    );
  }

  myConf. set  ( PERM_TYPE_PROP, permType_ );

  boundPerm_ = false;
  myProps.find ( boundPerm_, BOUND_PERM_PROP );
  myConf. set  ( BOUND_PERM_PROP, boundPerm_ );

  // Gravity acts in the negative direction of the last coordinate

  gravity_     = true;
  myProps.find ( gravity_, GRAVITY_PROP );
  myConf. set  ( GRAVITY_PROP, gravity_ );

  g_ = gravity_ ? 9.81 : 0.0;

  Keff_     = kappa_     / mu_ ;
  KeffFrac_ = kappaFrac_ / muFrac_ ;

  gVec_.resize ( rank_ );
  gVec_ = 0.0;
  gVec_[rank_-1] = -g_;

  // Voigt form of the identity (normal components)

  voigtDiv_.resize ( STRAIN_COUNTS[rank_] );
  voigtDiv_ = 0.0;

  for ( int i = 0; i < rank_; i++ )
  {
    voigtDiv_[i] = 1.0;
  }

  // Assemble the phase-field coupling blocks of the stiffness matrix

  keepOffDiags_  = false;
  myProps.find ( keepOffDiags_, KEEP_OFF_DIAGS_PROP );
  myConf. set  ( KEEP_OFF_DIAGS_PROP, keepOffDiags_ );

  // Model contribution to arc-length function

  arcLenMode_  = false;
  myProps.find ( arcLenMode_, ARCLEN_MODE_PROP );
  myConf. set  ( ARCLEN_MODE_PROP, arcLenMode_ );

  // Fracture type

  myProps.get ( fracType_, FRACTURE_TYPE_PROP );

  if ( fracType_ != BRITTLE_AT1     && fracType_ != BRITTLE_AT2     &&
       fracType_ != LINEAR_CZM      && fracType_ != EXPONENTIAL_CZM &&
       fracType_ != CORNELISSEN_CZM && fracType_ != HYPERBOLIC_CZM )
  {
    myProps.propertyError (
      FRACTURE_TYPE_PROP,
      "invalid fracture type: " + fracType_ + " (should be at1, at2, "
      "czmLinear, czmExponential, czmCornelissen or czmHyperbolic)"
    );
  }

  myConf. set  ( FRACTURE_TYPE_PROP, fracType_ );

  // Configure phase-field fracture parameters

  gc_          = 2.7;
  myProps.find ( gc_, GRIFFITH_ENERGY_PROP );
  myConf. set  ( GRIFFITH_ENERGY_PROP, gc_ );

  l0_          = 0.015;
  myProps.find ( l0_, LENGTH_SCALE_PROP );
  myConf. set  ( LENGTH_SCALE_PROP, l0_ );

  sigmaT_      = 0.0;
  myProps.find ( sigmaT_, TENSILE_STRENGTH_PROP );
  myConf. set  ( TENSILE_STRENGTH_PROP, sigmaT_ );

  convexify_   = false;
  myProps.find ( convexify_, CONVEXIFY_PROP );
  myConf. set  ( CONVEXIFY_PROP, convexify_ );

  // Fracture constants (set in configure)

  cw_ = 2.0;  p_ = 2.0;  eta_ = 0.0;
  a1_ = 2.0;  a2_ = -0.5;  a3_ = 0.0;
  Psi0_ = 0.0;
  diss_ = 0.0;

  lastTime_ = 0.0;
  ownTime_  = false;

  hist0_.resize ( ipCount );
  hist_ .resize ( ipCount );

  hist0_ = 0.0;
  hist_  = 0.0;
}


SaturatedPorousFractureModel::~SaturatedPorousFractureModel ()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void SaturatedPorousFractureModel::configure

  ( const Properties&  props,
    const Properties&  globdat )

{
  Properties  myProps  = props  .findProps ( myName_ );
  Properties  matProps = myProps.findProps ( MATERIAL_PROP );

  material_->configure ( matProps, globdat );

  if ( rank_ == 2 && material_->getState() == Material::AxiSymmetric )
  {
    throw IllegalInputException (
      getContext (),
      "SaturatedPorousFracture does not support AXISYMMETRIC; use "
      "PLANE_STRAIN"
    );
  }

  const bool czm = ( fracType_ != BRITTLE_AT1 && fracType_ != BRITTLE_AT2 );

  if ( czm && sigmaT_ <= 0.0 )
  {
    myProps.propertyError ( TENSILE_STRENGTH_PROP,
                            "must be positive for a cohesive model" );
  }

  const double E = material_->getYoung ();

  if ( fracType_ == BRITTLE_AT1 )
  {
    cw_     = 8.0/3.0;
    eta_    = 1.0;
    p_      = 2.0;
    a1_     = 2.0;
    a2_     = -0.5;
    a3_     = 0.0;
    Psi0_   = (3. * gc_)/ (16. * l0_);
  }
  else if ( fracType_ == BRITTLE_AT2 )
  {
    cw_    = 2.0;
    eta_   = 0.0;
    p_     = 2.0;
    a1_    = 2.0;
    a2_    = -0.5;
    a3_    = 0.0;
    Psi0_  = 0.0;
  }
  else
  {
    cw_    = PI;
    eta_   = 2.0;
    a1_    = ( 4.0 * E * gc_ )/( cw_ * l0_ * sigmaT_ * sigmaT_ );
    Psi0_  = 0.5 * (sigmaT_ * sigmaT_)/E;

    if      ( fracType_ == LINEAR_CZM )
    {
      p_ = 2.0;  a2_ = -0.5;                          a3_ = 0.0;
    }
    else if ( fracType_ == EXPONENTIAL_CZM )
    {
      p_ = 2.5;  a2_ = std::pow(2.0, 5.0/3.0) - 3.0;  a3_ = 0.0;
    }
    else if ( fracType_ == CORNELISSEN_CZM )
    {
      p_ = 2.0;  a2_ = 1.3868;                        a3_ = 0.6567;
    }
    else
    {
      p_ = 4.0;  a2_ = std::pow(2.0, 7.0/3.0) - 4.5;  a3_ = 0.0;
    }
  }

  // The history starts at the elastic threshold

  hist0_ = Psi0_;
  hist_  = Psi0_;
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void SaturatedPorousFractureModel::getConfig ( const Properties& conf,
                                               const Properties& globdat )  const
{
  Properties  myConf  = conf  .makeProps ( myName_ );
  Properties  matConf = myConf.makeProps ( MATERIAL_PROP  );

  material_->getConfig ( matConf, globdat );

  myConf.set ( DTIME_PROP, dtime_ );
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool SaturatedPorousFractureModel::takeAction

  ( const String&      action,
    const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::Actions;
  using jive::model::ActionParams;
  using jive::model::StateVector;

  // compute the tangent stiffness matrix and/or internal force vector

  if ( action == Actions::GET_MATRIX0 ||
       action == Actions::GET_INT_VECTOR )
  {
    Ref<MatrixBuilder>  mbuilder;

    Vector  state;
    Vector  state0;
    Vector  force;

    if ( action == Actions::GET_MATRIX0 )
    {
      params.get ( mbuilder, ActionParams::MATRIX0 );
    }

    params.get ( force, ActionParams::INT_VECTOR );

    StateVector::get    ( state,  dofs_, globdat );
    StateVector::getOld ( state0, dofs_, globdat );

    runOnAll ( globdat, [&] ()
    {
      getMatrix_ ( mbuilder, force, state, state0 );
    } );

    // Sum the dissipation of all processes (MPI)

    Ref<jem::mp::Context> mpx = jive::mp::Globdat::getMPContext ( globdat );

    diss_ = jem::mp::allsum ( *mpx, diss_ );

    storeDissipation ( globdat, this, diss_ );

    return true;
  }

  // compute mass matrix

  if ( action == Actions::GET_MATRIX2 )
  {
    Ref<MatrixBuilder> mbuilder;

    params.get ( mbuilder, ActionParams::MATRIX2 );

    getMatrix2_( *mbuilder );

    return true;
  }

  // INIT: tie the mid-side pressure DOFs (Taylor-Hood); the time
  // starts at zero unless it is already set.

  if ( action == Actions::INIT )
  {
    Ref<Constraints>  cons = Constraints::get ( dofs_, globdat );

    setTaylorHoodConstraints_ ( *cons );

    initTime_ ( globdat );

    return true;
  }

  // ADVANCE: a new step; advance the time by dtime if no stepper does

  if ( action == Actions::ADVANCE )
  {
    advanceTime_ ( globdat );

    return true;
  }

  // COMMIT: accept the history and the time.

  if ( action == Actions::COMMIT )
  {
    hist0_ = hist_;

    material_->commit ();

    commitTime_ ( globdat );

    return true;
  }

  // CANCEL: the step was rejected; restore the history and the time.

  if ( action == Actions::CANCEL )
  {
    hist_ = hist0_;

    material_->cancel ();

    cancelTime_ ( globdat );

    return true;
  }

  // GET_TABLE: post-processing (stress, strain, history).

  if ( action == Actions::GET_TABLE )
  {
    return getTable_ ( params, globdat );
  }

  // SET_STEP_SIZE: a solver (TSArclenModule, AdaptiveStepping)
  // changes the time step.

  if ( action == XActions::SET_STEP_SIZE )
  {
    setStepSize_ ( params, globdat );

    return true;
  }

  // GET_ARC_FUNC: the arc-length function

  if ( action == ArclenActions::GET_ARC_FUNC && arcLenMode_ )
  {
    getArcFunc_ ( params, globdat );

    return true;
  }

  // GET_UNIT_LOAD: the unit load

  if ( action == ArclenActions::GET_UNIT_LOAD && arcLenMode_ )
  {
    getUnitLoad_ ( params, globdat );

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getDegradation_
//-----------------------------------------------------------------------

/** g = (1-phi)^p / ( (1-phi)^p + a1 phi + a1 a2 phi^2 + a1 a2 a3 phi^3 )
 *  plus a residual 1e-6; dg and ddg are the derivatives (without the
 *  residual). As in PhaseFractureModel, 1 - phi is limited to zero, so
 *  that g does not grow again (p even) or become undefined (p = 2.5) when
 *  phi exceeds one.
 */

void SaturatedPorousFractureModel::getDegradation_

  ( double&       g,
    double&       dg,
    double&       ddg,
    const double  pf ) const

{
  const double x    = std::max ( 1.0 - pf, 0.0 );

  const double gn   = std::pow ( x, p_ );
  const double gd   = gn + a1_*pf + a1_*a2_*pf*pf + a1_*a2_*a3_*pf*pf*pf;

  const double dgn  = ( x > 0.0 ) ? - p_ * std::pow ( x, p_ - 1.0 ) : 0.0;
  const double dgd  = dgn + a1_ + 2.0*a1_*a2_*pf + 3.0*a1_*a2_*a3_*pf*pf;

  const double ddgn = ( x > 0.0 ) ?
                      p_ * ( p_ - 1.0 ) * std::pow ( x, p_ - 2.0 ) : 0.0;
  const double ddgd = ddgn + 2.0*a1_*a2_ + 6.0*a1_*a2_*a3_*pf;

  g   = gn / gd + 1.e-6;
  dg  = ( dgn * gd - gn * dgd ) / ( gd * gd );
  ddg = ( ( ddgn * gd - gn * ddgd ) * gd
          - 2.0 * ( dgn * gd - gn * dgd ) * dgd ) / ( gd * gd * gd );
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------


void SaturatedPorousFractureModel::getMatrix_

  ( Ref<MatrixBuilder>  mbuilder,
    const Vector&       force,
    const Vector&       state,
    const Vector&       state0 )

{
  using jem::numeric::norm2;

  IdxVector   ielems     = egroup_.getIndices ();

  const int   ielemCount = ielems.size         ();
  const int   nodeCount  = shape_->nodeCount   ();
  const int   ipCount    = shape_->ipointCount ();
  const int   strCount   = STRAIN_COUNTS[rank_];

  const int   dispCount  = nodeCount * rank_;

  Cubix       grads      ( rank_, nodeCount, ipCount );
  Matrix      coords     ( rank_, nodeCount );

  Matrix      N          = shape_->getShapeFunctions ();

  // current and old step element state

  Vector      disp       ( dispCount );
  Vector      pres       ( nodeCount );
  Vector      phi        ( nodeCount );

  Vector      disp0      ( dispCount );
  Vector      pres0      ( nodeCount );
  Vector      phi0       ( nodeCount );

  Matrix      stiff      ( strCount, strCount );
  Vector      stress     ( strCount );
  Vector      stressP    ( strCount );
  Vector      strain     ( strCount );
  Vector      strain0    ( strCount );

  // internal force vector: displacement, pressure, phase-field

  Vector      elemForce1 ( dispCount );
  Vector      elemForce2 ( nodeCount );
  Vector      elemForce3 ( nodeCount );

  // element stiffness matrices

  Matrix      elemMat11  ( dispCount, dispCount ); // disp-disp
  Matrix      elemMat12  ( dispCount, nodeCount ); // disp-pres
  Matrix      elemMat13  ( dispCount, nodeCount ); // disp-phi

  Matrix      elemMat21  ( nodeCount, dispCount ); // pres-disp
  Matrix      elemMat22  ( nodeCount, nodeCount ); // pres-pres
  Matrix      elemMat23  ( nodeCount, nodeCount ); // pres-phi

  Matrix      elemMat31  ( nodeCount, dispCount ); // phi-disp
  Matrix      elemMat33  ( nodeCount, nodeCount ); // phi-phi

  // B matrices: displacement and scalar fields

  Matrix      bd         ( strCount, dispCount );
  Matrix      bdt        = bd.transpose ();

  Matrix      be         ( rank_, nodeCount );
  Matrix      bet        = be.transpose ();

  IdxVector   inodes     ( nodeCount );
  IdxVector   dispDofs   ( dispCount );
  IdxVector   presDofs   ( nodeCount );
  IdxVector   phiDofs    ( nodeCount );

  Vector      ipWeights  ( ipCount   );

  // permeability

  Matrix      I2         = tensorUtils::getI2 ( rank_ );
  Matrix      kappaComb  ( rank_, rank_ );
  Matrix      dkappaComb ( rank_, rank_ );
  Matrix      kappaFrac  ( rank_, rank_ );
  Vector      pfGrad     ( rank_ );
  Vector      flux       ( rank_ );

  MChain1     mc1;
  MChain2     mc2;
  MChain3     mc3;

  double      wip;

  double      gphi, dgphi, ddgphi;
  double      gphi0, dummy1, dummy2;

  diss_ = 0.0;

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );
    dofs_->getDofIndices ( presDofs, inodes, presTypes_ );
    dofs_->getDofIndices ( phiDofs,  inodes, phiTypes_  );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    // Area (volume) of the element

    const double area = sum ( ipWeights );

    disp  = select ( state,  dispDofs );
    pres  = select ( state,  presDofs );
    phi   = select ( state,  phiDofs  );

    disp0 = select ( state0, dispDofs );
    pres0 = select ( state0, presDofs );
    phi0  = select ( state0, phiDofs  );

    elemForce1 = 0.0;
    elemForce2 = 0.0;
    elemForce3 = 0.0;

    if ( mbuilder != nullptr )
    {
      elemMat11  = 0.0;
      elemMat12  = 0.0;
      elemMat13  = 0.0;

      elemMat21  = 0.0;
      elemMat22  = 0.0;
      elemMat23  = 0.0;

      elemMat31  = 0.0;
      elemMat33  = 0.0;
    }

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      int ipoint = ipMpMap_ ( ielem, ip );

      getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

      be = grads(ALL,ALL,ip);

      matmul ( strain,  bd, disp  );
      matmul ( strain0, bd, disp0 );

      const double evol  = dot ( voigtDiv_, strain  );
      const double evol0 = dot ( voigtDiv_, strain0 );

      // Integration point pressures and phase-fields

      const Vector Nip  = N( ALL,ip );
      const double p    = dot ( Nip, pres  );
      const double p0   = dot ( Nip, pres0 );

      const double pf   = dot ( Nip, phi  );
      const double pf0  = dot ( Nip, phi0 );

      // Degradation: g(phi_0), and g(phi) with its derivatives

      getDegradation_ ( gphi0, dummy1, dummy2, pf0 );
      getDegradation_ ( gphi,  dgphi,  ddgphi, pf  );

      // Derivatives of the locally dissipated energy w(phi)

      const double dw  = eta_ + 2.0 * ( 1.0 - eta_ ) * pf;
      const double ddw = 2.0 * ( 1.0 - eta_ );

      // Stress, tangent and fracture driving energy Psi+

      double Psi = material_->updateDegraded ( stress, stiff, stressP, strain,
                                               convexify_ ? gphi0 : gphi,
                                               ipoint );

      // Porosity, grows to one in the fracture (fracPorosity)

      double  n  = n0_;
      double  dn = 0.0;

      if ( pf > 0.8 && fracPorosity_ )
      {
        n += 25. * std::pow ( pf - 0.8, 2.0 ) * ( 1.0 - n0_ );
        dn = 50. * ( pf - 0.8 ) * ( 1.0 - n0_ );
      }

      // Storage coefficient and its derivative

      const double Sto  = ( ( alpha_ - n ) / Ks_ ) + ( n / Kf_ );

      double       dSto = 0.0;

      if ( pf > 0.8 && fracPorosity_ )
      {
        dSto = ( dn / Kf_ ) - ( dn / Ks_ );
      }

      // Dissipation

      diss_ += ipWeights[ip] * ( gphi0 - gphi ) * Psi;

      // History: H = max(Psi+, H0, Psi0)

      const double H0      = hist0_[ipoint];
      double       loading = 1.0;

      if ( Psi < H0 || Psi < Psi0_ )
      {
        loading = 0.0;
      }

      Psi            = std::max ( Psi, H0 );
      Psi            = std::max ( Psi, Psi0_ );
      hist_[ipoint]  = Psi;

      // Bulk and fracture permeability

      kappaComb  = 0.0;
      dkappaComb = 0.0;

      if ( permType_ == FIXED_ISO_PERM )
      {
        kappaComb  = Keff_ * I2;
      }
      else if ( permType_ == VOL_STRAIN_PERM )
      {
        const double effStrain = 0.3333 * evol;

        if ( effStrain > 0.0 )
        {
          kappaComb = ( Keff_ + 1.e+8 * effStrain * Keff_ ) * I2;
        }
        else
        {
          kappaComb = Keff_ * I2;
        }
      }
      else if ( permType_ == TENSILE_STRAIN_PERM )
      {
        using jem::numeric::EigenUtils;

        // The largest principal strain (in 1D the strain itself)

        double  effStrain = strain[0];

        if ( rank_ > 1 )
        {
          Matrix  strainT = tensorUtils::voigt2tensorStrain ( strain );
          Matrix  eigVecs ( 3, 3 );
          Vector  eigVals ( 3 );

          EigenUtils::symSolve ( eigVals, eigVecs, strainT );

          effStrain = jem::max ( eigVals );
        }

        if ( effStrain > 0.0 )
        {
          kappaComb = ( Keff_ + 1.e+7 * effStrain * Keff_ ) * I2;
        }
        else
        {
          kappaComb = Keff_ * I2;
        }
      }
      else if ( permType_ == INTERPOLATED_PERM )
      {
        kappaComb  = Keff_ * I2;

        if ( pf > 0.8 )
        {
          kappaComb  += 25. * std::pow ( pf - 0.8, 2.0 ) * KeffFrac_ * I2;
          dkappaComb  = 50. * ( pf - 0.8 ) * KeffFrac_ * I2;
        }
      }
      else // cubic law (anisotropic and isotropic versions)
      {
        kappaComb = Keff_ * I2;

        if ( pf > 0.8 )
        {
          // Residual crack opening: sqrt ( 12 * 10 * kappa )

          const double wr = std::sqrt ( 120. * kappa_ );

          // Normalized phase-field gradient (crack normal)

          matmul ( pfGrad, be, phi );

          const double pfGradNorm = norm2 ( pfGrad );

          if ( pfGradNorm > 0.0 )
          {
            pfGrad /= pfGradNorm;
          }

          // Crack opening from the strain normal to the crack

          Matrix strainT = tensorUtils::voigt2tensorRankStrain ( strain );

          const double wc = std::sqrt ( area ) *
                            ( 1.0 + dot ( pfGrad, matmul ( strainT, pfGrad ) ) );

          const double wh = std::max ( wr, wc );

          // Fracture permeability (cubic law)

          double KeffF = wh * wh / ( 12. * mu_ );

          if ( boundPerm_ )
          {
            KeffF = std::min ( KeffF, KeffFrac_ );
          }

          kappaFrac = KeffF * I2;

          // No flow normal to the crack (anisotropic version)

          if ( permType_ == CUBIC_PERM )
          {
            kappaFrac -= KeffF * matmul ( pfGrad, pfGrad );
          }

          kappaComb  += 25. * std::pow ( pf - 0.8, 2.0 ) * kappaFrac;
          dkappaComb  = 50. * ( pf - 0.8 ) * kappaFrac;
        }
      }

      // Darcy flux driver: grad p - rhoF g

      flux = mc1.matmul ( be, pres ) - rhoF_ * gVec_;

      wip  = ipWeights[ip];

      // Stiffness matrix components

      if ( mbuilder != nullptr )
      {
        elemMat11  += wip * mc3.matmul ( bdt, stiff, bd );
        elemMat12  -= wip * alpha_ * mc2.matmul ( bdt, matmul ( voigtDiv_, Nip ) );

        if ( ! convexify_ )
        {
          elemMat13  += wip * dgphi * matmul ( mc1.matmul ( bdt, stressP ), Nip );
        }

        elemMat21  += wip * alpha_ / dtime_ * mc2.matmul ( matmul ( Nip, voigtDiv_ ), bd );
        elemMat22  += wip * ( Sto / dtime_ * matmul ( Nip, Nip )
                              + mc3.matmul ( bet, kappaComb, be ) );

        if ( pf > 0.8 )
        {
          elemMat23  += wip * ( dSto / dtime_ * ( p - p0 ) * matmul ( Nip, Nip )
                                + matmul ( mc2.matmul ( bet, dkappaComb, flux ), Nip ) );
        }

        elemMat31  += wip * loading * dgphi * matmul ( Nip, mc1.matmul ( bdt, stressP ) );
        elemMat33  += wip * ( ( gc_/(cw_*l0_) * ddw + ddgphi * Psi )
                              * matmul ( Nip, Nip )
                              + ( 2.0 * gc_*l0_/cw_ ) * mc2.matmul ( bet, be ) );
      }

      // Internal forces

      elemForce1 +=  wip * mc1.matmul ( bdt, stress );
      elemForce1 -=  wip * alpha_ * p * mc1.matmul ( bdt, voigtDiv_ );
      elemForce2 +=  wip * ( Nip * ( Sto * ( p - p0 ) + alpha_ * ( evol - evol0 ) ) / dtime_
                             + mc2.matmul ( bet, kappaComb, flux ) );
      elemForce3 +=  wip * ( Nip * ( gc_/(cw_*l0_) * dw + dgphi * Psi )
                             + ( 2.0 * gc_*l0_/cw_ ) * mc2.matmul ( bet, be, phi ) );

      // Gravity body force on the mixture

      elemForce1[slice(rank_-1,END,rank_)] -=
        Nip * wip * ( n * rhoF_ + ( 1.0 - n ) * rhoS_ ) * gVec_[rank_-1];

    }  // end of loop on integration points

    // Assembly ...

    if ( mbuilder != nullptr )
    {
      mbuilder -> addBlock ( dispDofs, dispDofs, elemMat11 );
      mbuilder -> addBlock ( dispDofs, presDofs, elemMat12 );
      mbuilder -> addBlock ( presDofs, dispDofs, elemMat21 );
      mbuilder -> addBlock ( presDofs, presDofs, elemMat22 );
      mbuilder -> addBlock ( phiDofs,  phiDofs,  elemMat33 );

      // The phase-field coupling blocks; keepOffDiags_ = false for
      // staggered (BFGS) solvers.

      if ( keepOffDiags_ )
      {
        mbuilder -> addBlock ( dispDofs, phiDofs,  elemMat13 );
        mbuilder -> addBlock ( presDofs, phiDofs,  elemMat23 );
        mbuilder -> addBlock ( phiDofs,  dispDofs, elemMat31 );
      }
    }

    select ( force, dispDofs ) += elemForce1;
    select ( force, presDofs ) += elemForce2;
    select ( force, phiDofs  ) += elemForce3;
  }
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix
// current implementation: consistent mass matrix

void SaturatedPorousFractureModel::getMatrix2_

    ( MatrixBuilder&          mbuilder )
{
  IdxVector   ielems     = egroup_.getIndices  ();

  const int   ielemCount = ielems.size         ();
  const int   nodeCount  = shape_->nodeCount   ();
  const int   ipCount    = shape_->ipointCount ();
  const int   dofCount   = rank_ * nodeCount;

  Cubix       grads      ( rank_, nodeCount, ipCount );
  Matrix      coords     ( rank_, nodeCount );

  Matrix      elemMat    ( dofCount, dofCount );

  Matrix      R          ( rank_, rank_ );

  Matrix      sfuncs     = shape_->getShapeFunctions ();
  Matrix      N          ( rank_, rank_ * nodeCount );
  Matrix      Nt         = N.transpose ( );

  IdxVector   inodes     ( nodeCount );
  IdxVector   idofs      ( dofCount  );

  Vector      ipWeights  ( ipCount   );

  MChain3     mc3;

  const double rho = material_->getDensity ();

  R = 0.0;

  for ( int i = 0; i < rank_ ; i++ )
  {
    R(i,i) = rho;
  }

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes, ielem  );
    nodes_.getSomeCoords ( coords, inodes );
    dofs_->getDofIndices ( idofs,  inodes, dispTypes_ );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    elemMat   = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      getShapeFuncs_ ( N, sfuncs(ALL,ip) );

      elemMat   += ipWeights[ip] * mc3.matmul ( Nt, R, N );
    }

    mbuilder.addBlock ( idofs, idofs, elemMat );
  }
}


//-----------------------------------------------------------------------
//   getArcFunc_
//-----------------------------------------------------------------------

/** Dissipated energy of the step and its derivative with respect to
 *  the state (JACOBIAN10); stored as XProps::FE_DISSIPATION, from
 *  which ConstLoadArclen computes the arc-length function. The phase
 *  fields are clipped to [0, 1]. The history is not changed.
 */

void SaturatedPorousFractureModel::getArcFunc_

  ( const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::StateVector;

  Vector  state;
  Vector  state0;

  StateVector::get    ( state,  dofs_, globdat );
  StateVector::getOld ( state0, dofs_, globdat );

  // The part of this model is assembled here, and added to the vector of
  // the solver at the end. The solver has set that to zero, and there can
  // be more fracture models.

  Vector  jac10 ( dofs_->dofCount() );
  double  jac11 = 0.0;

  jac10 = 0.0;

  IdxVector   ielems     = egroup_.getIndices ();

  const int   ielemCount = ielems.size         ();
  const int   nodeCount  = shape_->nodeCount   ();
  const int   ipCount    = shape_->ipointCount ();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;

  Cubix       grads      ( rank_, nodeCount, ipCount );
  Matrix      coords     ( rank_, nodeCount );
  Matrix      N          = shape_->getShapeFunctions ();

  Vector      disp       ( dispCount );
  Vector      phi        ( nodeCount );
  Vector      phi0       ( nodeCount );

  Matrix      stiff      ( strCount, strCount );
  Vector      stress     ( strCount );
  Vector      strain     ( strCount );
  Vector      stressP    ( strCount );

  Vector      elemjac10_0 ( dispCount );
  Vector      elemjac10_2 ( nodeCount );

  Matrix      bd         ( strCount, dispCount );
  Matrix      bdt        = bd.transpose ();

  IdxVector   inodes     ( nodeCount );
  IdxVector   phiDofs    ( nodeCount );
  IdxVector   dispDofs   ( dispCount );

  Vector      ipWeights  ( ipCount   );

  MChain1     mc1;

  double      gphi, dgphi, gphi0, dummy;
  double      fvalue = 0.0;

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );
    dofs_->getDofIndices ( phiDofs,  inodes, phiTypes_  );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    disp  = select ( state,  dispDofs );
    phi   = select ( state,  phiDofs  );
    phi0  = select ( state0, phiDofs  );

    elemjac10_0 = 0.0;
    elemjac10_2 = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      int ipoint = ipMpMap_ ( ielem, ip );

      getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

      matmul ( strain, bd, disp );

      const Vector Nip  = N( ALL,ip );

      const double pf   = std::min ( std::max ( dot ( Nip, phi  ), 0.0 ), 1.0 );
      const double pf0  = std::min ( std::max ( dot ( Nip, phi0 ), 0.0 ), 1.0 );

      getDegradation_ ( gphi0, dummy, dummy, pf0 );
      getDegradation_ ( gphi,  dgphi, dummy, pf  );

      const double Psi = material_->updateDegraded ( stress, stiff, stressP,
                                                     strain, gphi, ipoint );

      const double wip = ipWeights[ip];

      fvalue      +=  wip * ( gphi0 - gphi ) * Psi;
      elemjac10_0 +=  wip * ( gphi0 - gphi ) * mc1.matmul ( bdt, stressP );
      elemjac10_2 -=  wip * Nip * dgphi * Psi;
    }

    select ( jac10, dispDofs ) += elemjac10_0;
    select ( jac10, phiDofs  ) += elemjac10_2;
  }

  // Add the contributions of all processes. jive does this for the
  // force vectors, but not for the arc-length function.

  Ref<jem::mp::Context> mpx = jive::mp::Globdat::getMPContext ( globdat );

  fvalue = jem::mp::allsum ( *mpx, fvalue );

  exchangeBorders ( jac10, dofs_, globdat );

  Vector  totalJac10;

  params.get ( totalJac10, ArclenParams::JACOBIAN10 );

  totalJac10 += jac10;

  storeDissipation ( globdat, this, fvalue );

  params .set ( ArclenParams::JACOBIAN11,  jac11  );
}


//-----------------------------------------------------------------------
//   getUnitLoad_
//-----------------------------------------------------------------------

/** Derivative of the pressure residual with respect to the time step:
 *  - N ( S (p - p0) + alpha (evol - evol0) ) / dt^2. In the first
 *  iteration of a step (globdat "iiter" = 0, set by TSArclenModule)
 *  the reference state is that of the step before (old old state).
 *  Stored as XProps::FE_UNIT_LOAD, which ConstLoadArclen uses.
 */

void SaturatedPorousFractureModel::getUnitLoad_

  ( const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::StateVector;

  idx_t   iiter = 0;

  globdat.find ( iiter, "iiter" );

  Vector  state;
  Vector  state0;

  StateVector::get ( state, dofs_, globdat );

  if ( iiter == 0 )
  {
    StateVector::getOldOld ( state0, dofs_, globdat );
  }
  else
  {
    StateVector::getOld    ( state0, dofs_, globdat );
  }

  // The part of this model, added to the vector of the solver at the end

  Vector  unitLoad ( dofs_->dofCount() );

  unitLoad = 0.0;

  IdxVector   ielems     = egroup_.getIndices ();

  const int   ielemCount = ielems.size         ();
  const int   nodeCount  = shape_->nodeCount   ();
  const int   ipCount    = shape_->ipointCount ();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;

  Cubix       grads      ( rank_, nodeCount, ipCount );
  Matrix      coords     ( rank_, nodeCount );
  Matrix      N          = shape_->getShapeFunctions ();

  Vector      disp       ( dispCount );
  Vector      pres       ( nodeCount );
  Vector      phi        ( nodeCount );
  Vector      disp0      ( dispCount );
  Vector      pres0      ( nodeCount );

  Vector      strain     ( strCount );
  Vector      strain0    ( strCount );

  Vector      elemUnitForce2 ( nodeCount );

  Matrix      bd         ( strCount, dispCount );

  IdxVector   inodes     ( nodeCount );
  IdxVector   dispDofs   ( dispCount );
  IdxVector   presDofs   ( nodeCount );
  IdxVector   phiDofs    ( nodeCount );

  Vector      ipWeights  ( ipCount   );

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );
    dofs_->getDofIndices ( presDofs, inodes, presTypes_ );
    dofs_->getDofIndices ( phiDofs,  inodes, phiTypes_  );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    disp  = select ( state,  dispDofs );
    pres  = select ( state,  presDofs );
    phi   = select ( state,  phiDofs  );

    disp0 = select ( state0, dispDofs );
    pres0 = select ( state0, presDofs );

    elemUnitForce2 = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

      matmul ( strain,  bd, disp  );
      matmul ( strain0, bd, disp0 );

      const Vector Nip  = N( ALL,ip );
      const double p    = dot ( Nip, pres  );
      const double p0   = dot ( Nip, pres0 );
      const double pf   = dot ( Nip, phi   );

      double n  = n0_;

      if ( pf > 0.8 && fracPorosity_ )
      {
        n += 25. * std::pow ( pf - 0.8, 2.0 ) * ( 1.0 - n0_ );
      }

      const double Sto   = ( ( alpha_ - n ) / Ks_ ) + ( n / Kf_ );

      const double evol  = dot ( voigtDiv_, strain  );
      const double evol0 = dot ( voigtDiv_, strain0 );

      elemUnitForce2 -= ipWeights[ip] * ( Nip * ( 1.0 / ( dtime_ * dtime_ ) ) *
                        ( Sto * ( p - p0 ) + alpha_ * ( evol - evol0 ) ) );
    }

    select ( unitLoad, presDofs ) += elemUnitForce2;
  }

  // Add the contributions of the other processes on the borders (MPI);
  // TSArclenModule does not exchange the unit load.

  exchangeBorders ( unitLoad, dofs_, globdat );

  Vector  totalLoad;

  params.get ( totalLoad, ArclenParams::UNIT_LOAD );

  totalLoad += unitLoad;

  globdat.set ( XProps::FE_UNIT_LOAD, totalLoad );
}


//-----------------------------------------------------------------------
//   setTaylorHoodConstraints_
//-----------------------------------------------------------------------


void SaturatedPorousFractureModel::setTaylorHoodConstraints_

    ( Constraints& cons )
{
  using jive::geom::Geometries;

  IdxVector     ielems     = egroup_.getIndices ();

  const int     ielemCount = ielems   .size     ();
  const int     nodeCount  = shape_->nodeCount  ();
  const String  shapeGeom  = shape_->getGeometry ();

  IdxVector     inodes     ( nodeCount );
  IdxVector     idofs      ( nodeCount );
  IdxVector     jdofs      ( 2 );
  Vector        coeffs     ( 2 );

  IntMatrix     cdofs;

  // only for quadratic elements

  if      ( shapeGeom == Geometries::LINE        && nodeCount == 2 )
  {
    return;
  }
  else if ( shapeGeom == Geometries::TRIANGLE    && nodeCount == 3 )
  {
    return;
  }
  else if ( shapeGeom == Geometries::SQUARE      && nodeCount == 4 )
  {
    return;
  }
  else if ( shapeGeom == Geometries::TETRAHEDRON && nodeCount == 4 )
  {
    return;
  }
  else if ( shapeGeom == Geometries::CUBE        && nodeCount == 8 )
  {
    return;
  }

  System::info() << myName_
                 << " : initializing constraints for Taylor-Hood element ...\n";

  // Row 0: local index of the constrained (mid-side) node; rows 1 and
  // 2: the two corner nodes of the edge.

  if      ( shapeGeom == Geometries::LINE && nodeCount == 3 )
  {
    cdofs.resize ( 3, 1 );

    cdofs(0,0) = 1;  cdofs(1,0) = 0;  cdofs(2,0) = 2;
  }
  else if ( shapeGeom == Geometries::TRIANGLE && nodeCount == 6 )
  {
    cdofs.resize ( 3, 3 );

    cdofs(0,0) = 1;  cdofs(1,0) = 0;  cdofs(2,0) = 2;
    cdofs(0,1) = 3;  cdofs(1,1) = 2;  cdofs(2,1) = 4;
    cdofs(0,2) = 5;  cdofs(1,2) = 4;  cdofs(2,2) = 0;
  }
  else if ( shapeGeom == Geometries::SQUARE && nodeCount == 8 )
  {
    cdofs.resize ( 3, 4 );

    cdofs(0,0) = 1;  cdofs(1,0) = 0;  cdofs(2,0) = 2;
    cdofs(0,1) = 3;  cdofs(1,1) = 2;  cdofs(2,1) = 4;
    cdofs(0,2) = 5;  cdofs(1,2) = 4;  cdofs(2,2) = 6;
    cdofs(0,3) = 7;  cdofs(1,3) = 6;  cdofs(2,3) = 0;
  }
  else if ( shapeGeom == Geometries::TETRAHEDRON && nodeCount == 10 )
  {
    cdofs.resize ( 3, 6 );

    cdofs(0,0) = 1;  cdofs(1,0) = 0;  cdofs(2,0) = 2;
    cdofs(0,1) = 3;  cdofs(1,1) = 2;  cdofs(2,1) = 4;
    cdofs(0,2) = 5;  cdofs(1,2) = 4;  cdofs(2,2) = 0;
    cdofs(0,3) = 6;  cdofs(1,3) = 9;  cdofs(2,3) = 0;
    cdofs(0,4) = 7;  cdofs(1,4) = 9;  cdofs(2,4) = 1;
    cdofs(0,5) = 8;  cdofs(1,5) = 9;  cdofs(2,5) = 4;
  }
  else if ( shapeGeom == Geometries::CUBE && nodeCount == 20 )
  {
    cdofs.resize ( 3, 12 );

    cdofs(0,0)  = 1;   cdofs(1,0)  = 0;   cdofs(2,0)  = 2;
    cdofs(0,1)  = 3;   cdofs(1,1)  = 2;   cdofs(2,1)  = 4;
    cdofs(0,2)  = 5;   cdofs(1,2)  = 4;   cdofs(2,2)  = 6;
    cdofs(0,3)  = 7;   cdofs(1,3)  = 6;   cdofs(2,3)  = 0;
    cdofs(0,4)  = 8;   cdofs(1,4)  = 0;   cdofs(2,4)  = 12;
    cdofs(0,5)  = 9;   cdofs(1,5)  = 2;   cdofs(2,5)  = 14;
    cdofs(0,6)  = 10;  cdofs(1,6)  = 4;   cdofs(2,6)  = 16;
    cdofs(0,7)  = 11;  cdofs(1,7)  = 6;   cdofs(2,7)  = 18;
    cdofs(0,8)  = 15;  cdofs(1,8)  = 14;  cdofs(2,8)  = 16;
    cdofs(0,9)  = 17;  cdofs(1,9)  = 16;  cdofs(2,9)  = 18;
    cdofs(0,10) = 19;  cdofs(1,10) = 18;  cdofs(2,10) = 12;
    cdofs(0,11) = 13;  cdofs(1,11) = 12;  cdofs(2,11) = 14;
  }
  else
  {
    throw IllegalInputException (
      getContext (),
      String::format (
        "unsupported shape geometry: %S%d",
        &shapeGeom,
        nodeCount
      )
    );
  }

  coeffs = 0.5;

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes, ielem );
    dofs_->getDofIndices ( idofs,  inodes, presTypes_ );

    for ( int j = 0; j < cdofs.size(1); j++ )
    {
      int  idof = idofs[cdofs(0,j)];

      if ( cons.isSlaveDof( idof ) )
      {
        cons.eraseConstraint( idof );
      }

      jdofs[0] = idofs[cdofs(1,j)];
      jdofs[1] = idofs[cdofs(2,j)];

      cons.addConstraint ( idof, jdofs, coeffs );
    }
  }
}


//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  SaturatedPorousFractureModel::initializeIPMPMap_ ( )

{
  IdxVector     ielems     = egroup_.getIndices  ();

  const idx_t   ielemCount = ielems.size         ();
  const idx_t   ipCount    = shape_->ipointCount ();

  idx_t         ipoint     = 0;

  for ( idx_t ie = 0; ie < ielemCount; ie++ )
  {
    const idx_t  ielem = ielems[ie];

    for ( idx_t ip = 0; ip < ipCount; ip++, ipoint++ )
    {
      ipMpMap_ ( ielem, ip ) = ipoint;
    }
  }
}


//-----------------------------------------------------------------------
//   getTable_
//-----------------------------------------------------------------------


bool SaturatedPorousFractureModel::getTable_

  ( const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::ActionParams;

  Ref<XTable>  table;
  Vector       weights;
  String       name;

  params.get ( table,   ActionParams::TABLE );
  params.get ( name,    ActionParams::TABLE_NAME );
  params.get ( weights, ActionParams::TABLE_WEIGHTS );

  const bool onNodes = ( table->getRowItems() == nodes_.getData() );
  const bool onElems = ( table->getRowItems() == elems_.getData() );

  if ( ! ( onNodes || onElems ) )
  {
    return false;
  }

  if ( name == "stress" )
  {
    getPostData_ ( *table, weights, 0, onNodes, globdat );
    return true;
  }

  if ( name == "strain" )
  {
    getPostData_ ( *table, weights, 1, onNodes, globdat );
    return true;
  }

  if ( name == "history" )
  {
    getPostData_ ( *table, weights, 2, onNodes, globdat );
    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getPostData_
//-----------------------------------------------------------------------

/** Degraded effective stress (g sigma+ + sigma-), strain or history in
 *  the integration points. Nodal output: shape function weighted
 *  values (smoothed by the caller). Element output: the integration
 *  point mean, with weight 1. The history is not changed.
 */

void SaturatedPorousFractureModel::getPostData_

  ( XTable&            table,
    const Vector&      weights,
    const int          what,
    const bool         nodal,
    const Properties&  globdat )

{
  using jive::model::StateVector;

  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;
  const int   colCount   = ( what == 2 ) ? 1 : strCount;

  Vector      state;

  StateVector::get ( state, dofs_, globdat );

  Cubix       grads     ( rank_, nodeCount, ipCount );
  Matrix      coords    ( rank_, nodeCount );
  Matrix      sfuncs    = shape_->getShapeFunctions();

  Vector      disp      ( dispCount );
  Vector      phi       ( nodeCount );
  Matrix      stiff     ( strCount, strCount );
  Vector      stress    ( strCount );
  Vector      stressP   ( strCount );
  Vector      strain    ( strCount );
  Vector      value     ( colCount );
  Matrix      bd        ( strCount, dispCount );

  IdxVector   inodes    ( nodeCount );
  IdxVector   dispDofs  ( dispCount );
  IdxVector   phiDofs   ( nodeCount );
  Vector      ipWeights ( ipCount );

  Matrix      ndData    ( nodeCount, colCount );
  Vector      ndWeights ( nodeCount );
  Vector      elData    ( colCount );

  IdxVector   jcols     ( colCount );

  double      gphi, dummy;

  if ( what == 2 )
  {
    jcols[0] = table.addColumn ( "history" );
  }
  else
  {
    for ( int i = 0; i < strCount; i++ )
    {
      jcols[i] = table.addColumn ( STRESS_NAMES[rank_][i] );
    }
  }

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );
    dofs_->getDofIndices ( phiDofs,  inodes, phiTypes_  );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    disp = select ( state, dispDofs );
    phi  = select ( state, phiDofs  );

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      const int ipoint = ipMpMap_ ( ielem, ip );

      if ( what == 2 )
      {
        value[0] = hist_[ipoint];
      }
      else
      {
        getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

        matmul ( strain, bd, disp );

        if ( what == 0 )
        {
          getDegradation_ ( gphi, dummy, dummy,
                            dot ( sfuncs(ALL,ip), phi ) );

          material_->updateDegraded ( stress, stiff, stressP,
                                      strain, gphi, ipoint );

          value = stress;
        }
        else
        {
          value = strain;
        }
      }

      if ( nodal )
      {
        ndData    += matmul ( sfuncs(ALL,ip), value );
        ndWeights += sfuncs(ALL,ip);
      }
      else
      {
        elData    += value;
      }
    }

    if ( nodal )
    {
      select ( weights, inodes ) += ndWeights;
      table.addBlock ( inodes, jcols, ndData );
    }
    else
    {
      elData          /= (double) ipCount;
      weights[ielem]  += 1.0;
      table.addRowValues ( ielem, jcols, elData );
    }
  }
}


//-----------------------------------------------------------------------
//   setStepSize_
//-----------------------------------------------------------------------

void SaturatedPorousFractureModel::setStepSize_

  ( const Properties&  params,
    const Properties&  globdat )

{
  double       dt;

  params.get ( dt,  XProps::STEP_SIZE   );

  System::info() << myName_ << " : setting step size to " << dt << " ("
    << dt / dtime_ * 100 << "% of previous step size)" << "\n";

  dtime_ = dt;

  // In a step whose time this model advanced (e.g. TSArclenModule
  // computes the step size): the time follows the new step size

  if ( ownTime_ )
  {
    double t0 = 0.0;

    globdat.get ( t0, Globdat::OLD_TIME );
    globdat.set ( Globdat::TIME, t0 + dtime_ );
  }
}


//-----------------------------------------------------------------------
//   initTime_, advanceTime_, commitTime_, cancelTime_
//-----------------------------------------------------------------------

/** The model advances the time by dtime in a step only if nothing else
 *  has changed the time since the last commit. A stepper (such as
 *  AdaptiveStepping) advances the time before the solver sends
 *  ADVANCE, and then owns it; so does a model that comes first in the
 *  model tree. The time is thus advanced once per step.
 */

void SaturatedPorousFractureModel::initTime_ ( const Properties& globdat )
{
  double t = 0.0;

  if ( ! globdat.find ( t, Globdat::TIME ) )
  {
    globdat.set ( Globdat::TIME,     t );
    globdat.set ( Globdat::OLD_TIME, t );
  }

  lastTime_ = t;
  ownTime_  = false;
}


void SaturatedPorousFractureModel::advanceTime_ ( const Properties& globdat )
{
  double t = 0.0;

  globdat.find ( t, Globdat::TIME );

  // The same step again (converged, not accepted, no CANCEL): keep
  // the time of this step, with the current step size

  if ( ownTime_ )
  {
    globdat.set ( Globdat::TIME, lastTime_ + dtime_ );
    return;
  }

  ownTime_ = ( t == lastTime_ );

  if ( ownTime_ )
  {
    globdat.set ( Globdat::OLD_TIME, t );
    globdat.set ( Globdat::TIME,     t + dtime_ );
  }
}


void SaturatedPorousFractureModel::commitTime_ ( const Properties& globdat )
{
  double t = 0.0;

  globdat.find ( t, Globdat::TIME );

  if ( ownTime_ )
  {
    globdat.set ( Globdat::OLD_TIME, t );
  }

  lastTime_ = t;
  ownTime_  = false;
}


void SaturatedPorousFractureModel::cancelTime_ ( const Properties& globdat )
{
  if ( ownTime_ )
  {
    globdat.set ( Globdat::TIME, lastTime_ );
  }

  ownTime_ = false;
}


//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newSaturatedPorousFractureModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newSaturatedPorousFractureModel

  ( const String&       name,
    const Properties&   conf,
    const Properties&   props,
    const Properties&   globdat )

{
  return newInstance<SaturatedPorousFractureModel> ( name, conf, props, globdat );
}


//-----------------------------------------------------------------------
//   declareSaturatedPorousFractureModel
//-----------------------------------------------------------------------


void declareSaturatedPorousFractureModel ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( "SaturatedPorousFracture",
                          & newSaturatedPorousFractureModel );
}
