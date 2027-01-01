
/** @file SaturatedPorousModel.cpp
 *  @brief Saturated porous media model.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 04 March 2022
 *
 *  Updates (when, what and who)
 *     - [11 March 2022] added option for perturbation
 *       based numerical stabilization (RB),
 *       DOI: 10.1002/nme2295
 *
 *     - [14 March 2022] modified pressure equation to
 *       obtain a symmetric stiffness matrix (RB)
 *
 *     - [22 March 2022] time step-size (dtime) can be
 *       modified by the solver that throws an action
 *       XImpActParams::SET_STEP_SIZE. (RB)
 *
 *     - [27 December 2023] getMatrix_ returns the internal force if
 *       mbuilder = nullptr. (RB)
 *
 *     - [20 December 2026] Ported to eagle, see SaturatedPorousModel.h.
 *       (RB)
 */

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jive/model/Actions.h>
#include <jive/geom/Geometries.h>

/* Include other headers */

#include "fem/research/poromech/FalconPoroMechModels.h"
#include "fem/research/poromech/SaturatedPorousModel.h"
#include "util/XNames.h"
#include "util/Constants.h"
#include "util/ParallelUtils.h"

//=======================================================================
//   class SaturatedPorousModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  SaturatedPorousModel::DOF_NAMES[3]      = { "ux", "uy", "uz" };
const char*  SaturatedPorousModel::PRES_NAME         = "p";
const char*  SaturatedPorousModel::SHAPE_PROP        = "shape";
const char*  SaturatedPorousModel::MATERIAL_PROP     = "material";

const char*  SaturatedPorousModel::STRESS_NAMES[4][6] =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

const char*  SaturatedPorousModel::INTRIN_PERM_PROP  = "intrinPerm";
const char*  SaturatedPorousModel::FLUID_VISC_PROP   = "fluidVisc";
const char*  SaturatedPorousModel::SOLID_STIFF_PROP  = "solidStiff";
const char*  SaturatedPorousModel::FLUID_STIFF_PROP  = "fluidStiff";
const char*  SaturatedPorousModel::POROSITY_PROP     = "porosity";
const char*  SaturatedPorousModel::BIOT_COEFF_PROP   = "biotCoeff";
const char*  SaturatedPorousModel::DTIME_PROP        = "dtime";

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


SaturatedPorousModel::SaturatedPorousModel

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

  // Make sure that the number of spatial dimensions (the rank of the
  // mesh) is valid.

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

  // Make sure that the rank of the shape matches the rank of the
  // mesh.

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

  // Make sure that each element has the same number of nodes as the
  // shape object.

  elems_.checkSomeElements (
    context,
    egroup_.getIndices (),
    shape_->nodeCount  ()
  );

  // Get the DOF space, add displacement and pressure DOFs

  dofs_ = XDofSpace::get ( nodes_.getData(), globdat );

  dofTypes_.resize ( rank_ + 1 );

  // Make a shallow copy of the first part of the dofTypes_ array.

  dispTypes_.ref ( dofTypes_[slice(BEGIN,rank_)] );

  for ( int i = 0; i < rank_; i++ )
  {
    dispTypes_[i] = dofs_->addType ( DOF_NAMES[i] );
  }

  // Make a shallow copy of the last part of the dofTypes_ array.

  presTypes_.ref ( dofTypes_[slice(rank_,END)] );

  presTypes_[0] = dofs_->addType ( PRES_NAME );

  dofs_->addDofs (
    elems_.getUniqueNodesOf ( egroup_.getIndices() ),
    dofTypes_
  );

  // Create a material model object; only small strain materials.

  material_ = newMaterial ( rank_, MATERIAL_PROP, myConf, myProps, globdat );

  if ( material_->getKinematics() != Material::SMALL_STRAIN )
  {
    throw IllegalInputException (
      context,
      "material `" + joinNames ( myName_, MATERIAL_PROP ) +
      "' is a large strain material; SaturatedPorous needs a "
      "small strain material (e.g. Hooke)"
    );
  }

  material_->allocPoints ( shape_->ipointCount() * egroup_.size() );

  initializeIPMPMap_ ();

  // Select the correct functions for computing the B-matrix and the
  // N-matrix.

  getShapeGrads_ = getShapeGradsFunc ( rank_ );
  getShapeFuncs_ = getShapeFunc      ( rank_ );

  // Configure poromechanical parameters

  kappa_       = 1.0e-12;
  myProps.find ( kappa_, INTRIN_PERM_PROP );
  myConf. set  ( INTRIN_PERM_PROP, kappa_ );

  mu_          = 8.9e-4;
  myProps.find ( mu_, FLUID_VISC_PROP );
  myConf. set  ( FLUID_VISC_PROP, mu_ );

  Ks_          = 1.0e+10;
  myProps.find ( Ks_, SOLID_STIFF_PROP );
  myConf. set  ( SOLID_STIFF_PROP, Ks_ );

  Kf_          = 2.0e+09;
  myProps.find ( Kf_, FLUID_STIFF_PROP );
  myConf. set  ( FLUID_STIFF_PROP, Kf_ );

  phi_         = 0.375;
  myProps.find ( phi_, POROSITY_PROP );
  myConf. set  ( POROSITY_PROP, phi_ );

  alpha_      = 1.0;
  myProps.find ( alpha_, BIOT_COEFF_PROP );
  myConf. set  ( BIOT_COEFF_PROP, alpha_ );

  dtime_       = 1.0;
  myProps.find ( dtime_, DTIME_PROP );
  myConf. set  ( DTIME_PROP, dtime_ );

  // Compute derived quantities

  Sto_  = ( phi_ / Kf_ ) + ( alpha_ - phi_ ) / Ks_;

  lastTime_ = 0.0;
  ownTime_  = false;
  Keff_ = kappa_ / mu_ ;

  // Voigt form of the identity: the normal components (xx, yy, zz).
  // In 2D, zz is the out-of-plane component, zero in plane strain.

  voigtDiv_.resize ( STRAIN_COUNTS[rank_] );
  voigtDiv_ = 0.0;

  for ( int i = 0; i < rank_; i++ )
  {
    voigtDiv_[i] = 1.0;
  }
}


SaturatedPorousModel::~SaturatedPorousModel ()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void SaturatedPorousModel::configure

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
      "SaturatedPorous does not support AXISYMMETRIC; use "
      "PLANE_STRAIN or PLANE_STRESS"
    );
  }
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void SaturatedPorousModel::getConfig ( const Properties& conf,
                                       const Properties& globdat )  const
{
  Properties  myConf  = conf  .makeProps ( myName_ );
  Properties  matConf = myConf.makeProps ( MATERIAL_PROP );

  material_->getConfig ( matConf, globdat );

  myConf.set ( DTIME_PROP, dtime_ );
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool SaturatedPorousModel::takeAction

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

    Vector  state0;
    Vector  state;
    Vector  force;
    double  time0 = 0.0;
    double  time  = 0.0;

    if ( action == Actions::GET_MATRIX0 )
    {
      params.get ( mbuilder, ActionParams::MATRIX0 );
    }

    params.get ( force, ActionParams::INT_VECTOR );

    // Get the old step and current state.

    StateVector::getOld ( state0, dofs_, globdat );
    StateVector::get    ( state,  dofs_, globdat );

    globdat.find ( time0, Globdat::OLD_TIME );
    globdat.find ( time,  Globdat::TIME     );

    runOnAll ( globdat, [&] ()
    {
      getMatrix_ ( mbuilder, force, state0, state, time0, time );
    } );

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

  // During initialization of the model, the pressure dofs of the
  // mid nodes of all domain elements are linearly constrained to
  // the corner nodes of the respective edge. This yields a Taylor
  // Hood element.

  if ( action == Actions::INIT )
  {
    Ref<Constraints>  cons = Constraints::get ( dofs_, globdat );

    setConstraints_ ( *cons );

    initTime_ ( globdat );

    return true;
  }

  // ADVANCE: a new step; advance the time by dtime if no stepper does

  if ( action == Actions::ADVANCE )
  {
    advanceTime_ ( globdat );

    return true;
  }

  // COMMIT: the step has converged; accept the material state and the
  // time.

  if ( action == Actions::COMMIT )
  {
    material_->commit ();

    commitTime_ ( globdat );

    return true;
  }

  // CANCEL: the step was rejected; restore the material state and the
  // time.

  if ( action == Actions::CANCEL )
  {
    material_->cancel ();

    cancelTime_ ( globdat );

    return true;
  }

  // GET_TABLE: post-processing (stress, strain).

  if ( action == Actions::GET_TABLE )
  {
    return getTable_ ( params, globdat );
  }

  // SET_STEP_SIZE: a solver (e.g. AdaptiveStepping) changes the time
  // step.

  if ( action == XActions::SET_STEP_SIZE )
  {
    setStepSize_ ( params, globdat );

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------


void SaturatedPorousModel::getMatrix_

  ( Ref<MatrixBuilder>      mbuilder,
    const Vector&           force,
    const Vector&           state0,
    const Vector&           state,
    const double            time0,
    const double            time )

{
  IdxVector   ielems     = egroup_.getIndices ();

  const int   ielemCount = ielems.size         ();
  const int   nodeCount  = shape_->nodeCount   ();
  const int   ipCount    = shape_->ipointCount ();
  const int   strCount   = STRAIN_COUNTS[rank_];

  // number of displacement and pressure dofs

  const int   dispCount  = nodeCount * rank_;
  const int   presCount  = nodeCount;

  Cubix       grads      ( rank_, nodeCount, ipCount );
  Matrix      coords     ( rank_, nodeCount );

  Matrix      N          = shape_->getShapeFunctions ();

  // current and old step element state: displacement and pressure

  Vector      pres       ( presCount );
  Vector      disp       ( dispCount );
  Vector      pres0      ( presCount );
  Vector      disp0      ( dispCount );

  Matrix      stiff      ( strCount, strCount );
  Vector      stress     ( strCount );
  Vector      strain     ( strCount );
  Vector      strain0    ( strCount );

  // internal force vector: displacement and pressure

  Vector      elemForce1 ( dispCount );
  Vector      elemForce2 ( presCount );

  // element stiffness matrices (four components)

  Matrix      elemMat1   ( dispCount, dispCount ); // disp-disp
  Matrix      elemMat2   ( dispCount, presCount ); // disp-pres
  Matrix      elemMat3   ( presCount, dispCount ); // pres-disp
  Matrix      elemMat4   ( presCount, presCount ); // pres-pres

  // B matrices: displacement and pressure

  Matrix      bd         ( strCount, dispCount );
  Matrix      bdt        = bd.transpose ();

  Matrix      be         ( rank_, presCount );
  Matrix      bet        = be.transpose ();

  IdxVector   inodes     ( nodeCount );
  IdxVector   presDofs   ( presCount );
  IdxVector   dispDofs   ( dispCount );

  Vector      ipWeights  ( ipCount   );

  MChain1     mc1;
  MChain2     mc2;
  MChain3     mc3;

  double      wip;

  // Iterate over all elements assigned to this model.

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    // Get the global element index.

    int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( presDofs, inodes, presTypes_ );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );

    // Compute the spatial derivatives of the element shape
    // functions in the integration points.

    shape_->getShapeGradients ( grads, ipWeights, coords );

    // Get current and old step nodal displacements and pressures

    pres  = select ( state,  presDofs );
    disp  = select ( state,  dispDofs );
    pres0 = select ( state0, presDofs );
    disp0 = select ( state0, dispDofs );

    // Initialize the internal forces and the tangent stiffness
    // matrix. The pressure rows (elemMat3, elemMat4) are also needed
    // for the internal force.

    elemForce1 = 0.0;
    elemForce2 = 0.0;
    elemMat3   = 0.0;
    elemMat4   = 0.0;

    if ( mbuilder != nullptr )
    {
      elemMat1   = 0.0;
      elemMat2   = 0.0;
    }

    // Loop on integration points

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      // get the corresponding material point ipoint
      // of element ielem integration point ip from the mapping

      int ipoint = ipMpMap_ ( ielem, ip );

      // Compute the B-matrix of the displacement and the pressure

      getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

      be = grads(ALL,ALL,ip);

      // Compute the strains

      matmul ( strain,  bd, disp  );
      matmul ( strain0, bd, disp0 );

      // Compute the integration point pressures

      Vector Nip          = N( ALL,ip );

      double p0           = dot ( Nip, pres0 );

      // Update the material model (effective stress).

      material_->update ( stress, stiff,
                          strain0, strain,
                          time0, time,
                          0.0, 0.0,
                          ipoint );

      // compute stiffness matrix components

      wip         = ipWeights[ip];

      if ( mbuilder != nullptr )
      {
        elemMat1   += wip * mc3.matmul ( bdt, stiff, bd );
        elemMat2   -= wip * alpha_ * mc2.matmul ( bdt, matmul ( voigtDiv_, Nip ) );
      }

      elemMat3     -= wip * alpha_ * mc2.matmul ( matmul ( Nip, voigtDiv_ ), bd );
      elemMat4     -= wip * ( Sto_ * matmul ( Nip, Nip )
                              + dtime_ * Keff_ * mc2.matmul ( bet, be ) );

      // compute internal forces

      double p     = dot ( Nip, pres );

      elemForce1 +=  wip * ( mc1.matmul ( bdt, stress ) );
      elemForce1 -=  wip * alpha_ * p * ( mc1.matmul ( bdt, voigtDiv_ ) );
      elemForce2 +=  wip * ( Sto_ * p0 * Nip  );

    }  // end of loop on integration points

    elemForce2   +=  mc1.matmul ( elemMat3, disp ) - mc1.matmul ( elemMat3, disp0 );
    elemForce2   +=  mc1.matmul ( elemMat4, pres );

    // Assembly ...

    if ( mbuilder != nullptr )
    {
      mbuilder -> addBlock ( dispDofs, dispDofs, elemMat1 );
      mbuilder -> addBlock ( dispDofs, presDofs, elemMat2 );
      mbuilder -> addBlock ( presDofs, dispDofs, elemMat3 );
      mbuilder -> addBlock ( presDofs, presDofs, elemMat4 );
    }

    select ( force, dispDofs )  += elemForce1;
    select ( force, presDofs )  += elemForce2;
  }
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix
// current implementation: consistent mass matrix

void SaturatedPorousModel::getMatrix2_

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

  // Iterate over all elements assigned to this model.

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
//   setConstraints_
//-----------------------------------------------------------------------


void SaturatedPorousModel::setConstraints_ ( Constraints& cons )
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

  // only do this constraint for high order elements
  // not for linear elements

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

  // Determine which pressure DOFS are to be constrained. The
  // first row of the cdofs matrix contains the DOF indices to be
  // constrained, and the other two rows contain the DOF indices of
  // the two master nodes. Note that the DOF indices are local with
  // respect to an element. They will be translated to global DOF
  // indices below.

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

  // Determine the constraint coefficients.

  coeffs = 0.5;

  // Iterate over all elements assigned to this model.

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes, ielem );
    dofs_->getDofIndices ( idofs,  inodes, presTypes_ );

    for ( int j = 0; j < cdofs.size(1); j++ )
    {
      // Get the global index of the DOF to be constrained.

      int  idof = idofs[cdofs(0,j)];

      // A DOF shared by two elements is constrained twice; keep the
      // last constraint (both are the same).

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


void  SaturatedPorousModel::initializeIPMPMap_ ( )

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


bool SaturatedPorousModel::getTable_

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
    getPostData_ ( *table, weights, true,  onNodes, globdat );
    return true;
  }

  if ( name == "strain" )
  {
    getPostData_ ( *table, weights, false, onNodes, globdat );
    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getPostData_
//-----------------------------------------------------------------------

/** Effective stresses (or strains) in the integration points. Nodal
 *  output: shape function weighted values (smoothed by the caller).
 *  Element output: the integration point mean, with weight 1.
 */

void SaturatedPorousModel::getPostData_

  ( XTable&            table,
    const Vector&      weights,
    const bool         wantStress,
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

  Vector      state0;
  Vector      state;
  double      time0 = 0.0;
  double      time  = 0.0;

  StateVector::getOld ( state0, dofs_, globdat );
  StateVector::get    ( state,  dofs_, globdat );

  globdat.find ( time0, Globdat::OLD_TIME );
  globdat.find ( time,  Globdat::TIME     );

  Cubix       grads     ( rank_, nodeCount, ipCount );
  Matrix      coords    ( rank_, nodeCount );
  Matrix      sfuncs    = shape_->getShapeFunctions();

  Vector      disp0     ( dispCount );
  Vector      disp      ( dispCount );
  Matrix      stiff     ( strCount, strCount );
  Vector      stress    ( strCount );
  Vector      strain0   ( strCount );
  Vector      strain    ( strCount );
  Matrix      bd        ( strCount, dispCount );

  IdxVector   inodes    ( nodeCount );
  IdxVector   dispDofs  ( dispCount );
  Vector      ipWeights ( ipCount );

  Matrix      ndData    ( nodeCount, strCount );
  Vector      ndWeights ( nodeCount );
  Vector      elData    ( strCount );

  IdxVector   jcols     ( strCount );

  for ( int i = 0; i < strCount; i++ )
  {
    jcols[i] = table.addColumn ( STRESS_NAMES[rank_][i] );
  }

  for ( int ie = 0; ie < ielemCount; ie++ )
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes  ( inodes,   ielem  );
    nodes_.getSomeCoords ( coords,   inodes );
    dofs_->getDofIndices ( dispDofs, inodes, dispTypes_ );

    shape_->getShapeGradients ( grads, ipWeights, coords );

    disp0 = select ( state0, dispDofs );
    disp  = select ( state,  dispDofs );

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      const int ipoint = ipMpMap_ ( ielem, ip );

      getShapeGrads_ ( bd, grads(ALL,ALL,ip) );

      matmul ( strain0, bd, disp0 );
      matmul ( strain,  bd, disp  );

      if ( wantStress )
      {
        material_->update ( stress, stiff,
                            strain0, strain,
                            time0, time,
                            0.0, 0.0,
                            ipoint );
      }

      const Vector& value = wantStress ? stress : strain;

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

void SaturatedPorousModel::setStepSize_

  ( const Properties&  params,
    const Properties&  globdat )

{
  double       dt;
  params.get ( dt,  XProps::STEP_SIZE   );

  System::debug() << "Setting step size to " << dt << " ("
    << dt / dtime_ * 100 << "% of previous step size)" << "\n";

  dtime_ = dt;

  // In a step whose time this model advanced: the time follows the new
  // step size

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

void SaturatedPorousModel::initTime_ ( const Properties& globdat )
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


void SaturatedPorousModel::advanceTime_ ( const Properties& globdat )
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


void SaturatedPorousModel::commitTime_ ( const Properties& globdat )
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


void SaturatedPorousModel::cancelTime_ ( const Properties& globdat )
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
//   newSaturatedPorousModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newSaturatedPorousModel

  ( const String&       name,
    const Properties&   conf,
    const Properties&   props,
    const Properties&   globdat )

{
  return newInstance<SaturatedPorousModel> ( name, conf, props, globdat );
}


//-----------------------------------------------------------------------
//   declareSaturatedPorousModel
//-----------------------------------------------------------------------


void declareSaturatedPorousModel ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( "SaturatedPorous", & newSaturatedPorousModel );
}
